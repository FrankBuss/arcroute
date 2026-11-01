//! Topological routing: A* over the gaps between existing crossings on the triangulation
//! edges, with layer changes at vias (`search`), and negotiated congestion with rip-up and
//! re-route (`negotiate`).
//!
//! A connection starts and ends at its pads or at the net's tree: a via or branch node of it,
//! or a new branch node on one of its wires. A via becomes a vertex of every signal layer when
//! a route places it, a branch node a vertex of its layer, and both go again when no wire uses
//! them any more (`vertices`). A search may ask for a free via site or a new branch node; they
//! are placed, and the connection is searched again, now through their vertices. A new wire
//! is laid by the band at once: one the band cannot lay goes again. After every change, the
//! edges the triangulation edits made are checked for room, and the wires that lost theirs
//! are ripped up.

use crate::board::{Board, ObstacleKind, Pad};
use crate::geom::{orient, point_seg_dist, V};
use crate::sites::Sites;
use crate::sketch::{Assume, BoundaryItem, Insert, Sketch, Step, Wire};
use crate::tri::{Block, LayerTri};
use ordered_float::OrderedFloat;
use rustc_hash::{FxHashMap as HashMap, FxHashSet as HashSet};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

#[derive(Debug, Clone)]
pub struct RouteParams {
    pub via_cost: f64,
    /// rip-up price of a standard wire in pass 1 (mm of trace); grows linearly with the pass
    pub ripup_cost: f64,
    pub history_cost: f64,
    pub max_expansions: usize,
    pub verbose: bool,
    /// seconds after which the negotiation stops
    pub time_budget: f64,
    pub seed: u64,
}

impl Default for RouteParams {
    fn default() -> Self {
        RouteParams { via_cost: 12.0, ripup_cost: 3.0, history_cost: 0.5, max_expansions: 150_000, verbose: false, time_budget: 240.0, seed: 1 }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Target {
    Pad(usize),
    Plane,
}

#[derive(Debug, Clone)]
pub struct Conn {
    pub net: usize,
    src: usize,
    target: Target,
    wire: Option<usize>,
    pub rips: usize,
    /// given up (the band could not lay its wire): not routed again
    given_up: bool,
    fails: usize,
    /// straight distance of the connection
    straight: f64,
    /// geometric length of the routed sketch path
    len: f64,
    /// random factor of this pass (Freerouting randomizes the rip-up price from pass 4 on)
    rand: f64,
}

pub struct Router<'a> {
    board: &'a Board,
    /// the triangulation of every signal layer
    pub tris: Vec<LayerTri>,
    pub sites: Sites,
    pub sketch: Sketch,
    pub params: RouteParams,
    /// pad -> (tri layer index, boundary edges) per layer
    pad_edges: Vec<Vec<(usize, Vec<usize>)>>,
    pub log: Vec<String>,
    pub conns: Vec<Conn>,
    wire_conn: HashMap<usize, usize>,
    site_hist: Vec<f64>,
    pass: usize,
    pub rip_count: usize,
    rng: u64,
    /// via sites no wire uses any more whose vertices are still to be removed
    orphans: Vec<usize>,
}

/// A path a search found.
#[derive(Debug, Clone, Default)]
struct Found {
    steps: Vec<Step>,
    /// (layer, edge, gap, width) per crossing
    gaps: Vec<(usize, usize, usize, f64)>,
    geo_len: f64,
    /// the new branch nodes it starts or ends at (their sites come when they are placed):
    /// (layer, wire split, its step before)
    nodes: Vec<(usize, usize, usize)>,
}

mod negotiate;
mod search;
mod vertices;

impl<'a> Router<'a> {
    pub fn new(board: &'a Board, tris: Vec<LayerTri>, sites: Sites, params: RouteParams) -> Router<'a> {
        let seed = 0x9E3779B97F4A7C15 ^ params.seed.wrapping_mul(0xD1B54A32D192ED03);
        let sketch = Sketch::new(board, &tris, &sites.pts, board.via_radius());
        // pad boundary edges per tri-layer: constraint edges with one side inside the pad
        let mut pad_edges: Vec<Vec<(usize, Vec<usize>)>> = vec![Vec::new(); board.pads.len()];
        for (tl, t) in tris.iter().enumerate() {
            let mut per_pad: HashMap<usize, Vec<usize>> = HashMap::default();
            for (ei, e) in t.edges.iter().enumerate() {
                if !e.constraint {
                    continue;
                }
                let mut inside = None;
                let mut outside_free = false;
                for f in e.faces.iter().flatten() {
                    match t.tris[*f].blocked {
                        Some(Block::Obstacle(oi)) => {
                            if let ObstacleKind::Pad(pi) = board.obstacles[oi].kind {
                                inside = Some(pi);
                            }
                        }
                        None => outside_free = true,
                        _ => {}
                    }
                }
                if let (Some(pi), true) = (inside, outside_free) {
                    per_pad.entry(pi).or_default().push(ei);
                }
            }
            for (pi, es) in per_pad {
                pad_edges[pi].push((tl, es));
            }
        }
        let n_sites = sites.pts.len();
        Router {
            board,
            tris,
            sites,
            sketch,
            params,
            pad_edges,
            log: Vec::new(),
            conns: Vec::new(),
            wire_conn: HashMap::default(),
            site_hist: vec![0.0; n_sites],
            pass: 1,
            rip_count: 0,
            rng: seed,
            orphans: Vec::new(),
        }
    }

    /// Sort the connections: by the number of other ratlines the straight connection crosses
    /// (Topola's presort), then by length; plane fanouts last (they take the room left).
    pub fn sort_connections(&mut self) {
        let segs: Vec<(V, V, bool)> = self
            .conns
            .iter()
            .map(|c| {
                let a = self.board.pads[c.src].center;
                let bq = match c.target {
                    Target::Pad(p) => self.board.pads[p].center,
                    Target::Plane => a,
                };
                (a, bq, matches!(c.target, Target::Plane))
            })
            .collect();
        let mut key: Vec<(usize, usize, f64)> = Vec::with_capacity(segs.len());
        for (i, s) in segs.iter().enumerate() {
            let mut n = 0usize;
            if !s.2 {
                for (j, o) in segs.iter().enumerate() {
                    if i != j && !o.2 && crate::geom::segs_intersect(s.0, s.1, o.0, o.1) {
                        n += 1;
                    }
                }
            }
            key.push((if s.2 { 1 } else { 0 }, n, s.0.dist(s.1)));
        }
        let mut idx: Vec<usize> = (0..self.conns.len()).collect();
        idx.sort_by(|&x, &y| key[x].0.cmp(&key[y].0).then(key[x].1.cmp(&key[y].1)).then(key[x].2.partial_cmp(&key[y].2).unwrap()));
        let old = std::mem::take(&mut self.conns);
        self.conns = idx.into_iter().map(|i| old[i].clone()).collect();
    }

    /// Build the list of connections: a via per SMD pad of plane nets, a minimum spanning
    /// tree over the pads of the other nets.
    pub fn build_connections(&mut self, nets: &[usize]) {
        for &ni in nets {
            let net = &self.board.nets[ni];
            if !net.plane_layers.is_empty() {
                for &pi in &net.pads {
                    if !self.board.pads[pi].through_hole {
                        self.conns.push(Conn { net: ni, src: pi, target: Target::Plane, wire: None, rips: 0, given_up: false, fails: 0, straight: 0.0, len: 0.0, rand: 1.0 });
                    }
                }
                continue;
            }
            let pads = &net.pads;
            if pads.len() < 2 {
                continue;
            }
            // Prim's MST over pad centres
            let mut in_tree = vec![false; pads.len()];
            in_tree[0] = true;
            for _ in 1..pads.len() {
                let mut best: Option<(f64, usize, usize)> = None;
                for (i, &pi) in pads.iter().enumerate() {
                    if !in_tree[i] {
                        continue;
                    }
                    for (j, &pj) in pads.iter().enumerate() {
                        if in_tree[j] {
                            continue;
                        }
                        let d = self.board.pads[pi].center.dist(self.board.pads[pj].center);
                        if best.map(|b| d < b.0).unwrap_or(true) {
                            best = Some((d, i, j));
                        }
                    }
                }
                let (_, i, j) = best.unwrap();
                in_tree[j] = true;
                let straight = self.board.pads[pads[i]].center.dist(self.board.pads[pads[j]].center);
                self.conns.push(Conn { net: ni, src: pads[i], target: Target::Pad(pads[j]), wire: None, rips: 0, given_up: false, fails: 0, straight, len: 0.0, rand: 1.0 });
            }
        }
    }

    /// With ARCROUTE_CHECK set, stop at the first edit that leaves the sketch inconsistent
    /// (showing the steps of the wire it concerns, if any).
    fn check(&self, what: &str, wire: Option<usize>) {
        if std::env::var("ARCROUTE_CHECK").is_err() {
            return;
        }
        for (tl, t) in self.tris.iter().enumerate() {
            let (crossing, loose) = self.sketch.defects(t, tl);
            if crossing + loose > 0 {
                if let Some(wi) = wire {
                    eprintln!("wire {} steps {:?}", wi, self.sketch.wires[wi].steps);
                }
                panic!("after {}: layer {}: {} crossing chords, {} loose steps", what, tl, crossing, loose);
            }
        }
    }

    /// Connections without a wire.
    pub fn open_count(&self) -> usize {
        self.conns.iter().filter(|c| c.wire.is_none()).count()
    }

    /// Edges whose room is exceeded after routing (for reporting): count and total missing.
    pub fn overflow_report(&self) -> (usize, f64) {
        let mut n = 0;
        let mut total = 0.0;
        for (tl, t) in self.tris.iter().enumerate() {
            for (ei, es) in self.sketch.edges[tl].iter().enumerate() {
                if es.crossings.is_empty() || !t.edges[ei].alive {
                    continue;
                }
                let left = self.sketch.room(self.board, t, tl, ei, None, &Assume::default());
                if left < -1e-6 {
                    n += 1;
                    total += -left;
                    if self.params.verbose {
                        let e = &t.edges[ei];
                        let (pa, pb) = (t.verts[e.a].p, t.verts[e.b].p);
                        let names: Vec<&str> = es.crossings.iter().map(|c| self.board.nets[self.sketch.wires[c.wire].net].name.as_str()).collect();
                        eprintln!("over full: layer {} ({:.3},{:.3})-({:.3},{:.3}) len {:.3} missing {:.3}: {}", tl, pa.x, -pa.y, pb.x, -pb.y, e.len, -left, names.join(" "));
                    }
                }
            }
        }
        (n, total)
    }
}
