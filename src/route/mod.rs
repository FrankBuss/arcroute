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

use crate::board::{Board, ObstacleKind, Pad, Who};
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
    /// cost of a via of a plane net (mm of trace): a plane pad's fanout stays short
    pub plane_via_cost: f64,
    /// rip-up price of a standard wire in pass 1 (mm of trace); grows linearly with the pass
    pub ripup_cost: f64,
    pub history_cost: f64,
    pub max_expansions: usize,
    /// seconds after which the negotiation stops
    pub time_budget: f64,
    /// seconds for placing the open connections by backtracking, each time (`backtrack`)
    pub backtrack_budget: f64,
    pub seed: u64,
    /// the cost of a millimetre of wire per net and layer (`Config::cost`; empty: 1)
    pub layer_cost: Vec<Vec<f64>>,
}

impl Default for RouteParams {
    fn default() -> Self {
        RouteParams { via_cost: 12.0, plane_via_cost: 2.0, ripup_cost: 3.0, history_cost: 0.5, max_expansions: 150_000, time_budget: 240.0, backtrack_budget: 120.0, seed: 1, layer_cost: Vec::new() }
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
    /// given up (the band could not lay its wire): not routed again
    given_up: bool,
    /// straight distance of the connection
    straight: f64,
    /// length of the routed sketch path, priced per layer (`layer_cost`)
    len: f64,
    /// random factor of this pass (Freerouting randomizes the rip-up price from pass 4 on)
    rand: f64,
}

#[derive(Clone)]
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
    phase: Phase,
    /// the connections whose wires may not be ripped (see `backtrack`)
    locks: Locks,
    /// the edges and via sites the connection being routed may not use (see `backtrack`)
    banned: Spots,
    /// the connections backtracking could not place, by the sketch revision they failed at, with
    /// the depth it tried (it is deterministic: there they fail again, as deep or less)
    failed: HashMap<(usize, u64), usize>,
}

/// What the router is doing, which decides what its searches price and how a new wire is
/// checked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Phase {
    /// routing in passes (`negotiate`): the congestion history is priced
    Negotiate,
    /// placing the open connections (`backtrack`): a new wire may rip what it leaves no room
    Backtrack,
    /// improvement trials (`improve`): a new wire is not laid at once, the trial is checked as
    /// a whole once its cost is known
    Improve,
}

impl Phase {
    /// Whether the searches price the congestion history: only the negotiation's means of
    /// spreading wires out; the other phases price what the board's cost does.
    fn prices_history(self) -> bool {
        self == Phase::Negotiate
    }

    /// Whether a new wire rips the wires it is bad beside (`check_new`): only in backtracking,
    /// whose tree places every connection it rips again; in the negotiation such a rip-up
    /// would go unpriced (it churns), there only the wires broken already go.
    fn rips_beside(self) -> bool {
        self == Phase::Backtrack
    }
}

/// Edges (layer, edge) and via sites: where a route failed, or what one may not use.
#[derive(Debug, Clone, Default)]
pub(super) struct Spots {
    edges: HashSet<(usize, usize)>,
    sites: HashSet<usize>,
}

impl Spots {
    fn extend(&mut self, other: Spots) {
        self.edges.extend(other.edges);
        self.sites.extend(other.sites);
    }

    fn is_empty(&self) -> bool {
        self.edges.is_empty() && self.sites.is_empty()
    }
}

/// The connections whose wires may not be ripped: those locked, or all of them.
#[derive(Debug, Clone, Default)]
struct Locks {
    conns: HashSet<usize>,
    all: bool,
}

/// A path a search found.
#[derive(Debug, Clone, Default)]
struct Found {
    steps: Vec<Step>,
    /// (layer, edge, gap, width) per crossing
    gaps: Vec<(usize, usize, usize, f64)>,
    /// the wire as copper the search priced the gaps for (ending at the connection's pads)
    who: Who,
    /// its length, priced per layer
    geo_len: f64,
    /// the new branch nodes it starts or ends at (their sites come when they are placed):
    /// (layer, wire split, its step before)
    nodes: Vec<(usize, usize, usize)>,
}

mod backtrack;
mod improve;
mod pull;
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
            phase: Phase::Negotiate,
            locks: Locks::default(),
            banned: Spots::default(),
            failed: HashMap::default(),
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
                        self.conns.push(Conn { net: ni, src: pi, target: Target::Plane, wire: None, given_up: false, straight: 0.0, len: 0.0, rand: 1.0 });
                    }
                }
                continue;
            }
            let pads = &net.pads;
            if pads.len() < 2 {
                continue;
            }
            // Prim's MST over pad centres; pads joined in copper (by the fixed wiring) are
            // connected already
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
                        let d = if self.board.pads[pi].joined == self.board.pads[pj].joined { 0.0 } else { self.board.pads[pi].center.dist(self.board.pads[pj].center) };
                        if best.map(|b| d < b.0).unwrap_or(true) {
                            best = Some((d, i, j));
                        }
                    }
                }
                let (_, i, j) = best.unwrap();
                in_tree[j] = true;
                if self.board.pads[pads[i]].joined == self.board.pads[pads[j]].joined {
                    continue;
                }
                let straight = self.board.pads[pads[i]].center.dist(self.board.pads[pads[j]].center);
                self.conns.push(Conn { net: ni, src: pads[i], target: Target::Pad(pads[j]), wire: None, given_up: false, straight, len: 0.0, rand: 1.0 });
            }
        }
    }

    /// The cost of a via of `net`.
    pub(super) fn via_cost(&self, net: usize) -> f64 {
        if self.board.nets[net].plane_layers.is_empty() { self.params.via_cost } else { self.params.plane_via_cost }
    }

    /// The cost of a millimetre of wire of `net` on signal layer `tl`.
    pub(super) fn layer_cost(&self, net: usize, tl: usize) -> f64 {
        self.params.layer_cost.get(net).map_or(1.0, |c| c[self.tris[tl].layer])
    }

    /// Connections without a wire.
    pub fn open_count(&self) -> usize {
        self.conns.iter().filter(|c| c.wire.is_none()).count()
    }
}
