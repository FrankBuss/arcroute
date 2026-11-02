//! The fixed copper around the edges of the triangulation, as a wire sees it.
//!
//! A wire crossing an edge keeps its distance from more than the edge's two end vertices:
//! copper near the edge whose clearance zone overlaps the zone of an end (directly or through
//! other such copper) is glued to that end, since no wire can pass between them, and the wires
//! keep its distance too, on that end's side. Copper is grouped into lumps: an obstacle no wire
//! may cross is one lump, every other copper vertex (a sample of the outline or of a wire's own
//! pad, a via) is a lump of its own. Two lumps are glued where they are closer than the
//! margins of a wire from both. (Copper glued to an end only through copper glued to
//! neither end is not seen.)
//!
//! The obstacles and the outline never change, so what they make of an edge is worked out once
//! per edge and wire (its net and width); the vias are added to that when the room is asked
//! for (see `Sketch::room`).

use crate::board::{Board, Who};
use crate::rules::Obj;
use crate::geom::{point_seg_dist, seg_seg_dist, Poly, V};
use crate::tri::{covering, LayerTri};
use rstar::primitives::GeomWithData;
use rstar::{RTree, AABB};
use rustc_hash::FxHashMap;
use crate::cache::Cache;
use std::sync::Arc;

/// Points with an index, for the spatial lookups of copper vertices and via sites.
pub type PointTree = RTree<GeomWithData<[f64; 2], usize>>;

pub fn point_tree(pts: impl Iterator<Item = (V, usize)>) -> PointTree {
    RTree::bulk_load(pts.map(|(p, i)| GeomWithData::new([p.x, p.y], i)).collect())
}

/// Copper that a wire passes as a whole: an obstacle, or a single vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Lump {
    Obstacle(usize),
    Point(usize),
}

/// A copper vertex near an edge: its lump (index into `Surround::lumps`), the vertex, its
/// position along the edge from the end its lump is glued to and its distance from the edge's
/// line, and the distance the wire keeps from it.
#[derive(Debug, Clone, Copy)]
pub struct Near {
    pub lump: usize,
    pub vertex: usize,
    pub along: f64,
    pub off: f64,
    pub radius: f64,
}

/// The fixed copper near an edge for one wire: the lumps glued to its ends with the wire's
/// margin from each and the end (0 for a, 1 for b), and their copper vertices. Blocked where
/// copper glues the two ends together.
#[derive(Debug, Clone)]
pub struct Surround {
    pub lumps: Vec<(Lump, f64, usize)>,
    pub verts: Vec<Near>,
    pub blocked: bool,
}

/// A wire as the copper sees it: what it may touch and half its width.
#[derive(Debug, Clone, Copy)]
pub struct WireKind {
    pub who: Who,
    pub half: f64,
}

/// (layer, the edge's end vertices and their places, the wire as the copper near the edge sees
/// it, half width, nesting depth)
type AroundKey = (usize, [usize; 2], [u64; 4], Who, u64, usize);

/// A point as a key: its coordinates' bits.
pub fn point_key(p: V) -> [u64; 2] {
    [p.x.to_bits(), p.y.to_bits()]
}

/// An edge as a key: its ends' coordinates' bits.
pub fn edge_key(a: V, b: V) -> [u64; 4] {
    [a.x.to_bits(), a.y.to_bits(), b.x.to_bits(), b.y.to_bits()]
}

pub struct Space {
    /// per layer: the samples of the obstacles and the outline
    samples: Vec<PointTree>,
    /// the outline of every obstacle as the triangulation has it (its convex hull)
    hulls: Vec<Poly>,
    /// how far from an edge copper can keep a wire of any class, and how much further for
    /// every other wire nested between them
    reach: f64,
    nest: f64,
    /// distances between obstacles, and from obstacles to points, filled on demand
    gaps: Cache<FxHashMap<(usize, usize), f64>>,
    point_gaps: Cache<FxHashMap<(usize, [u64; 2]), f64>>,
    /// the surround of an edge for a wire and nesting depth, filled on demand
    around: Cache<FxHashMap<AroundKey, Arc<Surround>>>,
}

impl Space {
    pub fn new(b: &Board, tris: &[LayerTri], via_radius: f64) -> Space {
        let widest = b.widest_half();
        let reach = (via_radius + widest).max(covering(widest)) + b.rules.max_clearance() + crate::board::MARGIN;
        let nest = (0..b.nets.len()).map(|n| b.clearance(Some(n), Obj::Wire, Some(n), Obj::Wire) + 2.0 * widest + crate::board::MARGIN).fold(0.0, f64::max);
        Space {
            samples: tris.iter().map(|t| point_tree((0..t.verts.len()).filter(|&v| t.verts[v].site.is_none() && !t.vert_edges[v].is_empty()).map(|v| (t.verts[v].p, v)))).collect(),
            hulls: b.obstacles.iter().map(|o| o.poly.convex_hull()).collect(),
            reach,
            nest,
            gaps: Cache::new(FxHashMap::default()),
            point_gaps: Cache::new(FxHashMap::default()),
            around: Cache::new(FxHashMap::default()),
        }
    }

    /// The samples of the obstacles and the outline of a layer within a box.
    pub fn samples_in(&self, layer: usize, lo: V, hi: V) -> impl Iterator<Item = usize> + '_ {
        self.samples[layer].locate_in_envelope(AABB::from_corners([lo.x, lo.y], [hi.x, hi.y])).map(|g| g.data)
    }

    /// How far from an edge copper can keep a wire with `depth` wires of other nets nested
    /// between them.
    pub fn reach(&self, depth: usize) -> f64 {
        self.reach + depth as f64 * self.nest
    }

    /// The distance between two lumps of copper (they never move).
    pub fn gap(&self, t: &LayerTri, x: Lump, y: Lump) -> f64 {
        let hull_gap = |o1: usize, o2: usize| {
            let (h1, h2) = (&self.hulls[o1], &self.hulls[o2]);
            if h1.pts.iter().any(|&p| h2.contains(p)) || h2.pts.iter().any(|&p| h1.contains(p)) {
                return 0.0;
            }
            h1.edges().flat_map(|(a, c)| h2.edges().map(move |(d, f)| seg_seg_dist(a, c, d, f))).fold(f64::INFINITY, f64::min)
        };
        match (x, y) {
            (Lump::Point(u), Lump::Point(w)) => t.verts[u].p.dist(t.verts[w].p),
            (Lump::Obstacle(o), Lump::Point(w)) | (Lump::Point(w), Lump::Obstacle(o)) => {
                let p = t.verts[w].p;
                *self.point_gaps.lock().entry((o, point_key(p))).or_insert_with(|| self.hulls[o].dist(p))
            }
            (Lump::Obstacle(o1), Lump::Obstacle(o2)) => *self.gaps.lock().entry((o1.min(o2), o1.max(o2))).or_insert_with(|| hull_gap(o1, o2)),
        }
    }

    /// The lump a fixed copper vertex belongs to for a wire, with the wire's margin from it:
    /// an obstacle is one lump only where the wire may not cross it (it may not touch it). A
    /// vertex without copper (a free via site) keeps nothing.
    fn lump_of(b: &Board, t: &LayerTri, v: usize, who: Who, half: f64) -> (Lump, f64) {
        match (t.verts[v].site, t.verts[v].owner) {
            (Some(_), _) => (Lump::Point(v), 0.0),
            (None, None) => (Lump::Point(v), b.wire_edge_margin(who.net, half)),
            (None, Some(oi)) => match b.wire_margin(who, half, oi) {
                Some(m) => (Lump::Obstacle(oi), m),
                None => (Lump::Point(v), 0.0),
            },
        }
    }

    /// The fixed copper near an edge for a wire, within the reach of `depth` nested wires.
    pub fn surround(&self, b: &Board, t: &LayerTri, layer: usize, edge: usize, wire: WireKind, depth: usize) -> Arc<Surround> {
        let r = self.reach(depth);
        let e = &t.edges[edge];
        let (pa, pb) = (t.verts[e.a].p, t.verts[e.b].p);
        let who = b.who_within(wire.who, V { x: pa.x.min(pb.x) - r, y: pa.y.min(pb.y) - r }, V { x: pa.x.max(pb.x) + r, y: pa.y.max(pb.y) + r });
        let key = (layer, [e.a, e.b], edge_key(pa, pb), who, wire.half.to_bits(), depth);
        if let Some(s) = self.around.lock().get(&key) {
            return s.clone();
        }
        let s = Arc::new(self.build(b, t, layer, edge, WireKind { who, half: wire.half }, r));
        self.around.lock().insert(key, s.clone());
        s
    }

    fn build(&self, b: &Board, t: &LayerTri, layer: usize, edge: usize, wire: WireKind, r: f64) -> Surround {
        let e = &t.edges[edge];
        let (pa, pb) = (t.verts[e.a].p, t.verts[e.b].p);
        let env = AABB::from_corners([pa.x.min(pb.x) - r, pa.y.min(pb.y) - r], [pa.x.max(pb.x) + r, pa.y.max(pb.y) + r]);
        let mut vs = vec![e.a, e.b];
        vs.extend(self.samples[layer].locate_in_envelope(env).map(|g| g.data).filter(|&v| v != e.a && v != e.b && point_seg_dist(t.verts[v].p, pa, pb) < r));
        let dir = (pb - pa) * (1.0 / e.len);
        // the lumps with the wire's margin, and the vertices of each
        let mut lumps: Vec<(Lump, f64)> = Vec::new();
        let mut of: Vec<Vec<usize>> = Vec::new();
        for (k, &v) in vs.iter().enumerate() {
            let (l, m) = Self::lump_of(b, t, v, wire.who, wire.half);
            // copper the wire keeps no distance from is no cut: only the edge's ends matter of
            // it (the zones of what it lies in overlap anyway)
            if m <= 0.0 && k >= 2 {
                continue;
            }
            match lumps.iter().position(|x| x.0 == l) {
                Some(i) => of[i].push(v),
                None => {
                    lumps.push((l, m));
                    of.push(vec![v]);
                }
            }
        }
        // the lumps glued to either end, through chains of overlapping zones
        let mut end: Vec<Option<usize>> = vec![None; lumps.len()];
        let mut blocked = false;
        for (s, &v) in [e.a, e.b].iter().enumerate() {
            let start = of.iter().position(|vs| vs.contains(&v)).expect("an edge's ends are among its copper");
            let mut todo = vec![start];
            while let Some(i) = todo.pop() {
                match end[i] {
                    Some(x) if x == s => continue,
                    Some(_) => {
                        // copper glued to both ends leaves no room; a wire's own copper is none
                        blocked |= lumps[i].1 > 0.0;
                        continue;
                    }
                    None => end[i] = Some(s),
                }
                let (li, mi) = lumps[i];
                todo.extend((0..lumps.len()).filter(|&j| end[j] != Some(s) && (mi > 0.0 || lumps[j].1 > 0.0) && self.gap(t, li, lumps[j].0) < mi + lumps[j].1));
            }
        }
        let mut glued: Vec<(Lump, f64, usize)> = Vec::new();
        let mut verts: Vec<Near> = Vec::new();
        for (i, &(l, m)) in lumps.iter().enumerate() {
            let Some(s) = end[i] else { continue };
            // (along from its end, off the line, vertex); the wire keeps the same distance from
            // every vertex of a lump (and the same nesting), so one that is further along and
            // nearer the line than another always reaches further: only those not outdone
            let mut pts: Vec<(f64, f64, usize)> = of[i]
                .iter()
                .map(|&v| {
                    let w = t.verts[v].p - pa;
                    (if s == 0 { w.dot(dir) } else { e.len - w.dot(dir) }, w.cross(dir).abs(), v)
                })
                .collect();
            pts.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.total_cmp(&y.1)));
            let mut nearest = f64::INFINITY;
            for (along, off, v) in pts {
                if off < nearest {
                    nearest = off;
                    verts.push(Near { lump: glued.len(), vertex: v, along, off, radius: if m > 0.0 { covering(m) } else { 0.0 } });
                }
            }
            glued.push((l, m, s));
        }
        Surround { lumps: glued, verts, blocked }
    }
}

