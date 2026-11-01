//! Candidate via locations: a hexagonal lattice of points where a through via fits on every
//! layer with clearance to all obstacles, the board edge and the via keepouts, plus fanout
//! candidates in front of every SMD pad.

use crate::board::Board;
use crate::geom::{v, V};
use crate::tri::{obstacle_index, ObsBox};
use rstar::RTree;
use std::collections::HashMap;

#[derive(Clone)]
pub struct Sites {
    pub pts: Vec<V>,
    /// how many SMD pads have their escape ray passing close to the site (a via there blocks them)
    pub blocking: Vec<usize>,
    /// sites too close to each other to both carry a via of different nets
    pub neighbors: Vec<Vec<usize>>,
    /// sites too close to each other to both carry a via even of the same net
    pub close: Vec<Vec<usize>>,
}

/// The via candidate points: the lattice of the given pitch (mm; 0 = none) and the fanout
/// candidates, for the largest via of the design.
pub fn via_sites(b: &Board, pitch: f64) -> Sites {
    let (lo, hi) = b.outline.bbox();
    let all: Vec<usize> = (0..b.obstacles.len()).collect();
    let index: RTree<ObsBox> = obstacle_index(b, &all);
    let r = b.via_radius();
    // how far an obstacle can matter
    let need = r + b.rules.max_clearance() + crate::board::MARGIN;
    let edge_need = b.via_edge_margin(r);
    let mut out: Vec<V> = Vec::new();
    let dy = pitch * 3f64.sqrt() / 2.0;
    let mut row = 0;
    let mut y = lo.y + pitch / 2.0;
    while pitch > 0.0 && y < hi.y {
        let mut x = lo.x + pitch / 2.0 + if row % 2 == 1 { pitch / 2.0 } else { 0.0 };
        while x < hi.x {
            let p = v(x, y);
            if site_ok(b, &index, p, r, need, edge_need) {
                out.push(p);
            }
            x += pitch;
        }
        y += dy;
        row += 1;
    }

    // fanout candidates: in front of every SMD pad, along its escape axis, where a via just
    // clears the pad and then a via of its net apart
    let mut comp_center: HashMap<&str, (V, usize)> = HashMap::new();
    for p in &b.pads {
        let e = comp_center.entry(p.reference.as_str()).or_insert((v(0.0, 0.0), 0));
        e.0 = e.0 + p.center;
        e.1 += 1;
    }
    // vias of different nets keep their clearance; vias of one net do not overlap
    let min_dist = b.via_spacing(r);
    let same_net_dist = 2.0 * r;
    // the escape ray of an SMD pad (from its far edge along its axis) as far as the candidates
    let escapes: Vec<(V, V)> = b
        .pads
        .iter()
        .filter(|p| !p.through_hole && !p.shapes.is_empty())
        .filter_map(|p| {
            let (sum, n) = comp_center[p.reference.as_str()];
            let (axis, far) = escape(p, sum * (1.0 / n as f64))?;
            Some((p.center + axis * far, axis))
        })
        .collect();
    let lattice: RTree<SitePt> = RTree::bulk_load(out.iter().enumerate().map(|(i, p)| SitePt { i, p: [p.x, p.y] }).collect());
    let mut extra: Vec<V> = Vec::new();
    for &(a, axis) in &escapes {
        for k in 0..FANOUT_SITES {
            let q = a + axis * (need + same_net_dist * k as f64);
            let taken = |p: V| p.dist(q) < r;
            let env = rstar::AABB::from_corners([q.x - r, q.y - r], [q.x + r, q.y + r]);
            if site_ok(b, &index, q, r, need, edge_need) && !lattice.locate_in_envelope_intersecting(env).any(|s| taken(v(s.p[0], s.p[1]))) && !extra.iter().any(|&p| taken(p)) {
                extra.push(q);
            }
        }
    }
    out.extend(extra);
    let tree: RTree<SitePt> = RTree::bulk_load(out.iter().enumerate().map(|(i, p)| SitePt { i, p: [p.x, p.y] }).collect());

    // a site within reach of an escape ray blocks that pad
    let mut blocking = vec![0usize; out.len()];
    let ray = need + same_net_dist * FANOUT_SITES as f64;
    for &(a, axis) in &escapes {
        let bq = a + axis * ray;
        let env = rstar::AABB::from_corners([a.x.min(bq.x) - need, a.y.min(bq.y) - need], [a.x.max(bq.x) + need, a.y.max(bq.y) + need]);
        for s in tree.locate_in_envelope_intersecting(env) {
            if crate::geom::point_seg_dist(v(s.p[0], s.p[1]), a, bq) < need {
                blocking[s.i] += 1;
            }
        }
    }

    // neighbour lists
    let n = out.len();
    let mut neighbors = vec![Vec::new(); n];
    let mut close = vec![Vec::new(); n];
    for (i, p) in out.iter().enumerate() {
        let env = rstar::AABB::from_corners([p.x - min_dist, p.y - min_dist], [p.x + min_dist, p.y + min_dist]);
        for q in tree.locate_in_envelope_intersecting(env) {
            let d = p.dist(v(q.p[0], q.p[1]));
            if q.i != i && d < min_dist {
                neighbors[i].push(q.i);
                if d < same_net_dist {
                    close[i].push(q.i);
                }
            }
        }
    }
    Sites { pts: out, blocking, neighbors, close }
}

/// Fanout candidates in front of every SMD pad.
const FANOUT_SITES: usize = 3;

/// The escape of an SMD pad: the axis of the pad (its longer extent breaks ties) nearest to the
/// direction away from its component's centre `cc`, and how far the pad reaches along it. None
/// for a pad at the centre.
fn escape(p: &crate::board::Pad, cc: V) -> Option<(V, f64)> {
    let d = p.center - cc;
    if d.len() < 1e-9 {
        return None;
    }
    let poly = &p.shapes[0].1;
    let (lo, hi) = poly.bbox();
    let axis = if d.x.abs() * (hi.y - lo.y) >= d.y.abs() * (hi.x - lo.x) { v(d.x.signum(), 0.0) } else { v(0.0, d.y.signum()) };
    let far = poly.pts.iter().map(|q| (*q - p.center).dot(axis)).fold(0.0, f64::max);
    Some((axis, far))
}

#[derive(Debug, Clone)]
struct SitePt {
    i: usize,
    p: [f64; 2],
}

impl rstar::RTreeObject for SitePt {
    type Envelope = rstar::AABB<[f64; 2]>;
    fn envelope(&self) -> Self::Envelope {
        rstar::AABB::from_point(self.p)
    }
}

/// Whether a via of radius r fits at p: inside the outline with its edge clearance, and clear
/// of every obstacle by the rules (for a via of any class; `need` bounds the search).
pub fn site_ok(b: &Board, index: &RTree<ObsBox>, p: V, r: f64, need: f64, edge_need: f64) -> bool {
    if !b.outline.contains(p) || b.outline.edge_dist(p) < edge_need {
        return false;
    }
    let env = rstar::AABB::from_corners([p.x - need, p.y - need], [p.x + need, p.y + need]);
    index.locate_in_envelope_intersecting(env).all(|ob| b.via_margin(None, r, ob.obstacle).is_none_or(|m| b.obstacles[ob.obstacle].poly.dist(p) >= m))
}
