//! The embedded result (wires as pieces of polylines with arcs, and vias) and its geometric
//! verification against the clearance rules.

use crate::board::{Board, ObstacleKind, Who};
use crate::geom::{seg_seg_dist, V};
use crate::rules::Obj;
use rayon::prelude::*;
use rstar::{RTree, RTreeObject, AABB};
use rustc_hash::FxHashSet;

#[derive(Debug, Clone)]
pub struct Piece {
    pub layer: usize,
    pub width: f64,
    pub pts: Vec<V>,
    /// point runs that are true arcs (inclusive index range, centre, radius)
    pub arcs: Vec<ArcRun>,
}

#[derive(Debug, Clone, Copy)]
pub struct ArcRun {
    pub lo: usize,
    pub hi: usize,
    pub c: V,
    pub r: f64,
}

#[derive(Debug, Clone)]
pub struct ViaOut {
    pub at: V,
}

#[derive(Debug, Clone, Default)]
pub struct WireGeom {
    /// its net and the pads it ends at
    pub who: Who,
    pub pieces: Vec<Piece>,
    pub vias: Vec<ViaOut>,
}

#[derive(Clone)]
pub struct Embedding {
    pub wires: Vec<WireGeom>,
    /// the wires the band could not lay (the shapes they pass overlapped: the corridor was too
    /// narrow), with where: their geometry is not valid
    pub failed: Vec<(usize, V)>,
    /// for every branch node (its site): the point its wires would meet at shortest (the
    /// Fermat point of where they leave it)
    pub steiner: Vec<(usize, V)>,
}

/// A copper item of the embedded result, for the verification index.
#[derive(Debug, Clone)]
struct Item {
    /// its index among the items
    id: usize,
    wire: usize,
    /// its wire's net and end pads (a via may touch every pad of its net)
    who: Who,
    /// None: a via (all layers)
    layer: Option<usize>,
    a: V,
    b: V,
    /// half width (via: radius); an arc segment adds the bulge of the arc over its chord
    half: f64,
    /// the box of its centre line (segment or point)
    bb: AABB<[f64; 2]>,
}

impl Item {
    fn obj(&self) -> Obj {
        if self.layer.is_some() {
            Obj::Wire
        } else {
            Obj::Via
        }
    }
}

impl RTreeObject for Item {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> AABB<[f64; 2]> {
        self.bb
    }
}

/// A rule broken: by these wires, there.
#[derive(Debug, Clone)]
pub struct Violation {
    pub wires: Vec<usize>,
    pub at: V,
}

/// Pieces every arc chord is measured in.
const ARC_SUB: usize = 8;

/// The copper of an embedding as items: every chord of its wires (arcs on finer chords, with
/// their bulge) and every via.
fn copper_items(b: &Board, emb: &Embedding) -> Vec<Item> {
    let mut items: Vec<Item> = Vec::new();
    for (wi, w) in emb.wires.iter().enumerate() {
        for pc in &w.pieces {
            for (i, s) in pc.pts.windows(2).enumerate() {
                // an arc piece is measured on finer points of its circle
                let arc = pc.arcs.iter().find(|a| i >= a.lo && i < a.hi);
                let sub: Vec<V> = match arc {
                    Some(a) => {
                        let (a0, a1) = ((s[0] - a.c).angle(), (s[1] - a.c).angle());
                        let sweep = (a1 - a0 + std::f64::consts::PI).rem_euclid(2.0 * std::f64::consts::PI) - std::f64::consts::PI;
                        (0..=ARC_SUB).map(|k| {
                            let t = a0 + sweep * k as f64 / ARC_SUB as f64;
                            a.c + V { x: a.r * t.cos(), y: a.r * t.sin() }
                        })
                        .collect()
                    }
                    None => vec![s[0], s[1]],
                };
                for q in sub.windows(2) {
                    let bulge = arc.map_or(0.0, |a| crate::geom::sagitta(a.r, q[0].dist(q[1])));
                    let (lo, hi) = crate::geom::bbox(&[q[0], q[1]]);
                    items.push(Item { id: items.len(), wire: wi, who: w.who, layer: Some(pc.layer), a: q[0], b: q[1], half: pc.width / 2.0 + bulge, bb: AABB::from_corners([lo.x, lo.y], [hi.x, hi.y]) });
                }
            }
        }
        for v in &w.vias {
            let r = b.class_of(w.who.net).via.diameter / 2.0;
            items.push(Item { id: items.len(), wire: wi, who: w.who, layer: None, a: v.at, b: v.at, half: r, bb: AABB::from_point([v.at.x, v.at.y]) });
        }
    }
    items
}

/// The box around an item as far as m.
fn near(it: &Item, m: f64) -> AABB<[f64; 2]> {
    let (lo, hi) = (it.bb.lower(), it.bb.upper());
    AABB::from_corners([lo[0] - m, lo[1] - m], [hi[0] + m, hi[1] + m])
}

/// Check the embedded geometry against itself, the board obstacles and the board outline with
/// the exact clearance rules (no margin). Returns the violations.
pub fn verify(b: &Board, emb: &Embedding) -> Vec<Violation> {
    let reach = b.rules.max_clearance();
    let items = copper_items(b, emb);
    // as far as copper can be too close to an item
    let widest = items.iter().map(|it| it.half).fold(0.0, f64::max);
    let tree = RTree::bulk_load(items.clone());
    let all: Vec<usize> = (0..b.obstacles.len()).collect();
    let oindex = crate::tri::obstacle_index(b, &all);
    // what a violation is one of: a pair of wires, a wire and an obstacle, a wire and the
    // outline (one violation of each)
    #[derive(Clone, Copy, PartialEq, Eq, Hash)]
    enum Of {
        Wires(usize, usize),
        Obstacle(usize, usize),
        Outline(usize),
    }
    // every item on its own (in parallel), each violation it is in once
    let found: Vec<Vec<(Of, Violation)>> = items
        .par_iter()
        .map(|it| {
            let mut out: Vec<(Of, Violation)> = Vec::new();
            let mut seen: FxHashSet<Of> = FxHashSet::default();
            let mut add = |of: Of, wires: Vec<usize>, d: f64, need: f64| {
                if d < need - 1e-6 && seen.insert(of) {
                    out.push((of, Violation { wires, at: it.a.lerp(it.b, 0.5) }));
                }
            };
            // every pair once
            for ot in tree.locate_in_envelope_intersecting(near(it, it.half + widest + reach)).filter(|ot| ot.id > it.id) {
                if ot.who.net == it.who.net || it.layer.zip(ot.layer).is_some_and(|(l1, l2)| l1 != l2) {
                    continue;
                }
                let need = it.half + ot.half + b.clearance(Some(it.who.net), it.obj(), Some(ot.who.net), ot.obj());
                add(Of::Wires(it.wire.min(ot.wire), it.wire.max(ot.wire)), vec![it.wire, ot.wire], seg_seg_dist(it.a, it.b, ot.a, ot.b), need);
            }
            for ob in oindex.locate_in_envelope_intersecting(near(it, it.half + reach)) {
                let oi = ob.obstacle;
                let o = &b.obstacles[oi];
                let touches = if it.layer.is_some() { b.touches(oi, it.who) } else { b.own_copper(oi, it.who.net) };
                if touches || it.layer.zip(o.layer).is_some_and(|(l1, l2)| l1 != l2) {
                    continue;
                }
                if matches!((o.kind, it.obj()), (ObstacleKind::ViaKeepout, Obj::Wire) | (ObstacleKind::WireKeepout, Obj::Via)) {
                    continue;
                }
                let need = it.half + b.obstacle_clearance(Some(it.who.net), it.obj(), oi);
                let d = if it.layer.is_none() { o.poly.dist(it.a) } else { o.poly.seg_dist(it.a, it.b) };
                add(Of::Obstacle(it.wire, oi), vec![it.wire], d, need);
            }
            let need = it.half + b.clearance(Some(it.who.net), it.obj(), None, Obj::Area);
            add(Of::Outline(it.wire), vec![it.wire], b.outline.edges().map(|(p, q)| seg_seg_dist(it.a, it.b, p, q)).fold(f64::INFINITY, f64::min), need);
            out
        })
        .collect();
    let mut seen: FxHashSet<Of> = FxHashSet::default();
    let mut out: Vec<Violation> = found.into_iter().flatten().filter_map(|(of, v)| seen.insert(of).then_some(v)).collect();
    out.extend(pad_exits(b, emb));
    out
}

/// Pads two wires leave side by side (`board::side_by_side`, the rule the router keeps). A wire leaves a pad where a piece of it starts or ends
/// inside the pad's outline on its layer, through the side of the outline it crosses; its
/// direction is that side's outward normal (`Pad::exit_dir`).
pub fn pad_exits(b: &Board, emb: &Embedding) -> Vec<Violation> {
    let mut exits: Vec<Vec<(usize, V)>> = vec![Vec::new(); b.pads.len()];
    for (wi, w) in emb.wires.iter().enumerate() {
        for pc in &w.pieces {
            for pts in [pc.pts.clone(), pc.pts.iter().rev().copied().collect::<Vec<V>>()] {
                let Some(&first) = pts.first() else { continue };
                for (pi, pad) in b.pads.iter().enumerate().filter(|(_, p)| p.net == Some(w.who.net)) {
                    let Some((_, poly)) = pad.shapes.iter().find(|(l, _)| *l == pc.layer) else { continue };
                    if !poly.contains(first) {
                        continue;
                    }
                    let Some(j) = pts.iter().position(|&p| !poly.contains(p)) else { continue };
                    let (inside, outside) = (pts[j - 1], pts[j]);
                    if let Some(d) = poly.edges().find(|&(p, q)| crate::geom::segs_intersect(inside, outside, p, q)).and_then(|(p, q)| pad.exit_dir(pc.layer, p.lerp(q, 0.5))) {
                        exits[pi].push((wi, d));
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    for (pi, ex) in exits.iter().enumerate() {
        for (i, &(wa, da)) in ex.iter().enumerate() {
            for &(wb, db) in &ex[i + 1..] {
                if crate::board::side_by_side(da, db) {
                    out.push(Violation { wires: vec![wa, wb], at: b.pads[pi].center });
                }
            }
        }
    }
    out
}

/// How many connections the embedded copper is short of joining every net (as KiCad counts
/// its unconnected items): pieces join their two ends, a via joins all layers at its point, a
/// piece end inside a pad of its net joins that pad, and a plane joins the vias and the through
/// hole pads of its net. Per net: its parts with pads, less one.
pub fn unconnected(b: &Board, emb: &Embedding) -> usize {
    fn find(parent: &mut [usize], x: usize) -> usize {
        let mut r = x;
        while parent[r] != r {
            r = parent[r];
        }
        parent[x] = r;
        r
    }
    // every net on its own, in parallel
    b.nets.par_iter().enumerate().filter(|(_, n)| n.pads.len() >= 2).map(|(ni, net)| {
        // items: the net's pads, the plane, then points (by position and layer)
        let plane = net.pads.len();
        let mut parent: Vec<usize> = (0..=plane).collect();
        let mut points: rustc_hash::FxHashMap<(i64, i64, usize), usize> = Default::default();
        let mut at = |parent: &mut Vec<usize>, p: V, layer: usize| -> usize {
            let key = ((p.x * 1e4).round() as i64, (p.y * 1e4).round() as i64, layer);
            *points.entry(key).or_insert_with(|| {
                parent.push(parent.len());
                parent.len() - 1
            })
        };
        let join = |parent: &mut Vec<usize>, x: usize, y: usize| {
            let (a, c) = (find(parent, x), find(parent, y));
            parent[a] = c;
        };
        let has_plane = !net.plane_layers.is_empty();
        for (i, &pi) in net.pads.iter().enumerate() {
            if has_plane && b.pads[pi].through_hole {
                join(&mut parent, i, plane);
            }
            // pads joined in copper (by the fixed wiring)
            if let Some(j) = net.pads.iter().position(|&q| q == b.pads[pi].joined) {
                join(&mut parent, i, j);
            }
        }
        for w in emb.wires.iter().filter(|w| w.who.net == ni) {
            for pc in &w.pieces {
                let (Some(&s), Some(&e)) = (pc.pts.first(), pc.pts.last()) else { continue };
                let (xs, xe) = (at(&mut parent, s, pc.layer), at(&mut parent, e, pc.layer));
                join(&mut parent, xs, xe);
                for (p, x) in [(s, xs), (e, xe)] {
                    for (i, &pi) in net.pads.iter().enumerate() {
                        if b.pads[pi].shapes.iter().any(|(l, poly)| *l == pc.layer && poly.contains(p)) {
                            join(&mut parent, i, x);
                        }
                    }
                }
            }
            for v in &w.vias {
                let x = at(&mut parent, v.at, usize::MAX);
                for l in 0..b.layers.len() {
                    let y = at(&mut parent, v.at, l);
                    join(&mut parent, x, y);
                }
                if has_plane {
                    join(&mut parent, x, plane);
                }
            }
        }
        let mut parts: Vec<usize> = (0..net.pads.len()).map(|i| find(&mut parent, i)).collect();
        parts.sort_unstable();
        parts.dedup();
        parts.len() - 1
    })
    .sum()
}
