//! The embedded result (wires as pieces of polylines with arcs, and vias) and its geometric
//! verification against the clearance rules.

use crate::board::{Board, ObstacleKind};
use crate::geom::{seg_seg_dist, V};
use crate::rules::Obj;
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
    pub net: usize,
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
    net: usize,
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

    fn describe(&self) -> String {
        if self.layer.is_none() {
            format!("via ({:.3},{:.3})", self.a.x, -self.a.y)
        } else {
            format!("({:.3},{:.3})-({:.3},{:.3})", self.a.x, -self.a.y, self.b.x, -self.b.y)
        }
    }
}

impl RTreeObject for Item {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> AABB<[f64; 2]> {
        self.bb
    }
}

#[derive(Debug, Clone)]
pub struct Violation {
    pub wires: Vec<usize>,
    pub at: V,
    pub what: String,
}

/// Pieces every arc chord is measured in.
const ARC_SUB: usize = 8;

/// Check the embedded geometry against itself, the board obstacles and the board outline with
/// the exact clearance rules (no margin). Returns the violations.
pub fn verify(b: &Board, emb: &Embedding) -> Vec<Violation> {
    let reach = b.rules.max_clearance();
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
                    items.push(Item { id: items.len(), wire: wi, net: w.net, layer: Some(pc.layer), a: q[0], b: q[1], half: pc.width / 2.0 + bulge, bb: AABB::from_corners([lo.x, lo.y], [hi.x, hi.y]) });
                }
            }
        }
        for v in &w.vias {
            let r = b.class_of(w.net).via.diameter / 2.0;
            items.push(Item { id: items.len(), wire: wi, net: w.net, layer: None, a: v.at, b: v.at, half: r, bb: AABB::from_point([v.at.x, v.at.y]) });
        }
    }
    // the box around an item as far as copper can be too close to it
    let widest = items.iter().map(|it| it.half).fold(0.0, f64::max);
    let near = |it: &Item, m: f64| {
        let (lo, hi) = (it.bb.lower(), it.bb.upper());
        AABB::from_corners([lo[0] - m, lo[1] - m], [hi[0] + m, hi[1] + m])
    };
    let tree = RTree::bulk_load(items.clone());
    let mut out: Vec<Violation> = Vec::new();
    // one violation per pair of wires, per wire and obstacle, per wire and the outline
    let mut seen: FxHashSet<(usize, usize)> = FxHashSet::default();
    for it in items.iter() {
        // every pair once
        for ot in tree.locate_in_envelope_intersecting(near(it, it.half + widest + reach)).filter(|ot| ot.id > it.id) {
            if ot.net == it.net {
                continue;
            }
            if let (Some(l1), Some(l2)) = (it.layer, ot.layer) {
                if l1 != l2 {
                    continue;
                }
            }
            let key = (it.wire.min(ot.wire), it.wire.max(ot.wire));
            if seen.contains(&key) {
                continue;
            }
            let d = seg_seg_dist(it.a, it.b, ot.a, ot.b);
            let need = it.half + ot.half + b.clearance(Some(it.net), it.obj(), Some(ot.net), ot.obj());
            if d < need - 1e-6 {
                seen.insert(key);
                out.push(Violation { wires: vec![it.wire, ot.wire], at: it.a.lerp(it.b, 0.5), what: format!("{} vs {}: {:.3} < {:.3} [{} vs {}]", b.nets[it.net].name, b.nets[ot.net].name, d, need, it.describe(), ot.describe()) });
            }
        }
    }
    // against obstacles
    let all: Vec<usize> = (0..b.obstacles.len()).collect();
    let oindex = crate::tri::obstacle_index(b, &all);
    let mut seen_obstacle: FxHashSet<(usize, usize)> = FxHashSet::default();
    let mut seen_outline: FxHashSet<usize> = FxHashSet::default();
    for it in &items {
        for ob in oindex.locate_in_envelope_intersecting(near(it, it.half + reach)) {
            let oi = ob.obstacle;
            let o = &b.obstacles[oi];
            if b.own_copper(oi, it.net) || seen_obstacle.contains(&(it.wire, oi)) {
                continue;
            }
            if let (Some(l1), Some(l2)) = (it.layer, o.layer) {
                if l1 != l2 {
                    continue;
                }
            }
            match (o.kind, it.obj()) {
                (ObstacleKind::ViaKeepout, Obj::Wire) | (ObstacleKind::WireKeepout, Obj::Via) => continue,
                _ => {}
            }
            let need = it.half + b.clearance(Some(it.net), it.obj(), o.net, b.obstacle_obj(oi));
            let d = if it.layer.is_none() { o.poly.dist(it.a) } else { o.poly.seg_dist(it.a, it.b) };
            if d < need - 1e-6 {
                seen_obstacle.insert((it.wire, oi));
                let label = match o.kind {
                    ObstacleKind::Pad(pi) => format!("pad {}", b.pads[pi].name()),
                    k => format!("{:?}", k).to_lowercase(),
                };
                out.push(Violation { wires: vec![it.wire], at: it.a.lerp(it.b, 0.5), what: format!("{} vs {}: {:.3} < {:.3} [{} w {:.3}]", b.nets[it.net].name, label, d, need, it.describe(), 2.0 * it.half) });
            }
        }
        // board outline
        if seen_outline.contains(&it.wire) {
            continue;
        }
        let need = it.half + b.clearance(Some(it.net), it.obj(), None, Obj::Area);
        let d = b.outline.edges().map(|(p, q)| seg_seg_dist(it.a, it.b, p, q)).fold(f64::INFINITY, f64::min);
        if d < need - 1e-6 {
            seen_outline.insert(it.wire);
            out.push(Violation { wires: vec![it.wire], at: it.a, what: format!("{} vs board edge: {:.3} < {:.3} [{}]", b.nets[it.net].name, d, need, it.describe()) });
        }
    }
    out.extend(pad_exits(b, emb));
    out
}

/// Pads two wires leave side by side: less than a right angle apart. (The router allows a
/// second wire only on the opposite side, see `board::OPPOSITE`; the margin is for a band that
/// leaves over a corner of the outline.) A wire leaves a pad where a piece of it starts or ends
/// inside the pad's outline on its layer, through the side of the outline it crosses; its
/// direction is that side's outward normal (`Pad::exit_dir`).
pub fn pad_exits(b: &Board, emb: &Embedding) -> Vec<Violation> {
    let mut exits: Vec<Vec<(usize, V)>> = vec![Vec::new(); b.pads.len()];
    for (wi, w) in emb.wires.iter().enumerate() {
        for pc in &w.pieces {
            for pts in [pc.pts.clone(), pc.pts.iter().rev().copied().collect::<Vec<V>>()] {
                let Some(&first) = pts.first() else { continue };
                for (pi, pad) in b.pads.iter().enumerate().filter(|(_, p)| p.net == Some(w.net)) {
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
                if da.dot(db) > 0.0 {
                    let pad = &b.pads[pi];
                    out.push(Violation { wires: vec![wa, wb], at: pad.center, what: format!("{}: two wires leave pad {} side by side ({:.0} degrees apart)", b.nets[emb.wires[wa].net].name, pad.name(), da.dot(db).clamp(-1.0, 1.0).acos().to_degrees()) });
                }
            }
        }
    }
    out
}
