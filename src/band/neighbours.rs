//! Wires of other nets too close to each other: found, and laid again with each other as copper.

use super::*;

/// Rounds of laying pieces again beside the wires they come too close to ...
pub(super) const NEIGHBOUR_ROUNDS: usize = 8;

/// ... with those wires' centre lines within this distance (mm) of each place as copper ...
pub(super) const NEIGHBOUR_REACH: f64 = 1.0;

/// ... sampled this finely (mm).
pub(super) const NEIGHBOUR_STEP: f64 = 0.05;

/// Pairs of pieces of different nets closer than their spacing, with where.
pub(super) fn too_close(b: &Board, sk: &Sketch, pieces: &[PieceInfo], geo: &[Vec<Prim>], half_of: &dyn Fn(usize, V) -> f64) -> Vec<(usize, usize, V)> {
    use rstar::primitives::Rectangle;
    let reach = 2.0 * b.widest_half() + b.rules.max_clearance();
    // (piece, chord, how far the arc bulges beyond the chord), in a box as far around it as
    // any two wires keep apart
    type Chord = GeomWithData<Rectangle<[f64; 2]>, (usize, V, V, f64)>;
    let mut segs: Vec<Chord> = Vec::new();
    for (pi, prims) in geo.iter().enumerate() {
        for prim in prims {
            let r = if let Prim::Arc(_, r, _, _) = *prim { r } else { 0.0 };
            for w in prim.samples().windows(2) {
                let bulge = crate::geom::sagitta(r, w[0].dist(w[1]));
                let (lo, hi) = crate::geom::bbox(&[w[0], w[1]]);
                segs.push(GeomWithData::new(Rectangle::from_corners([lo.x - reach, lo.y - reach], [hi.x + reach, hi.y + reach]), (pi, w[0], w[1], bulge)));
            }
        }
    }
    let tree = RTree::bulk_load(segs.clone());
    let mut out: Vec<(usize, usize, V)> = Vec::new();
    let mut seen: FxHashSet<(usize, usize, i64, i64)> = FxHashSet::default();
    for s in &segs {
        let (pa, a0, a1, ba) = s.data;
        let na = sk.wires[pieces[pa].wire].net;
        let (lo, hi) = crate::geom::bbox(&[a0, a1]);
        for o in tree.locate_in_envelope_intersecting(AABB::from_corners([lo.x, lo.y], [hi.x, hi.y])) {
            let (pb, b0, b1, bb) = o.data;
            let nb = sk.wires[pieces[pb].wire].net;
            if pb <= pa || na == nb || pieces[pa].layer != pieces[pb].layer {
                continue;
            }
            let at = a0.lerp(a1, 0.5);
            let need = b.wire_spacing(na, half_of(pa, at), nb, half_of(pb, b0.lerp(b1, 0.5)));
            // too close even where the arcs bulge out from their chords
            if crate::geom::seg_seg_dist(a0, a1, b0, b1) + ba + bb < need - 1e-6 {
                // one place per pair and half millimetre
                if seen.insert((pa, pb, (at.x * 2.0).round() as i64, (at.y * 2.0).round() as i64)) {
                    out.push((pa, pb, at));
                }
            }
        }
    }
    out
}

/// The centre line of a laid piece within `reach` of p, as points `NEIGHBOUR_STEP` apart.
pub(super) fn centre_points(prims: &[Prim], p: V, reach: f64) -> Vec<V> {
    let mut out = Vec::new();
    for prim in prims {
        for w in prim.samples().windows(2) {
            if point_seg_dist(p, w[0], w[1]) > reach {
                continue;
            }
            let n = (w[0].dist(w[1]) / NEIGHBOUR_STEP).ceil().max(1.0) as usize;
            out.extend((0..=n).map(|k| w[0].lerp(w[1], k as f64 / n as f64)).filter(|q| q.dist(p) <= reach));
        }
    }
    out
}
