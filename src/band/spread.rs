//! Spreading: wires kept further from the copper where there is room.

use super::*;

/// Spreading: the extra distance kept from each piece of copper (layer, lump).
pub type Spread = FxHashMap<(usize, Lump), f64>;

/// Take the spreading back along the given wires: the copper at every vertex they pass (the
/// ends of the edges they cross, their vias) keeps no extra distance.
pub fn calm(tris: &[LayerTri], sk: &Sketch, extra: &mut Spread, wires: &[usize]) {
    for &wi in wires {
        for st in &sk.wires[wi].steps {
            match *st {
                Step::Cross { layer, edge } => {
                    let t = &tris[layer];
                    for v in [t.edges[edge].a, t.edges[edge].b] {
                        extra.remove(&copper_of(t, layer, v));
                    }
                }
                Step::Via { site, .. } => {
                    for (layer, t) in tris.iter().enumerate() {
                        let v = sk.site_vertex[site][layer];
                        if v != usize::MAX {
                            extra.remove(&copper_of(t, layer, v));
                        }
                    }
                }
                _ => {}
            }
        }
    }
}

/// The copper a vertex belongs to, as spreading sees it: an obstacle, or the vertex alone.
pub(super) fn copper_of(t: &LayerTri, layer: usize, v: usize) -> (usize, Lump) {
    (layer, t.verts[v].owner.map_or(Lump::Point(v), Lump::Obstacle))
}

/// Extra distance, for spreading, that the wires keep from a piece of copper and from one
/// another around it: every edge with wires shares half its room (the stacks do not grow
/// linearly in the room everywhere) out over its gaps, at most `spread` times its widest
/// wire; the copper takes the least share of the edges at its vertices, as the band passes
/// it at one distance all along.
pub fn spreading(b: &Board, tris: &[LayerTri], sk: &Sketch, spread: f64) -> Spread {
    let mut extra: Spread = FxHashMap::default();
    for (layer, t) in tris.iter().enumerate() {
        for (edge, es) in sk.edges[layer].iter().enumerate() {
            let e = &t.edges[edge];
            if es.crossings.is_empty() || !e.alive {
                continue;
            }
            let room = sk.room(b, t, layer, edge, None, &Default::default());
            let widest = es.crossings.iter().map(|c| c.width).fold(0.0, f64::max);
            let share = (room / 2.0 / (es.crossings.len() + 1) as f64).clamp(0.0, spread * widest);
            for v in [e.a, e.b] {
                let x = extra.entry(copper_of(t, layer, v)).or_insert(share);
                *x = x.min(share);
            }
        }
    }
    extra
}
