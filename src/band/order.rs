//! The order pieces are laid in: inner first (a piece is laid after the wires nested between
//! it and the copper it bends around), in waves of pieces that do not neighbour each other.

use super::*;
use rstar::primitives::Rectangle;

/// For every piece, the pieces it nests around: those with a crossing between one of its
/// crossings and the vertex it bends around there (in `alone`, the piece laid on its own).
pub(super) fn nesting(tris: &[LayerTri], sk: &Sketch, pieces: &[PieceInfo], crossings: &[CrossInfo], cross_at: &FxHashMap<(usize, usize, usize), usize>, alone: &[Laid]) -> Vec<Vec<usize>> {
    pieces
        .iter()
        .enumerate()
        .map(|(pi, pc)| {
            let t = &tris[pc.layer];
            // the copper a bend is at: its obstacle, or the vertex alone
            let lump = |u: usize| t.verts[u].owner.map_or(Lump::Point(u), Lump::Obstacle);
            let around: Vec<(Lump, Side)> = alone[pi].2.iter().filter(|(u, _)| *u < t.verts.len()).map(|&(u, d)| (lump(u), d.side)).collect();
            let mut inner: Vec<usize> = Vec::new();
            for &ci in &pc.crossings {
                let c = &crossings[ci];
                let list = &sk.edges[c.layer][c.edge].crossings;
                for (v, side) in [(c.left, Side::Left), (c.right, Side::Right)] {
                    if !around.contains(&(lump(v), side)) {
                        continue;
                    }
                    let between = if t.edges[c.edge].a == v { 0..c.idx } else { c.idx + 1..list.len() };
                    inner.extend(between.filter_map(|j| cross_at.get(&(c.layer, c.edge, j))).map(|&cj| crossings[cj].piece).filter(|&q| q != pi));
                }
            }
            inner.sort_unstable();
            inner.dedup();
            inner
        })
        .collect()
}

/// The rank of every piece to lay (`usize::MAX` for the others): pieces after those they nest
/// around (a depth-first postorder; a cycle is broken where the search closes it).
pub(super) fn inner_first(nests: &[Vec<usize>], laid: &[bool]) -> Vec<usize> {
    let mut rank = vec![usize::MAX; nests.len()];
    let mut seen = vec![false; nests.len()];
    let mut next = 0;
    for root in (0..nests.len()).filter(|&p| laid[p]) {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        let mut stack = vec![(root, 0usize)];
        while let Some((p, i)) = stack.last_mut() {
            let p = *p;
            if let Some(&q) = nests[p].get(*i) {
                *i += 1;
                if laid[q] && !seen[q] {
                    seen[q] = true;
                    stack.push((q, 0));
                }
            } else {
                rank[p] = next;
                next += 1;
                stack.pop();
            }
        }
    }
    rank
}

/// The pieces to lay in waves: a piece comes in the wave after every neighbour (on its layer,
/// corridor boxes within `reach`) ranked before it, so a wave depends only on the waves before
/// it and is the same as laying all pieces one after another in rank order. Also returns
/// every piece's neighbours ranked before it.
pub(super) fn waves(rank: &[usize], pieces: &[PieceInfo], boxes: &[(V, V)], reach: f64) -> (Vec<Vec<usize>>, Vec<Vec<usize>>) {
    type Boxed = GeomWithData<Rectangle<[f64; 2]>, usize>;
    let h = reach / 2.0;
    let rect = |p: usize| Rectangle::from_corners([boxes[p].0.x - h, boxes[p].0.y - h], [boxes[p].1.x + h, boxes[p].1.y + h]);
    let mut todo: Vec<usize> = (0..rank.len()).filter(|&p| rank[p] != usize::MAX).collect();
    todo.sort_unstable_by_key(|&p| rank[p]);
    let tree = RTree::bulk_load(todo.iter().map(|&p| Boxed::new(rect(p), p)).collect());
    let mut wave = vec![0usize; rank.len()];
    let mut before: Vec<Vec<usize>> = vec![Vec::new(); rank.len()];
    let mut out: Vec<Vec<usize>> = Vec::new();
    for &p in &todo {
        let r = rect(p);
        before[p] = tree.locate_in_envelope_intersecting(r.envelope()).map(|o| o.data).filter(|&q| rank[q] < rank[p] && pieces[q].layer == pieces[p].layer).collect();
        wave[p] = before[p].iter().map(|&q| wave[q] + 1).max().unwrap_or(0);
        if out.len() <= wave[p] {
            out.resize(wave[p] + 1, Vec::new());
        }
        out[wave[p]].push(p);
    }
    (out, before)
}
