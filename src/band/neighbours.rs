//! The wires laid before a piece, beside its corridor: copper it keeps its distance from.

use super::*;
use crate::board::MARGIN;
use rstar::primitives::Rectangle;

/// A point of a laid wire's centre line: where, the wire's half width there, and how far its
/// copper bulges out beyond the chords between such points (on arcs).
pub(super) type CentrePoint = (V, f64, f64);

/// How far apart the points of a laid wire's centre line are: so close that a path keeping
/// distance m from every point comes at most a quarter of `MARGIN` nearer to the line between
/// two of them, for every distance m two wires keep (at least two wires of the narrowest half
/// width `half` on the board at the least clearance). The points are disks of radius m itself
/// (no larger, so wires fit side by side wherever the rules let them, as necked wires
/// leaving neighbouring pads at the least pitch); `MARGIN` takes the rest.
pub(super) fn wire_step(b: &Board, half: f64) -> f64 {
    let (m, d) = (b.rules.min_clearance() + 2.0 * half + MARGIN, MARGIN / 4.0);
    2.0 * (m * m - (m - d).powi(2)).sqrt()
}

/// The centre line of a laid piece as points at most `step` apart, on its true arcs.
pub(super) fn centre_points(prims: &[Prim], step: f64, half_at: impl Fn(V) -> f64) -> Vec<CentrePoint> {
    let mut out = Vec::new();
    for prim in prims {
        let (pts, bulge): (Vec<V>, f64) = match *prim {
            Prim::Line(a, b) => {
                let n = (a.dist(b) / step).ceil().max(1.0) as usize;
                ((0..=n).map(|k| a.lerp(b, k as f64 / n as f64)).collect(), 0.0)
            }
            Prim::Arc(c, r, a0, sweep) => {
                let n = (r * sweep.abs() / step).ceil().max(1.0) as usize;
                let step = sweep / n as f64;
                let pts = (0..=n).map(|k| {
                    let a = a0 + step * k as f64;
                    c + V { x: r * a.cos(), y: r * a.sin() }
                });
                (pts.collect(), crate::geom::sagitta(r, 2.0 * r * (step.abs() / 2.0).sin()))
            }
        };
        // (a prim starts where the one before ends: that point once)
        let skip = usize::from(out.last().is_some_and(|l: &CentrePoint| l.0.dist(pts[0]) < 1e-9));
        out.extend(pts.into_iter().skip(skip).map(|p| (p, half_at(p), bulge)));
    }
    out
}

/// The wires from a piece to a laid wire on an edge both cross, the laid one last: (piece,
/// net, the spacing of its net and the one before without their widths).
type Chain = Vec<(usize, usize, f64)>;

/// A laid wire of another net near a piece: its piece, net and centre points.
pub(super) struct Near<'a> {
    pub(super) piece: usize,
    pub(super) net: usize,
    pub(super) pts: &'a [CentrePoint],
}

/// The laid wires `near` a piece as copper reaching into its corridor (pokers: position among
/// the portals, an id, disk). The side a point lies on is the sketch's. Inside a cell of the
/// corridor whose portal edges the wire crosses, the side from the order there (the wire
/// cannot cross the piece within the cell, though it may come near copper of both sides).
/// Else a point whose disk
/// overlaps (by more than `MARGIN`: wires packed as tightly as the rules let them touch to
/// rounding) the disk of copper the piece keeps off at that copper's own margin (`copper`: the
/// portal vertices and the copper reaching in across a wall, (position, disk)) lies on that
/// copper's side (the piece cannot pass between them; so a wire attached to copper of its
/// net, as a via, lies on the side of that copper; not so the piece's own copper, as a pad it
/// ends in, which lies on both sides). Else inside a cell, the side of the cell's wall nearest
/// the point (a wire in the cell crossing neither portal edge goes in and out across one wall:
/// across both, it would cross the piece); outside the corridor, the side of the wall it
/// reaches in across (the nearest such wall). A point nearer to the piece's end points than
/// that distance is none: the wire passes copper of the piece's net that the piece ends in, as
/// close as that copper lets it. The distance kept is the two wires' spacing, summed over the wires between
/// them on the portal edge nearest the point that both cross (the wires not laid yet get their
/// room between the two, as in `stack`). Every spacing grows by spreading's extra between the
/// two wires (the less of theirs, none where either is necked: the room there is the neck's).
#[allow(clippy::too_many_arguments)]
pub(super) fn wire_pokers(ctx: &Ctx, real: &[usize], sides: &[Portal], walls: &[Wall], copper: &[(usize, Disk)], start: V, end: V, near: &[Near]) -> Vec<(usize, usize, Disk)> {
    type Boxed = GeomWithData<Rectangle<[f64; 2]>, usize>;
    let n = sides.len();
    let t = ctx.t;
    let ends = |k: usize| if k == 0 { [start; 2] } else if k == n + 1 { [end; 2] } else { [sides[k - 1][0].1.c, sides[k - 1][1].1.c] };
    let cells: Vec<[V; 4]> = (0..=n).map(|j| { let ([l0, r0], [l1, r1]) = (ends(j), ends(j + 1)); [l0, r0, r1, l1] }).collect();
    let inside = |q: V, j: usize| {
        let c = &cells[j];
        let o: Vec<f64> = (0..4).map(|i| orient(c[i], c[(i + 1) % 4], q)).collect();
        o.iter().all(|&x| x >= 0.0) || o.iter().all(|&x| x <= 0.0)
    };
    // the portals at cell j
    let portals = |j: usize| [j.checked_sub(1), (j < n).then_some(j)].into_iter().flatten();
    // the farthest any point keeps the piece: the cells as far around them, and the copper
    // (of other nets) as far round its disk, indexed
    let bulge = near.iter().flat_map(|w| w.pts.iter().map(|p| p.2)).fold(0.0, f64::max);
    let reach = ctx.b.rules.max_clearance() + 2.0 * ctx.b.widest_half() + MARGIN + ctx.spread.iter().fold(0.0, |a: f64, &b| a.max(b)) + bulge;
    let boxed = |pts: &[V], r: f64, id: usize| {
        let (lo, hi) = crate::geom::bbox(pts);
        Boxed::new(Rectangle::from_corners([lo.x - r, lo.y - r], [hi.x + r, hi.y + r]), id)
    };
    let cell_tree = RTree::bulk_load(cells.iter().enumerate().map(|(j, c)| boxed(c, reach, j)).collect());
    let copper_tree = RTree::bulk_load(copper.iter().enumerate().filter(|(_, (_, d))| d.r > 0.0).map(|(i, (_, d))| boxed(&[d.c], d.r + reach, i)).collect());
    // the spacing of two nets' wires without their widths
    let mut apart: FxHashMap<(usize, usize), f64> = FxHashMap::default();
    let mut out = Vec::new();
    for w in near {
        // at every portal it crosses too: its side, from the order on the edge, and the
        // crossings between the two there (pieces, nets and their spacing, from the piece on)
        let at_portal: Vec<Option<(usize, Chain)>> = real
            .iter()
            .map(|&ci| {
                let c = &ctx.crossings[ci];
                let at = |j: usize| ctx.cross_at.get(&(c.layer, c.edge, j)).map(|&cj| &ctx.crossings[cj]);
                let j = (0..ctx.sk.edges[c.layer][c.edge].crossings.len()).find(|&j| j != c.idx && at(j).is_some_and(|o| o.piece == w.piece))?;
                let between: Vec<usize> = if j < c.idx { (j + 1..c.idx).rev().collect() } else { (c.idx + 1..j).collect() };
                let mut from = ctx.net;
                let mut chain = Vec::new();
                for (u, net) in between.into_iter().filter_map(at).map(|o| (o.piece, ctx.sk.wires[o.wire].net)).chain([(w.piece, w.net)]) {
                    chain.push((u, net, *apart.entry((from, net)).or_insert_with(|| ctx.b.wire_spacing(from, 0.0, net, 0.0))));
                    from = net;
                }
                Some((usize::from((j < c.idx) != (c.left == t.edges[c.edge].a)), chain))
            })
            .collect();
        let shared: [Vec<usize>; 2] = [0, 1].map(|s| (0..n).filter(|&k| at_portal[k].as_ref().is_some_and(|c| c.0 == s)).collect());
        let alone = [(w.piece, w.net, *apart.entry((ctx.net, w.net)).or_insert_with(|| ctx.b.wire_spacing(ctx.net, 0.0, w.net, 0.0)))];
        for &(q, half, bulge) in w.pts {
            let cand: Vec<usize> = cell_tree.locate_all_at_point([q.x, q.y]).map(|b| b.data).collect();
            if cand.is_empty() {
                continue;
            }
            let own = ctx.necking.half_at(ctx.piece, q);
            // the distance kept from q past the wires between them (the last one q's)
            let radius = |chain: &[(usize, usize, f64)]| {
                let mut from = (ctx.piece, own);
                let mut sum = bulge;
                for &(u, _, gap) in chain {
                    let h = if u == w.piece { half } else { ctx.necking.half_at(u, q) };
                    let necked = from.1 < ctx.necking.full_half(from.0) || h < ctx.necking.full_half(u);
                    sum += gap + from.1 + h + if necked { 0.0 } else { ctx.spread[from.0].min(ctx.spread[u]) };
                    from = (u, h);
                }
                sum
            };
            let r = radius(&alone);
            // a wire passing the copper the piece ends in, as close as that copper lets it
            if q.dist(start) < r || q.dist(end) < r {
                continue;
            }
            let corner = copper_tree
                .locate_all_at_point([q.x, q.y])
                .map(|b| copper[b.data])
                .map(|(k, d)| (q.dist(d.c) - d.r, usize::from(d.side == Side::Right), k))
                .filter(|&(gap, ..)| gap + MARGIN < r)
                .min_by(|a, b| a.0.total_cmp(&b.0));
            // the side and cell: inside a cell whose portals it crosses, the side there (it
            // cannot cross the piece within the cell); else by a corner it is near; else inside
            // a cell by the cell's wall, outside by the wall it reaches in across
            let cell = cand.iter().copied().filter(|&j| inside(q, j)).min();
            let crossed = cell.and_then(|j| portals(j).find_map(|k| at_portal[k].as_ref().map(|c| (j, c.0))));
            let side = match (crossed, corner, cell) {
                (Some(js), _, _) => Some(js),
                (None, Some((_, s, k)), _) => Some((cell.unwrap_or(k.min(n)), s)),
                (None, None, Some(j)) => {
                    let wall = walls.iter().filter(|wl| wl.0 == j).min_by(|a, b| point_seg_dist(q, a.2 .0, a.3 .0).total_cmp(&point_seg_dist(q, b.2 .0, b.3 .0))).map_or(0, |wl| wl.1);
                    Some((j, wall))
                }
                (None, None, None) => walls.iter().filter(|&&(pos, _, (pp, _), (pq, _), po)| cand.contains(&pos) && orient(pp, pq, q) * orient(pp, pq, po) < 0.0 && point_seg_dist(q, pp, pq) < r).min_by(|a, b| point_seg_dist(q, a.2 .0, a.3 .0).total_cmp(&point_seg_dist(q, b.2 .0, b.3 .0))).map(|wl| (wl.0, wl.1)),
            };
            // the wires between them: on the portal edge nearest the cell both cross with it on
            // that side
            if let Some((j, s)) = side {
                let k = shared[s].iter().copied().min_by_key(|&k| (2 * k + 1).abs_diff(2 * j));
                let r = k.map_or(r, |k| radius(&at_portal[k].as_ref().unwrap().1));
                out.push((j, usize::MAX - 1 - out.len(), Disk { c: q, r, side: if s == 0 { Side::Left } else { Side::Right } }));
            }
        }
    }
    out
}
