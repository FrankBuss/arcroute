//! The embedding: every wire as a rubber band, the shortest path through its corridor that
//! keeps the required distance from the copper and from the wires of other nets beside it.
//!
//! A wire is the shortest path through its corridor that keeps its distances: the funnel
//! algorithm finds the copper it bends around, and the path is made of the tangents between
//! disks of those radii and arcs around them, smooth where they meet (an arc spline).
//!
//! Wires are laid inner first: a wire after the wires nested between it and the copper it
//! bends around (on the edges it crosses), with the wires of other nets laid before it as
//! copper (their centre lines, on the side the sketch gives). So a wire keeps its distance
//! from where its neighbours really are. Toward a vertex whose nested wires are not laid yet,
//! it keeps their stack (the vertex's margin plus the nested wires and their spacing, the same
//! sum the router checks on the edge), so it leaves them the room the router counted on.

use crate::board::{Board, Pad, Who};
use crate::embed::{ArcRun, Embedding, Piece, ViaOut, WireGeom};
use crate::geom::{orient, point_seg_dist, V};
use crate::sketch::{Sketch, Step};
use crate::space::Lump;
use crate::tri::LayerTri;
use rayon::prelude::*;
use rstar::primitives::GeomWithData;
use rstar::{RTree, RTreeObject};
use rustc_hash::{FxHashMap, FxHashSet};
use std::f64::consts::PI;

mod neighbours;
mod order;
mod path;
mod spread;

use neighbours::{centre_points, wire_pokers, wire_step, CentrePoint, Near};
use path::{band_path, Disk, Prim, Side};
pub use spread::{calm, spreading, Spread};
use spread::copper_of;

/// A wire's run on one layer.
struct PieceInfo {
    wire: usize,
    layer: usize,
    /// its end points (pad anchors, via or branch node centres)
    start: V,
    end: V,
    /// via or branch node vertices the piece starts and ends at (None: a pad)
    start_vertex: Option<usize>,
    end_vertex: Option<usize>,
    /// crossings (ids)
    crossings: Vec<usize>,
    /// pads at its ends (for the neck width)
    pads: Vec<usize>,
}

struct CrossInfo {
    layer: usize,
    edge: usize,
    wire: usize,
    /// index in the edge's crossing list
    idx: usize,
    /// the piece it belongs to
    piece: usize,
    /// vertices on the wire's left and right
    left: usize,
    right: usize,
}

/// The neck model. Within `NECK_REACH` of a narrow end pad and as far again as copper keeps
/// a wire (`slack`), a wire is as wide as the pad's neck; the output is necked in all of that
/// zone. Copper whose whole disk at the necked width lies in it is passed at the necked width,
/// other copper at the full width.
struct Necking<'n> {
    /// per piece: its width and the narrow pads at its ends
    pieces: Vec<(f64, Vec<&'n Pad>)>,
    slack: f64,
    /// per piece: its wire as copper sees it
    who: Vec<Who>,
}

impl<'n> Necking<'n> {
    fn new(b: &'n Board, sk: &Sketch, pieces: &[PieceInfo]) -> Necking<'n> {
        let m = b.rules.max_clearance() + b.widest_half() + crate::board::MARGIN;
        Necking {
            pieces: pieces
                .iter()
                .map(|pc| {
                    let w = sk.wires[pc.wire].width;
                    (w, pc.pads.iter().map(|&p| &b.pads[p]).filter(|pd| pd.neck < w).collect())
                })
                .collect(),
            slack: (sk.via_radius + m).max(crate::tri::covering(m)),
            who: pieces.iter().map(|pc| sk.who(b, pc.wire)).collect(),
        }
    }

    /// The narrowest half width of any piece.
    fn narrowest(&self) -> f64 {
        self.pieces.iter().flat_map(|(w, pads)| std::iter::once(*w).chain(pads.iter().map(|pd| pd.neck))).fold(f64::INFINITY, f64::min) / 2.0
    }

    /// The half width of piece `pi` where it is not necked.
    fn full_half(&self, pi: usize) -> f64 {
        self.pieces[pi].0 / 2.0
    }

    /// The half width of piece `pi` at p.
    fn half_at(&self, pi: usize, p: V) -> f64 {
        let (w, pads) = &self.pieces[pi];
        pads.iter().filter(|pd| pd.necked_at(p, self.slack)).fold(*w, |x, pd| x.min(pd.neck)) / 2.0
    }

    /// The half width piece `pi` passes vertex v at, and the distance it keeps from it.
    fn at_vertex(&self, b: &Board, sk: &Sketch, t: &LayerTri, pi: usize, v: usize) -> (f64, f64) {
        let (w, pads) = &self.pieces[pi];
        let margin = |h: f64| sk.vertex_margin(b, t, v, self.who[pi], h, &Default::default());
        let mut best = (w / 2.0, margin(w / 2.0));
        for pd in pads {
            let (h, r) = (pd.neck / 2.0, margin(pd.neck / 2.0));
            if h < best.0 && pd.necked_at(t.verts[v].p, self.slack - r) {
                best = (h, r);
            }
        }
        best
    }
}

/// Embed the wires of the sketch (`only` these, if given), spread apart by `extra` (empty: at
/// their least distances).
pub fn embed(b: &Board, tris: &[LayerTri], sk: &Sketch, site_pts: &[V], extra: &Spread, only: Option<&FxHashSet<usize>>) -> Embedding {
    let wanted = |wi: usize| only.is_none_or(|o| o.contains(&wi));
    // the wires whose crossings the wanted ones nest with: those on the edges they cross (how
    // far a crossing keeps from a vertex depends only on the wires inside it on its edge)
    let involved: Option<FxHashSet<usize>> = only.map(|o| {
        let mut set = o.clone();
        for &wi in o {
            for st in &sk.wires[wi].steps {
                if let Step::Cross { layer, edge } = *st {
                    set.extend(sk.edges[layer][edge].crossings.iter().map(|c| c.wire));
                }
            }
        }
        set
    });
    // pieces and crossings
    let mut pieces: Vec<PieceInfo> = Vec::new();
    let mut crossings: Vec<CrossInfo> = Vec::new();
    // (layer, edge, index on the edge) -> crossing
    let mut cross_at: FxHashMap<(usize, usize, usize), usize> = FxHashMap::default();
    let mut vias: Vec<Vec<ViaOut>> = vec![Vec::new(); sk.wires.len()];
    for (wi, w) in sk.wires.iter().enumerate() {
        if !w.alive || involved.as_ref().is_some_and(|set| !set.contains(&wi)) {
            continue;
        }
        let mut cur: Option<PieceInfo> = None;
        let mut start = V::default();
        let mut start_vertex = None;
        let mut start_pad: Option<usize> = None;
        for (si, st) in w.steps.iter().enumerate() {
            match *st {
                Step::PadStart(p) => {
                    start = b.pads[p].anchor;
                    start_pad = Some(p);
                }
                Step::Node { site, layer: to } | Step::Via { site, to, .. } => {
                    // a branch node or a via: the piece ends at its vertex and the next starts
                    // there (on the layer the via goes to)
                    let p = site_pts[site];
                    if matches!(st, Step::Via { .. }) {
                        vias[wi].push(ViaOut { at: p });
                    }
                    if let Some(mut pc) = cur.take() {
                        pc.end = p;
                        pc.end_vertex = Some(sk.site_vertex[site][pc.layer]);
                        pieces.push(pc);
                    }
                    start = p;
                    start_vertex = Some(sk.site_vertex[site][to]);
                    start_pad = None;
                }
                Step::Cross { layer, edge } => {
                    let pc = cur.get_or_insert_with(|| PieceInfo { wire: wi, layer, start, end: start, start_vertex, end_vertex: None, crossings: Vec::new(), pads: start_pad.into_iter().collect() });
                    let idx = sk.edges[layer][edge].crossings.iter().position(|c| c.wire == wi && c.step == si).expect("crossing missing from its edge");
                    cross_at.insert((layer, edge, idx), crossings.len());
                    pc.crossings.push(crossings.len());
                    crossings.push(CrossInfo { layer, edge, wire: wi, idx, piece: pieces.len(), left: 0, right: 0 });
                }
                Step::PadEnd(p) => {
                    if let Some(mut pc) = cur.take() {
                        pc.end = b.pads[p].anchor;
                        pc.pads.push(p);
                        pieces.push(pc);
                    }
                }
            }
        }
    }
    // the sides of every crossing, from the triangle the wire comes from
    for pc in &pieces {
        let t = &tris[pc.layer];
        for &ci in &pc.crossings {
            let c = &crossings[ci];
            let e = &t.edges[c.edge];
            // the triangle the wire comes from (the sketch's; from a pad: the pad's)
            let step = sk.edges[c.layer][c.edge].crossings[c.idx].step;
            let before = sk.between(t, c.layer, c.wire, step - 1).or_else(|| e.faces.into_iter().flatten().find(|&f| !t.is_free(f)));
            let third = before.and_then(|f| t.tris[f].verts.into_iter().find(|&x| x != e.a && x != e.b));
            let came_from_left = third.is_some_and(|c| orient(t.verts[e.a].p, t.verts[e.b].p, t.verts[c].p) > 0.0);
            let (l, r) = if came_from_left { (e.b, e.a) } else { (e.a, e.b) };
            crossings[ci].left = l;
            crossings[ci].right = r;
        }
    }
    // the distance every crossing keeps from the vertices at its edge's ends: while a wire
    // nested inside it toward a vertex is not laid yet, the stack of the nested wires (the sum
    // the router checks on the edge, so it leaves them their room); once they are laid, only
    // the copper's own margin (the laid wires are copper of their own)
    let necking = Necking::new(b, sk, &pieces);
    let mut stacked: Vec<[Option<f64>; 2]> = vec![[None, None]; crossings.len()];
    for ci in (0..crossings.len()).filter(|&ci| wanted(crossings[ci].wire)) {
        for side in 0..2 {
            stack(b, tris, sk, &necking, extra, &crossings, &cross_at, &mut stacked, ci, side);
        }
    }
    let radii = |pi: usize, rank: &[usize]| -> Vec<[f64; 2]> {
        pieces[pi]
            .crossings
            .iter()
            .map(|&ci| {
                let c = &crossings[ci];
                let list = &sk.edges[c.layer][c.edge].crossings;
                [0, 1].map(|s| {
                    let v = if s == 0 { c.left } else { c.right };
                    let mut between = if tris[c.layer].edges[c.edge].a == v { 0..c.idx } else { c.idx + 1..list.len() };
                    let open = between.any(|j| cross_at.get(&(c.layer, c.edge, j)).is_none_or(|&cj| rank[crossings[cj].piece] >= rank[pi]));
                    if open { stacked[ci][s].expect("every crossing of a piece laid has its distances") } else { own(b, tris, sk, &necking, extra, c, v).1 }
                })
            })
            .collect()
    };
    let step = wire_step(b, necking.narrowest());
    let spread: Vec<f64> = pieces
        .iter()
        .map(|pc| {
            let x = pc.crossings.iter().flat_map(|&ci| [crossings[ci].left, crossings[ci].right]).map(|v| extra.get(&copper_of(&tris[pc.layer], pc.layer, v)).copied().unwrap_or(0.0)).fold(f64::INFINITY, f64::min);
            if x.is_finite() { x } else { 0.0 }
        })
        .collect();
    let solve = |pi: usize, radii: &[[f64; 2]], near: &[Near]| {
        let pc = &pieces[pi];
        let net = sk.wires[pc.wire].net;
        let half = sk.wires[pc.wire].width / 2.0;
        let ctx = Ctx { b, sk, net, half, piece: pi, necking: &necking, spread: &spread, t: &tris[pc.layer], layer: pc.layer, crossings: &crossings, cross_at: &cross_at };
        solve_piece(&ctx, &pc.crossings, radii, (pc.start, pc.start_vertex), (pc.end, pc.end_vertex), near)
    };
    // every piece on its own first, with all wires nested in it stacked (in parallel): which
    // copper it bends around tells the wires it nests around
    let laid: Vec<bool> = pieces.iter().map(|pc| wanted(pc.wire)).collect();
    let unranked = vec![usize::MAX; pieces.len()];
    let alone: Vec<Laid> = pieces.par_iter().enumerate().map(|(pi, _)| if laid[pi] { solve(pi, &radii(pi, &unranked), &[]) } else { Default::default() }).collect();
    let rank = order::inner_first(&order::nesting(tris, sk, &pieces, &crossings, &cross_at, &alone), &laid);
    // then every piece again, inner first, beside the wires of other nets laid before it (in
    // waves of pieces that do not neighbour each other, in parallel); where it does not fit
    // so, but alone, it stays as alone
    let boxes: Vec<(V, V)> = pieces
        .iter()
        .map(|pc| {
            let t = &tris[pc.layer];
            let pts: Vec<V> = pc.crossings.iter().flat_map(|&ci| [crossings[ci].left, crossings[ci].right]).map(|v| t.verts[v].p).chain([pc.start, pc.end]).collect();
            crate::geom::bbox(&pts)
        })
        .collect();
    let most = extra.values().fold(0.0, |a: f64, &x| a.max(x));
    let reach = b.rules.max_clearance() + 2.0 * b.widest_half() + crate::board::MARGIN + most + step;
    let (waves, before) = order::waves(&rank, &pieces, &boxes, reach);
    let mut geo: Vec<Vec<Prim>> = vec![Vec::new(); pieces.len()];
    let mut pinch: Vec<Option<V>> = vec![None; pieces.len()];
    let mut centre: Vec<Vec<CentrePoint>> = vec![Vec::new(); pieces.len()];
    for wave in waves {
        let done: Vec<(usize, Vec<Prim>, Option<V>)> = wave
            .par_iter()
            .map(|&pi| {
                let net = sk.wires[pieces[pi].wire].net;
                let near: Vec<Near> = before[pi].iter().map(|&q| Near { piece: q, net: sk.wires[pieces[q].wire].net, pts: &centre[q] }).filter(|w| w.net != net).collect();
                let (prims, pinched, _) = solve(pi, &radii(pi, &rank), &near);
                if pinched.is_empty() || !alone[pi].1.is_empty() {
                    (pi, prims, pinched.first().copied())
                } else {
                    (pi, alone[pi].0.clone(), None)
                }
            })
            .collect();
        for (pi, prims, p) in done {
            centre[pi] = centre_points(&prims, step, |q| necking.half_at(pi, q));
            geo[pi] = prims;
            pinch[pi] = p;
        }
    }
    let failed: Vec<(usize, V)> = pinch.iter().enumerate().filter_map(|(pi, p)| p.map(|at| (pieces[pi].wire, at))).collect();
    let geo: Vec<Option<Vec<Prim>>> = geo.into_iter().enumerate().map(|(pi, g)| wanted(pieces[pi].wire).then_some(g)).collect();
    // output, split where the neck width changes
    let mut wires: Vec<WireGeom> = (0..sk.wires.len()).map(|wi| WireGeom { who: sk.who(b, wi), pieces: Vec::new(), vias: std::mem::take(&mut vias[wi]) }).collect();
    for (pi, pc) in pieces.iter().enumerate() {
        let Some(prims) = &geo[pi] else { continue };
        let width_at = |p: V| 2.0 * necking.half_at(pi, p);
        let mut cur: Option<Piece> = None;
        for prim in prims {
            let pts = prim.samples();
            let width = pts.iter().map(|&p| width_at(p)).fold(f64::INFINITY, f64::min);
            if cur.as_ref().is_some_and(|c| c.width != width) {
                wires[pc.wire].pieces.push(cur.take().unwrap());
            }
            let piece = cur.get_or_insert_with(|| Piece { layer: tris[pc.layer].layer, width, pts: vec![pts[0]], arcs: Vec::new() });
            let lo = piece.pts.len() - 1;
            piece.pts.extend_from_slice(&pts[1..]);
            if let Prim::Arc(c, r, _, _) = *prim {
                piece.arcs.push(ArcRun { lo, hi: piece.pts.len() - 1, c, r });
            }
        }
        wires[pc.wire].pieces.extend(cur);
    }
    // where the wires at every branch node leave it, and the point they would meet at shortest
    let mut leave: FxHashMap<usize, Vec<V>> = FxHashMap::default();
    for (pi, pc) in pieces.iter().enumerate() {
        let Some(prims) = &geo[pi] else { continue };
        let pts: Vec<V> = prims.iter().flat_map(|p| p.samples()).collect();
        let t = &tris[pc.layer];
        let away = |at: V| move |q: &&V| q.dist(at) > 1e-6;
        for (v, q) in [(pc.start_vertex, pts.iter().find(away(pc.start))), (pc.end_vertex, pts.iter().rev().find(away(pc.end)))] {
            let Some(site) = v.and_then(|v| t.verts[v].site).filter(|&s| sk.site_node[s].is_some()) else { continue };
            if let Some(&q) = q {
                leave.entry(site).or_default().push(q);
            }
        }
    }
    let steiner = leave.into_iter().filter(|(_, pts)| pts.len() >= 3).map(|(site, pts)| (site, crate::geom::fermat(&pts))).collect();
    Embedding { wires, failed, steiner }
}

/// A piece laid: its path, where it was pinched and the copper it bends around (vertex or id,
/// disk).
type Laid = (Vec<Prim>, Vec<V>, Vec<(usize, Disk)>);

/// What the shapes of a piece are made from.
struct Ctx<'x> {
    b: &'x Board,
    sk: &'x Sketch,
    net: usize,
    /// the wire's half width (not necked)
    half: f64,
    piece: usize,
    necking: &'x Necking<'x>,
    /// per piece: spreading's extra between it and other wires (the least extra of the copper
    /// at its portals)
    spread: &'x [f64],
    t: &'x LayerTri,
    /// its index among the signal layers
    layer: usize,
    crossings: &'x [CrossInfo],
    cross_at: &'x FxHashMap<(usize, usize, usize), usize>,
}

/// A wall of a corridor: its position among the portals, its side, its ends as (point,
/// vertex) and the corridor's corner opposite.
type Wall = (usize, usize, (V, Option<usize>), (V, Option<usize>), V);

/// A portal of a corridor: its two ends (vertex, disk), left and right.
type Portal = [(usize, Disk); 2];

/// The path of one piece: through its portals (`real` crossings, keeping `radii` from their
/// ends) from `start` to `end`, beside the laid wires `near` it.
///
/// First the bends: every portal is shrunk by the distances its ends keep, and the funnel
/// algorithm finds the shortest path of points through them, which tells which vertices the
/// path bends around, on which side. Then the exact path: tangents between the bends' disks
/// and arcs around them. A bend it turns the wrong way at is dropped, and copper it comes too
/// close to (a vertex of a portal, copper or a laid wire reaching into the corridor) becomes
/// a bend, until there is neither. Returns the path, where its tangents were pinched and the
/// copper it bends around (vertex or id, disk).
#[allow(clippy::too_many_arguments)]
fn solve_piece(ctx: &Ctx, real: &[usize], radii: &[[f64; 2]], start: (V, Option<usize>), end: (V, Option<usize>), near: &[Near]) -> Laid {
    let t = ctx.t;
    // the two sides of every portal: (vertex, disk)
    let sides: Vec<Portal> = real
        .iter()
        .zip(radii)
        .map(|(&ci, r)| {
            let c = &ctx.crossings[ci];
            let side = |v: usize, s: usize, side: Side| (v, Disk { c: t.verts[v].p, r: r[s], side });
            [side(c.left, 0, Side::Left), side(c.right, 1, Side::Right)]
        })
        .collect();
    // the walls of the corridor, the sides of its triangles the path does not cross, and the
    // sides from its ends (pad anchor, via or branch node) to the first and last portals
    let n = sides.len();
    let at = |v: usize| (t.verts[v].p, Some(v));
    let mut walls: Vec<Wall> = Vec::new();
    for k in 1..n {
        let (prev, cur) = (sides[k - 1], sides[k]);
        let s = if prev[0].0 != cur[0].0 { 0 } else { 1 };
        walls.push((k, s, at(prev[s].0), at(cur[s].0), t.verts[cur[1 - s].0].p));
    }
    if let (Some(first), Some(last)) = (sides.first(), sides.last()) {
        for s in 0..2 {
            walls.push((0, s, start, at(first[s].0), t.verts[first[1 - s].0].p));
            walls.push((n, s, at(last[s].0), end, t.verts[last[1 - s].0].p));
        }
    }
    // copper beyond a wall whose disk reaches into the corridor: on the wall's side, at its
    // place, at its margin; an obstacle's next samples also as far beyond it as the wires
    // nested at a portal vertex of that obstacle (they go along its outline too)
    let margin = |u: usize| ctx.necking.at_vertex(ctx.b, ctx.sk, t, ctx.piece, u).1;
    let mut held: FxHashMap<usize, f64> = FxHashMap::default();
    let mut nested: FxHashMap<usize, f64> = FxHashMap::default();
    for &(v, d) in sides.iter().flatten() {
        let e = held.entry(v).or_default();
        *e = e.max(d.r);
        let e = nested.entry(v).or_default();
        *e = e.max(d.r - margin(v));
    }
    let corridor: FxHashSet<usize> = held.keys().copied().chain(start.1).chain(end.1).collect();
    let stack_of = |v: usize| held.get(&v).copied().unwrap_or(0.0);
    let base = ctx.sk.via_radius + ctx.b.rules.max_clearance() + 2.0 * ctx.half;
    // copper reaching in across several walls: at the first one's place and side
    walls.sort_by_key(|w| w.0);
    let mut found: FxHashSet<usize> = FxHashSet::default();
    let mut pokers: Vec<(usize, usize, Disk)> = Vec::new();
    // the copper the piece keeps off at its own margin (no wires nested): (position, disk)
    let mut own: Vec<(usize, Disk)> = sides.iter().enumerate().flat_map(|(k, p)| p.map(|(v, d)| (k + 1, Disk { r: margin(v), ..d }))).collect();
    for &(pos, s, (pp, p), (pq, q), po) in &walls {
        let reach = base.max(p.map_or(0.0, stack_of)).max(q.map_or(0.0, stack_of));
        let inside = orient(pp, pq, po);
        let (lo, hi) = crate::geom::bbox(&[pp, pq]);
        for u in ctx.sk.copper_in(ctx.layer, lo - V { x: reach, y: reach }, hi + V { x: reach, y: reach }) {
            let pu = t.verts[u].p;
            if found.contains(&u) || corridor.contains(&u) || orient(pp, pq, pu) * inside > 0.0 {
                continue;
            }
            let mut stack: f64 = 0.0;
            for w in [p, q].into_iter().flatten() {
                if t.verts[u].site.is_none() && t.verts[w].site.is_none() && t.verts[u].owner == t.verts[w].owner {
                    stack = stack.max(nested.get(&w).copied().unwrap_or(0.0));
                }
            }
            let m = margin(u);
            if m <= 0.0 || point_seg_dist(pu, pp, pq) >= m + stack {
                continue;
            }
            found.insert(u);
            let side = if s == 0 { Side::Left } else { Side::Right };
            pokers.push((pos, u, Disk { c: pu, r: m + stack, side }));
            own.push((pos, Disk { c: pu, r: m, side }));
        }
    }
    let wires = wire_pokers(ctx, real, &sides, &walls, &own, start.0, end.0, near);
    pokers.extend(wires);
    let (bends, prims, pinched) = band_path(start.0, end.0, &sides, &pokers);
    (prims, pinched, bends)
}

/// The half width crossing c passes vertex v at, the distance it keeps from v's copper alone
/// and spreading's extra there (it adds to every distance kept from other copper, none from
/// the wire's own, and nothing where the wire is necked: the room there is the neck's).
fn own(b: &Board, tris: &[LayerTri], sk: &Sketch, necking: &Necking, extra: &Spread, c: &CrossInfo, v: usize) -> (f64, f64, f64) {
    let t = &tris[c.layer];
    let (half, r0) = necking.at_vertex(b, sk, t, c.piece, v);
    let x = if half < sk.wires[c.wire].width / 2.0 { 0.0 } else { extra.get(&copper_of(t, c.layer, v)).copied().unwrap_or(0.0) };
    (half, if r0 > 0.0 { r0 + x } else { r0 }, x)
}

/// The distance crossing `ci` keeps from the vertex on its side `side` (0 left, 1 right) with
/// the wires nested inside it on the edge stacked: the vertex's margin for the wire and, for
/// the wire nested next to it, that wire's distance plus their spacing: the same sum the
/// router checks on the edge.
#[allow(clippy::too_many_arguments)]
fn stack(b: &Board, tris: &[LayerTri], sk: &Sketch, necking: &Necking, extra: &Spread, crossings: &[CrossInfo], cross_at: &FxHashMap<(usize, usize, usize), usize>, rho: &mut [[Option<f64>; 2]], ci: usize, side: usize) -> f64 {
    if let Some(r) = rho[ci][side] {
        return r;
    }
    let c = &crossings[ci];
    let t = &tris[c.layer];
    let v = if side == 0 { c.left } else { c.right };
    let net = sk.wires[c.wire].net;
    let (half, mut r, x) = own(b, tris, sk, necking, extra, c, v);
    let grow = |d: f64| if d > 0.0 { d + x } else { d };
    let list = &sk.edges[c.layer][c.edge].crossings;
    let inner = if t.edges[c.edge].a == v { c.idx.checked_sub(1) } else { Some(c.idx + 1).filter(|&i| i < list.len()) };
    if let Some(&nci) = inner.and_then(|ii| cross_at.get(&(c.layer, c.edge, ii))) {
        let n = &crossings[nci];
        let nside = if n.left == v { 0 } else { 1 };
        let nnet = sk.wires[n.wire].net;
        // no spacing between wires that meet at copper of their net
        let spacing = if sk.meet_at(b, t, v, necking.who[n.piece], necking.who[c.piece]) { 0.0 } else { grow(b.wire_spacing(nnet, necking.at_vertex(b, sk, t, n.piece, v).0, net, half)) };
        r = r.max(stack(b, tris, sk, necking, extra, crossings, cross_at, rho, nci, nside) + spacing);
    }
    rho[ci][side] = Some(r);
    r
}
