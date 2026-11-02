//! The path of one band: the shortest path through a corridor of portals that keeps off
//! disks of copper (the funnel algorithm on a sampled sleeve), as tangents and arcs.

use super::*;
use crate::geom::funnel;

/// angular step of the sampled arcs
const ARC_STEP: f64 = 0.15;

/// A bend turning further than this round its vertex is one the path turns the wrong way at
/// (a small turn the wrong way measures almost a full circle).
const WRONG_TURN: f64 = 1.5 * PI;

/// The band's sleeve is sampled by transversals at most this angle apart round a corner and
/// this far apart along a wall.
const SLEEVE_ANGLE: f64 = 0.1;

const SLEEVE_STEP: f64 = 0.05;

/// Rounding: a band squeezed between disks on its two sides that overlap by at most this
/// passes between them (wires packed as tightly as the rules let them leave exactly their
/// room, between neighbours laid before them), and a cut into a disk this shallow is none.
/// With the sampling of laid wires (`wire_step`) well within `MARGIN`.
const ROUNDING: f64 = crate::board::MARGIN / 4.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Side {
    Left,
    Right,
}

/// A disk the path passes on one side: the copper at a vertex inflated by the distance the
/// wire keeps from it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Disk {
    pub(super) c: V,
    pub(super) r: f64,
    pub(super) side: Side,
}

impl Disk {
    fn point(p: V) -> Disk {
        Disk { c: p, r: 0.0, side: Side::Left }
    }

    /// Signed radius: the path touches the disk at c + sigma * right(d), d its direction.
    fn sigma(&self) -> f64 {
        match self.side {
            Side::Left => self.r,
            Side::Right => -self.r,
        }
    }

    fn touch(&self, d: V) -> V {
        self.c + right(d) * self.sigma()
    }
}

/// The direction rotated 90 degrees clockwise.
fn right(d: V) -> V {
    V { x: d.y, y: -d.x }
}

/// Direction of the common tangent leaving disk a towards disk b, each passed on its side;
/// None when there is none (the disks overlap that way by more than `ROUNDING`).
fn tangent(a: &Disk, b: &Disk) -> Option<V> {
    let d = b.c - a.c;
    let l = d.len();
    if l < 1e-12 {
        return None;
    }
    let k = (a.sigma() - b.sigma()) / l;
    if k.abs() > 1.0 + ROUNDING / l {
        return None;
    }
    let alpha = d.angle() + k.clamp(-1.0, 1.0).asin();
    Some(V { x: alpha.cos(), y: alpha.sin() })
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Prim {
    Line(V, V),
    /// centre, radius, start angle, signed sweep
    Arc(V, f64, f64, f64),
}

impl Prim {
    pub(super) fn samples(&self) -> Vec<V> {
        match *self {
            Prim::Line(a, b) => vec![a, b],
            Prim::Arc(c, r, a0, sweep) => {
                let n = (sweep.abs() / ARC_STEP).ceil().max(1.0) as usize;
                (0..=n).map(|k| {
                    let a = a0 + sweep * k as f64 / n as f64;
                    c + V { x: r * a.cos(), y: r * a.sin() }
                })
                .collect()
            }
        }
    }
}

/// The arc around c from point `from` to point `to`, turning left (ccw) or right; a tiny
/// turn the wrong way (it would measure almost a full circle) is the straight line.
fn arc(c: V, r: f64, from: V, to: V, ccw: bool) -> Prim {
    let (a0, a1) = ((from - c).angle(), (to - c).angle());
    let sweep = if ccw { (a1 - a0).rem_euclid(2.0 * PI) } else { -(a0 - a1).rem_euclid(2.0 * PI) };
    if sweep.abs() > WRONG_TURN {
        Prim::Line(from, to)
    } else {
        Prim::Arc(c, r, a0, sweep)
    }
}

/// How far the path turns at a bend, in the bend's sense (left disks counter-clockwise),
/// from direction din to dout, in [0, 2 pi).
fn turn(side: Side, din: V, dout: V) -> f64 {
    let t = dout.angle() - din.angle();
    match side {
        Side::Left => t.rem_euclid(2.0 * PI),
        Side::Right => (-t).rem_euclid(2.0 * PI),
    }
}

/// The path along bends (disks in order): tangents between them and arcs around them. Also
/// returns where tangents did not exist (the disks overlap: the corridor is too narrow).
fn trace(bends: &[Disk]) -> (Vec<Prim>, Vec<V>) {
    let mut prims = Vec::new();
    let mut pinched = Vec::new();
    let mut arrive: Option<V> = None;
    for w in bends.windows(2) {
        let (pa, pb) = match tangent(&w[0], &w[1]) {
            // squeezed between overlapping disks (within `ROUNDING`): through the middle
            Some(d) if (w[1].touch(d) - w[0].touch(d)).dot(d) < 0.0 => {
                let m = (w[0].touch(d) + w[1].touch(d)) * 0.5;
                (m, m)
            }
            Some(d) => (w[0].touch(d), w[1].touch(d)),
            None => {
                pinched.push((w[0].c + w[1].c) * 0.5);
                (w[0].c, w[1].c)
            }
        };
        if let Some(p_in) = arrive {
            // a bend the path only touches turns by nothing: no arc
            if w[0].r > 0.0 && p_in.dist(pa) > 1e-9 {
                prims.push(arc(w[0].c, w[0].r, p_in, pa, w[0].side == Side::Left));
            }
        }
        prims.push(Prim::Line(pa, pb));
        arrive = Some(pb);
    }
    (prims, pinched)
}

/// A bend of a band: the portal it lies at (for the order), its vertex and disk.
#[derive(Clone, Copy, Debug)]
struct Bend {
    portal: usize,
    vertex: usize,
    disk: Disk,
}

/// The band from `start` to `end` through portals given as their two sides (vertex, disk),
/// with `pokers` (position among the portals, vertex, disk) the copper reaching into the
/// corridor between them: its bends (vertex or id, disk), its path and where its tangents
/// were pinched (see `solve_piece`).
pub(super) fn band_path(start: V, end: V, sides: &[[(usize, Disk); 2]], pokers: &[(usize, usize, Disk)]) -> (Vec<(usize, Disk)>, Vec<Prim>, Vec<V>) {
    // a band pinned at its ends passes copper no closer than its ends lie to it: no disk
    // reaches over them (an end inside one: a pad at the clearance limit, or spreading's extra
    // where there is no room for it; how far the wire keeps is measured when it is verified)
    let clip = |d: Disk| Disk { r: d.r.min(d.c.dist(start)).min(d.c.dist(end)), ..d };
    let sides: Vec<[(usize, Disk); 2]> = sides.iter().map(|p| p.map(|(v, d)| (v, clip(d)))).collect();
    let pokers: Vec<(usize, usize, Disk)> = pokers.iter().map(|&(k, v, d)| (k, v, clip(d))).collect();
    let n = sides.len();
    let at_portal = |k: usize, s: usize| Bend { portal: k, vertex: sides[k - 1][s].0, disk: sides[k - 1][s].1 };
    let point = |portal: usize, p: V| Bend { portal, vertex: usize::MAX, disk: Disk::point(p) };
    // the ends of portal k (0 the start, n + 1 the end) and the cell between portals j and j + 1
    let ends = |k: usize| if k == 0 { [start; 2] } else if k == n + 1 { [end; 2] } else { [sides[k - 1][0].1.c, sides[k - 1][1].1.c] };
    let reaches = |d: &Disk, j: usize| {
        let ([l0, r0], [l1, r1]) = (ends(j), ends(j + 1));
        let q = [l0, r0, r1, l1];
        let o: Vec<f64> = (0..4).map(|i| orient(q[i], q[(i + 1) % 4], d.c)).collect();
        o.iter().all(|&x| x >= 0.0) || o.iter().all(|&x| x <= 0.0) || (0..4).any(|i| point_seg_dist(d.c, q[i], q[(i + 1) % 4]) < d.r)
    };
    // the copper the path keeps off: every portal end at its distance and the copper reaching
    // in across the walls, on its side, in the cells it reaches into from its own on
    let mut copper: Vec<Bend> = Vec::new();
    let mut cells: Vec<Vec<usize>> = vec![Vec::new(); n + 1];
    let homes = (1..=n).flat_map(|k| [(at_portal(k, 0), k - 1, k), (at_portal(k, 1), k - 1, k)]).chain(pokers.iter().map(|&(pos, u, d)| (Bend { portal: pos, vertex: u, disk: d }, pos, pos)));
    for (b, mut lo, mut hi) in homes {
        if b.disk.r <= 0.0 {
            continue;
        }
        while lo > 0 && reaches(&b.disk, lo - 1) {
            lo -= 1;
        }
        while hi < n && reaches(&b.disk, hi + 1) {
            hi += 1;
        }
        for cell in &mut cells[lo..=hi] {
            cell.push(copper.len());
        }
        copper.push(b);
    }
    // the sleeve: transversals across every cell from wall to wall, each cut down to its part
    // outside that copper; the path crosses them in order, so the shortest path of points
    // through them (the funnel algorithm) bends round the copper it has to, in a consistent
    // order, and every bend point tells which copper it is
    let mut pts = vec![start];
    let mut ids = vec![point(0, start)];
    let mut portals = vec![(0, 0)];
    for j in 0..=n {
        let ([l0, r0], [l1, r1]) = (ends(j), ends(j + 1));
        let corner = |a: V, p: V, q: V| if a.dist(p) > 1e-12 && a.dist(q) > 1e-12 { (p - a).cross(q - a).atan2((p - a).dot(q - a)).abs() } else { 0.0 };
        let span = if l0.dist(l1) < 1e-12 { corner(l0, r0, r1) } else if r0.dist(r1) < 1e-12 { corner(r0, l0, l1) } else { 0.0 };
        let m = ((span / SLEEVE_ANGLE).max(l0.dist(l1).max(r0.dist(r1)) / SLEEVE_STEP).ceil() as usize).max(1);
        for i in usize::from(j == 0)..m {
            let f = i as f64 / m as f64;
            let (l, r) = (l0.lerp(l1, f), r0.lerp(r1, f));
            // what the ends are where no copper covers them: the portal's vertices, a corner
            // the cell shares, or a point of a wall
            let bare = |s: usize, p: V, shared: bool| if i == 0 || (shared && j > 0) { at_portal(j, s) } else { point(j, p) };
            let (mut lid, mut rid) = (bare(0, l, l0.dist(l1) < 1e-12), bare(1, r, r0.dist(r1) < 1e-12));
            let len = l.dist(r);
            let (mut lo, mut hi) = (0.0, len);
            if len > 1e-12 {
                let u = (r - l) * (1.0 / len);
                let near = if i == 0 && j > 0 { &cells[j - 1][..] } else { &[] };
                for &ci in cells[j].iter().chain(near) {
                    let b = copper[ci];
                    let d = b.disk;
                    let w = d.c - l;
                    let (along, off) = (w.dot(u), w.cross(u));
                    let h2 = d.r * d.r - off * off;
                    if h2 <= 0.0 {
                        continue;
                    }
                    let h = h2.sqrt();
                    if along + h <= 0.0 || along - h >= len {
                        continue;
                    }
                    if d.side == Side::Left && along + h > lo {
                        (lo, lid) = (along + h, Bend { disk: d, ..b });
                    } else if d.side == Side::Right && along - h < hi {
                        (hi, rid) = (along - h, Bend { disk: d, ..b });
                    }
                }
                if lo > hi {
                    // pinched: the copper of both sides overlaps here
                    lo = (lo + hi) / 2.0;
                    hi = lo;
                }
                pts.push(l + u * lo.min(len));
                pts.push(l + u * hi.max(0.0));
            } else {
                pts.push(l);
                pts.push(r);
            }
            ids.push(lid);
            ids.push(rid);
            portals.push((pts.len() - 2, pts.len() - 1));
        }
    }
    pts.push(end);
    ids.push(point(n + 1, end));
    portals.push((pts.len() - 1, pts.len() - 1));
    // several points of one copper, or disks round one centre (copper and a laid wire running
    // through it, as a wire through a via of its net), are one bend, at the largest distance
    let same = |a: &Bend, b: &Bend| a.disk.side == b.disk.side && ((a.vertex == b.vertex && b.vertex != usize::MAX) || (a.disk.r > 0.0 && b.disk.r > 0.0 && a.disk.c.dist(b.disk.c) < 1e-12));
    let mut bends: Vec<Bend> = Vec::new();
    for i in funnel(&pts, &portals) {
        let b = ids[i];
        match bends.last_mut() {
            Some(l) if same(l, &b) => {
                if b.disk.r > l.disk.r {
                    l.disk = b.disk;
                }
            }
            // a point the funnel passed twice (a portal touching the start)
            Some(l) if l.disk.r == 0.0 && b.disk.r == 0.0 && l.disk.c.dist(b.disk.c) < 1e-12 => {}
            _ => bends.push(b),
        }
    }
    if bends.len() < 2 {
        bends.push(point(n + 1, end));
    }
    // the deepest cut of a piece of path (points) into the copper of the portals from..to and
    // the copper reaching into the corridor there, skipping its own bends: (depth, bend, index
    // of the piece's segment)
    let deepest = |piece: &[V], from: usize, to: usize, skip: &[usize]| -> Option<(f64, Bend, usize)> {
        let (lo, hi) = crate::geom::bbox(piece);
        let mut worst: Option<(f64, Bend, usize)> = None;
        for b in copper.iter().filter(|b| b.portal >= from && b.portal <= to) {
            let r = b.disk.r;
            if skip.contains(&b.vertex) || b.disk.c.x < lo.x - r || b.disk.c.x > hi.x + r || b.disk.c.y < lo.y - r || b.disk.c.y > hi.y + r {
                continue;
            }
            let (d, j) = piece.windows(2).enumerate().map(|(j, w)| (point_seg_dist(b.disk.c, w[0], w[1]), j)).fold((f64::INFINITY, 0), |a, b| if b.0 < a.0 { b } else { a });
            if r - d > ROUNDING / 2.0 && worst.as_ref().is_none_or(|w| r - d > w.0) {
                worst = Some((r - d, *b, j));
            }
        }
        worst
    };
    // a bend by its copper, portal, side and radius; a tangent by its two bends, an arc by
    // its bend and the two next to it
    type Key = (usize, usize, bool, u64);
    // the deepest cut of a tangent or arc: (depth, the copper as a bend, where)
    type Cut = Option<(f64, Bend, usize)>;
    let mut seen: FxHashMap<(Key, Key, Option<Key>), Cut> = FxHashMap::default();
    let mut answered: FxHashSet<(usize, bool)> = FxHashSet::default();
    let mut jammed: Option<V> = None;
    // the exact path
    for _ in 0..8 * n + 32 {
        let disks: Vec<Disk> = bends.iter().map(|b| b.disk).collect();
        let tans: Vec<Option<V>> = disks.windows(2).map(|w| tangent(&w[0], &w[1])).collect();
        // a bend the path turns the wrong way at is none
        let wrong = (1..bends.len() - 1).find(|&i| match (tans[i - 1], tans[i]) {
            (Some(din), Some(dout)) => disks[i].r > 0.0 && turn(disks[i].side, din, dout) > WRONG_TURN,
            _ => false,
        });
        // a bend without copper (the wire's own) never keeps a clearance; where it leaves no
        // tangent to its neighbour (that neighbour's disk covers it), it is none
        let lone = || (0..tans.len()).filter(|&i| tans[i].is_none()).flat_map(|i| [i, i + 1]).find(|&j| j > 0 && j + 1 < bends.len() && disks[j].r == 0.0);
        if let Some(i) = wrong.or_else(lone) {
            bends.remove(i);
            // the bends it was between may be one copper
            if same(&bends[i - 1], &bends[i]) {
                let r = bends[i].disk.r.max(bends[i - 1].disk.r);
                bends.remove(i);
                bends[i - 1].disk.r = r;
            }
            continue;
        }
        // the deepest cut into copper by a tangent or an arc: (depth, new bend, where); a piece
        // whose bends did not change cuts what it cut before
        let mut worst: Option<(f64, Bend, usize)> = None;
        for i in 0..bends.len() - 1 {
            let Some(d) = tans[i] else { continue };
            let key = |b: &Bend| (b.vertex, b.portal, b.disk.side == Side::Left, b.disk.r.to_bits());
            let seg_key = (key(&bends[i]), key(&bends[i + 1]), None);
            let found = *seen.entry(seg_key).or_insert_with(|| {
                let seg = [disks[i].touch(d), disks[i + 1].touch(d)];
                deepest(&seg, bends[i].portal, bends[i + 1].portal, &[bends[i].vertex, bends[i + 1].vertex]).map(|(depth, b, _)| (depth, b, 1))
            });
            if let Some((depth, b, off)) = found {
                if worst.as_ref().is_none_or(|w| depth > w.0) {
                    worst = Some((depth, b, i + off));
                }
            }
            if i > 0 && disks[i].r > 0.0 {
                if let Some(din) = tans[i - 1] {
                    let arc_key = (key(&bends[i - 1]), key(&bends[i]), Some(key(&bends[i + 1])));
                    let found = *seen.entry(arc_key).or_insert_with(|| {
                        let a = arc(disks[i].c, disks[i].r, disks[i].touch(din), disks[i].touch(d), disks[i].side == Side::Left).samples();
                        // before the bend when nearer the arc's start
                        let half = a.len() / 2;
                        deepest(&a, bends[i - 1].portal, bends[i + 1].portal, &[bends[i].vertex]).map(|(depth, b, j)| (depth, b, usize::from(j >= half)))
                    });
                    if let Some((depth, b, off)) = found {
                        if worst.as_ref().is_none_or(|w| depth > w.0) {
                            worst = Some((depth, b, i + off));
                        }
                    }
                }
            }
        }
        let Some((_, b, at)) = worst else { break };
        // a disk round the centre of a bend next to it is that bend, at the larger distance
        if let Some(j) = [at - 1, at].into_iter().find(|&j| bends[j].vertex != b.vertex && same(&bends[j], &b)) {
            if b.disk.r > bends[j].disk.r {
                bends[j].disk = b.disk;
                continue;
            }
        }
        // a vertex next to its own bend is that bend: the cut stays (the corridor is too
        // narrow there), nothing more to add; a cut that a bend answered before and that came
        // back (the bend was dropped as a wrong turn) does not settle either
        if [at - 1, at].iter().any(|&j| same(&bends[j], &b)) || !answered.insert((b.vertex, b.disk.side == Side::Left)) {
            break;
        }
        // keep the portal order; bends out of it already mean the corridor is too narrow
        let (lo, hi) = (bends[at - 1].portal, bends[at].portal);
        if lo > hi {
            jammed = Some(b.disk.c);
            break;
        }
        bends.insert(at, Bend { portal: b.portal.clamp(lo, hi), ..b });
    }
    let disks: Vec<Disk> = bends.iter().map(|b| b.disk).collect();
    let (prims, mut pinched) = trace(&disks);
    pinched.extend(jammed);
    (bends.iter().map(|b| (b.vertex, b.disk)).collect(), prims, pinched)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::v;

    fn disk(x: f64, y: f64, r: f64, side: Side) -> Disk {
        Disk { c: v(x, y), r, side }
    }

    /// The band's bend count, its length and the least clearance it keeps from every disk
    /// (negative: it cuts into one; the sampled arcs lie inside the true ones by their
    /// sagitta, which is allowed for).
    fn check(start: V, end: V, sides: &[[(usize, Disk); 2]]) -> (usize, f64, f64) {
        let (bends, prims, _) = band_path(start, end, sides, &[]);
        let pts: Vec<V> = prims.iter().flat_map(|p| p.samples()).collect();
        let len: f64 = pts.windows(2).map(|w| w[0].dist(w[1])).sum();
        let sagitta = |r: f64| r * (1.0 - (ARC_STEP / 2.0).cos());
        let worst = sides.iter().flatten().map(|(_, d)| d).filter(|d| d.r > 0.0).map(|d| pts.windows(2).map(|w| point_seg_dist(d.c, w[0], w[1])).fold(f64::INFINITY, f64::min) - d.r + sagitta(d.r)).fold(f64::INFINITY, f64::min);
        (bends.len(), len, worst)
    }

    #[test]
    fn straight_corridor() {
        // posts at y = +-1 every unit: the path from (0,0) to (10,0) runs straight
        let sides: Vec<[(usize, Disk); 2]> = (1..10).map(|k| [(2 * k, disk(k as f64, 1.0, 0.2, Side::Left)), (2 * k + 1, disk(k as f64, -1.0, 0.2, Side::Right))]).collect();
        let (bends, len, worst) = check(v(0.0, 0.0), v(10.0, 0.0), &sides);
        assert_eq!(bends, 2);
        assert!((len - 10.0).abs() < 1e-9 && worst > 0.0, "len {} worst {}", len, worst);
    }

    #[test]
    fn bend_around_a_post() {
        // a right post sticks up into the corridor: the path passes above it at its radius
        let sides: Vec<[(usize, Disk); 2]> = (1..10).map(|k| [(2 * k, disk(k as f64, 2.0, 0.2, Side::Left)), (2 * k + 1, disk(k as f64, if k == 5 { 0.5 } else { -1.0 }, 0.3, Side::Right))]).collect();
        let (bends, len, worst) = check(v(0.0, 0.0), v(10.0, 0.0), &sides);
        assert_eq!(bends, 3);
        assert!(worst > -1e-9 && len > 10.0 && len < 11.0, "len {} worst {}", len, worst);
    }

    #[test]
    fn zigzag() {
        // a left post low, then a right post high: an S
        let sides = [[(1, disk(2.0, -0.5, 0.3, Side::Left)), (2, disk(2.0, -3.0, 0.3, Side::Right))], [(3, disk(4.0, 3.0, 0.3, Side::Left)), (4, disk(4.0, 0.5, 0.3, Side::Right))]];
        let (bends, _, worst) = check(v(0.0, 0.0), v(6.0, 0.0), &sides);
        assert_eq!(bends, 4);
        assert!(worst > -1e-9, "worst {}", worst);
    }

    #[test]
    fn u_turn_around_a_post() {
        // from the west below a post, around it, back to the west above it
        let sides: Vec<[(usize, Disk); 2]> = (0..9)
            .map(|k| {
                let a = (-120.0 + k as f64 * 30.0f64).to_radians();
                [(0, disk(0.0, 0.0, 0.4, Side::Left)), (k + 1, disk(2.0 * a.cos(), 2.0 * a.sin(), 0.2, Side::Right))]
            })
            .collect();
        let (bends, len, worst) = check(v(-3.0, -1.0), v(-3.0, 1.0), &sides);
        assert_eq!(bends, 3);
        assert!(worst > -1e-9 && len < 8.0, "len {} worst {}", len, worst);
    }

    #[test]
    fn rounded_corner_then_far_post() {
        // the case that defeats string pulling on disks: the path wraps a rounded corner (a
        // run of close left disks) while a far right disk lies ahead across the gap
        let corner: Vec<V> = (0..5).map(|k| v(0.0, 0.0) + V { x: (k as f64 * 0.4).cos() * 0.1, y: (k as f64 * 0.4).sin() * 0.1 }).collect();
        let mut sides: Vec<[(usize, Disk); 2]> = Vec::new();
        for (k, c) in corner.iter().enumerate() {
            sides.push([(k, disk(c.x, c.y, 0.2, Side::Left)), (10, disk(0.0, 1.0, 0.32, Side::Right))]);
        }
        let (_, _, worst) = check(v(0.4, -1.0), v(-1.5, 0.5), &sides);
        assert!(worst > -1e-9, "worst {}", worst);
    }

    /// An S between a left and a right disk that overlap by less than the rounding (wires packed
    /// as tightly as the rules allow, laid beside each other): the band passes between them.
    #[test]
    fn squeezed_within_rounding() {
        let r = 0.3;
        let d = 2.0 * r - ROUNDING / 2.0;
        let sides = [[(1, disk(0.0, 0.0, r, Side::Left)), (2, disk(0.0, -3.0, r, Side::Right))], [(3, disk(d, 3.0, r, Side::Left)), (4, disk(d, 0.0, r, Side::Right))]];
        let (bends, _, pinched) = band_path(v(-1.0, -1.0), v(d + 1.0, 1.0), &sides, &[]);
        assert!(pinched.is_empty() && bends.len() == 4, "bends {:?} pinched {:?}", bends, pinched);
    }

    /// Copper and a larger disk round its centre on the same side (a laid wire running through
    /// a via of its net): one bend at the larger distance, not a pinch.
    #[test]
    fn concentric_disks() {
        let sides: Vec<[(usize, Disk); 2]> = (1..4).map(|k| [(1, disk(1.0, 0.5, 0.3, Side::Left)), (10 + k, disk(k as f64 * 0.5, -2.0, 0.2, Side::Right))]).collect();
        let pokers = [(2, usize::MAX - 1, disk(1.0, 0.5, 0.6, Side::Left))];
        let (bends, prims, pinched) = band_path(v(0.0, 0.0), v(2.0, 0.0), &sides, &pokers);
        let pts: Vec<V> = prims.iter().flat_map(|p| p.samples()).collect();
        let least = pts.windows(2).map(|w| point_seg_dist(v(1.0, 0.5), w[0], w[1])).fold(f64::INFINITY, f64::min);
        assert!(pinched.is_empty() && bends.len() == 3 && least > 0.6 - 0.01, "bends {:?} least {}", bends, least);
    }

    /// A wire leaving a pad, passing a via of its own net (radius 0) and entering the gap
    /// between the two pads of a capacitor (taken from the picocart board, y up).
    #[test]
    fn via_then_gap() {
        let d = |x: f64, y: f64, r: f64, side: Side| Disk { c: v(x, -y), r, side };
        let rows: [(f64, f64, f64, f64, f64, f64); 8] = [
            (75.902, 74.713, 0.065, 75.902, 75.375, 0.065),
            (76.504, 74.713, 0.0, 75.902, 75.375, 0.065),
            (76.504, 74.713, 0.0, 75.896, 75.404, 0.065),
            (76.504, 74.713, 0.0, 78.550, 73.980, 0.194),
            (76.504, 74.713, 0.0, 78.462, 73.963, 0.194),
            (77.538, 73.963, 0.194, 78.462, 73.963, 0.194),
            (77.538, 73.963, 0.194, 78.387, 73.913, 0.194),
            (77.613, 73.913, 0.194, 78.387, 73.913, 0.194),
        ];
        let ids = |x: f64, y: f64| ((x * 1000.0).round() as usize) * 100_000 + (y * 1000.0).round() as usize;
        let sides: Vec<[(usize, Disk); 2]> = rows.iter().map(|&(lx, ly, lr, rx, ry, rr)| [(ids(lx, ly), d(lx, ly, lr, Side::Left)), (ids(rx, ry), d(rx, ry, rr, Side::Right))]).collect();
        let (bends, _, _) = band_path(v(75.750, -74.713), v(78.0, -73.0), &sides, &[]);
        let names: Vec<(f64, f64)> = bends.iter().map(|(_, b)| (b.c.x, -b.c.y)).collect();
        assert!(!names.contains(&(78.550, 73.980)), "{:?}", names);
    }
}
