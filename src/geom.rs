//! 2D geometry: points, segments, convex polygons, circles, distances.
//!
//! Everything is in millimetres, y up (DSN convention).

use std::ops::{Add, Mul, Neg, Sub};

pub const EPS: f64 = 1e-9;

/// Largest turn (radians) at a polygon vertex that is taken as a sample of an arc.
const MAX_ARC_STEP: f64 = std::f64::consts::PI / 6.0;

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct V {
    pub x: f64,
    pub y: f64,
}

pub const fn v(x: f64, y: f64) -> V {
    V { x, y }
}

impl V {
    pub fn dot(self, o: V) -> f64 {
        self.x * o.x + self.y * o.y
    }
    pub fn cross(self, o: V) -> f64 {
        self.x * o.y - self.y * o.x
    }
    pub fn len(self) -> f64 {
        self.dot(self).sqrt()
    }
    pub fn len2(self) -> f64 {
        self.dot(self)
    }
    pub fn dist(self, o: V) -> f64 {
        (self - o).len()
    }
    pub fn norm(self) -> V {
        let l = self.len();
        if l < EPS {
            v(0.0, 0.0)
        } else {
            self * (1.0 / l)
        }
    }
    /// Rotate 90 degrees counter-clockwise.
    pub fn perp(self) -> V {
        v(-self.y, self.x)
    }
    pub fn rotate(self, deg: f64) -> V {
        let (s, c) = deg.to_radians().sin_cos();
        v(self.x * c - self.y * s, self.x * s + self.y * c)
    }
    pub fn angle(self) -> f64 {
        self.y.atan2(self.x)
    }
    pub fn lerp(self, o: V, t: f64) -> V {
        self + (o - self) * t
    }
}

impl Add for V {
    type Output = V;
    fn add(self, o: V) -> V {
        v(self.x + o.x, self.y + o.y)
    }
}
impl Sub for V {
    type Output = V;
    fn sub(self, o: V) -> V {
        v(self.x - o.x, self.y - o.y)
    }
}
impl Mul<f64> for V {
    type Output = V;
    fn mul(self, k: f64) -> V {
        v(self.x * k, self.y * k)
    }
}
impl Neg for V {
    type Output = V;
    fn neg(self) -> V {
        v(-self.x, -self.y)
    }
}

/// The turn from a to b seen from c (the cross product of c→a and c→b), with points in one
/// line (to rounding) counted as none.
pub fn turn(c: V, a: V, b: V) -> f64 {
    let (u, w) = (a - c, b - c);
    let x = u.cross(w);
    if x.abs() <= 1e-9 * u.len() * w.len() { 0.0 } else { x }
}

/// Whether two points are one (to rounding).
pub fn same(a: V, b: V) -> bool {
    a.dist(b) < 1e-12
}

/// The bend points of the shortest path through the portals (pairs of point indices, left
/// and right as seen moving on; the first and the last a single point): the funnel algorithm
/// (string pulling). Every bend it finds before the last portal is final: portals after the
/// last ones given cannot move it.
pub fn funnel(pts: &[V], portals: &[(usize, usize)]) -> Vec<usize> {
    let same = |a: usize, b: usize| same(pts[a], pts[b]);
    let turn = |c: usize, a: usize, b: usize| turn(pts[c], pts[a], pts[b]);
    let start = portals[0].0;
    let mut path = vec![start];
    let (mut apex, mut left, mut right) = (start, start, start);
    let (mut left_i, mut right_i) = (0, 0);
    let mut i = 1;
    while i < portals.len() {
        let (l, r) = portals[i];
        // the right side: tighten, or the left tip becomes a bend when it is crossed
        if same(apex, right) || turn(apex, right, r) >= 0.0 {
            if same(apex, right) || turn(apex, left, r) < 0.0 {
                right = r;
                right_i = i;
            } else {
                path.push(left);
                apex = left;
                right = apex;
                right_i = left_i;
                i = left_i + 1;
                continue;
            }
        }
        if same(apex, left) || turn(apex, left, l) <= 0.0 {
            if same(apex, left) || turn(apex, right, l) > 0.0 {
                left = l;
                left_i = i;
            } else {
                path.push(right);
                apex = right;
                left = apex;
                left_i = right_i;
                i = right_i + 1;
                continue;
            }
        }
        i += 1;
    }
    let end = portals[portals.len() - 1].0;
    if !same(*path.last().unwrap(), end) {
        path.push(end);
    }
    path
}

/// Signed area * 2 of triangle abc (> 0 when counter-clockwise).
pub fn orient(a: V, b: V, c: V) -> f64 {
    (b - a).cross(c - a)
}

/// Distance from point p to segment ab.
pub fn point_seg_dist(p: V, a: V, b: V) -> f64 {
    let ab = b - a;
    let l2 = ab.len2();
    if l2 < EPS {
        return p.dist(a);
    }
    let t = ((p - a).dot(ab) / l2).clamp(0.0, 1.0);
    p.dist(a + ab * t)
}

/// Distance between segments ab and cd (0 if they intersect).
pub fn seg_seg_dist(a: V, b: V, c: V, d: V) -> f64 {
    if segs_intersect(a, b, c, d) {
        return 0.0;
    }
    point_seg_dist(a, c, d)
        .min(point_seg_dist(b, c, d))
        .min(point_seg_dist(c, a, b))
        .min(point_seg_dist(d, a, b))
}

pub fn segs_intersect(a: V, b: V, c: V, d: V) -> bool {
    let d1 = orient(c, d, a);
    let d2 = orient(c, d, b);
    let d3 = orient(a, b, c);
    let d4 = orient(a, b, d);
    if ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0)) {
        return true;
    }
    let on = |p: V, q: V, r: V| -> bool {
        orient(p, q, r).abs() < EPS && r.x >= p.x.min(q.x) - EPS && r.x <= p.x.max(q.x) + EPS && r.y >= p.y.min(q.y) - EPS && r.y <= p.y.max(q.y) + EPS
    };
    on(c, d, a) || on(c, d, b) || on(a, b, c) || on(a, b, d)
}

/// A closed polygon (counter-clockwise after `normalize`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Poly {
    pub pts: Vec<V>,
}

impl Poly {
    pub fn new(pts: Vec<V>) -> Poly {
        let mut p = Poly { pts };
        p.normalize();
        p
    }

    /// Drop duplicate consecutive points and make the orientation counter-clockwise.
    pub fn normalize(&mut self) {
        let mut out: Vec<V> = Vec::with_capacity(self.pts.len());
        for &p in &self.pts {
            if out.last().map(|q| q.dist(p) > 1e-7).unwrap_or(true) {
                out.push(p);
            }
        }
        while out.len() > 1 && out[0].dist(*out.last().unwrap()) < 1e-7 {
            out.pop();
        }
        if signed_area(&out) < 0.0 {
            out.reverse();
        }
        self.pts = out;
    }

    pub fn bbox(&self) -> (V, V) {
        bbox(&self.pts)
    }

    pub fn contains(&self, p: V) -> bool {
        let n = self.pts.len();
        let mut inside = false;
        let mut j = n - 1;
        for i in 0..n {
            let a = self.pts[i];
            let b = self.pts[j];
            if (a.y > p.y) != (b.y > p.y) {
                let x = a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x);
                if p.x < x {
                    inside = !inside;
                }
            }
            j = i;
        }
        inside
    }

    /// Distance from p to the polygon (0 inside).
    pub fn dist(&self, p: V) -> f64 {
        if self.contains(p) {
            return 0.0;
        }
        self.edge_dist(p)
    }

    /// Distance from p to the polygon boundary.
    pub fn edge_dist(&self, p: V) -> f64 {
        let n = self.pts.len();
        let mut best = f64::INFINITY;
        for i in 0..n {
            best = best.min(point_seg_dist(p, self.pts[i], self.pts[(i + 1) % n]));
        }
        best
    }

    /// Distance from segment ab to the polygon (0 if it touches or enters).
    pub fn seg_dist(&self, a: V, b: V) -> f64 {
        if self.contains(a) || self.contains(b) {
            return 0.0;
        }
        let n = self.pts.len();
        let mut best = f64::INFINITY;
        for i in 0..n {
            best = best.min(seg_seg_dist(a, b, self.pts[i], self.pts[(i + 1) % n]));
            if best == 0.0 {
                return 0.0;
            }
        }
        best
    }

    pub fn edges(&self) -> impl Iterator<Item = (V, V)> + '_ {
        let n = self.pts.len();
        (0..n).map(move |i| (self.pts[i], self.pts[(i + 1) % n]))
    }

    pub fn translate(&self, d: V) -> Poly {
        Poly { pts: self.pts.iter().map(|&p| p + d).collect() }
    }

    pub fn rotate(&self, deg: f64) -> Poly {
        Poly { pts: self.pts.iter().map(|&p| p.rotate(deg)).collect() }
    }

    pub fn convex_hull(&self) -> Poly {
        convex_hull(&self.pts)
    }

    /// Polygon of a rectangle given two corners.
    pub fn rect(a: V, b: V) -> Poly {
        Poly::new(vec![v(a.x, a.y), v(b.x, a.y), v(b.x, b.y), v(a.x, b.y)])
    }

    /// Regular polygon of n points around a circle (its sides touch the circle, so it
    /// contains it).
    pub fn circle(c: V, r: f64, n: usize) -> Poly {
        let rr = r / (std::f64::consts::PI / n as f64).cos();
        let pts = (0..n)
            .map(|i| {
                let t = i as f64 / n as f64 * std::f64::consts::TAU;
                c + v(rr * t.cos(), rr * t.sin())
            })
            .collect();
        Poly::new(pts)
    }

    /// A polygon whose consecutive vertices lie on one circle stands for an arc given as
    /// chords (as CAD tools write rounded corners); a chord of angular step a lies inside its
    /// arc by up to r (1 - cos(a/2)). Such vertices move out to r / cos(a/2) from the centre,
    /// so that the polygon contains the arcs. Vertices where the outline turns by more than
    /// `MAX_ARC_STEP` are corners, not arc samples.
    pub fn circumscribe_arcs(&self) -> Poly {
        let n = self.pts.len();
        let mut push: Vec<Option<(V, f64)>> = vec![None; n];
        for i in 0..n {
            let (a, b, c) = (self.pts[(i + n - 1) % n], self.pts[i], self.pts[(i + 1) % n]);
            let turn = (b - a).cross(c - b).atan2((b - a).dot(c - b));
            if turn <= 1e-9 || turn > MAX_ARC_STEP {
                continue;
            }
            // the circle through the three points
            let (ab, ac) = (b - a, c - a);
            let d = 2.0 * ab.cross(ac);
            let centre = a + v(ac.y * ab.len2() - ab.y * ac.len2(), ab.x * ac.len2() - ac.x * ab.len2()) * (1.0 / d);
            let f = 1.0 / (turn / 2.0).cos();
            for j in [(i + n - 1) % n, i, (i + 1) % n] {
                if push[j].is_none_or(|(_, g)| f > g) {
                    push[j] = Some((centre, f));
                }
            }
        }
        let pts = self.pts.iter().zip(&push).map(|(&p, q)| match q {
            Some((c, f)) => *c + (p - *c) * *f,
            None => p,
        });
        Poly::new(pts.collect())
    }

    /// Stadium (oval) polygon around the open path with the given width (containing it).
    pub fn path_outline(pts: &[V], width: f64) -> Poly {
        let mut all = Vec::new();
        for &p in pts {
            all.extend(Poly::circle(p, width / 2.0, 16).pts);
        }
        convex_hull(&all)
    }

    /// Minkowski-style outward offset of a convex polygon by d, with rounded corners
    /// approximated by `arc_pts` segments per corner whose sides touch the true arc (so the
    /// result contains the exact offset).
    pub fn offset_convex(&self, d: f64, arc_pts: usize) -> Poly {
        if d <= 0.0 {
            return self.clone();
        }
        let n = self.pts.len();
        let mut out = Vec::new();
        for i in 0..n {
            let p = self.pts[i];
            let prev = self.pts[(i + n - 1) % n];
            let next = self.pts[(i + 1) % n];
            let n1 = -(p - prev).norm().perp(); // outward normal of edge prev->p (ccw polygon)
            let n2 = -(next - p).norm().perp();
            let a1 = n1.angle();
            let mut a2 = n2.angle();
            while a2 < a1 {
                a2 += std::f64::consts::TAU;
            }
            let steps = arc_pts.max(1);
            let dd = d / ((a2 - a1) / steps as f64 / 2.0).cos();
            for k in 0..=steps {
                let t = a1 + (a2 - a1) * k as f64 / steps as f64;
                out.push(p + v(dd * t.cos(), dd * t.sin()));
            }
        }
        Poly::new(out)
    }
}

pub fn signed_area(pts: &[V]) -> f64 {
    let n = pts.len();
    if n < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for i in 0..n {
        a += pts[i].cross(pts[(i + 1) % n]);
    }
    a / 2.0
}

pub fn bbox(pts: &[V]) -> (V, V) {
    let mut lo = v(f64::INFINITY, f64::INFINITY);
    let mut hi = v(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in pts {
        lo.x = lo.x.min(p.x);
        lo.y = lo.y.min(p.y);
        hi.x = hi.x.max(p.x);
        hi.y = hi.y.max(p.y);
    }
    (lo, hi)
}

pub fn convex_hull(pts: &[V]) -> Poly {
    let mut p: Vec<V> = pts.to_vec();
    p.sort_by(|a, b| a.x.partial_cmp(&b.x).unwrap().then(a.y.partial_cmp(&b.y).unwrap()));
    p.dedup_by(|a, b| a.dist(*b) < 1e-9);
    if p.len() < 3 {
        return Poly { pts: p };
    }
    let mut lower: Vec<V> = Vec::new();
    for &q in &p {
        while lower.len() >= 2 && orient(lower[lower.len() - 2], lower[lower.len() - 1], q) <= 0.0 {
            lower.pop();
        }
        lower.push(q);
    }
    let mut upper: Vec<V> = Vec::new();
    for &q in p.iter().rev() {
        while upper.len() >= 2 && orient(upper[upper.len() - 2], upper[upper.len() - 1], q) <= 0.0 {
            upper.pop();
        }
        upper.push(q);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    Poly { pts: lower }
}

/// The point with the least sum of distances to the given points (Weiszfeld's iteration).
pub fn fermat(pts: &[V]) -> V {
    let mut x = pts.iter().fold(V::default(), |a, &p| a + p) * (1.0 / pts.len() as f64);
    for _ in 0..100 {
        if let Some(&p) = pts.iter().find(|p| p.dist(x) < 1e-9) {
            return p;
        }
        let (num, den) = pts.iter().fold((V::default(), 0.0), |(n, d), &p| (n + p * (1.0 / p.dist(x)), d + 1.0 / p.dist(x)));
        let next = num * (1.0 / den);
        if next.dist(x) < 1e-7 {
            return next;
        }
        x = next;
    }
    x
}

/// How far an arc of radius r (at most a half circle) bulges beyond its chord of length l.
pub fn sagitta(r: f64, l: f64) -> f64 {
    r - (r * r - (l / 2.0).powi(2)).max(0.0).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hull_and_contains() {
        let p = Poly::new(vec![v(0.0, 0.0), v(2.0, 0.0), v(2.0, 1.0), v(0.0, 1.0)]);
        assert!(p.contains(v(1.0, 0.5)));
        assert!(!p.contains(v(3.0, 0.5)));
        assert!((p.dist(v(3.0, 0.5)) - 1.0).abs() < 1e-9);
        let h = convex_hull(&[v(0.0, 0.0), v(1.0, 0.0), v(0.5, 0.2), v(1.0, 1.0), v(0.0, 1.0)]);
        assert_eq!(h.pts.len(), 4);
        // a quarter circle of radius 1 in four chords is pushed out to contain the arc
        let mut arc: Vec<V> = (0..=4).map(|k| v((k as f64 * std::f64::consts::FRAC_PI_8).cos(), (k as f64 * std::f64::consts::FRAC_PI_8).sin())).collect();
        arc.push(v(0.0, 0.0));
        let c = Poly::new(arc).circumscribe_arcs();
        let mid = v((std::f64::consts::PI / 16.0).cos(), (std::f64::consts::PI / 16.0).sin());
        assert!(c.contains(mid * 0.999_999) && c.edge_dist(mid) < 1e-9);
        let o = p.offset_convex(0.5, 4);
        assert!((o.dist(v(2.4, 0.5))).abs() < 1e-9);
        assert!(o.dist(v(2.6, 0.5)) > 0.05);
    }

    #[test]
    fn seg_dist() {
        assert!((seg_seg_dist(v(0.0, 0.0), v(1.0, 0.0), v(0.0, 1.0), v(1.0, 1.0)) - 1.0).abs() < 1e-9);
        assert_eq!(seg_seg_dist(v(0.0, 0.0), v(1.0, 1.0), v(0.0, 1.0), v(1.0, 0.0)), 0.0);
    }
}
