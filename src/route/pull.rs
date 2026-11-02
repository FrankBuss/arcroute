//! The rubber band of a partial path in the search: the path from where it starts through the
//! portals it has crossed, pulled tight (string pulling), so that the search measures every
//! path by the length its wire will have, not by points fixed on the edges.

use crate::geom::{funnel, point_seg_dist, V};

const NONE: u32 = u32::MAX;

/// The portals crossed by the bands of one search, each with the one crossed before it (a
/// persistent list: bands that share their beginning share its portals).
#[derive(Default)]
pub(super) struct Portals(Vec<(V, V, u32)>);

/// A partial path pulled tight: its length up to its last bend that later portals cannot move
/// (the apex), and the portals crossed since (the newest `count` of the list at `head`).
#[derive(Clone, Copy)]
pub(super) struct Band {
    len: f64,
    apex: V,
    head: u32,
    count: u32,
}

impl Band {
    /// A band ending at p, `len` long.
    pub(super) fn at(p: V, len: f64) -> Band {
        Band { len, apex: p, head: NONE, count: 0 }
    }

    /// The portals since the apex, oldest first.
    fn since(&self, all: &Portals) -> Vec<(V, V)> {
        let mut out = Vec::with_capacity(self.count as usize);
        let mut k = self.head;
        for _ in 0..self.count {
            let (l, r, prev) = all.0[k as usize];
            out.push((l, r));
            k = prev;
        }
        out.reverse();
        out
    }

    /// The band from the apex through `portals`, on to `end` if given: its bends before the
    /// end with the portal each lies at, and its length.
    fn pull(&self, portals: &[(V, V)], end: Option<V>) -> (Vec<(V, usize)>, f64) {
        let mut pts = vec![self.apex];
        let mut idx = vec![(0, 0)];
        for &(l, r) in portals.iter().chain(end.map(|e| (e, e)).iter()) {
            pts.extend([l, r]);
            idx.push((pts.len() - 2, pts.len() - 1));
        }
        let path = funnel(&pts, &idx);
        let len = path.windows(2).map(|w| pts[w[0]].dist(pts[w[1]])).sum();
        let bends = if path.len() > 2 { path[1..path.len() - 1].iter().map(|&k| (pts[k], (k - 1) / 2)).collect() } else { Vec::new() };
        (bends, len)
    }

    /// The band through one more portal (left and right as seen moving on): the apex moves on
    /// to its last bend.
    pub(super) fn through(&self, all: &mut Portals, l: V, r: V) -> Band {
        all.0.push((l, r, self.head));
        let next = Band { head: (all.0.len() - 1) as u32, count: self.count + 1, ..*self };
        let portals = next.since(all);
        let (bends, _) = next.pull(&portals, None);
        let Some(&(apex, k)) = bends.last() else { return next };
        let len = self.len + bends.iter().fold((0.0, self.apex), |(s, at), &(p, _)| (s + at.dist(p), p)).0;
        Band { len, apex, count: (portals.len() - 1 - k) as u32, ..next }
    }

    /// The least length the band can have up to its last portal.
    pub(super) fn least(&self, all: &Portals) -> f64 {
        if self.count == 0 {
            return self.len;
        }
        let (l, r, _) = all.0[self.head as usize];
        self.len + point_seg_dist(self.apex, l, r)
    }

    /// The length of the band ended at p.
    pub(super) fn to(&self, all: &Portals, p: V) -> f64 {
        self.len + self.pull(&self.since(all), Some(p)).1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::v;

    /// A band through a gap beside a post and back: as long as the tight path, not as the
    /// path through the middles of the gaps.
    #[test]
    fn pulled_tight() {
        let mut all = Portals::default();
        // portals across a corridor along x, the last one narrowed from below by a post
        let mut b = Band::at(v(0.0, 0.0), 0.0);
        for x in 1..5 {
            let low = if x == 2 { 0.5 } else { -1.0 };
            b = b.through(&mut all, v(x as f64, 1.0), v(x as f64, low));
        }
        let len = b.to(&all, v(5.0, 0.0));
        let tight = v(0.0, 0.0).dist(v(2.0, 0.5)) + v(2.0, 0.5).dist(v(5.0, 0.0));
        assert!((len - tight).abs() < 1e-9, "{} {}", len, tight);
        assert!(b.least(&all) <= len);
    }
}
