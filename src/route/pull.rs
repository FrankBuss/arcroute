//! The rubber band of a partial path in the search: the path from where it starts through the
//! portals it has crossed, pulled tight (string pulling), so that the search measures every
//! path by the length its wire will have, not by points fixed on the edges.

use crate::geom::{point_seg_dist, same, turn, V};

const NONE: u32 = u32::MAX;

/// The portals crossed by the bands of one search, each with the one crossed before it (a
/// persistent list: bands that share their beginning share its portals).
#[derive(Default)]
pub(super) struct Portals(Vec<(V, V, u32)>);

/// A partial path pulled tight, as the funnel algorithm keeps it while it goes on portal by
/// portal: its length up to its last bend that later portals cannot move (the apex), and the
/// funnel's left and right tips (each a point with the portal it lies at); `head` is the
/// newest portal; `cost` the price of a millimetre of it. `len` is priced.
#[derive(Clone, Copy)]
pub(super) struct Band {
    len: f64,
    cost: f64,
    apex: V,
    left: (V, u32),
    right: (V, u32),
    head: u32,
}

impl Band {
    /// A band ending at p, `len` long (priced), on a layer where a millimetre costs `cost`.
    pub(super) fn at(p: V, len: f64, cost: f64) -> Band {
        Band { len, cost, apex: p, left: (p, NONE), right: (p, NONE), head: NONE }
    }

    /// The portals of this band after portal `k`, oldest first.
    fn after(&self, all: &Portals, k: u32) -> Vec<(V, V, u32)> {
        let mut out = Vec::new();
        let mut i = self.head;
        while i != k && i != NONE {
            let (l, r, prev) = all.0[i as usize];
            out.push((l, r, i));
            i = prev;
        }
        out.reverse();
        out
    }

    /// The funnel on through the given portals (left and right as seen moving on): a tip the
    /// other side crosses becomes the apex, and the portals after it are taken again.
    fn advance(mut self, all: &Portals, mut queue: Vec<(V, V, u32)>, end: Option<V>) -> Band {
        let mut i = 0;
        while i < queue.len() {
            let (l, r, k) = queue[i];
            let mut bend = None;
            if same(self.apex, self.right.0) || turn(self.apex, self.right.0, r) >= 0.0 {
                if same(self.apex, self.right.0) || turn(self.apex, self.left.0, r) < 0.0 {
                    self.right = (r, k);
                } else {
                    bend = Some(self.left);
                }
            }
            if bend.is_none() && (same(self.apex, self.left.0) || turn(self.apex, self.left.0, l) <= 0.0) {
                if same(self.apex, self.left.0) || turn(self.apex, self.right.0, l) > 0.0 {
                    self.left = (l, k);
                } else {
                    bend = Some(self.right);
                }
            }
            if let Some(tip) = bend {
                self.len += self.cost * self.apex.dist(tip.0);
                (self.apex, self.left, self.right) = (tip.0, tip, tip);
                // (a bend at the end point ends the band)
                queue = if tip.1 == NONE { Vec::new() } else { self.after(all, tip.1) };
                queue.extend(end.filter(|_| tip.1 != NONE).map(|p| (p, p, NONE)));
                i = 0;
                continue;
            }
            i += 1;
        }
        self
    }

    /// The band through one more portal (left and right as seen moving on).
    pub(super) fn through(&self, all: &mut Portals, l: V, r: V) -> Band {
        all.0.push((l, r, self.head));
        let head = (all.0.len() - 1) as u32;
        Band { head, ..*self }.advance(all, vec![(l, r, head)], None)
    }

    /// The least (priced) length the band can have up to its last portal.
    pub(super) fn least(&self, all: &Portals) -> f64 {
        if self.head == NONE {
            return self.len;
        }
        let (l, r, _) = all.0[self.head as usize];
        self.len + self.cost * point_seg_dist(self.apex, l, r)
    }

    /// The (priced) length of the band ended at p.
    pub(super) fn to(&self, all: &Portals, p: V) -> f64 {
        let b = self.advance(all, vec![(p, p, NONE)], Some(p));
        b.len + b.cost * b.apex.dist(p)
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
        let mut b = Band::at(v(0.0, 0.0), 0.0, 1.0);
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
