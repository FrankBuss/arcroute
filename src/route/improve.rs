//! Improvement passes on a routed board (as Freerouting's optimizer): every connection in turn
//! is ripped and routed again with the others fixed, plane fanouts now free to share a via.
//! What gets better (fewer vias, shorter wires) and stays clean is kept, anything else is put
//! back as it was: a pass never makes the board worse.

use super::*;
use std::time::Instant;

impl Router<'_> {
    /// The board's cost: the length of its wires plus the via cost for every via (a via several
    /// wires use counts once).
    fn quality(&self) -> f64 {
        let vias: HashSet<usize> = self.sketch.wires.iter().filter(|w| w.alive).flat_map(|w| w.steps.iter().filter_map(|s| if let Step::Via { site, .. } = *s { Some(site) } else { None })).collect();
        self.conns.iter().filter(|c| c.wire.is_some()).map(|c| c.len).sum::<f64>() + self.params.via_cost * vias.len() as f64
    }

    /// Passes over the connections, those that may save most first (`trial_order`), until a
    /// pass improves nothing or `budget` seconds are over. A trial rips a connection's wire (with the wires
    /// that hang on it) and routes the connections that lost theirs again; it is kept where
    /// all of them are routed, no other wire had to go, the board's cost went down and the
    /// board is clean around the new wires (`clean_around`). Returns how many trials were kept.
    pub fn improve(&mut self, budget: f64) -> usize {
        let t0 = Instant::now();
        self.share_vias = true;
        let mut kept = 0;
        loop {
            let order = self.trial_order();
            let mut improved = 0;
            for ci in order {
                if t0.elapsed().as_secs_f64() > budget {
                    break;
                }
                let Some(wi) = self.conns[ci].wire else { continue };
                let before = self.clone();
                let (cost, open) = (self.quality(), self.open_count());
                self.rip_up(wi, &mut Found::default());
                self.settle(None);
                let todo: Vec<usize> = (0..self.conns.len()).filter(|&c| self.conns[c].wire.is_none() && before.conns[c].wire.is_some()).collect();
                let mut new: HashSet<usize> = HashSet::default();
                let routed = todo.iter().all(|&c| self.route_conn(c).map(|w| new.insert(w)).is_some());
                if routed && self.open_count() == open && self.quality() < cost - 1e-6 && self.clean_around(&new) {
                    kept += 1;
                    improved += 1;
                } else {
                    *self = before;
                }
            }
            eprintln!("  improve [{:.0}s]: {} kept", t0.elapsed().as_secs_f64(), improved);
            if improved == 0 || t0.elapsed().as_secs_f64() > budget {
                break;
            }
        }
        self.share_vias = false;
        kept
    }

    /// The connections in the order of what a trial may likely save: first those whose via has
    /// another via of the net nearer than the via cost (walking there costs less than the via;
    /// nearest first), then the others by the detour of their wire (its length over the
    /// straight distance), most first.
    fn trial_order(&self) -> Vec<usize> {
        let via_sites = |w: usize| -> Vec<usize> { self.sketch.wires[w].steps.iter().filter_map(|s| if let Step::Via { site, .. } = *s { Some(site) } else { None }).collect() };
        let mut net_vias: Vec<HashSet<usize>> = vec![HashSet::default(); self.board.nets.len()];
        for (wi, w) in self.sketch.wires.iter().enumerate().filter(|(_, w)| w.alive) {
            net_vias[w.net].extend(via_sites(wi));
        }
        // (whether a via may go, how near the other via is, the detour less, the connection)
        let mut order: Vec<(bool, f64, f64, usize)> = Vec::new();
        for (ci, c) in self.conns.iter().enumerate() {
            let Some(w) = c.wire else { continue };
            let nearest = via_sites(w).iter().flat_map(|&s| net_vias[c.net].iter().filter(move |&&o| o != s).map(move |&o| self.sites.pts[s].dist(self.sites.pts[o]))).fold(f64::INFINITY, f64::min);
            let merge = nearest < self.params.via_cost;
            order.push((!merge, if merge { nearest } else { 0.0 }, -(c.len - c.straight), ci));
        }
        order.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.total_cmp(&b.2)));
        order.into_iter().map(|x| x.3).collect()
    }

    /// Whether a trial's new wires leave the board clean around them: laid with every wire
    /// near them (as far as a via or wire change reaches through the triangulation), every one
    /// of those is laid and breaks no rule.
    fn clean_around(&self, new: &HashSet<usize>) -> bool {
        let reach = 2.0 * (self.board.via_radius() + self.board.rules.max_clearance() + 2.0 * self.board.widest_half());
        // where the new wires run: their crossings' edges and their vias and nodes
        let mut pts: Vec<V> = Vec::new();
        for &w in new {
            for st in &self.sketch.wires[w].steps {
                match *st {
                    Step::Cross { layer, edge } => {
                        let e = &self.tris[layer].edges[edge];
                        pts.extend([self.tris[layer].verts[e.a].p, self.tris[layer].verts[e.b].p]);
                    }
                    Step::Via { site, .. } | Step::Node { site, .. } => pts.push(self.sites.pts[site]),
                    _ => {}
                }
            }
        }
        let (lo, hi) = crate::geom::bbox(&pts);
        let near = |p: V| p.x >= lo.x - reach && p.x <= hi.x + reach && p.y >= lo.y - reach && p.y <= hi.y + reach;
        let only: HashSet<usize> = self
            .sketch
            .wires
            .iter()
            .enumerate()
            .filter(|(_, w)| {
                w.alive
                    && w.steps.iter().any(|st| match *st {
                        Step::Cross { layer, edge } => near(self.tris[layer].edge_mid(edge)),
                        Step::Via { site, .. } | Step::Node { site, .. } => near(self.sites.pts[site]),
                        _ => false,
                    })
            })
            .map(|(wi, _)| wi)
            .collect();
        Self::bad_in(self.board, &self.lay_only(&only)).is_empty()
    }
}
