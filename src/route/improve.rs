//! Improvement passes on a routed board (as Freerouting's optimizer): every via and every
//! connection in turn is ripped and routed again with the others fixed; plane fanouts may end
//! at any via or wire of their net. What gets better (fewer vias, shorter wires) and stays
//! clean is kept, anything else is put back: a pass never makes the board worse.

use super::negotiate::Near;
use super::*;
use std::time::Instant;

/// What a trial rips: every wire at a via site (so the via can go), or one connection's wire.
enum Trial {
    Via(usize),
    Conn(usize),
}

impl Router<'_> {
    /// The board's cost: the length of its wires plus the cost of every via (`via_cost`; a via
    /// several wires use counts once).
    fn quality(&self) -> f64 {
        let vias: HashSet<(usize, usize)> = self.sketch.wires.iter().filter(|w| w.alive).flat_map(|w| w.steps.iter().filter_map(|s| if let Step::Via { site, .. } = *s { Some((site, w.net)) } else { None })).collect();
        self.conns.iter().filter(|c| c.wire.is_some()).map(|c| c.len).sum::<f64>() + vias.iter().map(|&(_, net)| self.via_cost(net)).sum::<f64>()
    }

    /// Passes of trials, those that may save most first (`trial_order`), until a pass improves
    /// nothing or `budget` seconds are over. A trial rips wires (every wire at a via, or one
    /// connection's wire; with the wires that hang on them) and routes the connections that
    /// lost theirs again; it is kept where all of them are routed, no other wire had to go,
    /// the board's cost went down and the board is clean around the new wires
    /// (`clean_around`). After the first pass, only trials of a net or near wires a kept trial
    /// changed are made again. Returns how many trials were kept.
    pub fn improve(&mut self, budget: f64) -> usize {
        let t0 = Instant::now();
        let phase = std::mem::replace(&mut self.phase, Phase::Improve);
        let mut kept = 0;
        // what the last pass changed: None before the first
        let mut changed: Option<(Near, HashSet<usize>)> = None;
        loop {
            let order = self.trial_order();
            let (mut improved, mut tried, total) = (0, 0, order.len());
            let (mut pts, mut nets): (Vec<V>, HashSet<usize>) = Default::default();
            for trial in order {
                if t0.elapsed().as_secs_f64() > budget {
                    break;
                }
                let wires: Vec<usize> = match trial {
                    Trial::Via(site) => self.sketch.site_wires[site].clone(),
                    Trial::Conn(ci) => self.conns[ci].wire.into_iter().collect(),
                };
                let touched = |w: &usize| changed.as_ref().is_none_or(|(near, nets)| nets.contains(&self.sketch.wires[*w].net) || self.run_points(*w).into_iter().any(|p| near.contains(p)));
                if !wires.iter().any(touched) {
                    continue;
                }
                tried += 1;
                let before = self.clone();
                let (cost, open) = (self.quality(), self.open_count());
                self.rip_all(wires, &mut Found::default());
                self.settle(None);
                let todo: Vec<usize> = (0..self.conns.len()).filter(|&c| self.conns[c].wire.is_none() && before.conns[c].wire.is_some()).collect();
                let mut new: HashSet<usize> = HashSet::default();
                let routed = todo.iter().all(|&c| self.route_conn(c).map(|w| new.insert(w)).is_ok());
                if routed && self.open_count() == open && self.quality() < cost - 1e-6 && self.clean_around(&new) {
                    kept += 1;
                    improved += 1;
                    for &c in &todo {
                        let (old, now) = (before.conns[c].wire.expect("routed before"), self.conns[c].wire.expect("routed now"));
                        pts.extend(before.run_points(old).into_iter().chain(self.run_points(now)));
                        nets.insert(self.conns[c].net);
                    }
                } else {
                    *self = before;
                }
            }
            eprintln!("  improve [{:.0}s]: {} kept of {} tried ({} trials)", t0.elapsed().as_secs_f64(), improved, tried, total);
            if improved == 0 || t0.elapsed().as_secs_f64() > budget {
                break;
            }
            changed = Some((Near::new(self.reach(), pts.into_iter()), nets));
        }
        self.phase = phase;
        kept
    }

    /// The trials in the order of what they may likely save: first every via with another via
    /// of its net nearer than the via cost (its wires walking there cost less than the via;
    /// nearest first), then the connections by the detour of their wire (its length over the
    /// straight distance), most first.
    fn trial_order(&self) -> Vec<Trial> {
        let via_sites = |w: usize| self.sketch.wires[w].steps.iter().filter_map(|s| if let Step::Via { site, .. } = *s { Some(site) } else { None });
        let mut net_vias: Vec<HashSet<usize>> = vec![HashSet::default(); self.board.nets.len()];
        for (wi, w) in self.sketch.wires.iter().enumerate().filter(|(_, w)| w.alive) {
            net_vias[w.net].extend(via_sites(wi));
        }
        let mut vias: Vec<(f64, usize)> = Vec::new();
        for (net, sites) in net_vias.iter().enumerate() {
            for &s in sites {
                let nearest = sites.iter().filter(|&&o| o != s).map(|&o| self.sites.pts[s].dist(self.sites.pts[o])).fold(f64::INFINITY, f64::min);
                if nearest < self.via_cost(net) {
                    vias.push((nearest, s));
                }
            }
        }
        vias.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut conns: Vec<(f64, usize)> = self.conns.iter().enumerate().filter(|(_, c)| c.wire.is_some()).map(|(ci, c)| (-(c.len - c.straight), ci)).collect();
        conns.sort_by(|a, b| a.0.total_cmp(&b.0));
        vias.into_iter().map(|(_, s)| Trial::Via(s)).chain(conns.into_iter().map(|(_, ci)| Trial::Conn(ci))).collect()
    }

    /// Whether a trial's new wires leave the board clean around them: every wire near them is
    /// laid and breaks no rule there.
    pub(super) fn clean_around(&self, new: &HashSet<usize>) -> bool {
        self.bad_around(new).is_empty()
    }
}
