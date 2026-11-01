//! Negotiated congestion: routing the connections pass by pass, ripping up and re-routing.

use super::*;

/// Last-mile rip-up (as in Freerouting): when at most this many connections stay open ...
const LAST_MILE_OPEN: usize = 8;
/// ... for this many passes without the open count improving ...
const LAST_MILE_STALL: usize = 3;
/// ... the wires of other nets nearest to their airlines go, at most this many in all ...
const LAST_MILE_WIRES: usize = 24;
/// ... at most this many times per negotiation.
const LAST_MILE_TRIES: usize = 2;
/// How often a connection is searched, placing the new vias and branch nodes its path asks
/// for in between (all but the last search may ask for them).
const VIA_ROUNDS: usize = 2;

impl Router<'_> {
    /// Price of ripping up wire `wi` (Freerouting's checkRipup): the pass-scaled base cost
    /// times the width factor, divided by the detour of its connection, times a protection
    /// factor for plane fanouts, times the pass random factor.
    pub(super) fn rip_price(&self, wi: usize) -> f64 {
        let base = self.params.ripup_cost * self.pass as f64;
        let w = &self.sketch.wires[wi];
        let c = &self.conns[self.wire_conn[&wi]];
        let width_factor = (w.width / 0.2).max(0.5);
        let detour = if c.straight > 0.05 { (c.len / c.straight).max(1.0) } else { 1.0 };
        let fanout = if matches!(c.target, Target::Plane) { if self.pass <= 2 { 6.0 } else { 2.0 } } else { 1.0 };
        base * width_factor * fanout / detour * c.rand
    }

    /// Cheapest set of wires crossing an edge (of other nets than the insertion's; without an
    /// insertion any but `protect`) and of other nets' vias at its ends whose removal makes
    /// room for the insertion, with its total price. None if even all of them would not.
    pub(super) fn edge_victims(&self, tl: usize, edge: usize, ins: Option<&Insert>, protect: Option<usize>) -> Option<(Vec<usize>, f64)> {
        let t = &self.tris[tl];
        let net = ins.map(|i| i.net);
        // candidates: (price, wires, via site freed)
        let mut cands: Vec<(f64, Vec<usize>, Option<usize>)> = Vec::new();
        for c in &self.sketch.edges[tl][edge].crossings {
            if Some(self.sketch.wires[c.wire].net) != net && Some(c.wire) != protect && !cands.iter().any(|x| x.1.contains(&c.wire)) {
                cands.push((self.rip_price(c.wire), vec![c.wire], None));
            }
        }
        let e = &t.edges[edge];
        for vi in [e.a, e.b] {
            let Some(site) = t.verts[vi].site else { continue };
            let owners = &self.sketch.site_wires[site];
            if self.sketch.site_net[site].is_some_and(|n| Some(n) != net) && !owners.is_empty() && !owners.iter().any(|&w| Some(w) == protect) {
                let price = owners.iter().map(|&w| self.rip_price(w)).sum();
                cands.push((price, owners.clone(), Some(site)));
            }
        }
        cands.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        let fits = |gone: &[usize], freed: &[usize]| self.sketch.room(self.board, t, tl, edge, ins, &Assume { gone, freed, no_vias: false }) >= 0.0;
        let mut gone: Vec<usize> = Vec::new();
        let mut freed: Vec<usize> = Vec::new();
        let mut price = 0.0;
        for (p, wires, site) in cands {
            if fits(&gone, &freed) {
                break;
            }
            price += p;
            gone.extend(wires);
            freed.extend(site);
        }
        fits(&gone, &freed).then_some((gone, price))
    }

    /// Wires whose vias conflict with a via of `net` at `site`: another net's via there or at
    /// a site too close for vias of different nets (or for any two vias). None when such a
    /// via has no wire to rip (it is reserved for a connection being routed).
    pub(super) fn site_victims(&self, site: usize, net: usize) -> Option<Vec<usize>> {
        let mut out: Vec<usize> = Vec::new();
        let mut take = |s: usize| -> Option<()> {
            let owners = &self.sketch.site_wires[s];
            if owners.is_empty() {
                return None;
            }
            out.extend(owners.iter().copied());
            Some(())
        };
        if self.sketch.site_net[site].is_some_and(|n| n != net) {
            take(site)?;
        }
        for &nb in &self.sites.neighbors[site] {
            if let Some(n) = self.sketch.site_net[nb] {
                if n != net || self.sites.close[site].contains(&nb) {
                    take(nb)?;
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        Some(out)
    }

    /// Give up the given wires: rip them, and their connections stay open (the negotiation
    /// does not route them again).
    pub fn give_up(&mut self, wires: &[usize]) {
        for &wi in wires {
            if let Some(&ci) = self.wire_conn.get(&wi) {
                self.conns[ci].given_up = true;
            }
        }
        self.rip_all(wires.to_vec(), &mut Found::default());
        self.settle(None);
    }

    /// Wires of other nets that conflict with the found path: on its edges and at its vias.
    /// Adds history to the contested edges and sites. (The wires a new via leaves without
    /// room go when it is placed.)
    fn conflicts(&mut self, net: usize, f: &Found) -> Vec<usize> {
        let h = self.params.history_cost;
        let mut out: Vec<usize> = Vec::new();
        let mut gaps = f.gaps.iter();
        for st in &f.steps {
            match *st {
                Step::Cross { layer, edge } => {
                    let Some(&(_, _, gap, wd)) = gaps.next() else { continue };
                    let ins = Insert { gap, net, half: wd / 2.0 };
                    if self.sketch.room(self.board, &self.tris[layer], layer, edge, Some(&ins), &Assume::default()) < 0.0 {
                        // the search took the edge only where its victims make room
                        let (v, _) = self.edge_victims(layer, edge, Some(&ins), None).expect("the search priced the edge");
                        out.extend(v);
                        self.sketch.edges[layer][edge].history += h;
                    }
                }
                Step::Via { site, .. } if self.sketch.site_net[site] != Some(net) => {
                    let v = self.site_victims(site, net).unwrap_or_default();
                    if !v.is_empty() {
                        self.site_hist[site] += h;
                    }
                    out.extend(v);
                }
                _ => {}
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Remove a wire and put its connection back into the queue; adjusts the gap indices of
    /// a pending path. Its vias stay vertices until `settle`.
    fn rip_up(&mut self, wi: usize, pending: &mut Found) {
        // the wires attached to it dangle without it: at a branch node all its wires, at a via
        // of it the wires that end there
        let mut attached: Vec<usize> = Vec::new();
        for st in &self.sketch.wires[wi].steps {
            let site = match *st {
                Step::Node { site, .. } if self.sketch.site_node[site].is_some() => site,
                Step::Via { site, .. } => site,
                _ => continue,
            };
            let ends_here = |w: usize| self.sketch.wires[w].steps.iter().any(|x| matches!(*x, Step::Node { site: s, .. } if s == site));
            attached.extend(self.sketch.site_wires[site].iter().copied().filter(|&w| w != wi && (self.sketch.site_node[site].is_some() || ends_here(w))));
        }
        let steps = self.sketch.wires[wi].steps.clone();
        for (si, st) in steps.iter().enumerate() {
            if let Step::Cross { layer, edge } = *st {
                if let Some(idx) = self.sketch.edges[layer][edge].crossings.iter().position(|c| c.wire == wi && c.step == si) {
                    for g in pending.gaps.iter_mut() {
                        if g.0 == layer && g.1 == edge && g.2 > idx {
                            g.2 -= 1;
                        }
                    }
                }
                self.sketch.edges[layer][edge].history += self.params.history_cost;
            } else if let Step::Via { site, .. } = *st {
                self.site_hist[site] += self.params.history_cost;
            }
        }
        let orphans = self.sketch.remove_wire(wi);
        self.orphans.extend(orphans);
        if let Some(ci) = self.wire_conn.remove(&wi) {
            self.conns[ci].wire = None;
            self.conns[ci].rips += 1;
        }
        self.rip_count += 1;
        for w in attached {
            if self.sketch.wires[w].alive {
                self.rip_up(w, pending);
            }
        }
    }

    pub(super) fn rip_all(&mut self, wires: Vec<usize>, pending: &mut Found) {
        for wi in wires {
            if self.sketch.wires[wi].alive {
                self.rip_up(wi, pending);
            }
        }
    }

    /// Route one connection, placing the new vias its path needs. Returns its wire.
    fn route_conn(&mut self, ci: usize, with_conflicts: &mut Vec<String>) -> Option<usize> {
        let (net, src, target) = (self.conns[ci].net, self.conns[ci].src, self.conns[ci].target);
        let mut reserved: Vec<usize> = Vec::new();
        let mut branched: Vec<(usize, usize)> = Vec::new();
        let mut wire = None;
        for round in 0..VIA_ROUNDS {
            // the vias and branch nodes a round places are what the next one takes
            let Some(mut f) = self.search(net, src, target, round + 1 < VIA_ROUNDS) else { break };
            let victims = self.conflicts(net, &f);
            if !victims.is_empty() {
                with_conflicts.push(format!("{} ({} victims)", self.conn_name(ci), victims.len()));
            }
            self.rip_all(victims, &mut f);
            let sites: Vec<usize> = f.steps.iter().filter_map(|s| if let Step::Via { site, .. } = *s { Some(site) } else { None }).collect();
            let new: Vec<usize> = sites.into_iter().filter(|&s| self.sketch.site_vertex[s].contains(&usize::MAX)).collect();
            if new.is_empty() && f.nodes.is_empty() {
                // the band decides what fits: a wire it cannot lay goes (with history there),
                // the wires beside it it pushes out are ripped like conflicts
                let wi = self.commit(ci, &f);
                let bad = self.unlaid(wi);
                if let Some(&(_, p)) = bad.iter().find(|x| x.0 == wi) {
                    self.blame(wi, p);
                    self.rip_up(wi, &mut Found::default());
                    with_conflicts.push(format!("{}: not laid", self.conn_name(ci)));
                } else {
                    let others: Vec<usize> = bad.iter().map(|x| x.0).collect();
                    self.rip_all(others, &mut Found::default());
                    wire = Some(wi);
                }
                break;
            }
            if round + 1 == VIA_ROUNDS {
                self.log.push(format!("pass {}: {}: new vias or branch nodes still wanted after {} rounds", self.pass, self.board.nets[net].name, VIA_ROUNDS));
                break;
            }
            // the branch nodes first: they refer to the wires' steps as the search saw them
            for &(layer, w, i) in &f.nodes {
                if let Some(site) = self.place_node(layer, w, i) {
                    branched.push((site, w));
                }
            }
            for s in new {
                if self.place_via(s, net) {
                    reserved.push(s);
                } else {
                    self.site_hist[s] += self.params.history_cost;
                }
            }
            self.settle(None);
        }
        // branch nodes placed for this connection that it did not take: the wire split there
        // passes a vertex for nothing, it is routed again
        for (site, w) in branched {
            if self.sketch.site_wires[site].len() < 2 && self.sketch.wires[w].alive {
                self.rip_up(w, &mut Found::default());
            }
        }
        // vias placed for this connection that its wire did not take
        for s in reserved {
            if self.sketch.site_wires[s].is_empty() && self.sketch.site_net[s] == Some(net) {
                self.sketch.set_site_net(s, None);
                self.orphans.push(s);
            }
        }
        self.settle(wire);
        wire
    }

    /// Route the wires the embedding found in violation again: the given (wire, place) pairs
    /// rip their wire and add history to the edges it crosses near the place, then the
    /// negotiation runs `passes` passes at most. Returns the number of failed connections.
    pub fn reroute(&mut self, at: &[(usize, V)], passes: usize) -> usize {
        for &(wi, p) in at {
            if self.sketch.wires[wi].alive {
                self.blame(wi, p);
                self.rip_up(wi, &mut Found::default());
            }
        }
        self.settle(None);
        self.negotiate(passes)
    }

    /// History on the edges a wire crosses near a place it failed at.
    fn blame(&mut self, wi: usize, p: V) {
        for st in self.sketch.wires[wi].steps.clone() {
            if let Step::Cross { layer, edge } = st {
                let t = &self.tris[layer];
                if point_seg_dist(p, t.verts[t.edges[edge].a].p, t.verts[t.edges[edge].b].p) < 0.5 {
                    self.sketch.edges[layer][edge].history += self.params.history_cost;
                }
            }
        }
    }

    /// Lay a new wire and the wires beside it (on the edges it crosses) with the band: the
    /// wires it cannot lay (their corridors too narrow), with where. (How far the laid wires
    /// keep from one another is the embedding's to settle, see `lay` in main.)
    fn unlaid(&self, wi: usize) -> Vec<(usize, V)> {
        let mut only: HashSet<usize> = HashSet::default();
        only.insert(wi);
        for st in &self.sketch.wires[wi].steps {
            if let Step::Cross { layer, edge } = *st {
                only.extend(self.sketch.edges[layer][edge].crossings.iter().map(|c| c.wire));
            }
        }
        crate::band::embed(self.board, &self.tris, &self.sketch, &self.sites.pts, &Default::default(), Some(&only)).failed
    }

    /// Route all unrouted connections in passes (Freerouting style): every pass tries each
    /// unrouted connection once; wires ripped up during a pass are routed in the next pass; the
    /// rip-up price grows with the pass number; at most `passes` passes. Returns the number of
    /// failed connections.
    pub fn negotiate(&mut self, passes: usize) -> usize {
        let t0 = std::time::Instant::now();
        let mut prev_incomplete = usize::MAX;
        let mut stagnation = 0usize;
        let mut best_open = usize::MAX;
        let mut no_improve = 0usize;
        let mut last_mile = 0usize;
        let mut order: Vec<usize> = (0..self.conns.len()).collect();
        // every call gets its own pass budget; the rip-up price keeps growing across calls
        let pass_limit = self.pass + passes;
        loop {
            let pass = self.pass;
            // random factors of this pass
            let randomize = pass >= 4 && !pass.is_multiple_of(3);
            for i in 0..self.conns.len() {
                let r = if randomize { let x = self.next_rand(); 0.5 + x * x } else { 1.0 };
                self.conns[i].rand = r;
            }
            let todo: Vec<usize> = order.iter().copied().filter(|&ci| self.conns[ci].wire.is_none() && !self.conns[ci].given_up).collect();
            if todo.is_empty() {
                break;
            }
            let rips_before = self.rip_count;
            let mut routed = 0usize;
            let mut failed = 0usize;
            let mut with_conflicts: Vec<String> = Vec::new();
            for &ci in &todo {
                if t0.elapsed().as_secs_f64() > self.params.time_budget {
                    break;
                }
                if self.route_conn(ci, &mut with_conflicts).is_some() {
                    routed += 1;
                    continue;
                }
                self.conns[ci].fails += 1;
                failed += 1;
                if self.params.verbose || self.conns[ci].fails >= 3 {
                    self.log.push(format!("pass {}: no path for {}", pass, self.conn_name(ci)));
                }
            }
            let incomplete = self.open_count();
            eprintln!("  pass {} [{:.0}s]: {} tried, {} routed, {} failed, {} ripped, {} still open", pass, t0.elapsed().as_secs_f64(), todo.len(), routed, failed, self.rip_count - rips_before, incomplete);
            if self.params.verbose || pass.is_multiple_of(10) {
                for s in with_conflicts.iter().take(40) {
                    eprintln!("      conflict: {}", s);
                }
            }
            if incomplete == 0 {
                break;
            }
            if incomplete >= prev_incomplete {
                stagnation += 1;
            } else {
                stagnation = 0;
            }
            prev_incomplete = incomplete;
            if incomplete < best_open {
                best_open = incomplete;
                no_improve = 0;
            } else {
                no_improve += 1;
            }
            if incomplete <= LAST_MILE_OPEN && no_improve >= LAST_MILE_STALL && last_mile < LAST_MILE_TRIES {
                let removed = self.last_mile_ripup(&mut order);
                eprintln!("  last-mile rip-up: {} wires near the airlines of {} open connections", removed, incomplete);
                last_mile += 1;
                no_improve = 0;
                stagnation = 0;
            }
            if stagnation >= 2 {
                // shuffle the order (Fisher-Yates)
                for i in (1..order.len()).rev() {
                    let j = (self.next_rand() * (i + 1) as f64) as usize;
                    order.swap(i, j.min(i));
                }
            }
            self.pass += 1;
            if self.pass > pass_limit || t0.elapsed().as_secs_f64() > self.params.time_budget {
                self.log.push(format!("stopped after pass {} with {} open connections ({} rip-ups, {:.0}s)", pass, incomplete, self.rip_count, t0.elapsed().as_secs_f64()));
                let open: Vec<String> = (0..self.conns.len()).filter(|&ci| self.conns[ci].wire.is_none()).map(|ci| self.conn_name(ci)).collect();
                self.log.push(format!("open: {}", open.join(", ")));
                break;
            }
        }
        self.open_count()
    }

    /// A connection by its net and pads, for the log.
    fn conn_name(&self, ci: usize) -> String {
        let c = &self.conns[ci];
        let target = match c.target {
            Target::Plane => "plane".to_string(),
            Target::Pad(p) => self.board.pads[p].name(),
        };
        format!("{} {}->{}", self.board.nets[c.net].name, self.board.pads[c.src].name(), target)
    }

    /// Rip up the wires of other nets nearest to the airlines of the open connections and move
    /// those connections to the front of the order, so that they take their room first.
    fn last_mile_ripup(&mut self, order: &mut Vec<usize>) -> usize {
        let open: Vec<usize> = order.iter().copied().filter(|&ci| self.conns[ci].wire.is_none()).collect();
        if open.is_empty() {
            return 0;
        }
        let per_conn = LAST_MILE_WIRES.div_ceil(open.len());
        let mut victims: Vec<usize> = Vec::new();
        for &ci in &open {
            let c = &self.conns[ci];
            let a = self.board.pads[c.src].center;
            let b = match c.target {
                Target::Pad(p) => self.board.pads[p].center,
                Target::Plane => a,
            };
            // the airline's box, grown by a quarter of its span (at least 0.5 mm)
            let grow = ((a.x - b.x).abs().max((a.y - b.y).abs()) / 4.0).max(0.5);
            let (lo, hi) = crate::geom::bbox(&[a, b]);
            let inside = |p: V| p.x >= lo.x - grow && p.x <= hi.x + grow && p.y >= lo.y - grow && p.y <= hi.y + grow;
            let mut near: Vec<(f64, usize)> = Vec::new();
            for (wi, w) in self.sketch.wires.iter().enumerate() {
                if !w.alive || w.net == c.net || victims.contains(&wi) {
                    continue;
                }
                let d = w
                    .steps
                    .iter()
                    .filter_map(|st| match *st {
                        Step::Cross { layer, edge } => Some(self.tris[layer].edge_mid(edge)),
                        Step::Via { site, .. } => Some(self.sites.pts[site]),
                        _ => None,
                    })
                    .filter(|&p| inside(p))
                    .map(|p| point_seg_dist(p, a, b))
                    .fold(f64::INFINITY, f64::min);
                if d.is_finite() {
                    near.push((d, wi));
                }
            }
            near.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            victims.extend(near.into_iter().take(per_conn).map(|(_, wi)| wi));
        }
        victims.truncate(LAST_MILE_WIRES);
        let removed = victims.iter().filter(|&&wi| self.sketch.wires[wi].alive).count();
        self.rip_all(victims, &mut Found::default());
        self.settle(None);
        order.retain(|ci| !open.contains(ci));
        order.splice(0..0, open);
        removed
    }

    fn next_rand(&mut self) -> f64 {
        // xorshift64*
        self.rng ^= self.rng >> 12;
        self.rng ^= self.rng << 25;
        self.rng ^= self.rng >> 27;
        (self.rng.wrapping_mul(0x2545F4914F6CDD1D) >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Add the found path as the wire of connection `ci`.
    fn commit(&mut self, ci: usize, f: &Found) -> usize {
        let net = self.conns[ci].net;
        self.conns[ci].len = f.geo_len;
        let w = Wire { net, width: self.board.width_of(net), steps: f.steps.clone(), alive: true };
        let wi = self.sketch.add_wire(w, &f.gaps);
        self.check(&format!("adding wire {}", wi), Some(wi));
        self.conns[ci].wire = Some(wi);
        self.wire_conn.insert(wi, ci);
        wi
    }
}
