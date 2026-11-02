//! Negotiated congestion: routing the connections pass by pass, ripping up and re-routing.

use super::*;

/// Passes without fewer open connections than the best state so far that end a negotiation
/// (it goes back to that state).
const NEGOTIATE_STALL: usize = 8;
/// How often a connection is searched, placing the new vias and branch nodes its path asks
/// for in between (all but the last search may ask for them).
const VIA_ROUNDS: usize = 2;
/// How far from where a wire failed the edges it crosses and the vias it uses take the blame
/// (mm).
const BLAME_REACH: f64 = 0.5;

impl Router<'_> {
    /// The wires that go when wire `wi` is ripped: it, the wires attached to it, and theirs
    /// (`rip_up`).
    fn rip_set(&self, wi: usize) -> Vec<usize> {
        let mut set = vec![wi];
        let mut i = 0;
        while i < set.len() {
            for w in self.attached(set[i]) {
                if !set.contains(&w) {
                    set.push(w);
                }
            }
            i += 1;
        }
        set
    }

    /// Price of ripping up wire `wi`: the price of every wire that goes with it; None when one
    /// of them is locked.
    pub(super) fn rip_price(&self, wi: usize) -> Option<f64> {
        let set = self.rip_set(wi);
        let locked = |w: &usize| self.locks.all || self.wire_conn.get(w).is_some_and(|c| self.locks.conns.contains(c));
        (!set.iter().any(locked)).then(|| set.iter().map(|&w| self.wire_price(w)).sum())
    }

    /// Price of ripping up all the given wires; None when one of them may not go.
    pub(super) fn rip_prices(&self, wires: &[usize]) -> Option<f64> {
        wires.iter().map(|&w| self.rip_price(w)).sum()
    }

    /// Price of ripping up wire `wi` alone (Freerouting's checkRipup): the pass-scaled base
    /// cost times the width factor, divided by the detour of its connection, times a
    /// protection factor for plane fanouts, times the pass random factor.
    fn wire_price(&self, wi: usize) -> f64 {
        let base = self.params.ripup_cost * self.pass as f64;
        let w = &self.sketch.wires[wi];
        let c = &self.conns[self.wire_conn[&wi]];
        let width_factor = (w.width / 0.2).max(0.5);
        let detour = if c.straight > 0.05 { (c.len / c.straight).max(1.0) } else { 1.0 };
        let fanout = if matches!(c.target, Target::Plane) { if self.pass <= 2 { 6.0 } else { 2.0 } } else { 1.0 };
        base * width_factor * fanout / detour * c.rand
    }

    /// Cheapest set of wires crossing an edge (of other nets than the insertion's; without an
    /// insertion any but `protect`) and of other nets' vias whose copper the edge's room counts
    /// (at its ends or near it, `Sketch::vias_near`), whose removal makes room for the
    /// insertion, with its total price: the cheapest first until it fits, then those it fits
    /// without dropped again. None if even all of them would not.
    pub(super) fn edge_victims(&self, tl: usize, edge: usize, ins: Option<&Insert>, protect: Option<usize>) -> Option<(Vec<usize>, f64)> {
        let t = &self.tris[tl];
        let net = ins.map(|i| i.who.net);
        // candidates: (price, wires, via site freed)
        let mut cands: Vec<(f64, Vec<usize>, Option<usize>)> = Vec::new();
        let crossings = &self.sketch.edges[tl][edge].crossings;
        for c in crossings {
            if Some(self.sketch.wires[c.wire].net) != net && Some(c.wire) != protect && !cands.iter().any(|x| x.1.contains(&c.wire)) {
                if let Some(price) = self.rip_price(c.wire) {
                    cands.push((price, vec![c.wire], None));
                }
            }
        }
        for site in self.sketch.vias_near(t, tl, edge, crossings.len()) {
            let owners = &self.sketch.site_wires[site];
            if self.sketch.site_net[site].is_some_and(|n| Some(n) != net) && !owners.is_empty() && !owners.iter().any(|&w| Some(w) == protect) {
                if let Some(price) = self.rip_prices(owners) {
                    cands.push((price, owners.clone(), Some(site)));
                }
            }
        }
        cands.sort_by(|a, b| a.0.total_cmp(&b.0));
        let fits = |taken: &[bool]| {
            let chosen = || cands.iter().zip(taken).filter(|x| *x.1).map(|x| x.0);
            let gone: Vec<usize> = chosen().flat_map(|c| c.1.iter().copied()).collect();
            let freed: Vec<usize> = chosen().filter_map(|c| c.2).collect();
            self.sketch.room(self.board, t, tl, edge, ins, &Assume { gone: &gone, freed: &freed, no_vias: false }) >= 0.0
        };
        let mut taken = vec![false; cands.len()];
        for i in 0..cands.len() {
            if fits(&taken) {
                break;
            }
            taken[i] = true;
        }
        if !fits(&taken) {
            return None;
        }
        for i in (0..cands.len()).rev() {
            if taken[i] {
                taken[i] = false;
                if !fits(&taken) {
                    taken[i] = true;
                }
            }
        }
        let chosen = cands.iter().zip(&taken).filter(|x| *x.1).map(|x| x.0);
        let price = chosen.clone().map(|c| c.0).sum();
        let mut gone: Vec<usize> = chosen.flat_map(|c| c.1.iter().copied()).collect();
        gone.sort_unstable();
        gone.dedup();
        Some((gone, price))
    }

    /// Wires whose vias conflict with a via of `net` at `site`: another net's via there or at
    /// a site too close for vias of different nets (or for any two vias). None when such a
    /// via has no wire to rip (it is reserved for a connection being routed) or a locked one.
    pub(super) fn site_victims(&self, site: usize, net: usize) -> Option<Vec<usize>> {
        let mut out: Vec<usize> = Vec::new();
        let mut take = |s: usize| -> Option<()> {
            let owners = &self.sketch.site_wires[s];
            if owners.is_empty() {
                return None;
            }
            self.rip_prices(owners)?;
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
        let who = f.who;
        let mut out: Vec<usize> = Vec::new();
        let mut gaps = f.gaps.iter();
        for st in &f.steps {
            match *st {
                Step::Cross { layer, edge } => {
                    let Some(&(_, _, gap, wd)) = gaps.next() else { continue };
                    let ins = Insert { gap, who, half: wd / 2.0 };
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

    /// The wires that dangle without wire `wi`: at a branch node of it all its wires, at a via
    /// of it the wires that end there.
    fn attached(&self, wi: usize) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        for st in &self.sketch.wires[wi].steps {
            let site = match *st {
                Step::Node { site, .. } if self.sketch.site_node[site].is_some() => site,
                Step::Via { site, .. } => site,
                _ => continue,
            };
            let ends_here = |w: usize| self.sketch.wires[w].steps.iter().any(|x| matches!(*x, Step::Node { site: s, .. } if s == site));
            out.extend(self.sketch.site_wires[site].iter().copied().filter(|&w| w != wi && (self.sketch.site_node[site].is_some() || ends_here(w))));
        }
        out
    }

    /// Remove a wire and put its connection back into the queue; adjusts the gap indices of
    /// a pending path. Its vias stay vertices until `settle`.
    pub(super) fn rip_up(&mut self, wi: usize, pending: &mut Found) {
        let attached = self.attached(wi);
        for g in pending.gaps.iter_mut() {
            g.2 = gap_without(&self.sketch.edges[g.0][g.1].crossings, wi, g.2);
        }
        let orphans = self.sketch.remove_wire(wi);
        self.orphans.extend(orphans);
        if let Some(ci) = self.wire_conn.remove(&wi) {
            self.conns[ci].wire = None;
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

    /// Route one connection, placing the new vias its path needs. Returns its wire, or where
    /// it failed.
    pub(super) fn route_conn(&mut self, ci: usize) -> Result<usize, Spots> {
        let (net, src, target) = (self.conns[ci].net, self.conns[ci].src, self.conns[ci].target);
        let mut reserved: Vec<usize> = Vec::new();
        let mut unplaced = Spots::default();
        let mut branched: Vec<(usize, usize)> = Vec::new();
        let mut wire = None;
        for round in 0..VIA_ROUNDS {
            // the vias and branch nodes a round places are what the next one takes
            let Some(mut f) = self.search(net, src, target, round + 1 < VIA_ROUNDS) else { break };
            let victims = self.conflicts(net, &f);
            self.rip_all(victims, &mut f);
            let sites: Vec<usize> = f.steps.iter().filter_map(|s| if let Step::Via { site, .. } = *s { Some(site) } else { None }).collect();
            let new: Vec<usize> = sites.into_iter().filter(|&s| self.sketch.site_vertex[s].contains(&usize::MAX)).collect();
            if new.is_empty() && f.nodes.is_empty() {
                wire = Some(self.commit(ci, &f));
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
                    unplaced.sites.insert(s);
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
        let Some(wi) = wire.filter(|&w| self.sketch.wires[w].alive) else {
            return Err(unplaced);
        };
        self.check_new(ci, wi).map_err(|mut at| {
            at.extend(unplaced);
            at
        })
    }

    /// Check the new wire `wi` of connection `ci` with the band (`bad`; an improvement trial
    /// is checked as a whole once its cost is known, `improve`) on the board as it stays (the
    /// vias and branch nodes it did not take gone): the band decides what fits. The wires bad
    /// beside it go (where they may, and not with it) and it is checked again: in backtracking
    /// all of them (`Phase::rips_beside`), else those bad without it too (broken already). A
    /// wire that stays bad itself or leaves a wire beside it no room (a rip-up the search did
    /// not price) is taken back; it failed at the edges and vias near where it is bad.
    fn check_new(&mut self, ci: usize, wi: usize) -> Result<usize, Spots> {
        if self.phase == Phase::Improve {
            return Ok(wi);
        }
        loop {
            let bad = self.bad(wi);
            if bad.is_empty() {
                return Ok(wi);
            }
            let mut at = Spots::default();
            for &(_, p) in &bad {
                self.blamed(&self.sketch.wires[wi].steps, p, &mut at);
            }
            let mut beside: Vec<usize> = bad.iter().map(|x| x.0).filter(|&w| w != wi).collect();
            beside.sort_unstable();
            beside.dedup();
            if !self.phase.rips_beside() {
                if bad.iter().any(|x| x.0 == wi) {
                    beside.clear();
                } else {
                    let mut without = self.clone();
                    without.uncommit(ci, wi);
                    let still: HashSet<usize> = without.bad_near(&self.run_points(wi), &HashSet::default()).into_iter().map(|x| x.0).collect();
                    beside.retain(|w| still.contains(w));
                }
            }
            if beside.is_empty() || self.rip_prices(&beside).is_none() || beside.iter().any(|&b| self.rip_set(b).contains(&wi)) {
                self.uncommit(ci, wi);
                self.settle(None);
                return Err(at);
            }
            self.rip_all(beside, &mut Found::default());
            self.settle(Some(wi));
        }
    }

    /// Route the wires the embedding found in violation again: the given (wire, place) pairs
    /// rip their wire and add history to the edges it crosses near the place, then the
    /// negotiation runs `passes` passes at most. Returns the number of failed connections.
    pub fn reroute(&mut self, at: &[(usize, V)], passes: usize) -> usize {
        for &(wi, p) in at {
            if self.sketch.wires[wi].alive {
                let mut spots = Spots::default();
                self.blamed(&self.sketch.wires[wi].steps, p, &mut spots);
                self.add_history(&spots);
                self.rip_up(wi, &mut Found::default());
            }
        }
        self.settle(None);
        self.negotiate(passes)
    }

    /// The edges a wire crosses and the via sites it uses near a place it failed at, added to
    /// `at`.
    fn blamed(&self, steps: &[Step], p: V, at: &mut Spots) {
        for &st in steps {
            match st {
                Step::Cross { layer, edge } => {
                    let t = &self.tris[layer];
                    if point_seg_dist(p, t.verts[t.edges[edge].a].p, t.verts[t.edges[edge].b].p) < BLAME_REACH {
                        at.edges.insert((layer, edge));
                    }
                }
                Step::Via { site, .. } if self.sites.pts[site].dist(p) < BLAME_REACH => {
                    at.sites.insert(site);
                }
                _ => {}
            }
        }
    }

    /// History on the edges and via sites where a route failed (the negotiation's means of
    /// sending the next search elsewhere).
    fn add_history(&mut self, at: &Spots) {
        for &(layer, edge) in &at.edges {
            self.sketch.edges[layer][edge].history += self.params.history_cost;
        }
        for &site in &at.sites {
            self.site_hist[site] += self.params.history_cost;
        }
    }

    /// Lay a new wire and the wires near it with the band and verify them: the wires it cannot
    /// lay (their corridors too narrow) or that break a rule near it, with where (the test
    /// `lay` in main makes on the whole board, so a wire accepted here is not rejected there).
    /// What is bad further away is not its doing (the wires there are laid without some of
    /// their neighbours).
    fn bad(&self, wi: usize) -> Vec<(usize, V)> {
        self.bad_around(&std::iter::once(wi).collect())
    }

    /// The wires bad near the given ones, laid with every wire near them (see `bad`).
    pub(super) fn bad_around(&self, new: &HashSet<usize>) -> Vec<(usize, V)> {
        let pts: Vec<V> = new.iter().flat_map(|&w| self.run_points(w)).collect();
        self.bad_near(&pts, new)
    }

    /// The wires bad near the given points, laid with the given wires, the wires on the edges
    /// they cross and every wire near the points.
    fn bad_near(&self, pts: &[V], new: &HashSet<usize>) -> Vec<(usize, V)> {
        let near = Near::new(self.reach(), pts.iter().copied());
        let mut only: HashSet<usize> = new.clone();
        for &w in new {
            for st in &self.sketch.wires[w].steps {
                if let Step::Cross { layer, edge } = *st {
                    only.extend(self.sketch.edges[layer][edge].crossings.iter().map(|c| c.wire));
                }
            }
        }
        only.extend((0..self.sketch.wires.len()).filter(|&w| self.sketch.wires[w].alive && self.run_points(w).into_iter().any(|p| near.contains(p))));
        Self::bad_in(self.board, &self.lay_only(&only)).into_iter().filter(|x| near.contains(x.1)).collect()
    }

    /// How far a via or a wire change reaches through the triangulation.
    pub(super) fn reach(&self) -> f64 {
        2.0 * (self.board.via_radius() + self.board.rules.max_clearance() + 2.0 * self.board.widest_half())
    }

    /// The points a wire runs by: its crossings' edge ends and midpoints, its vias and nodes.
    pub(super) fn run_points(&self, w: usize) -> Vec<V> {
        let mut out = Vec::new();
        for st in &self.sketch.wires[w].steps {
            match *st {
                Step::Cross { layer, edge } => {
                    let t = &self.tris[layer];
                    let e = &t.edges[edge];
                    out.extend([t.verts[e.a].p, t.verts[e.b].p, t.edge_mid(edge)]);
                }
                Step::Via { site, .. } | Step::Node { site, .. } => out.push(self.sites.pts[site]),
                _ => {}
            }
        }
        out
    }

    /// The given wires laid by the band (with the wires they nest with).
    fn lay_only(&self, only: &HashSet<usize>) -> crate::embed::Embedding {
        crate::band::embed(self.board, &self.tris, &self.sketch, &self.sites.pts, &Default::default(), Some(only))
    }

    /// The wires of an embedding the band could not lay or that break a rule, with where.
    fn bad_in(b: &Board, emb: &crate::embed::Embedding) -> Vec<(usize, V)> {
        let mut bad = emb.failed.clone();
        bad.extend(crate::embed::verify(b, emb).into_iter().flat_map(|v| v.wires.into_iter().map(move |w| (w, v.at))));
        bad
    }

    /// Route all unrouted connections in passes (Freerouting style): every pass tries each
    /// unrouted connection once; wires ripped up during a pass are routed in the next pass; the
    /// rip-up price grows with the pass number; at most `passes` passes. Returns the number of
    /// failed connections.
    pub fn negotiate(&mut self, passes: usize) -> usize {
        let t0 = std::time::Instant::now();
        let mut prev_incomplete = usize::MAX;
        let mut stagnation = 0usize;
        // the state with the fewest open connections so far
        let mut best: Option<(usize, Box<Self>)> = None;
        let mut no_improve = 0usize;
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
            for &ci in &todo {
                if t0.elapsed().as_secs_f64() > self.params.time_budget {
                    break;
                }
                match self.route_conn(ci) {
                    Ok(_) => routed += 1,
                    Err(at) => {
                        self.add_history(&at);
                        failed += 1;
                    }
                }
            }
            let incomplete = self.open_count();
            eprintln!("  pass {} [{:.0}s]: {} tried, {} routed, {} failed, {} ripped, {} still open", pass, t0.elapsed().as_secs_f64(), todo.len(), routed, failed, self.rip_count - rips_before, incomplete);
            if incomplete == 0 {
                break;
            }
            if incomplete >= prev_incomplete {
                stagnation += 1;
            } else {
                stagnation = 0;
            }
            prev_incomplete = incomplete;
            if best.as_ref().is_none_or(|b| incomplete < b.0) {
                best = Some((incomplete, Box::new(self.clone())));
                no_improve = 0;
            } else {
                no_improve += 1;
            }
            if stagnation >= 2 {
                // shuffle the order (Fisher-Yates)
                for i in (1..order.len()).rev() {
                    let j = (self.next_rand() * (i + 1) as f64) as usize;
                    order.swap(i, j.min(i));
                }
            }
            self.pass += 1;
            if self.pass >= pass_limit || no_improve >= NEGOTIATE_STALL || t0.elapsed().as_secs_f64() > self.params.time_budget {
                // back to the best state, going on with the pass count and the time spent
                if let Some((open, b)) = best.take().filter(|b| b.0 < incomplete) {
                    let (pass, rips) = (self.pass, self.rip_count);
                    *self = *b;
                    (self.pass, self.rip_count) = (pass, rips);
                    eprintln!("  back to the state with {} open connections", open);
                }
                let incomplete = self.open_count();
                self.log.push(format!("stopped after pass {} with {} open connections ({} rip-ups, {:.0}s)", pass, incomplete, self.rip_count, t0.elapsed().as_secs_f64()));
                let open: Vec<String> = (0..self.conns.len()).filter(|&ci| self.conns[ci].wire.is_none()).map(|ci| self.conn_name(ci)).collect();
                self.log.push(format!("open: {}", open.join(", ")));
                break;
            }
        }
        self.open_count()
    }

    /// A connection by its net and pads, for the log.
    pub(super) fn conn_name(&self, ci: usize) -> String {
        let c = &self.conns[ci];
        let target = match c.target {
            Target::Plane => "plane".to_string(),
            Target::Pad(p) => self.board.pads[p].name(),
        };
        format!("{} {}->{}", self.board.nets[c.net].name, self.board.pads[c.src].name(), target)
    }

    fn next_rand(&mut self) -> f64 {
        // xorshift64*
        self.rng ^= self.rng >> 12;
        self.rng ^= self.rng << 25;
        self.rng ^= self.rng >> 27;
        (self.rng.wrapping_mul(0x2545F4914F6CDD1D) >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Take back the wire `wi` just added for connection `ci` (unlike a rip-up, the wires
    /// attached to it stay: they were there before it).
    fn uncommit(&mut self, ci: usize, wi: usize) {
        let orphans = self.sketch.remove_wire(wi);
        self.orphans.extend(orphans);
        self.wire_conn.remove(&wi);
        self.conns[ci].wire = None;
    }

    /// Add the found path as the wire of connection `ci`.
    fn commit(&mut self, ci: usize, f: &Found) -> usize {
        let net = self.conns[ci].net;
        self.conns[ci].len = f.geo_len;
        let w = Wire { net, width: self.board.width_of(net), steps: f.steps.clone(), alive: true };
        let wi = self.sketch.add_wire(w, &f.gaps);
        self.conns[ci].wire = Some(wi);
        self.wire_conn.insert(wi, ci);
        wi
    }
}

/// A gap among `crossings` once wire `wi` is gone: down by its crossings before the gap.
fn gap_without(crossings: &[crate::sketch::Crossing], wi: usize, gap: usize) -> usize {
    gap - crossings[..gap.min(crossings.len())].iter().filter(|c| c.wire == wi).count()
}

/// Points by grid cell, to tell what lies within a reach of them.
pub(super) struct Near {
    reach: f64,
    cells: HashMap<(i64, i64), Vec<V>>,
}

impl Near {
    pub(super) fn new(reach: f64, pts: impl Iterator<Item = V>) -> Near {
        let mut n = Near { reach, cells: HashMap::default() };
        for p in pts {
            n.cells.entry(n.cell(p)).or_default().push(p);
        }
        n
    }

    fn cell(&self, p: V) -> (i64, i64) {
        ((p.x / self.reach).floor() as i64, (p.y / self.reach).floor() as i64)
    }

    pub(super) fn contains(&self, p: V) -> bool {
        let (cx, cy) = self.cell(p);
        (cx - 1..=cx + 1).any(|x| (cy - 1..=cy + 1).any(|y| self.cells.get(&(x, y)).is_some_and(|ps| ps.iter().any(|q| q.dist(p) < self.reach))))
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Phase, RouteParams, Router};
    use crate::sketch::{Assume, Crossing, Insert};
    use std::path::Path;

    /// The reversed bus (eight nets between two rows; the last ones need vias), negotiated
    /// for `passes` passes.
    fn bus(b: &crate::board::Board, passes: usize) -> Router<'_> {
        let (sites, tris) = crate::setup(b, 1.0).unwrap();
        let mut r = Router::new(b, tris, sites, RouteParams::default());
        r.build_connections(&crate::nets(b, None));
        r.sort_connections();
        r.negotiate(passes);
        r
    }

    /// A wire crossing an edge twice leaves a gap past both of its crossings two lower (the
    /// gap had moved down once: a crossing inserted beyond the edge's end, full board).
    #[test]
    fn gap_without_a_wire_crossing_twice() {
        let c = |wire: usize| Crossing { wire, step: 0, width: 0.2 };
        let cs = [c(1), c(2), c(1), c(3)];
        assert_eq!([0, 1, 2, 3, 4].map(|g| super::gap_without(&cs, 1, g)), [0, 0, 1, 1, 2]);
    }

    /// A pad's edge whose room vias of other nets take, though they are no ends of it, has
    /// the vias' wires as victims (U3-51 between two vias had no way out: the victims were only
    /// the wires on the edge and the vias at its ends).
    #[test]
    fn victims_at_vias_near_an_edge() {
        let (_, b) = crate::load(Path::new("testdata/bus.dsn")).unwrap();
        let r = bus(&b, crate::MAX_PASSES);
        let mut seen = 0;
        for (pi, pad) in b.pads.iter().enumerate() {
            let Some(net) = pad.net else { continue };
            let ins = Insert { gap: 0, who: b.who(net, [pi, crate::board::NO_PAD]), half: pad.neck.min(b.width_of(net)) / 2.0 };
            for (tl, es) in &r.pad_edges[pi] {
                let t = &r.tris[*tl];
                for &e in es.iter().filter(|&&e| r.sketch.edges[*tl][e].crossings.is_empty()) {
                    let vias: Vec<usize> = r.sketch.vias_near(t, *tl, e, 0).into_iter().filter(|&s| r.sketch.site_net[s] != Some(net) && !r.sketch.site_wires[s].is_empty()).collect();
                    let ends = [t.edges[e].a, t.edges[e].b].map(|v| t.verts[v].site);
                    if vias.is_empty() || vias.iter().any(|s| ends.contains(&Some(*s))) || r.sketch.room(&b, t, *tl, e, Some(&ins), &Assume::default()) >= 0.0 {
                        continue;
                    }
                    let owners: Vec<usize> = vias.iter().flat_map(|&s| r.sketch.site_wires[s].iter().copied()).collect();
                    if r.sketch.room(&b, t, *tl, e, Some(&ins), &Assume { gone: &owners, freed: &vias, no_vias: false }) < 0.0 {
                        continue;
                    }
                    seen += 1;
                    let (victims, _) = r.edge_victims(*tl, e, Some(&ins), None).expect("the vias can go");
                    assert!(victims.iter().any(|w| owners.contains(w)), "edge {} on layer {}: victims {:?}, the vias' wires {:?}", e, tl, victims, owners);
                }
            }
        }
        assert!(seen > 0, "no pad edge blocked by vias that are not its ends");
    }

    /// A wire `route_conn` returns is good on the board as it stays: checked after the vias
    /// and branch nodes it did not take are gone (it was checked before, and removing an
    /// unused via changes the triangulation the band lays it in: C64_ROML, seed 2).
    #[test]
    fn checked_as_it_stays() {
        let (_, b) = crate::load(Path::new("testdata/bus.dsn")).unwrap();
        let mut r = bus(&b, 0);
        r.phase = Phase::Backtrack;
        for ci in 0..r.conns.len() {
            if let Ok(wi) = r.route_conn(ci) {
                assert!(r.bad(wi).is_empty(), "{}", r.conn_name(ci));
            }
        }
    }
}
