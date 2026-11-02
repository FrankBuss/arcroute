//! Backtracking for the connections left open (rip-up and reroute with locking): a connection
//! is routed, ripping what its path needs, and locked; every connection it ripped is placed
//! again the same way one level deeper, where the locked ones are out of reach (so no
//! connection rips one that ripped it). A connection that cannot be placed again is locked
//! for the one that ripped it, which then searches its next path. A connection is kept only
//! where every connection it ripped is placed again and the board is clean around the new
//! wires; anything else is put back, so the board never gets worse. The trees grow one
//! level at a time (iterative deepening).

use super::*;
use std::time::Instant;

/// The deepest tree: how many levels of ripped connections are placed again (the last level
/// may rip nothing).
const MAX_DEPTH: usize = 6;
/// The paths a connection tries, each with one more connection locked that it must not rip.
const ALTERNATIVES: usize = 3;

impl Router<'_> {
    /// Place the open connections (not given up) by backtracking with iterative deepening:
    /// rounds at a depth while a round places one, then one level deeper, until `MAX_DEPTH`
    /// or the budget (`RouteParams::backtrack_budget`) is over. Most connections fit with a
    /// shallow tree, and a deep one costs many times more. A connection that failed on this
    /// very board as deep (`failed`) is not tried again. Returns the number of open
    /// connections.
    pub fn backtrack(&mut self) -> usize {
        let t0 = Instant::now();
        let until = t0 + std::time::Duration::from_secs_f64(self.params.backtrack_budget);
        let phase = std::mem::replace(&mut self.phase, Phase::Backtrack);
        // the rip-up prices only order the paths: no random factors
        for c in &mut self.conns {
            c.rand = 1.0;
        }
        let mut depth = 1;
        loop {
            let open: Vec<usize> = (0..self.conns.len()).filter(|&ci| self.conns[ci].wire.is_none() && !self.conns[ci].given_up).collect();
            if open.is_empty() {
                break;
            }
            let (mut placed, mut tried) = (0, 0);
            for &ci in &open {
                if Instant::now() > until {
                    break;
                }
                let at = (ci, self.sketch.revision());
                if self.failed.get(&at).is_some_and(|&d| d >= depth) {
                    continue;
                }
                tried += 1;
                let before = self.clone();
                if self.place(ci, depth, until) && self.clean_around(&self.new_wires(&before)) {
                    placed += 1;
                } else {
                    // a failure for want of time says nothing about the board
                    let failed = Instant::now() <= until;
                    *self = before;
                    if failed {
                        self.failed.insert(at, depth);
                    }
                }
                self.locks = Locks::default();
            }
            if tried > 0 {
                eprintln!("  backtrack [{:.0}s] depth {}: {} of {} open connections placed", t0.elapsed().as_secs_f64(), depth, placed, open.len());
            }
            if Instant::now() > until || (placed == 0 && depth == MAX_DEPTH) {
                break;
            }
            if placed == 0 {
                depth += 1;
            }
        }
        self.phase = phase;
        self.open_count()
    }

    /// Route connection `ci`, lock it and place every connection it ripped again, `depth`
    /// levels deep (at level 0 it may rip nothing). Its next path is searched with one more
    /// nogood: a ripped connection that cannot be placed again is locked, and the edges and
    /// via sites where its route failed are banned. False when no path of it ends with every
    /// ripped connection placed (or the time is over); the state is then the caller's to put
    /// back.
    fn place(&mut self, ci: usize, depth: usize, until: Instant) -> bool {
        let start = self.clone();
        let (mut kept, mut banned) = (Vec::new(), Spots::default());
        for attempt in 0..ALTERNATIVES {
            if Instant::now() > until {
                return false;
            }
            if attempt > 0 {
                *self = start.clone();
                self.locks.conns.extend(kept.iter().copied());
            }
            let wired: Vec<bool> = self.conns.iter().map(|c| c.wire.is_some()).collect();
            let all = std::mem::replace(&mut self.locks.all, depth == 0);
            self.banned = banned.clone();
            let routed = self.route_conn(ci);
            self.banned = Spots::default();
            self.locks.all = all;
            match routed {
                Ok(_) => {}
                Err(at) if at.is_empty() => return false,
                Err(at) => {
                    banned.extend(at);
                    continue;
                }
            }
            self.locks.conns.insert(ci);
            let ripped: Vec<usize> = (0..self.conns.len()).filter(|&c| wired[c] && self.conns[c].wire.is_none()).collect();
            match ripped.into_iter().find(|&r| depth == 0 || !self.place(r, depth - 1, until)) {
                None => return true,
                Some(r) => kept.push(r),
            }
        }
        false
    }

    /// The wires alive now that were not in the state `before`.
    fn new_wires(&self, before: &Self) -> HashSet<usize> {
        (before.sketch.wires.len()..self.sketch.wires.len()).filter(|&w| self.sketch.wires[w].alive).collect()
    }
}
