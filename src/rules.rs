//! Specctra clearance rules. A rule set (of the whole design, or of a net class) gives a
//! default clearance and clearances for pairs of object types, written `smd_wire`, `via_via`
//! and so on. An object takes its value from its class: the typed clearance for the pair if
//! the class has one, else the class's default, else the design's typed clearance, else the
//! design's default. Two objects keep the larger of their two values (the stricter rule
//! wins). Objects without a net (keepouts, the board outline) use the design's rules. A pad
//! whose padstack has a rule of its own takes its value from that rule, and is a type no typed
//! rule names: the other object keeps its class's default (`Board::obstacle_clearance`).

use crate::dsn;

/// Object types of the Specctra clearance rules.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash, PartialOrd, Ord)]
pub enum Obj {
    Smd,
    Pin,
    Via,
    Wire,
    Area,
}

const OBJS: [Obj; 5] = [Obj::Smd, Obj::Pin, Obj::Via, Obj::Wire, Obj::Area];

impl Obj {
    fn parse(s: &str) -> Option<Obj> {
        Some(match s {
            "smd" => Obj::Smd,
            "pin" => Obj::Pin,
            "via" => Obj::Via,
            "wire" => Obj::Wire,
            "area" => Obj::Area,
            _ => return None,
        })
    }
}

#[derive(Debug, Clone, Default)]
pub struct RuleSet {
    default: Option<f64>,
    /// pairs stored with the smaller type first
    typed: Vec<((Obj, Obj), f64)>,
}

impl RuleSet {
    pub fn from_dsn(r: &dsn::Rule) -> RuleSet {
        let mut out = RuleSet::default();
        for (v, types) in &r.clearances {
            if types.is_empty() {
                out.default = Some(*v);
            }
            for t in types {
                let pair = t.split_once('_').and_then(|(x, y)| Some((Obj::parse(x)?, Obj::parse(y)?)));
                match pair {
                    Some((x, y)) => {
                        let key = (x.min(y), x.max(y));
                        out.typed.retain(|e| e.0 != key);
                        out.typed.push((key, *v));
                    }
                    None => eprintln!("clearance type {:?} not supported, ignored", t),
                }
            }
        }
        out
    }

    fn typed(&self, x: Obj, y: Obj) -> Option<f64> {
        let key = (x.min(y), x.max(y));
        self.typed.iter().find(|e| e.0 == key).map(|e| e.1)
    }
}

#[derive(Debug, Clone, Default)]
pub struct Rules {
    /// per class (the last: no net), the clearance an object of each type asks for against
    /// one of each type, and against one no typed rule names
    sides: Vec<([[f64; 5]; 5], f64)>,
    max: f64,
    min: f64,
}

impl Rules {
    /// The rules of the design, of every class, and the clearances of padstack rules (see
    /// `Board::obstacle_clearance`).
    pub fn new(design: &RuleSet, classes: &[RuleSet], pads: &[f64]) -> Rules {
        let resolve = |c: Option<&RuleSet>| {
            let side = |own: Obj, other: Obj| c.and_then(|r| r.typed(own, other)).or(c.and_then(|r| r.default)).or(design.typed(own, other)).or(design.default).unwrap_or(0.0);
            (OBJS.map(|own| OBJS.map(|other| side(own, other))), c.and_then(|r| r.default).or(design.default).unwrap_or(0.0))
        };
        let sides = classes.iter().map(Some).chain([None]).map(resolve).collect();
        let all = || std::iter::once(design).chain(classes).flat_map(|r| r.default.into_iter().chain(r.typed.iter().map(|e| e.1))).chain(pads.iter().copied());
        let max = all().fold(0.0, f64::max);
        Rules { sides, max, min: all().fold(f64::INFINITY, f64::min).min(max) }
    }

    fn of(&self, class: Option<usize>) -> &([[f64; 5]; 5], f64) {
        class.and_then(|c| self.sides.get(c)).unwrap_or_else(|| self.sides.last().expect("the rules of no net"))
    }

    /// The clearance an object of class `class` (None: no net) asks for against an object
    /// of type `other`, being itself of type `own`.
    pub fn side(&self, class: Option<usize>, own: Obj, other: Obj) -> f64 {
        self.of(class).0[own as usize][other as usize]
    }

    /// The clearance an object of class `class` asks for against an object no typed rule
    /// names: its class's default, else the design's.
    pub fn untyped(&self, class: Option<usize>) -> f64 {
        self.of(class).1
    }

    /// The largest clearance any rule asks for.
    pub fn max_clearance(&self) -> f64 {
        self.max
    }

    /// The smallest clearance any rule asks for.
    pub fn min_clearance(&self) -> f64 {
        self.min
    }

    /// Clearance between two objects (copper outline to copper outline).
    pub fn clearance(&self, class_a: Option<usize>, a: Obj, class_b: Option<usize>, b: Obj) -> f64 {
        self.side(class_a, a, b).max(self.side(class_b, b, a))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rule(cl: &[(f64, &[&str])]) -> dsn::Rule {
        dsn::Rule { width: None, clearances: cl.iter().map(|(v, t)| (*v, t.iter().map(|s| s.to_string()).collect())).collect() }
    }

    #[test]
    fn stricter_rule_wins() {
        let r = Rules::new(
            &RuleSet::from_dsn(&rule(&[(0.2, &[]), (0.05, &["smd_smd"])])),
            &[RuleSet::from_dsn(&rule(&[(0.15, &[]), (0.127, &["wire_wire", "smd_wire"])])), RuleSet::from_dsn(&rule(&[(0.13, &[])]))],
            &[],
        );
        // typed class value
        assert_eq!(r.clearance(Some(0), Obj::Wire, Some(0), Obj::Wire), 0.127);
        assert_eq!(r.clearance(Some(0), Obj::Wire, Some(0), Obj::Smd), 0.127);
        // class default for an untyped pair
        assert_eq!(r.clearance(Some(0), Obj::Wire, Some(0), Obj::Via), 0.15);
        // the larger of two classes
        assert_eq!(r.clearance(Some(0), Obj::Wire, Some(1), Obj::Wire), 0.13);
        // no net: the design's rules
        assert_eq!(r.clearance(None, Obj::Smd, None, Obj::Smd), 0.05);
        assert_eq!(r.clearance(Some(1), Obj::Wire, None, Obj::Area), 0.2);
    }
}
