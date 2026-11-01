//! Specctra clearance rules. A rule set (of the whole design, or of a net class) gives a
//! default clearance and clearances for pairs of object types, written `smd_wire`, `via_via`
//! and so on. An object takes its value from its class: the typed clearance for the pair if
//! the class has one, else the class's default, else the design's typed clearance, else the
//! design's default. Two objects keep the larger of their two values (the stricter rule
//! wins). Objects without a net (keepouts, the board outline) use the design's rules.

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
    pub design: RuleSet,
    pub classes: Vec<RuleSet>,
}

impl Rules {
    /// The clearance an object of class `class` (None: no net) asks for against an object
    /// of type `other`, being itself of type `own`.
    fn one(&self, class: Option<usize>, own: Obj, other: Obj) -> f64 {
        let c = class.and_then(|c| self.classes.get(c));
        c.and_then(|r| r.typed(own, other))
            .or(c.and_then(|r| r.default))
            .or(self.design.typed(own, other))
            .or(self.design.default)
            .unwrap_or(0.0)
    }

    /// The largest clearance any rule asks for.
    pub fn max_clearance(&self) -> f64 {
        std::iter::once(&self.design).chain(&self.classes).flat_map(|r| r.default.into_iter().chain(r.typed.iter().map(|e| e.1))).fold(0.0, f64::max)
    }

    /// Clearance between two objects (copper outline to copper outline).
    pub fn clearance(&self, class_a: Option<usize>, a: Obj, class_b: Option<usize>, b: Obj) -> f64 {
        self.one(class_a, a, b).max(self.one(class_b, b, a))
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
        let r = Rules {
            design: RuleSet::from_dsn(&rule(&[(0.2, &[]), (0.05, &["smd_smd"])])),
            classes: vec![
                RuleSet::from_dsn(&rule(&[(0.15, &[]), (0.127, &["wire_wire", "smd_wire"])])),
                RuleSet::from_dsn(&rule(&[(0.13, &[])])),
            ],
        };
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
