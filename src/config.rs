//! The routing preferences of a board that its DSN does not carry, from a configuration file
//! (an s-expression, as the DSN):
//!
//! ```text
//! (arcroute
//!   (layer PWR (cost 3) (cost 1 +3V3 +5V) (fill))
//!   (layer F.Cu (cost 2 +3V3 +5V)))
//! ```
//!
//! `(cost F)` prices a millimetre of wire on the layer F times its length for every net,
//! `(cost F name...)` for the nets named (by net or class name; the entry naming a net wins
//! over the layer's own, the later over the earlier); a net's cost on a layer is 1 where
//! nothing names it. `(fill)`: the wires and the other copper of the layer grow into its
//! free room (`fill`).

use crate::board::{Board, LayerId};
use crate::dsn::Dsn;
use crate::sexpr::{self, Sx};
use anyhow::{anyhow, bail, Result};

#[derive(Debug, Clone, Default)]
pub struct Config {
    /// cost of a millimetre of wire per net and layer (empty: 1 everywhere)
    pub cost: Vec<Vec<f64>>,
    /// the layers whose copper grows into the free room
    pub fill: Vec<LayerId>,
}

impl Config {
    pub fn load(text: &str, d: &Dsn, b: &Board) -> Result<Config> {
        let root = sexpr::parse(text)?;
        if !root.is("arcroute") {
            bail!("a configuration starts with (arcroute ...)");
        }
        let mut cfg = Config { cost: vec![vec![1.0; b.layers.len()]; b.nets.len()], fill: Vec::new() };
        for layer in root.find_all("layer") {
            let name = layer.arg(0)?;
            let li = b.layer_id(name).ok_or_else(|| anyhow!("no layer {}", name))?;
            if !b.layers[li].signal {
                bail!("layer {} is no signal layer", name);
            }
            // the layer's own cost first, then the named nets, in order
            let (all, named): (Vec<&Sx>, Vec<&Sx>) = layer.find_all("cost").partition(|c| c.args().len() == 1);
            for c in all.into_iter().chain(named) {
                let f = c.arg_f64(0)?;
                if f <= 0.0 {
                    bail!("cost {} on layer {} is not positive", f, name);
                }
                let names = &c.atom_args()[1..];
                for (ni, n) in b.nets.iter().enumerate() {
                    let class = d.classes.get(n.class).map(|c| c.name.as_str());
                    if names.is_empty() || names.iter().any(|&x| x == n.name || Some(x) == class) {
                        cfg.cost[ni][li] = f;
                    }
                }
                if let Some(x) = names.iter().find(|&&x| !b.nets.iter().any(|n| n.name == x) && !d.classes.iter().any(|c| c.name == x)) {
                    bail!("no net or class {}", x);
                }
            }
            if layer.find("fill").is_some() {
                cfg.fill.push(li);
            }
        }
        Ok(cfg)
    }
}
