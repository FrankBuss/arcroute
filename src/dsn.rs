//! Specctra DSN design file model and loader (the subset KiCad and Freerouting produce).
//!
//! All coordinates are converted to millimetres, y up (as in the DSN file; KiCad negates y
//! when exporting, so a DSN y of -150000 um is KiCad y = 150 mm).

use crate::sexpr::{self, Sx};
use anyhow::{anyhow, bail, Context, Result};
use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LayerKind {
    Signal,
    Power,
    Other,
}

#[derive(Debug, Clone)]
pub struct Layer {
    pub name: String,
    pub kind: LayerKind,
    pub index: usize,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct P {
    pub x: f64,
    pub y: f64,
}

/// A shape as it appears in padstacks, keepouts and planes. `layer` is the DSN layer name
/// (`pcb` / `signal` mean "all layers").
#[derive(Debug, Clone)]
pub enum Shape {
    Circle { layer: String, diameter: f64, center: P },
    Rect { layer: String, a: P, b: P },
    Polygon { layer: String, width: f64, pts: Vec<P> },
    /// Open path with a width (oval pads, thick outlines).
    Path { layer: String, width: f64, pts: Vec<P> },
}

impl Shape {
    pub fn layer(&self) -> &str {
        match self {
            Shape::Circle { layer, .. } | Shape::Rect { layer, .. } | Shape::Polygon { layer, .. } | Shape::Path { layer, .. } => layer,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KeepoutKind {
    /// `keepout`: no copper at all
    All,
    /// `via_keepout`
    Via,
    /// `wire_keepout`
    Wire,
    /// `place_keepout` (ignored by the router)
    Place,
}

#[derive(Debug, Clone)]
pub struct Keepout {
    pub kind: KeepoutKind,
    pub shape: Shape,
}

#[derive(Debug, Clone)]
pub struct Plane {
    pub net: String,
    pub shape: Shape,
}

#[derive(Debug, Clone)]
pub struct Padstack {
    pub shapes: Vec<Shape>,
    pub attach: bool,
    /// the clearance of its own rule, if it has one
    pub clearance: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct PinDef {
    pub padstack: String,
    pub rotate: f64,
    pub id: String,
    pub at: P,
}

#[derive(Debug, Clone)]
pub struct Image {
    pub pins: Vec<PinDef>,
    pub keepouts: Vec<Keepout>,
}

#[derive(Debug, Clone)]
pub struct Place {
    pub image: String,
    pub reference: String,
    pub at: P,
    pub front: bool,
    pub rotation: f64,
}

#[derive(Debug, Clone)]
pub struct Net {
    pub name: String,
    /// (component reference, pin id)
    pub pins: Vec<(String, String)>,
}

#[derive(Debug, Clone, Default)]
pub struct Rule {
    pub width: Option<f64>,
    /// (value, object type pairs) e.g. (0.15, []), (0.0375, ["smd_smd"])
    pub clearances: Vec<(f64, Vec<String>)>,
}

impl Rule {
    pub fn default_clearance(&self) -> Option<f64> {
        self.clearances.iter().find(|c| c.1.is_empty()).map(|c| c.0)
    }
}

#[derive(Debug, Clone)]
pub struct Class {
    pub name: String,
    pub nets: Vec<String>,
    pub use_via: Vec<String>,
    pub rule: Rule,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WireKind {
    Route,
    Protect,
    Fix,
}

#[derive(Debug, Clone)]
pub struct Wire {
    pub layer: String,
    pub width: f64,
    pub pts: Vec<P>,
    pub net: String,
    pub kind: WireKind,
}

#[derive(Debug, Clone)]
pub struct Via {
    pub padstack: String,
    pub at: P,
    pub net: String,
    pub kind: WireKind,
}

#[derive(Debug, Clone)]
pub struct Dsn {
    pub name: String,
    /// multiply DSN numbers by this to get millimetres
    pub scale: f64,
    pub unit: String,
    pub resolution: f64,
    pub layers: Vec<Layer>,
    pub boundary: Vec<P>,
    pub planes: Vec<Plane>,
    pub keepouts: Vec<Keepout>,
    pub via_padstacks: Vec<String>,
    pub rule: Rule,
    pub places: Vec<Place>,
    pub images: HashMap<String, Image>,
    pub padstacks: HashMap<String, Padstack>,
    pub nets: Vec<Net>,
    pub classes: Vec<Class>,
    pub wires: Vec<Wire>,
    pub vias: Vec<Via>,
}

fn unit_scale(unit: &str) -> Result<f64> {
    Ok(match unit {
        "um" => 0.001,
        "mm" => 1.0,
        "cm" => 10.0,
        "mil" => 0.0254,
        "inch" => 25.4,
        u => bail!("unknown unit {:?}", u),
    })
}

struct Ctx {
    scale: f64,
}

impl Ctx {
    fn p(&self, x: f64, y: f64) -> P {
        P { x: x * self.scale, y: y * self.scale }
    }

    fn pts(&self, nums: &[f64]) -> Result<Vec<P>> {
        if !nums.len().is_multiple_of(2) {
            bail!("odd number of coordinates");
        }
        Ok(nums.chunks(2).map(|c| self.p(c[0], c[1])).collect())
    }

    fn shape(&self, s: &Sx) -> Result<Shape> {
        let layer = s.arg(0)?.to_string();
        let nums = s.numbers(1);
        match s.head().unwrap_or("") {
            "circle" => {
                if nums.is_empty() {
                    bail!("circle without diameter");
                }
                let center = if nums.len() >= 3 { self.p(nums[1], nums[2]) } else { P { x: 0.0, y: 0.0 } };
                Ok(Shape::Circle { layer, diameter: nums[0] * self.scale, center })
            }
            "rect" => {
                if nums.len() < 4 {
                    bail!("rect needs 4 numbers");
                }
                Ok(Shape::Rect { layer, a: self.p(nums[0], nums[1]), b: self.p(nums[2], nums[3]) })
            }
            "polygon" => {
                if nums.is_empty() {
                    bail!("polygon without width");
                }
                Ok(Shape::Polygon { layer, width: nums[0] * self.scale, pts: self.pts(&nums[1..])? })
            }
            "path" => {
                if nums.is_empty() {
                    bail!("path without width");
                }
                Ok(Shape::Path { layer, width: nums[0] * self.scale, pts: self.pts(&nums[1..])? })
            }
            h => bail!("unsupported shape ({} ...)", h),
        }
    }

    /// The shape inside a `(keepout id (shape...))`, `(plane net (shape))`, `(outline (shape))` etc.
    fn inner_shape(&self, node: &Sx) -> Result<Shape> {
        for c in node.args() {
            if matches!(c.head(), Some("circle") | Some("rect") | Some("polygon") | Some("path")) {
                return self.shape(c);
            }
        }
        bail!("no shape in ({} ...)", node.head().unwrap_or("?"))
    }

    fn keepout(&self, node: &Sx) -> Result<Keepout> {
        let kind = match node.head().unwrap_or("") {
            "keepout" => KeepoutKind::All,
            "via_keepout" => KeepoutKind::Via,
            "wire_keepout" => KeepoutKind::Wire,
            "place_keepout" => KeepoutKind::Place,
            h => bail!("unknown keepout kind {}", h),
        };
        Ok(Keepout { kind, shape: self.inner_shape(node)? })
    }

    fn rule(&self, node: &Sx) -> Result<Rule> {
        let mut r = Rule::default();
        for c in node.args() {
            match c.head() {
                Some("width") => r.width = Some(c.arg_f64(0)? * self.scale),
                Some("clearance") | Some("clear") => {
                    let v = c.arg_f64(0)? * self.scale;
                    let t = c.find("type").map(|t| t.atom_args().into_iter().map(|s| s.to_string()).collect()).unwrap_or_default();
                    r.clearances.push((v, t));
                }
                _ => {}
            }
        }
        Ok(r)
    }
}

fn is_keepout(c: &Sx) -> bool {
    matches!(c.head(), Some("keepout") | Some("via_keepout") | Some("wire_keepout") | Some("place_keepout"))
}

fn wire_kind(node: &Sx) -> WireKind {
    match node.find("type").and_then(|t| t.arg(0).ok()) {
        Some("protect") => WireKind::Protect,
        Some("fix") => WireKind::Fix,
        _ => WireKind::Route,
    }
}

pub fn load(text: &str) -> Result<Dsn> {
    let root = sexpr::parse(text).context("parsing DSN")?;
    if !root.is("pcb") {
        bail!("not a Specctra design file (expected (pcb ...))");
    }
    let name = root.arg(0).unwrap_or("").to_string();
    let unit = root.find("unit").and_then(|u| u.arg(0).ok()).unwrap_or("um").to_string();
    let resolution = root.find("resolution").and_then(|r| r.arg_f64(1).ok()).unwrap_or(1.0);
    let res_unit = root.find("resolution").and_then(|r| r.arg(0).ok()).unwrap_or(&unit).to_string();
    // KiCad: (resolution um 10) (unit um) -> numbers are in um. Without (unit), numbers are in the
    // resolution unit.
    let scale = if root.find("unit").is_some() { unit_scale(&unit)? } else { unit_scale(&res_unit)? };
    let cx = Ctx { scale };

    let structure = root.find("structure").ok_or_else(|| anyhow!("no (structure)"))?;
    let mut layers = Vec::new();
    for (i, l) in structure.find_all("layer").enumerate() {
        let kind = match l.find("type").and_then(|t| t.arg(0).ok()) {
            Some("signal") => LayerKind::Signal,
            Some("power") => LayerKind::Power,
            _ => LayerKind::Other,
        };
        let index = l
            .find("property")
            .and_then(|p| p.find("index"))
            .and_then(|ix| ix.arg_f64(0).ok())
            .map(|v| v as usize)
            .unwrap_or(i);
        layers.push(Layer { name: l.arg(0)?.to_string(), kind, index });
    }
    layers.sort_by_key(|l| l.index);

    let boundary_node = structure.find("boundary").ok_or_else(|| anyhow!("no (boundary)"))?;
    let bshape = cx.inner_shape(boundary_node)?;
    let boundary = match bshape {
        Shape::Polygon { pts, .. } | Shape::Path { pts, .. } => pts,
        Shape::Rect { a, b, .. } => vec![a, P { x: b.x, y: a.y }, b, P { x: a.x, y: b.y }],
        Shape::Circle { .. } => bail!("circular boundary not supported"),
    };

    let mut planes = Vec::new();
    for pl in structure.find_all("plane") {
        planes.push(Plane { net: pl.arg(0)?.to_string(), shape: cx.inner_shape(pl)? });
    }
    let mut keepouts = Vec::new();
    for c in structure.args().iter().filter(|c| is_keepout(c)) {
        keepouts.push(cx.keepout(c)?);
    }
    let via_padstacks = structure.find("via").map(|v| v.atom_args().iter().map(|s| s.to_string()).collect()).unwrap_or_default();
    let rule = structure.find("rule").map(|r| cx.rule(r)).transpose()?.unwrap_or_default();

    let mut places = Vec::new();
    if let Some(placement) = root.find("placement") {
        for comp in placement.find_all("component") {
            let image = comp.arg(0)?.to_string();
            for pl in comp.find_all("place") {
                let a = pl.atom_args();
                if a.len() < 5 {
                    bail!("(place ...) needs ref x y side rotation");
                }
                places.push(Place {
                    image: image.clone(),
                    reference: a[0].to_string(),
                    at: cx.p(a[1].parse()?, a[2].parse()?),
                    front: a[3].eq_ignore_ascii_case("front"),
                    rotation: a[4].parse()?,
                });
            }
        }
    }

    let mut images = HashMap::new();
    let mut padstacks = HashMap::new();
    if let Some(lib) = root.find("library") {
        for im in lib.find_all("image") {
            let iname = im.arg(0)?.to_string();
            let mut pins = Vec::new();
            for pin in im.find_all("pin") {
                // (pin padstack [(rotate a)] id x y)
                let a = pin.atom_args();
                if a.len() < 4 {
                    bail!("(pin ...) in image {} needs padstack id x y", iname);
                }
                let rotate = pin.find("rotate").and_then(|r| r.arg_f64(0).ok()).unwrap_or(0.0);
                pins.push(PinDef {
                    padstack: a[0].to_string(),
                    rotate,
                    id: a[1].to_string(),
                    at: cx.p(a[2].parse()?, a[3].parse()?),
                });
            }
            let mut ks = Vec::new();
            for c in im.args().iter().filter(|c| is_keepout(c)) {
                ks.push(cx.keepout(c)?);
            }
            images.insert(iname, Image { pins, keepouts: ks });
        }
        for ps in lib.find_all("padstack") {
            let pname = ps.arg(0)?.to_string();
            let mut shapes = Vec::new();
            for sh in ps.find_all("shape") {
                shapes.push(cx.inner_shape(sh)?);
            }
            let attach = ps.find("attach").and_then(|a| a.arg(0).ok()).map(|v| v == "on").unwrap_or(false);
            let clearance = ps.find("rule").map(|r| cx.rule(r)).transpose()?.and_then(|r| r.default_clearance());
            padstacks.insert(pname, Padstack { shapes, attach, clearance });
        }
    }

    let mut nets = Vec::new();
    let mut classes = Vec::new();
    if let Some(network) = root.find("network") {
        for n in network.find_all("net") {
            let mut pins = Vec::new();
            if let Some(p) = n.find("pins") {
                for a in p.atom_args() {
                    let (r, id) = a.rsplit_once('-').ok_or_else(|| anyhow!("bad pin reference {:?}", a))?;
                    pins.push((r.to_string(), id.to_string()));
                }
            }
            nets.push(Net { name: n.arg(0)?.to_string(), pins });
        }
        for c in network.find_all("class") {
            let a = c.atom_args();
            let name = a.first().ok_or_else(|| anyhow!("class without name"))?.to_string();
            let cnets = a[1..].iter().map(|s| s.to_string()).collect();
            let use_via = c
                .find("circuit")
                .and_then(|ci| ci.find("use_via"))
                .map(|u| u.atom_args().iter().map(|s| s.to_string()).collect())
                .unwrap_or_default();
            let rule = c.find("rule").map(|r| cx.rule(r)).transpose()?.unwrap_or_default();
            classes.push(Class { name, nets: cnets, use_via, rule });
        }
    }

    let mut wires = Vec::new();
    let mut vias = Vec::new();
    if let Some(wiring) = root.find("wiring") {
        for w in wiring.find_all("wire") {
            let net = w.find("net").and_then(|n| n.arg(0).ok()).unwrap_or("").to_string();
            let kind = wire_kind(w);
            for c in w.args() {
                match c.head() {
                    Some("path") => {
                        if let Shape::Path { layer, width, pts } = cx.shape(c)? {
                            wires.push(Wire { layer, width, pts, net: net.clone(), kind });
                        }
                    }
                    // routed wiring of other shapes is replaced anyway; fixed wiring would be an
                    // obstacle the router does not know
                    Some(h @ ("polyline_path" | "polygon" | "rect" | "circle" | "qarc")) if kind != WireKind::Route => eprintln!("fixed wiring ({} ...) of net {} not supported, ignored", h, net),
                    _ => {}
                }
            }
        }
        for v in wiring.find_all("via") {
            let a = v.atom_args();
            if a.len() < 3 {
                bail!("(via ...) needs padstack x y");
            }
            vias.push(Via {
                padstack: a[0].to_string(),
                at: cx.p(a[1].parse()?, a[2].parse()?),
                net: v.find("net").and_then(|n| n.arg(0).ok()).unwrap_or("").to_string(),
                kind: wire_kind(v),
            });
        }
    }

    Ok(Dsn {
        name,
        scale,
        unit,
        resolution,
        layers,
        boundary,
        planes,
        keepouts,
        via_padstacks,
        rule,
        places,
        images,
        padstacks,
        nets,
        classes,
        wires,
        vias,
    })
}
