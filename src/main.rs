mod band;
mod board;
mod cache;
mod config;
mod dsn;
mod embed;
mod fill;
mod geom;
mod route;
mod rules;
mod ses;
mod sexpr;
mod sites;
mod sketch;
mod space;
mod svg;
mod tri;

use anyhow::{anyhow, Context, Result};
use clap::{Parser, Subcommand};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser)]
#[command(name = "arcroute", about = "Topological PCB autorouter: Specctra DSN in, SES out")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Parse a DSN file and print what was found
    Stats { dsn: PathBuf },
    /// Render the board (pads, keepouts, existing wiring) to an SVG for inspection
    Svg {
        dsn: PathBuf,
        out: PathBuf,
        /// Layer to draw on top (others are drawn faintly)
        #[arg(long)]
        layer: Option<String>,
    },
    /// Build the triangulation of a layer and render it
    Tri {
        dsn: PathBuf,
        out: PathBuf,
        #[arg(long, default_value = "F.Cu")]
        layer: String,
        /// via site lattice pitch in mm (0 = no lattice)
        #[arg(long, default_value_t = 1.0)]
        pitch: f64,
    },
    /// Route the board: sketch, embedding with arcs, spreading; write SES and SVG
    Route {
        dsn: PathBuf,
        /// SVG of the result
        #[arg(long, short = 's')]
        svg: Option<PathBuf>,
        /// via site lattice pitch in mm (0 = no lattice)
        #[arg(long, default_value_t = 1.0)]
        pitch: f64,
        /// only route nets whose name contains this text
        #[arg(long)]
        only: Option<String>,
        /// cost of a via (mm of trace)
        #[arg(long, default_value_t = route::RouteParams::default().via_cost)]
        via_cost: f64,
        /// cost of a via of a plane net (mm of trace): how much longer a plane pad's fanout may
        /// get to share a via
        #[arg(long, default_value_t = route::RouteParams::default().plane_via_cost)]
        plane_via_cost: f64,
        /// write the result as a Specctra session file
        #[arg(long, short = 'o')]
        out: Option<PathBuf>,
        /// seconds for the improvement passes after routing (fewer vias, shorter wires; 0 = none)
        #[arg(long, default_value_t = 120.0)]
        improve: f64,
        /// spreading: extra spacing between wires, where there is room, of up to this many
        /// trace widths (0 = none)
        #[arg(long, default_value_t = 2.0)]
        spread: f64,
        /// maximum number of negotiation passes
        #[arg(long, default_value_t = MAX_PASSES)]
        max_passes: usize,
        /// seconds for the negotiation before remaining conflicts are accepted
        #[arg(long, default_value_t = route::RouteParams::default().time_budget)]
        time_budget: f64,
        /// seconds for placing the open connections by backtracking after the negotiation and
        /// in every lay round
        #[arg(long, default_value_t = route::RouteParams::default().backtrack_budget)]
        backtrack: f64,
        /// rip-up price of a standard wire in the first pass (mm of trace)
        #[arg(long, default_value_t = route::RouteParams::default().ripup_cost)]
        ripup_cost: f64,
        /// history added to a contested edge or via site per conflict
        #[arg(long, default_value_t = route::RouteParams::default().history_cost)]
        history_cost: f64,
        /// seed of the negotiation's random order and rip-up factors
        #[arg(long, default_value_t = route::RouteParams::default().seed)]
        seed: u64,
        /// configuration file: wire cost per layer and net, layers to fill (`config`)
        #[arg(long, short = 'c')]
        config: Option<PathBuf>,
    },
}

/// Negotiation passes of the routing at most (the time budget usually ends it first: late
/// passes are short and still make progress).
const MAX_PASSES: usize = 200;

fn load(path: &Path) -> Result<(dsn::Dsn, board::Board)> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let d = dsn::load(&text)?;
    let b = board::Board::from_dsn(&d)?;
    Ok((d, b))
}

fn write(path: &Path, text: String) -> Result<()> {
    std::fs::write(path, text).with_context(|| format!("writing {}", path.display()))?;
    println!("wrote {}", path.display());
    Ok(())
}

/// The via sites and the triangulation of every signal layer.
fn setup(b: &board::Board, pitch: f64) -> Result<(sites::Sites, Vec<tri::LayerTri>)> {
    let sites = sites::via_sites(b, pitch);
    let tris = b.signal_layers().map(|li| tri::LayerTri::build(b, li, &sites.pts)).collect::<Result<Vec<_>>>()?;
    Ok((sites, tris))
}

/// The nets to route: those whose name contains `only`, if given.
fn nets(b: &board::Board, only: Option<&str>) -> Vec<usize> {
    (0..b.nets.len()).filter(|&ni| only.is_none_or(|o| b.nets[ni].name.contains(o))).collect()
}

/// The embedding of the sketch and the wires that are bad in it: not laid (the corridor too
/// narrow) or in violation of a rule, each with where.
fn embed_checked(b: &board::Board, r: &route::Router, extra: &band::Spread) -> (embed::Embedding, Vec<(usize, geom::V)>) {
    let emb = band::embed(b, &r.tris, &r.sketch, &r.sites.pts, extra, None);
    let mut bad = emb.failed.clone();
    for v in embed::verify(b, &emb) {
        bad.extend(v.wires.iter().map(|&w| (w, v.at)));
    }
    (emb, bad)
}

/// Rounds of routing again that reach no better clean state before `lay` ends ...
const LAY_STALL: usize = 2;
/// ... each with at most this many negotiation passes.
const LAY_PASSES: usize = 5;

/// Embed the routed wires. No wire the band cannot lay (its corridor too narrow) or that
/// violates a rule is output: such wires are routed again (negotiation passes, with history
/// where they failed), and the connections still open are placed by backtracking, round
/// after round while the rounds reach clean
/// states (every wire laid, none bad) with fewer open connections and a round still changes
/// the board; the end is the best of them. Without any clean state for `LAY_STALL` rounds, the bad wires are given up (their
/// connections stay open).
fn lay(b: &board::Board, r: &mut route::Router) -> embed::Embedding {
    let mut best: Option<(usize, route::Router, embed::Embedding)> = None;
    let mut stall = 0usize;
    for round in 0.. {
        let (emb, bad) = embed_checked(b, r, &band::Spread::default());
        let open = r.open_count();
        if bad.is_empty() && best.as_ref().is_none_or(|x| open < x.0) {
            if open == 0 {
                return emb;
            }
            best = Some((open, r.clone(), emb));
            stall = 0;
        } else {
            stall += 1;
        }
        if stall >= LAY_STALL && best.is_some() {
            break;
        }
        let mut names: Vec<&str> = bad.iter().map(|f| b.nets[r.sketch.wires[f.0].net].name.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        if stall >= LAY_STALL {
            println!("lay round {}: giving up the wires of {}", round, names.join(", "));
            let wires: Vec<usize> = bad.iter().map(|f| f.0).collect();
            r.give_up(&wires);
            stall = 0;
        } else {
            println!("lay round {}: {} wires bad ({}), {} connections open, routing them again", round, bad.len(), names.join(", "), open);
            let revision = r.sketch.revision();
            if !bad.is_empty() {
                r.reroute(&bad, LAY_PASSES);
            }
            r.backtrack();
            // the next round would lay this board again
            if r.sketch.revision() == revision && best.is_some() {
                break;
            }
        }
    }
    let (open, kept, emb) = best.expect("the rounds end at a clean state");
    println!("lay: back to the clean state with {} connections open", open);
    *r = kept;
    emb
}

/// Rounds of moving the branch nodes to the Steiner points of their wires.
const STEINER_ROUNDS: usize = 4;

/// Move every branch node towards the Steiner point of its wires and lay again; take back the
/// moves whose wires are then bad (all of them when no bad wire is at a moved node).
fn relax(b: &board::Board, r: &mut route::Router, mut emb: embed::Embedding) -> embed::Embedding {
    for round in 0..STEINER_ROUNDS {
        let mut moved: Vec<(usize, geom::V)> = emb.steiner.iter().filter_map(|&(site, p)| r.move_node(site, p).map(|from| (site, from))).collect();
        let tried = moved.len();
        while !moved.is_empty() {
            let (next, bad) = embed_checked(b, r, &band::Spread::default());
            if bad.is_empty() {
                emb = next;
                break;
            }
            let at_bad = |site: usize| r.sketch.site_wires[site].iter().any(|w| bad.iter().any(|f| f.0 == *w));
            let back: Vec<(usize, geom::V)> = if moved.iter().any(|&(s, _)| at_bad(s)) { moved.iter().copied().filter(|&(s, _)| at_bad(s)).collect() } else { std::mem::take(&mut moved) };
            moved.retain(|m| !back.contains(m));
            for &(site, from) in &back {
                r.set_node(site, from);
            }
        }
        println!("steiner round {}: {} of {} nodes moved", round, moved.len(), tried);
        if moved.is_empty() {
            break;
        }
    }
    emb
}

/// Rounds of spreading, each taking it back along the wires bad in the one before.
const SPREAD_ROUNDS: usize = 6;

/// The last step: spread the wires apart where there is room (up to `spread` trace widths),
/// and take it back along every wire it makes bad, until it makes none.
fn spread(b: &board::Board, r: &route::Router, emb: embed::Embedding, spread: f64) -> embed::Embedding {
    let mut extra = band::spreading(b, &r.tris, &r.sketch, spread);
    for round in 0..SPREAD_ROUNDS {
        let (spread_emb, bad) = embed_checked(b, r, &extra);
        println!("spread round {}: {} wires bad{}", round, bad.len(), if bad.is_empty() { ", kept" } else { "" });
        if bad.is_empty() {
            return spread_emb;
        }
        let wires: Vec<usize> = bad.iter().map(|f| f.0).collect();
        band::calm(&r.tris, &r.sketch, &mut extra, &wires);
    }
    emb
}

/// What the negotiation left: wires, vias, branch nodes, failures, and any inconsistency of
/// the sketch.
fn report(b: &board::Board, r: &route::Router, failed: usize, took: std::time::Duration) {
    let alive = || r.sketch.wires.iter().filter(|w| w.alive);
    let vias: usize = alive().map(|w| w.steps.iter().filter(|s| matches!(s, sketch::Step::Via { .. })).count()).sum();
    let nodes = r.sketch.site_node.iter().filter(|n| n.is_some()).count();
    for (tl, t) in r.tris.iter().enumerate() {
        let (crossing, loose) = r.sketch.defects(t, tl);
        if crossing + loose > 0 {
            println!("sketch defects on {}: {} crossing chords, {} steps without a common triangle", b.layers[t.layer].name, crossing, loose);
        }
    }
    println!("routed {} wires, {} vias, {} branch nodes, {} failed connections, {} rip-ups in {:?}", alive().count(), vias, nodes, failed, r.rip_count, took);
    for l in &r.log {
        println!("  {}", l);
    }
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Stats { dsn } => {
            let (d, b) = load(&dsn)?;
            println!("design {:?}: unit {} (scale {}), resolution {}", d.name, d.unit, d.scale, d.resolution);
            println!("layers: {:?}", d.layers.iter().map(|l| format!("{}:{:?}", l.name, l.kind)).collect::<Vec<_>>());
            println!("boundary points {}, planes {}, keepouts {}, via padstacks {:?}", d.boundary.len(), d.planes.len(), d.keepouts.len(), d.via_padstacks);
            println!("default rule {:?}", d.rule);
            println!("components {}, images {}, padstacks {}", d.places.len(), d.images.len(), d.padstacks.len());
            println!("nets {}, classes {}, wires {}, vias {}", d.nets.len(), d.classes.len(), d.wires.len(), d.vias.len());
            for c in &d.classes {
                println!("  class {} ({} nets): width {:?} clearance {:?} via {:?}", c.name, c.nets.len(), c.rule.width, c.rule.default_clearance(), c.use_via);
            }
            println!("board: {} pads, {} obstacles, {} nets to route", b.pads.len(), b.obstacles.len(), b.nets.len());
            println!("nets with >= 2 pads: {}", b.nets.iter().filter(|n| n.pads.len() >= 2).count());
            Ok(())
        }
        Cmd::Svg { dsn, out, layer } => {
            let (_, b) = load(&dsn)?;
            write(&out, svg::board_svg(&b, layer.as_deref()))
        }
        Cmd::Tri { dsn, out, layer, pitch } => {
            let (_, b) = load(&dsn)?;
            let li = b.layer_id(&layer).ok_or_else(|| anyhow!("no layer {}", layer))?;
            let t0 = Instant::now();
            let (sites, tris) = setup(&b, pitch)?;
            let lt = tris.iter().find(|t| t.layer == li).ok_or_else(|| anyhow!("{} is no signal layer", layer))?;
            println!("{} via sites, layer {}: {} in {:?}", sites.pts.len(), layer, lt.stats(), t0.elapsed());
            let (lo, hi) = b.outline.bbox();
            let mut s = svg::Svg::new(lo, hi);
            svg::draw_board(&mut s, &b, Some(&layer));
            for e in &lt.edges {
                let free = e.faces.iter().all(|f| f.is_some_and(|t| lt.is_free(t)));
                let (color, w) = if e.constraint { ("#ffffff", 0.02) } else if free { ("#80c0ff", 0.012) } else { ("#606060", 0.008) };
                s.line(lt.verts[e.a].p, lt.verts[e.b].p, color, w, 0.7);
            }
            for p in &sites.pts {
                s.circle(*p, 0.05, "#ffff00", "none", 0.0, 0.6);
            }
            write(&out, s.finish())
        }
        Cmd::Route { dsn, svg: svg_out, pitch, only, via_cost, plane_via_cost, out, spread: widths, max_passes, time_budget, ripup_cost, history_cost, seed, improve, backtrack, config } => {
            let (d, b) = load(&dsn)?;
            let cfg = match &config {
                Some(p) => config::Config::load(&std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?, &d, &b)?,
                None => config::Config::default(),
            };
            let t0 = Instant::now();
            let (sites, tris) = setup(&b, pitch)?;
            println!("{} via sites", sites.pts.len());
            for t in &tris {
                println!("layer {}: {}", b.layers[t.layer].name, t.stats());
            }
            println!("setup {:?}", t0.elapsed());
            let params = route::RouteParams { via_cost, plane_via_cost, ripup_cost, history_cost, seed, time_budget, backtrack_budget: backtrack, layer_cost: cfg.cost.clone(), ..Default::default() };
            let mut r = route::Router::new(&b, tris, sites, params);
            r.build_connections(&nets(&b, only.as_deref()));
            r.sort_connections();
            println!("{} connections", r.conns.len());
            let t1 = Instant::now();
            r.negotiate(max_passes);
            let failed = r.backtrack();
            report(&b, &r, failed, t1.elapsed());
            let t2 = Instant::now();
            let mut emb = lay(&b, &mut r);
            if improve > 0.0 {
                let t = Instant::now();
                let kept = r.improve(improve);
                println!("improved {} connections in {:?}", kept, t.elapsed());
                emb = lay(&b, &mut r);
            }
            let mut emb = relax(&b, &mut r, emb);
            println!("embedded in {:?}: {} open connections, {} unconnected in the copper", t2.elapsed(), r.open_count(), embed::unconnected(&b, &emb));
            if widths > 0.0 {
                let t3 = Instant::now();
                emb = spread(&b, &r, emb, widths);
                println!("spread in {:?}", t3.elapsed());
            }
            let t4 = Instant::now();
            let fills: Vec<fill::Fill> = cfg.fill.iter().flat_map(|&l| fill::fill(&b, &emb, l)).collect();
            if !cfg.fill.is_empty() {
                println!("filled {} nets on {} layers in {:?}", fills.len(), cfg.fill.len(), t4.elapsed());
            }
            if let Some(out) = &out {
                write(out, ses::write_ses(&d, &b, &emb, &fills))?;
            }
            if let Some(out) = &svg_out {
                let (lo, hi) = b.outline.bbox();
                let mut s = svg::Svg::new(lo, hi);
                svg::draw_board(&mut s, &b, None);
                svg::draw_fills(&mut s, &fills);
                svg::draw_embedding(&mut s, &b, &emb);
                write(out, s.finish())?;
            }
            Ok(())
        }
    }
}

/// Regression tests on small boards in testdata: every connection routed, every wire laid and
/// no violation (laying leaves no wire that is not laid or in violation).
#[cfg(test)]
mod regression {
    use super::*;

    /// Route a test board and lay it: the board, the open connections and the embedding.
    fn route(dsn: &str) -> (board::Board, usize, embed::Embedding) {
        route_with(dsn, None)
    }

    /// Route a test board with a configuration (its text).
    fn route_with(dsn: &str, config: Option<&str>) -> (board::Board, usize, embed::Embedding) {
        let (d, b) = load(Path::new(dsn)).unwrap();
        let (sites, tris) = setup(&b, 1.0).unwrap();
        let cfg = config.map(|c| config::Config::load(c, &d, &b).unwrap()).unwrap_or_default();
        let params = route::RouteParams { layer_cost: cfg.cost, ..Default::default() };
        let mut r = route::Router::new(&b, tris, sites, params);
        r.build_connections(&nets(&b, None));
        r.sort_connections();
        r.negotiate(MAX_PASSES);
        r.backtrack();
        lay(&b, &mut r);
        r.improve(60.0);
        let emb = lay(&b, &mut r);
        let emb = relax(&b, &mut r, emb);
        let open = r.open_count();
        drop(r);
        (b, open, emb)
    }

    /// A net whose wire costs three times as much on the top layer takes the bottom layer for
    /// a long run (two vias are cheaper), the other net stays on top.
    #[test]
    fn layer_cost() {
        let (b, open, emb) = route_with("testdata/layers.dsn", Some("(arcroute (layer F.Cu (cost 3 power)))"));
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let on = |net: &str, layer: &str| -> f64 {
            let li = b.layer_id(layer).unwrap();
            emb.wires.iter().filter(|w| b.nets[w.who.net].name == net).flat_map(|w| &w.pieces).filter(|p| p.layer == li).map(|p| p.pts.windows(2).map(|s| s[0].dist(s[1])).sum::<f64>()).sum()
        };
        assert!(on("P", "B.Cu") > 25.0 && on("P", "F.Cu") < 5.0, "P: {} mm on top, {} mm on the bottom", on("P", "F.Cu"), on("P", "B.Cu"));
        assert!(on("S", "B.Cu") == 0.0, "S takes the bottom layer");
    }

    /// The copper of a filled layer grows into all its free room, keeping the clearances:
    /// between the fills of two nets, from a fill to the other net's wire, and from the board's
    /// edge; each fill holds its net's copper.
    #[test]
    fn fill_keeps_clearances() {
        let (d, b) = load(Path::new("testdata/layers.dsn")).unwrap();
        let (_, open, emb) = route_with("testdata/layers.dsn", Some("(arcroute (layer F.Cu (cost 3 power)))"));
        assert_eq!(open, 0);
        let top = b.layer_id("F.Cu").unwrap();
        let cfg = config::Config::load("(arcroute (layer F.Cu (fill)))", &d, &b).unwrap();
        assert_eq!(cfg.fill, vec![top]);
        let fills = fill::fill(&b, &emb, top);
        let names: Vec<&str> = fills.iter().map(|f| b.nets[f.net].name.as_str()).collect();
        assert_eq!(names, ["P", "S"]);
        // one piece of copper: the cells of a net merge without seams
        assert_eq!(fills[1].shapes.len(), 1);
        let edges = |f: &fill::Fill| -> Vec<(geom::V, geom::V)> { f.shapes.iter().flatten().flat_map(|c| (0..c.len()).map(move |i| (c[i], c[(i + 1) % c.len()]))).collect() };
        let (p, s) = (edges(&fills[0]), edges(&fills[1]));
        let apart = p.iter().flat_map(|e| s.iter().map(move |f| geom::seg_seg_dist(e.0, e.1, f.0, f.1))).fold(f64::INFINITY, f64::min);
        assert!(apart >= 0.2, "fills {} mm apart", apart);
        let wire: Vec<(geom::V, geom::V)> = emb.wires.iter().filter(|w| b.nets[w.who.net].name == "S").flat_map(|w| &w.pieces).flat_map(|pc| pc.pts.windows(2).map(|x| (x[0], x[1]))).collect();
        let to_wire = p.iter().flat_map(|e| wire.iter().map(move |f| geom::seg_seg_dist(e.0, e.1, f.0, f.1))).fold(f64::INFINITY, f64::min);
        assert!(to_wire >= 0.2 + 0.125, "P's fill {} mm from S's wire centre", to_wire);
        let to_edge = p.iter().chain(&s).map(|e| b.outline.edge_dist(e.0)).fold(f64::INFINITY, f64::min);
        assert!(to_edge >= 0.3, "a fill {} mm from the board's edge", to_edge);
        // S's fill takes the free room: most of the board's lower half
        let area: f64 = fills[1].shapes.iter().map(|sh| geom::signed_area(&sh[0]).abs() - sh[1..].iter().map(|h| geom::signed_area(h).abs()).sum::<f64>()).sum();
        assert!(area > 150.0, "S's fill only {} mm2", area);
    }

    /// A wire from the middle one of three fine pitch pads leaves it straight along the pad,
    /// out past the pad's end, before it turns towards its target (no bend inside the pad).
    #[test]
    fn straight_escape() {
        let (b, open, emb) = route("testdata/escape.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let pad = b.pads.iter().find(|p| p.reference == "U1" && p.pin == "2").unwrap();
        let pts = &emb.wires.iter().find(|w| b.nets[w.who.net].name == "N").unwrap().pieces[0].pts;
        // the piece runs from either end: take the one at the pad
        let pts: Vec<geom::V> = if pts[0].dist(pad.center) < 1e-6 { pts.clone() } else { pts.iter().rev().copied().collect() };
        let d = pts[1] - pts[0];
        assert!(d.y.abs() < 0.1 * d.x.abs() && d.x.abs() > 0.39, "first segment {:?} -> {:?} does not leave the pad along it", pts[0], pts[1]);
    }

    /// A net of five pads, one in the middle, crossed by another net: it branches at a node,
    /// never at a pad (two wires leaving a pad side by side are a violation).
    #[test]
    fn tree() {
        let (b, open, emb) = route("testdata/tree.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
    }

    /// Eight nets between two rows of fine pitch pads in reversed order: the last ones need
    /// vias, and a via placed on an almost empty layer (whose triangles are fans from the
    /// outline) must be reachable across the edges at it.
    #[test]
    fn reversed_bus() {
        let (b, open, emb) = route("testdata/bus.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
    }

    /// Eight nets between two rows in reversed order after one negotiation pass: backtracking
    /// alone places the connections it left open, and the board is clean.
    #[test]
    fn backtracking() {
        let (_, b) = load(Path::new("testdata/bus.dsn")).unwrap();
        let (sites, tris) = setup(&b, 1.0).unwrap();
        let mut r = route::Router::new(&b, tris, sites, route::RouteParams::default());
        r.build_connections(&nets(&b, None));
        r.sort_connections();
        assert!(r.negotiate(1) > 0, "one pass routes the board");
        assert_eq!(r.backtrack(), 0);
        let (emb, bad) = embed_checked(&b, &r, &band::Spread::default());
        assert!(bad.is_empty(), "{} wires bad", bad.len());
        assert_eq!(embed::unconnected(&b, &emb), 0);
    }

    /// Three wires past a row of pins, one level with it: each is laid as tight as a rubber
    /// band (the search measures paths by their pulled length).
    #[test]
    fn past_a_row() {
        let (b, open, emb) = route("testdata/header.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let len = |name: &str| -> f64 {
            let w = emb.wires.iter().find(|w| b.nets[w.who.net].name == name).unwrap();
            w.pieces.iter().map(|pc| pc.pts.windows(2).map(|q| q[0].dist(q[1])).sum::<f64>()).sum()
        };
        // W: past the row at the pins' clearance, about 19.9 mm
        assert!(len("W") < 20.5, "W is {} mm long", len("W"));
    }

    /// A round pin with two connections at a right angle (U12-10): both wires leave it
    /// straight.
    #[test]
    fn right_angle_exits() {
        let (b, open, emb) = route("testdata/corner.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let len: f64 = emb.wires.iter().flat_map(|w| &w.pieces).map(|pc| pc.pts.windows(2).map(|q| q[0].dist(q[1])).sum::<f64>()).sum();
        // 6 mm to the left, 4 mm up, both from the pin's centre
        assert!((len - 10.0).abs() < 0.01, "{} mm", len);
    }

    /// Four adjacent fine-pitch SMD pads of a plane net (0.5 mm, as U6) share one via (the
    /// improvement pass joins the fanouts; the wires leave their pads straight at the end).
    #[test]
    fn adjacent_fanout() {
        let (b, open, emb) = route("testdata/adjacent.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let g = b.nets.iter().position(|n| n.name == "G").unwrap();
        let vias: std::collections::HashSet<(i64, i64)> = emb.wires.iter().filter(|w| w.who.net == g).flat_map(|w| w.vias.iter().map(|v| ((v.at.x * 1e4).round() as i64, (v.at.y * 1e4).round() as i64))).collect();
        assert_eq!(vias.len(), 1);
    }

    /// Six plane pads of a fine-pitch row split by two signal pads (U6-9..15): one via for
    /// all (a trial rips every wire at a via). Their wires keep their clearance from the plane
    /// pads they do not end at, so each leaves its pad straight between its neighbours.
    #[test]
    fn split_fanout() {
        let (b, open, emb) = route("testdata/split.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        assert!(embed::verify(&b, &emb).is_empty());
        let g = b.nets.iter().position(|n| n.name == "G").unwrap();
        let vias: std::collections::HashSet<(i64, i64)> = emb.wires.iter().filter(|w| w.who.net == g).flat_map(|w| w.vias.iter().map(|v| ((v.at.x * 1e4).round() as i64, (v.at.y * 1e4).round() as i64))).collect();
        assert_eq!(vias.len(), 1);
    }

    /// Three plane pads of a row sharing a via: the middle pad's fanout tees into the wire of
    /// the far pad above it, not a second wire beside it to the via (U6, bottom row).
    #[test]
    fn fanout_tee() {
        let (b, open, emb) = route("testdata/tee.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        assert!(embed::verify(&b, &emb).is_empty());
        let g = b.nets.iter().position(|n| n.name == "G").unwrap();
        let len: f64 = emb.wires.iter().filter(|w| w.who.net == g).flat_map(|w| &w.pieces).map(|p| p.pts.windows(2).map(|s| s[0].dist(s[1])).sum::<f64>()).sum();
        assert!(len < 12.0, "G wires {len} mm long (side by side: 16.4)");
    }

    /// Two caps side by side: their plane fanouts share one via (the improvement pass joins
    /// them where the wires stay apart), not a via each.
    #[test]
    fn shared_fanout_via() {
        let (b, open, emb) = route("testdata/caps.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let g = b.nets.iter().position(|n| n.name == "G").unwrap();
        let vias: std::collections::HashSet<(i64, i64)> = emb.wires.iter().filter(|w| w.who.net == g).flat_map(|w| w.vias.iter().map(|v| ((v.at.x * 1e4).round() as i64, (v.at.y * 1e4).round() as i64))).collect();
        assert_eq!(vias.len(), 1);
    }

    /// A pad whose padstack has a rule of its own (a connector pad, J1) asks for that
    /// clearance, and a wire beside it keeps its class's default, not the typed smd_wire
    /// clearance.
    #[test]
    fn padstack_rule() {
        let (_, b) = load(Path::new("testdata/connector.dsn")).unwrap();
        let s = b.nets.iter().position(|n| n.name == "S").unwrap();
        let obstacle = |pin: &str| b.obstacles.iter().position(|o| matches!(o.kind, board::ObstacleKind::Pad(p) if b.pads[p].reference == "J1" && b.pads[p].pin == pin)).unwrap();
        assert!((b.obstacle_clearance(Some(s), rules::Obj::Wire, obstacle("1")) - 0.2).abs() < 1e-9);
        assert!((b.obstacle_clearance(Some(s), rules::Obj::Wire, obstacle("2")) - 0.1).abs() < 1e-9);
        let (b, open, emb) = route("testdata/connector.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        assert!(embed::verify(&b, &emb).is_empty());
    }

    /// Pads joined by fixed wiring (protected wires the router keeps) are connected: no wire
    /// is routed for them, and the session carries the fixed wiring.
    #[test]
    fn fixed_wiring() {
        let (d, _) = load(Path::new("testdata/fixed.dsn")).unwrap();
        let (b, open, emb) = route("testdata/fixed.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let f = b.nets.iter().position(|n| n.name == "F").unwrap();
        assert!(emb.wires.iter().all(|w| w.who.net != f || w.pieces.is_empty()));
        assert!(ses::write_ses(&d, &b, &emb, &[]).contains("(wire (path F.Cu 2000 20000 -20000 100000 -20000))"));
    }

    /// An arc ending in a pad of its net goes out as a polygon tangent to it from outside
    /// (U3-44, U3-47), keeping the arc's distance from the corner it bends round.
    #[test]
    fn arc_in_pad_polygon() {
        let (d, b) = load(Path::new("testdata/corner.dsn")).unwrap();
        let pad = b.pads.iter().find(|p| p.reference == "P1").unwrap();
        let (c, r) = (pad.center + geom::v(0.3, 0.0), 0.3);
        let pts: Vec<geom::V> = (0..=4).map(|k| c + geom::v(-r, 0.0).rotate(5.0 * k as f64)).collect();
        let arc = embed::ArcRun { lo: 0, hi: pts.len() - 1, c, r };
        let who = board::Who { net: pad.net.unwrap(), ends: [board::NO_PAD; 2] };
        let piece = embed::Piece { layer: pad.shapes[0].0, width: 0.25, pts, arcs: vec![arc] };
        let emb = embed::Embedding { wires: vec![embed::WireGeom { who, pieces: vec![piece], vias: Vec::new() }], failed: Vec::new(), steiner: Vec::new() };
        let ses = ses::write_ses(&d, &b, &emb, &[]);
        assert!(ses.contains("(wire (path") && !ses.contains("qarc"));
        // every corner of the written path keeps the radius from the centre
        let line = ses.lines().find(|l| l.contains("(wire (path")).unwrap();
        let n: Vec<f64> = line.split(|ch: char| !(ch.is_ascii_digit() || ch == '-')).filter(|x| !x.is_empty()).filter_map(|x| x.parse().ok()).collect();
        let corners: Vec<geom::V> = n[n.len() - 2 * (n.len() / 2 - 1)..].chunks(2).map(|p| geom::v(p[0] / 1e4, p[1] / 1e4)).collect();
        assert!(corners.len() >= 3 && corners.iter().all(|p| p.dist(c) >= r - 1e-4));
    }

    /// SMD pads of a plane net between signal pads fan out to their plane through one via, the
    /// others teeing into its wire.
    #[test]
    fn fanout() {
        let (b, open, emb) = route("testdata/fanout.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        assert!(embed::verify(&b, &emb).is_empty());
        assert_eq!(emb.wires.iter().map(|w| w.vias.len()).sum::<usize>(), 1);
    }
}
