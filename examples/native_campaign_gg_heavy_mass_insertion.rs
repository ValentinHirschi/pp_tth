//! Native one-loop closed-top internal-mass derivative D M¹_h in g g → t t̄ H
//! (HV, all 16 helicities, both colour orders), by graph class.
//!
//! Convention (`renormalization::two_loop`): D = m ∂/∂M with the internal top
//! mass M varied in every internal top line of the n_h graphs: the closed
//! top loop (denominators and numerator masses) and the open top line
//! (tree denominators and numerator masses). Held fixed: external momenta,
//! external spinors and polarizations built at the on-shell m, the unit Htt
//! and QCD couplings, μ, helicity and colour conventions.
//!
//! Graph selection: every native gg one-loop graph whose loop edges are all
//! top quarks. Classes: open-H (H on the open line: vacuum polarization and
//! three-gluon triangles) and the 20 closed-H parents (Box, Triangle(S|R1|R2),
//! Compton(R1|R2)) of `classify_parent`.
//!
//! Route A: `DiagramProjector::internal_mass_insertion` (exact Lagrange
//! numerator derivative, dotted loop slots, tree factor), reduced by the
//! native index-parametric recurrence and contracted with stored masters:
//! the published finite-ε AMF boundary at 1 TeV (through ε³) and the native
//! transported 500 GeV gg solution (through ε²). Route B1: the library's
//! independent finite-difference variation of the complete integrand at fresh
//! loop momenta in D = 5 and 7 (`check = true`). Analytic and λ-rescaled
//! controls for the open-H and both ordered Compton classes are computed by
//! `gg_heavy_mass_insertion_controls` without Symbolica.
//!
//! Graph generation, numerator fitting and rational reduction require
//! Symbolica. Use `benchmarks/with-symbolica` for this step.
//!
//! Prepare the two verified sources with the benchmark's `prepare_native.py`.
//! Usage: native_campaign_gg_heavy_mass_insertion OUT.json --inputs DIRECTORY
//! or native_campaign_gg_heavy_mass_insertion --check-inputs DIRECTORY.
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product},
    contraction::{DiagramProjector, HelicityTargets, MasterProjection, RawAmplitude},
    families::{Channel, Inventory, ScalarSector, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::{BankPoint, PublishedBoundary, SectorCatalog},
    ordered_solution::OrderedPhysicalSolution,
    two_loop::closed_higgs_three_gluon::{GluonBridge, ParentClass, classify_parent},
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    f64::consts::PI,
    fs,
    path::{Path, PathBuf},
    time::Instant,
};
use symbolica::prelude::Float;
use symbolica_amflow::ComplexFloat;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type C = C64;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const FIRST: i32 = -2;
const MANIFEST: &str = "benchmarks/renormalization/gg-heavy-mass-insertion/manifest.json";
const PARTS: [&str; 5] = ["central", "numerator", "tree", "dotted", "total"];

fn cj(z: C) -> Value {
    json!([z.re, z.im])
}
fn abs(z: C) -> f64 {
    z.re.hypot(z.im)
}
fn zero() -> C {
    C::new(0., 0.)
}

fn class_name(c: Option<ParentClass>) -> &'static str {
    match c {
        None => "open_H",
        Some(ParentClass::Box) => "box",
        Some(ParentClass::Triangle(GluonBridge::S)) => "triangle_S",
        Some(ParentClass::Triangle(GluonBridge::R1)) => "triangle_R1",
        Some(ParentClass::Triangle(GluonBridge::R2)) => "triangle_R2",
        Some(ParentClass::Compton(GluonBridge::R1)) => "compton_R1",
        Some(ParentClass::Compton(GluonBridge::R2)) => "compton_R2",
        Some(other) => panic!("unexpected closed-H class {other:?}"),
    }
}
const CLASSES: [&str; 7] = [
    "open_H",
    "box",
    "triangle_S",
    "triangle_R1",
    "triangle_R2",
    "compton_R1",
    "compton_R2",
];

struct Graph {
    name: String,
    class: &'static str,
    projector: DiagramProjector,
}

struct Event {
    name: &'static str,
    point: PhaseSpacePoint,
}

fn events() -> Result<Vec<Event>> {
    let mut out = vec![];
    for (name, file) in [
        ("authors_1tev", "squared_amplitudes_1tev.json"),
        ("archived_500gev", "squared_amplitudes_500gev.json"),
    ] {
        let doc: Value = serde_json::from_str(&fs::read_to_string(
            Path::new(ROOT).join("one_loop_squared/fixtures").join(file),
        )?)?;
        let k = &doc["kinematics"];
        let momenta: [[f64; 4]; 5] = serde_json::from_value(k["momenta"].clone())?;
        let point = PhaseSpacePoint::new(
            momenta,
            k["top_mass"].as_f64().ok_or("mt")?,
            k["higgs_mass"].as_f64().ok_or("mh")?,
        )
        .map_err(|e| e.to_string())?;
        out.push(Event { name, point });
    }
    Ok(out)
}

fn build() -> Result<(Vec<Graph>, SectorCatalog, usize, f64)> {
    let t = Instant::now();
    let diagrams = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?.diagrams;
    let routes = diagrams
        .iter()
        .map(route_diagram)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
    let mut graphs = vec![];
    for (d, r) in diagrams.iter().zip(&routes) {
        let loop_pdgs: Vec<i64> = r
            .edges
            .iter()
            .filter(|e| e.slot.is_some())
            .map(|e| e.pdg.abs())
            .collect();
        if loop_pdgs.is_empty() || !loop_pdgs.iter().all(|&p| p == 6) {
            continue;
        }
        graphs.push(Graph {
            name: d.name().to_owned(),
            class: class_name(classify_parent(r)?),
            projector: DiagramProjector::new(d, Channel::Gg).map_err(|e| format!("{}: {e}", d.name()))?,
        });
    }
    Ok((graphs, catalog, diagrams.len(), t.elapsed().as_secs_f64()))
}

/// Raw top-unit integral scale −1/(16π² mt)(e^γ μ²/mt²)^ε (as `VirtualProjection`).
fn physical_scale(mt: f64, mu2: f64, n: usize) -> Vec<f64> {
    let l = 0.577_215_664_901_532_9 + mu2.ln() - 2. * mt.ln();
    let mut s = vec![-1. / (16. * PI * PI * mt)];
    for k in 1..=n {
        s.push(s[k - 1] * l / k as f64);
    }
    s
}

struct Masters {
    source: String,
    order: Vec<ScalarSector>,
    last: i32,
    coefficients: Vec<Vec<ComplexFloat>>,
    errors: Vec<Vec<Float>>,
    seconds: f64,
}

impl Masters {
    fn published(order: &[ScalarSector], directory: &Path) -> Result<Self> {
        let t = Instant::now();
        let b = PublishedBoundary::load(directory, order, 3).map_err(|e| e.to_string())?;
        let mut coefficients = vec![];
        let mut errors = vec![];
        for power in FIRST..=3 {
            coefficients.push(b.ordered.iter().map(|s| s.coefficients[&power].clone()).collect());
            errors.push(
                b.ordered
                    .iter()
                    .map(|s| s.comparison_errors[&power].clone())
                    .collect(),
            );
        }
        Ok(Self {
            source: "published finite-ε AMF boundary at the authors' point (verified one_loop_amflow)".into(),
            order: order.to_vec(),
            last: 3,
            coefficients,
            errors,
            seconds: t.elapsed().as_secs_f64(),
        })
    }
    fn archived(path: &Path, point: &BankPoint) -> Result<Self> {
        let t = Instant::now();
        let s = OrderedPhysicalSolution::load(path)?;
        if &s.point != point {
            return Err("archived gg master solution belongs to a different chart".into());
        }
        if s.first_power != FIRST {
            return Err("archived masters must start at ε^-2".into());
        }
        Ok(Self {
            source: format!(
                "native transported gg solution ({})",
                path.strip_prefix(ROOT).unwrap_or(path).display()
            ),
            order: s.masters.clone(),
            last: s.last_power,
            coefficients: s.coefficients.clone(),
            errors: s.errors.clone(),
            seconds: t.elapsed().as_secs_f64(),
        })
    }
    fn aligned(&self, order: &[ScalarSector], last: i32) -> Result<(Vec<Vec<ComplexFloat>>, Vec<Vec<Float>>)> {
        let by: BTreeMap<_, _> = self.order.iter().enumerate().map(|(j, k)| (k, j)).collect();
        let cols = order
            .iter()
            .map(|k| by.get(k).copied().ok_or("scalar master absent from the source"))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let n = (last.min(self.last) - FIRST + 1) as usize;
        Ok((
            self.coefficients[..n]
                .iter()
                .map(|r| cols.iter().map(|&j| r[j].clone()).collect())
                .collect(),
            self.errors[..n]
                .iter()
                .map(|r| cols.iter().map(|&j| r[j].clone()).collect())
                .collect(),
        ))
    }
}

struct Projected {
    /// 2⟨B|·⟩ HV spin and colour sum, ε^FIRST..last, GeV⁻².
    interference: Vec<C>,
    abs_error: Vec<f64>,
    /// Ordered colour coefficients per helicity and order (GeV⁻¹).
    colour: Vec<Vec<[C; 3]>>,
    helicity_interference: Vec<Vec<C>>,
    below_first: f64,
    required_master_power: i32,
}

fn contract(
    w: &MasterProjection,
    m: &Masters,
    born: &GgBorn,
    mt: f64,
    mu2: f64,
    last: i32,
) -> Result<Projected> {
    let first_weight = w.first_weight_power().unwrap_or(0).min(0);
    let first_output = FIRST + first_weight;
    let required = (0..w.masters.len())
        .filter_map(|j| w.first_power_for_master(j).map(|p| last - p))
        .max()
        .unwrap_or(FIRST);
    if required > m.last {
        return Err(format!("masters through ε^{required} required, source has {}", m.last).into());
    }
    let (c, e) = m.aligned(&w.masters, required.max(FIRST))?;
    let scale = physical_scale(mt, mu2, (last - first_output) as usize);
    let raw: RawAmplitude = w.project_scaled_values(&w.masters, &c, &e, FIRST, first_output, last, &scale)?;
    let n = (last - FIRST + 1) as usize;
    let mut out = Projected {
        interference: vec![zero(); n],
        abs_error: vec![0.; n],
        colour: vec![vec![[zero(); 3]; n]; 16],
        helicity_interference: vec![vec![zero(); n]; 16],
        below_first: 0.,
        required_master_power: required,
    };
    for (j, power) in (raw.first..=last).enumerate() {
        for (h, b) in born.helicities.iter().enumerate() {
            let a = raw.coefficients[j][h];
            if power < FIRST {
                out.below_first = out.below_first.max(a.iter().map(|z| abs(*z)).fold(0., f64::max));
                continue;
            }
            let i = (power - FIRST) as usize;
            let tree = [b.amplitudes[0], b.amplitudes[1], zero()];
            let v = colour_inner_product(&tree, &GG_COLOUR_GRAM, &a) * 2.;
            out.interference[i] += v;
            out.colour[h][i] = a;
            out.helicity_interference[h][i] = v;
            for k in 0..3 {
                let mut unit = [zero(); 3];
                unit[k] = C::new(1., 0.);
                let sens = abs(colour_inner_product(&tree, &GG_COLOUR_GRAM, &unit) * 2.);
                out.abs_error[i] += sens
                    * (raw.scalar_abs_error[j][h][k]
                        + raw.projection_roundoff_estimate[j][h][k]
                        + raw.numerator_roundoff_sensitivity[j][h][k]);
            }
        }
    }
    Ok(out)
}

fn pj(p: &Projected, with_helicities: bool) -> Value {
    let mut v = json!({"first_power": FIRST, "2<B|.>_hv": p.interference.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
        "abs_error": p.abs_error, "max_amplitude_below_eps^-2": p.below_first,
        "highest_master_power_used": p.required_master_power});
    if with_helicities {
        v["per_helicity_2<B|.>"] = json!(
            p.helicity_interference
                .iter()
                .map(|r| r.iter().map(|z| cj(*z)).collect::<Vec<_>>())
                .collect::<Vec<_>>()
        );
        v["per_helicity_ordered_colour"] = json!(
            p.colour
                .iter()
                .map(|r| r
                    .iter()
                    .map(|c| c.iter().map(|z| cj(*z)).collect::<Vec<_>>())
                    .collect::<Vec<_>>())
                .collect::<Vec<_>>()
        );
    }
    v
}

fn run(out: &Path, published: &Path, archived: &Path) -> Result<()> {
    let total = Instant::now();
    let (graphs, catalog, all, setup) = build()?;
    let mut by_class: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    for g in &graphs {
        by_class.entry(g.class).or_default().push(g.name.clone());
    }
    eprintln!(
        "setup {setup:.2}s: {} closed-top graphs of {all}: {:?}",
        graphs.len(),
        by_class.iter().map(|(k, v)| (k, v.len())).collect::<Vec<_>>()
    );
    let mut report = serde_json::Map::new();
    report.insert("graphs".into(), json!({"generated_gg_one_loop": all, "closed_top": graphs.len(), "by_class": by_class, "setup_seconds": setup}));
    for ev in events()? {
        let et = Instant::now();
        let born = GgBorn::from_point(&ev.point)?;
        let mt = ev.point.top_mass();
        let bp = BankPoint::from_point(&ev.point).map_err(|e| e.to_string())?;
        let mut e = serde_json::Map::new();
        let masters = if ev.name == "authors_1tev" {
            Masters::published(&MasterProjection::new(&catalog, &ev.point, 0)?.masters, published)?
        } else {
            Masters::archived(archived, &bp)?
        };
        // Numerators with the integrand finite-difference check (route B1).
        let t = Instant::now();
        let mut targets: BTreeMap<(&str, &str), Vec<HelicityTargets>> = BTreeMap::new();
        let mut reports = vec![];
        for g in &graphs {
            let ins = g
                .projector
                .internal_mass_insertion(&ev.point, true)
                .map_err(|x| format!("{}: {x}", g.name))?;
            let mut r = serde_json::to_value(&ins.report)?;
            r["class"] = json!(g.class);
            r["numerator_holdout_scaled_error"] = json!(ins.central.check.largest_scaled_error);
            reports.push(r);
            for (part, x) in PARTS
                .iter()
                .zip([ins.central, ins.numerator, ins.tree, ins.dotted, ins.total])
            {
                targets.entry((g.class, part)).or_default().push(x);
            }
        }
        let numerator_seconds = t.elapsed().as_secs_f64();
        // Reduction and contraction at μ = m_t (and at μ² = 1 GeV² for the scale-law control).
        let mut last = masters.last.min(2);
        let mut results: BTreeMap<String, Projected> = BTreeMap::new();
        let mut reduction = serde_json::Map::new();
        let mut keys: Vec<(&str, &str)> = PARTS.iter().map(|p| ("all", *p)).collect();
        for c in CLASSES {
            if targets.contains_key(&(c, "central")) {
                keys.push((c, "central"));
                keys.push((c, "total"));
            }
        }
        for (class, part) in keys {
            let tt = Instant::now();
            loop {
                let mut w = MasterProjection::new(&catalog, &ev.point, last - FIRST)?;
                let mut count = 0;
                for ((c, p), xs) in &targets {
                    if *p == part && (class == "all" || *c == class) {
                        for x in xs {
                            w.add(x)?;
                            count += 1;
                        }
                    }
                }
                let red = tt.elapsed().as_secs_f64();
                match contract(&w, &masters, &born, mt, mt * mt, last) {
                    Ok(p) => {
                        let name = format!("{class}:{part}");
                        reduction.insert(name.clone(), json!({"graphs": count, "unique_targets": w.unique_target_count(),
                            "first_weight_power": w.first_weight_power(), "reduction_seconds": red, "last_power": last,
                            "largest_numerator_check": w.largest_numerator_check}));
                        if class == "all" && part == "total" {
                            let low = contract(&w, &masters, &born, mt, 1., last)?;
                            results.insert("all:total@mu2=1".into(), low);
                        }
                        if class == "all" && part == "central" {
                            let low = contract(&w, &masters, &born, mt, 1., last)?;
                            results.insert("all:central@mu2=1".into(), low);
                        }
                        results.insert(name, p);
                        break;
                    }
                    Err(err) if last > 0 && err.to_string().contains("required") => {
                        eprintln!("{} {class}:{part}: {err}; lowering depth", ev.name);
                        last -= 1;
                    }
                    Err(err) => return Err(err),
                }
            }
        }
        let n = (last - FIRST + 1) as usize;
        let get = |k: &str, i: usize| results[k].interference.get(i).copied().unwrap_or(zero());
        // Linearity: total = numerator + tree + dotted; classes sum to all.
        let mut lin = 0_f64;
        let mut class_sum = 0_f64;
        let mut abs_part_residual = Vec::new();
        for i in 0..n {
            let parts = get("all:numerator", i) + get("all:tree", i) + get("all:dotted", i);
            abs_part_residual.push(abs(parts - get("all:total", i)));
            lin = lin.max(abs(parts - get("all:total", i)) / abs(get("all:total", i)).max(1e-300));
            let mut s = zero();
            for c in CLASSES {
                if results.contains_key(&format!("{c}:total")) {
                    s += get(&format!("{c}:total"), i);
                }
            }
            class_sum = class_sum.max(abs(s - get("all:total", i)) / abs(get("all:total", i)).max(1e-300));
        }
        // Scale law of the bare one-loop amplitude: X(μ²=1) = (1/μ²)^ε X(μ).
        let scale_law = |key: &str| -> f64 {
            let a = &results[key].interference;
            let b = &results[&format!("{key}@mu2=1")].interference;
            let l = -(mt * mt).ln();
            let mut worst = 0_f64;
            for i in 0..n {
                let mut x = zero();
                let mut f = 1.;
                for k in 0..=i {
                    if k > 0 {
                        f *= l / k as f64;
                    }
                    x += a[i - k] * f;
                }
                worst = worst.max(abs(x - b[i]) / (abs(b[i]) + results[key].abs_error[i]).max(1e-300));
            }
            worst
        };
        let mut worst = BTreeMap::<&str, f64>::new();
        for r in &reports {
            for k in [
                "largest_scaled_error",
                "largest_scaled_error_central",
                "largest_step_difference",
            ] {
                let v = r["integrand_check"][k].as_f64().unwrap_or(f64::NAN);
                let s = worst.entry(k).or_default();
                *s = s.max(v);
            }
            for k in ["numerator_degree_residual", "numerator_holdout_scaled_error"] {
                let v = r[k].as_f64().unwrap_or(f64::NAN);
                let s = worst.entry(k).or_default();
                *s = s.max(v);
            }
        }
        let poles: Vec<f64> = (0..2usize).map(|i| abs(get("all:total", i))).collect();
        e.insert("top_mass".into(), json!(mt));
        e.insert("mu_squared".into(), json!(mt * mt));
        e.insert("momenta".into(), json!(ev.point.momenta()));
        e.insert(
            "helicity_labels".into(),
            json!(born.helicities.iter().map(|h| h.helicities).collect::<Vec<_>>()),
        );
        e.insert("born_spin_colour_sum".into(), json!(born.spin_colour_sum));
        e.insert("born_2BB_hv".into(), json!(2. * born.spin_colour_sum));
        e.insert("masters".into(), json!({"source": masters.source, "last_power": masters.last, "count": masters.order.len(), "load_seconds": masters.seconds}));
        e.insert("output_last_power".into(), json!(last));
        e.insert(
            "projections".into(),
            Value::Object(
                results
                    .iter()
                    .map(|(k, p)| {
                        (
                            k.clone(),
                            pj(p, k == "all:total" || k == "all:central" || k.ends_with(":total")),
                        )
                    })
                    .collect(),
            ),
        );
        e.insert(
            "checks".into(),
            json!({
                "D_M1h_pole_magnitudes_eps-2_eps-1": poles,
                "D_M1h_pole_abs_errors": [results["all:total"].abs_error[0], results["all:total"].abs_error[1]],
                "linearity_total_vs_parts_rel": lin,
                "linearity_total_vs_parts_absolute_by_power": abs_part_residual,
                "classes_sum_to_all_rel": class_sum,
                "scale_law_central_over_err_or_value": scale_law("all:central"),
                "scale_law_total_over_err_or_value": scale_law("all:total"),
                "integrand_route_b1_worst": worst,
            }),
        );
        e.insert("graph_reports".into(), json!(reports));
        e.insert("reduction".into(), Value::Object(reduction));
        e.insert("seconds".into(), json!({"numerators_with_integrand_checks": numerator_seconds, "event_total": et.elapsed().as_secs_f64()}));
        eprintln!(
            "{}: D M1_h {:?} ({:.1}s)",
            ev.name,
            results["all:total"].interference,
            et.elapsed().as_secs_f64()
        );
        report.insert(ev.name.into(), Value::Object(e));
    }
    report.insert("total_seconds".into(), json!(total.elapsed().as_secs_f64()));
    fs::write(out, serde_json::to_string_pretty(&Value::Object(report))?)?;
    Ok(())
}

fn verified_inputs(directory: &str) -> Result<(PathBuf, PathBuf)> {
    let manifest: Value = serde_json::from_slice(&fs::read(Path::new(ROOT).join(MANIFEST))?)?;
    let published = Path::new(directory).join("one_loop_amflow");
    let archived = Path::new(directory).join("archived-gg.json");
    let check = |path: &Path, expected: &Value| -> Result<()> {
        let actual = format!("{:x}", Sha256::digest(fs::read(path)?));
        if expected.as_str() != Some(&actual) {
            return Err(format!("fixed-event input hash mismatch: {}", path.display()).into());
        }
        Ok(())
    };
    for name in ["calc.wl", "config", "results"] {
        check(
            &published.join(name),
            &manifest["originals_sha256"][format!("checks/authors-amf-point/{name}")],
        )?;
    }
    check(&archived, &manifest["native_prepared_solution_sha256"])?;
    Ok((published, archived))
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [flag, directory] if flag == "--check-inputs" => {
            let (_, archived) = verified_inputs(directory)?;
            let solution = OrderedPhysicalSolution::load(archived)?;
            let archived_point = events()?.into_iter().find(|ev| ev.name == "archived_500gev").ok_or("archived event")?;
            let expected = BankPoint::from_point(&archived_point.point).map_err(|e| e.to_string())?;
            if solution.point != expected || solution.channel.as_deref() != Some("gg") || solution.masters.len() != 82
                || (solution.first_power, solution.last_power) != (-2, 2) {
                return Err("wrong archived gg master chart, channel or depth".into());
            }
            println!("Verified the published measurements and 82 ordered gg masters through epsilon^2.");
            Ok(())
        }
        [out, flag, directory] if flag == "--inputs" => {
            let (published, archived) = verified_inputs(directory)?;
            run(Path::new(out), &published, &archived)
        }
        _ => Err("usage: native_campaign_gg_heavy_mass_insertion OUT.json --inputs DIRECTORY | --check-inputs DIRECTORY".into()),
    }
}
