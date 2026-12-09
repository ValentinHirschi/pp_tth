//! PRIVATE DIAGNOSTIC: held-out numerator refits of the undisplaced closed-top
//! one-loop amplitude M1,h and their propagation through
//! V = 2<B|M1,h> (HV, 16 helicities, SU(3) colour sum) at both native events.
//!
//! Same kinematics, ordered colour basis, Born, masters and native contraction
//! as `examples/native_campaign_gg_heavy_mass_insertion.rs` (central part only).
//! Only the numerator sampling varies, selected with `set_holdout_variant`.
//!
//! usage: v2_holdout OUT.json --inputs DIR --variants VARIANTS.json [--events a,b]
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product},
    contraction::{
        DiagramProjector, GraphContraction, HelicityTargets, HoldoutVariant, MasterProjection, RawAmplitude,
        set_holdout_variant,
    },
    families::{Channel, Inventory, ScalarSector, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::{BankPoint, PublishedBoundary, SectorCatalog},
    ordered_solution::OrderedPhysicalSolution,
    two_loop::closed_higgs_three_gluon::{GluonBridge, ParentClass, classify_parent},
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, f64::consts::PI, fs, path::Path, time::Instant};
use symbolica::prelude::Float;
use symbolica_amflow::ComplexFloat;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type C = C64;
const FIRST: i32 = -2;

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

struct Event {
    name: String,
    point: PhaseSpacePoint,
}

fn events(root: &Path) -> Result<Vec<Event>> {
    let mut out = vec![];
    for (name, file) in [
        ("authors_1tev", "squared_amplitudes_1tev.json"),
        ("archived_500gev", "squared_amplitudes_500gev.json"),
    ] {
        let doc: Value =
            serde_json::from_str(&fs::read_to_string(root.join("one_loop_squared/fixtures").join(file))?)?;
        let k = &doc["kinematics"];
        let momenta: [[f64; 4]; 5] = serde_json::from_value(k["momenta"].clone())?;
        let point = PhaseSpacePoint::new(
            momenta,
            k["top_mass"].as_f64().ok_or("mt")?,
            k["higgs_mass"].as_f64().ok_or("mh")?,
        )
        .map_err(|e| e.to_string())?;
        out.push(Event { name: name.into(), point });
    }
    Ok(out)
}

fn physical_scale(mt: f64, mu2: f64, n: usize) -> Vec<f64> {
    let l = 0.577_215_664_901_532_9 + mu2.ln() - 2. * mt.ln();
    let mut s = vec![-1. / (16. * PI * PI * mt)];
    for k in 1..=n {
        s.push(s[k - 1] * l / k as f64);
    }
    s
}

struct Masters {
    order: Vec<ScalarSector>,
    last: i32,
    coefficients: Vec<Vec<ComplexFloat>>,
    errors: Vec<Vec<Float>>,
}

impl Masters {
    fn published(order: &[ScalarSector], directory: &Path) -> Result<Self> {
        let b = PublishedBoundary::load(directory, order, 3).map_err(|e| e.to_string())?;
        let mut coefficients = vec![];
        let mut errors = vec![];
        for power in FIRST..=3 {
            coefficients.push(b.ordered.iter().map(|s| s.coefficients[&power].clone()).collect());
            errors.push(b.ordered.iter().map(|s| s.comparison_errors[&power].clone()).collect());
        }
        Ok(Self { order: order.to_vec(), last: 3, coefficients, errors })
    }
    fn archived(path: &Path, point: &BankPoint) -> Result<Self> {
        let s = OrderedPhysicalSolution::load(path)?;
        if &s.point != point || s.first_power != FIRST {
            return Err("archived gg master solution chart/depth mismatch".into());
        }
        Ok(Self { order: s.masters.clone(), last: s.last_power, coefficients: s.coefficients.clone(), errors: s.errors.clone() })
    }
    fn aligned(&self, order: &[ScalarSector], last: i32) -> Result<(Vec<Vec<ComplexFloat>>, Vec<Vec<Float>>)> {
        let by: BTreeMap<_, _> = self.order.iter().enumerate().map(|(j, k)| (k, j)).collect();
        let cols = order
            .iter()
            .map(|k| by.get(k).copied().ok_or("scalar master absent from the source"))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let n = (last.min(self.last) - FIRST + 1) as usize;
        Ok((
            self.coefficients[..n].iter().map(|r| cols.iter().map(|&j| r[j].clone()).collect()).collect(),
            self.errors[..n].iter().map(|r| cols.iter().map(|&j| r[j].clone()).collect()).collect(),
        ))
    }
}

struct Projected {
    interference: Vec<C>,
    abs_error: Vec<f64>,
    /// Components of abs_error: scalar, projection roundoff, one-ulp numerator.
    components: [Vec<f64>; 3],
    helicity: Vec<Vec<C>>,
    colour: Vec<Vec<[C; 3]>>,
}

/// Identical arithmetic to the native driver's `contract`.
fn contract(w: &MasterProjection, m: &Masters, born: &GgBorn, mt: f64, mu2: f64, last: i32) -> Result<Projected> {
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
        components: [vec![0.; n], vec![0.; n], vec![0.; n]],
        helicity: vec![vec![zero(); n]; 16],
        colour: vec![vec![[zero(); 3]; n]; 16],
    };
    for (j, power) in (raw.first..=last).enumerate() {
        for (h, b) in born.helicities.iter().enumerate() {
            let a = raw.coefficients[j][h];
            if power < FIRST {
                continue;
            }
            let i = (power - FIRST) as usize;
            let tree = [b.amplitudes[0], b.amplitudes[1], zero()];
            let v = colour_inner_product(&tree, &GG_COLOUR_GRAM, &a) * 2.;
            out.interference[i] += v;
            out.helicity[h][i] = v;
            out.colour[h][i] = a;
            for k in 0..3 {
                let mut unit = [zero(); 3];
                unit[k] = C::new(1., 0.);
                let sens = abs(colour_inner_product(&tree, &GG_COLOUR_GRAM, &unit) * 2.);
                out.abs_error[i] += sens
                    * (raw.scalar_abs_error[j][h][k]
                        + raw.projection_roundoff_estimate[j][h][k]
                        + raw.numerator_roundoff_sensitivity[j][h][k]);
                out.components[0][i] += sens * raw.scalar_abs_error[j][h][k];
                out.components[1][i] += sens * raw.projection_roundoff_estimate[j][h][k];
                out.components[2][i] += sens * raw.numerator_roundoff_sensitivity[j][h][k];
            }
        }
    }
    Ok(out)
}

fn project(
    catalog: &SectorCatalog,
    point: &PhaseSpacePoint,
    targets: &[&HelicityTargets],
    masters: &Masters,
    born: &GgBorn,
) -> Result<(Projected, Projected, f64)> {
    let t = Instant::now();
    let mt = point.top_mass();
    let last = masters.last.min(2);
    let mut w = MasterProjection::new(catalog, point, last - FIRST)?;
    for x in targets {
        w.add(x)?;
    }
    let a = contract(&w, masters, born, mt, mt * mt, last)?;
    let b = contract(&w, masters, born, mt, 1., last)?;
    Ok((a, b, t.elapsed().as_secs_f64()))
}

fn pj(p: &Projected, detail: bool) -> Value {
    let mut v = json!({
        "V": p.interference.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
        "abs_error": p.abs_error,
        "abs_error_components": {"scalar": p.components[0], "projection_roundoff": p.components[1], "numerator_one_ulp": p.components[2]},
    });
    if detail {
        v["per_helicity"] = json!(p.helicity.iter().map(|r| r.iter().map(|z| cj(*z)).collect::<Vec<_>>()).collect::<Vec<_>>());
        v["colour_eps2"] = json!(p.colour.iter().map(|r| r[r.len() - 1].iter().map(|z| cj(*z)).collect::<Vec<_>>()).collect::<Vec<_>>());
    }
    v
}

/// splitmix64 in [0,1)
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

type Terms = BTreeMap<Vec<i16>, ([[C; 3]; 16], [[C; 3]; 16])>;

fn terms_of(t: &HelicityTargets) -> Terms {
    t.terms.iter().map(|(k, c)| (k.clone(), (c.at_four, c.epsilon))).collect()
}

fn coefficient_difference(a: &Terms, b: &Terms) -> Value {
    let zero_rows = [[zero(); 3]; 16];
    let norm = |r: &[[C; 3]; 16]| r.iter().flatten().map(|z| abs(*z)).fold(0., f64::max);
    let (mut s4, mut se, mut d4, mut de) = (0f64, 0f64, 0f64, 0f64);
    let mut only_a = 0;
    let mut only_b = 0;
    for (k, (x4, xe)) in a {
        s4 = s4.max(norm(x4));
        se = se.max(norm(xe));
        let (y4, ye) = b.get(k).copied().unwrap_or_else(|| {
            only_a += 1;
            (zero_rows, zero_rows)
        });
        for (p, q) in x4.iter().flatten().zip(y4.iter().flatten()) {
            d4 = d4.max(abs(*p - *q));
        }
        for (p, q) in xe.iter().flatten().zip(ye.iter().flatten()) {
            de = de.max(abs(*p - *q));
        }
    }
    for (k, (y4, ye)) in b {
        if !a.contains_key(k) {
            only_b += 1;
            d4 = d4.max(norm(y4));
            de = de.max(norm(ye));
        }
    }
    json!({"max_abs_at_four": d4, "max_abs_epsilon": de, "scale_at_four": s4, "scale_epsilon": se,
           "rel_at_four": d4 / s4.max(f64::MIN_POSITIVE), "rel_epsilon": de / se.max(f64::MIN_POSITIVE),
           "keys_only_native": only_a, "keys_only_variant": only_b})
}

fn top_units(p: &PhaseSpacePoint) -> Result<PhaseSpacePoint> {
    let m = p.top_mass();
    Ok(PhaseSpacePoint::new(p.momenta().map(|v| v.map(|x| x / m)), 1., p.higgs_mass() / m).map_err(|e| e.to_string())?)
}

fn variant_of(v: &Value) -> Result<HoldoutVariant> {
    let mut out = HoldoutVariant::NATIVE;
    if let Some(x) = v.get("node_shift") { out.node_shift = x.as_f64().ok_or("node_shift")?; }
    if let Some(x) = v.get("mu2_shift") { out.mu2_shift = x.as_f64().ok_or("mu2_shift")?; }
    if let Some(x) = v.get("node_scale") { out.node_scale = x.as_f64().ok_or("node_scale")?; }
    if let Some(x) = v.get("eps_scale") { out.eps_scale = x.as_f64().ok_or("eps_scale")?; }
    if let Some(x) = v.get("sample_ulp_seed") { out.sample_ulp_seed = x.as_u64().ok_or("seed")?; }
    if let Some(x) = v.get("dims") { out.dims = serde_json::from_value(x.clone())?; }
    Ok(out)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 5 || args[1] != "--inputs" || args[3] != "--variants" {
        return Err("usage: v2_holdout OUT.json --inputs DIR --variants VARIANTS.json [--events a,b] [--root REPO]".into());
    }
    let out = Path::new(&args[0]);
    let dir = Path::new(&args[2]);
    let spec: Value = serde_json::from_slice(&fs::read(&args[4])?)?;
    let mut only: Option<Vec<String>> = None;
    let mut root = Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf();
    let mut i = 5;
    while i + 1 < args.len() {
        match args[i].as_str() {
            "--events" => only = Some(args[i + 1].split(',').map(String::from).collect()),
            "--root" => root = Path::new(&args[i + 1]).to_path_buf(),
            _ => return Err("unknown flag".into()),
        }
        i += 2;
    }
    let total = Instant::now();
    let diagrams = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?.diagrams;
    let routes = diagrams.iter().map(route_diagram).collect::<std::result::Result<Vec<_>, _>>()?;
    let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
    let mut selected = vec![];
    for (idx, r) in routes.iter().enumerate() {
        let loop_pdgs: Vec<i64> = r.edges.iter().filter(|e| e.slot.is_some()).map(|e| e.pdg.abs()).collect();
        if !loop_pdgs.is_empty() && loop_pdgs.iter().all(|&p| p == 6) {
            selected.push((idx, diagrams[idx].name().to_owned(), class_name(classify_parent(r)?)));
        }
    }
    eprintln!("{} closed-top graphs of {}", selected.len(), diagrams.len());
    let evs: Vec<Event> = events(&root)?
        .into_iter()
        .filter(|e| only.as_ref().is_none_or(|o| o.contains(&e.name)))
        .collect();
    let mut masters = BTreeMap::new();
    let mut borns = BTreeMap::new();
    for ev in &evs {
        let m = if ev.name == "authors_1tev" {
            Masters::published(&MasterProjection::new(&catalog, &ev.point, 0)?.masters, &dir.join("one_loop_amflow"))?
        } else {
            Masters::archived(&dir.join("archived-gg.json"), &BankPoint::from_point(&ev.point).map_err(|e| e.to_string())?)?
        };
        masters.insert(ev.name.clone(), m);
        borns.insert(ev.name.clone(), GgBorn::from_point(&ev.point)?);
    }
    let mut native_terms: BTreeMap<(String, String), Terms> = BTreeMap::new();
    let mut report = serde_json::Map::new();
    let mut variants_out = vec![];
    for var in spec["variants"].as_array().ok_or("variants")? {
        let name = var["name"].as_str().ok_or("name")?.to_string();
        let cfg = variant_of(var)?;
        let holdouts = var.get("numerator_holdouts").and_then(|x| x.as_u64()).unwrap_or(0) as usize;
        let holdout_dims: Vec<usize> = var
            .get("holdout_dims")
            .map(|x| serde_json::from_value(x.clone()))
            .transpose()?
            .unwrap_or_else(|| vec![5, 6, 7, 8, 9]);
        let per_graph = var.get("per_graph").and_then(|x| x.as_bool()).unwrap_or(true);
        set_holdout_variant(cfg);
        let vt = Instant::now();
        let projectors = selected
            .iter()
            .map(|(idx, n, _)| DiagramProjector::new(&diagrams[*idx], Channel::Gg).map_err(|e| format!("{n}: {e}")))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let setup = vt.elapsed().as_secs_f64();
        let mut ev_out = serde_json::Map::new();
        for ev in &evs {
            let et = Instant::now();
            let born = &borns[&ev.name];
            let m = &masters[&ev.name];
            let ptop = top_units(&ev.point)?;
            let mut targets = vec![];
            let mut graphs = serde_json::Map::new();
            let ft = Instant::now();
            for ((idx, gname, class), proj) in selected.iter().zip(&projectors) {
                let t = proj.at(&ev.point).map_err(|e| format!("{gname}: {e}"))?;
                let terms = terms_of(&t);
                let key = (ev.name.clone(), gname.clone());
                let diff = if name == "native" {
                    native_terms.insert(key, terms);
                    Value::Null
                } else if let Some(n) = native_terms.get(&key) {
                    coefficient_difference(n, &terms)
                } else {
                    Value::Null
                };
                let mut g = json!({
                    "class": class,
                    "terms": t.terms.len(),
                    "fit_rank": t.check.rank,
                    "training_sites": t.check.training_points_per_dimension,
                    "builtin_holdout_points": t.check.held_out_points,
                    "builtin_holdout_scaled_error": t.check.largest_scaled_error,
                    "builtin_holdout_cartesian_error": t.check.largest_cartesian_error,
                    "condition": t.check.condition,
                    "coefficients_vs_native": diff,
                });
                if holdouts > 0 {
                    // Off-training numerator comparisons on a distinct contraction route
                    // (GraphContraction::evaluate) at random loop momenta, with mu^2 spread
                    // over all extra-dimensional components.
                    let mut rng = Rng(0x5EED_0000 ^ (*idx as u64) << 20 ^ ev.name.len() as u64);
                    let mut rows = vec![];
                    for &d in &holdout_dims {
                        let direct = GraphContraction::new(&diagrams[*idx], Channel::Gg, d).map_err(|e| format!("{gname} D{d}: {e}"))?;
                        for _ in 0..holdouts {
                            let mut k = vec![0.; d];
                            for c in k.iter_mut().take(4) {
                                *c = 3. * rng.next() - 1.5;
                            }
                            let mu2 = 2. * rng.next();
                            if d > 4 {
                                let mut dirn: Vec<f64> = (4..d).map(|_| rng.next() - 0.5).collect();
                                let nrm = dirn.iter().map(|x| x * x).sum::<f64>().sqrt();
                                for (j, x) in dirn.iter_mut().enumerate() {
                                    k[4 + j] = *x / nrm * mu2.sqrt();
                                }
                            }
                            let reference = match direct.evaluate(&ptop, &k) {
                                Ok(r) => r,
                                Err(e) => { rows.push(json!({"D": d, "error": e})); continue; }
                            };
                            let predicted = t.at_numerator(&ptop, &k, d)?;
                            let scale = reference.iter().flatten().map(|v| abs(*v)).fold(f64::MIN_POSITIVE, f64::max);
                            let err = reference.iter().flatten().zip(predicted.iter().flatten()).map(|(a, b)| abs(*a - *b)).fold(0., f64::max);
                            rows.push(json!({"D": d, "k": k, "scaled_error": err / scale, "abs_error": err, "scale": scale}));
                        }
                    }
                    g["numerator_holdouts"] = json!(rows);
                }
                if per_graph {
                    let (a, b, secs) = project(&catalog, &ev.point, &[&t], m, born)?;
                    g["mu_mt"] = pj(&a, true);
                    g["mu2_1"] = pj(&b, true);
                    g["projection_seconds"] = json!(secs);
                }
                graphs.insert(gname.clone(), g);
                targets.push(t);
            }
            let fit_seconds = ft.elapsed().as_secs_f64();
            // Native driver order: BTreeMap keyed by (class, part), graphs in generation order within a class.
            let mut order: Vec<usize> = (0..targets.len()).collect();
            order.sort_by_key(|&i| selected[i].2);
            let refs: Vec<&HelicityTargets> = order.iter().map(|&i| &targets[i]).collect();
            let (a, b, secs) = project(&catalog, &ev.point, &refs, m, born)?;
            eprintln!("{name} {}: V2(mt)={:?} V2(1)={:?} {:.1}s", ev.name, a.interference[4], b.interference[4], et.elapsed().as_secs_f64());
            ev_out.insert(ev.name.clone(), json!({
                "top_mass": ev.point.top_mass(),
                "born_spin_colour_sum": born.spin_colour_sum,
                "born_helicity_amplitudes": born.helicities.iter().map(|h| json!({"helicities": h.helicities, "amplitudes": [cj(h.amplitudes[0]), cj(h.amplitudes[1])]})).collect::<Vec<_>>(),
                "all": {"mu_mt": pj(&a, true), "mu2_1": pj(&b, true), "projection_seconds": secs},
                "graphs": graphs,
                "seconds": {"fits_holdouts_and_graph_projections": fit_seconds, "event_total": et.elapsed().as_secs_f64()},
            }));
        }
        variants_out.push(json!({"name": name, "config": var, "resolved": format!("{cfg:?}"),
            "projector_setup_seconds": setup, "seconds": vt.elapsed().as_secs_f64(), "events": ev_out}));
    }
    set_holdout_variant(HoldoutVariant::NATIVE);
    report.insert("schema".into(), json!("private.gg_hv_heavy_v2_numerator_holdout.run/1"));
    report.insert("graphs".into(), json!(selected.iter().map(|(_, n, c)| json!([n, c])).collect::<Vec<_>>()));
    report.insert("variants".into(), json!(variants_out));
    report.insert("total_seconds".into(), json!(total.elapsed().as_secs_f64()));
    fs::write(out, serde_json::to_string(&Value::Object(report))?)?;
    Ok(())
}
