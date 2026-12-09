//! Native one-loop gauge mass insertion D M¹_gauge in q q̄ → t t̄ H (HV) and the
//! two-loop gauge-monomial UV addition it completes.
//!
//! Convention (`renormalization::two_loop`): D = m ∂/∂M with the internal top
//! mass M = m(1+δ) varied in every internal top line (fermion numerators, loop
//! denominators, tree denominators). External momenta, external spinors built
//! at the on-shell m, the unit Htt and QCD couplings, μ, helicity and colour
//! conventions are fixed. D is the δ¹ Taylor coefficient of the integrand,
//! i.e. explicit numerator and squared-propagator mass insertions in the same
//! on-shell integral families (library `DiagramProjector::internal_mass_insertion`).
//!
//! The bare gauge piece is selected by graph content: every native one-loop
//! graph whose loop is not a closed quark loop. Closed light loops (n_l) and
//! closed top loops (n_h) are evaluated separately with the same machinery.
//!
//! Routes and checks:
//!  * A: exact Lagrange numerator derivative + dotted top slots + tree factor,
//!    reduced by the native index-parametric IBP recurrence (`CommonBank`).
//!  * B1 (integrand): independent finite-difference variation of the complete
//!    graph integrand at fresh loop momenta, D = 5 and 7 (library check).
//!  * B2 (reduction): a strict RustRed finite-field Laporta table of every signed
//!    D target at each event, plus row-by-row exact comparison.
//!  * B3 (closed-top control): the same insertion applied to the n_h graphs is
//!    compared with the archived independent λ-variation D M¹_h (fresh
//!    Feynman-parameter masters at rescaled internal mass. The 500 GeV
//!    stencil stays on the above-threshold side).
//!  * Central: native gauge/light/heavy M¹ vs the archived fixture split.
//!
//! usage:
//!   native_campaign_gauge_mass_insertion run OUT.json PRIOR.json ONE_LOOP_AMFLOW ARCHIVED_MASTERS.json TABLE_1TEV.json TABLE_500GEV.json
//!   native_campaign_gauge_mass_insertion manifest EVENT OUT.json
//!   EVENT = authors_1tev | archived_500gev
use pp_tth::{
    amplitude::{C64, QqBorn},
    contraction::{
        DiagramProjector, HelicityTargets, MasterProjection, MissingTableRows, PointReductionTable,
        RawAmplitude,
    },
    families::{Channel, Inventory, ScalarSector, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::{BankPoint, PublishedBoundary, SectorCatalog},
    numerator::Coordinate,
    ordered_solution::OrderedPhysicalSolution,
    renormalization::two_loop::{
        Kind, Laurent, MONOMIALS, Monomial, NATIVE_LOOP, TwoLoopUvScheme, UvProjection,
    },
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, f64::consts::PI, fs, path::Path, time::Instant};
use symbolica::prelude::Float;
use symbolica_amflow::{ComplexFloat, Precision};
#[allow(dead_code)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type C = C64;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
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

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Content {
    Gauge,
    Light,
    Heavy,
}

struct Graph {
    name: String,
    content: Content,
    projector: DiagramProjector,
}

struct Event {
    name: &'static str,
    point: PhaseSpacePoint,
    mu2: f64,
}

fn events() -> Result<Vec<Event>> {
    let mut out = vec![];
    for (name, file) in [
        ("authors_1tev", "squared_amplitudes_1tev.json"),
        ("archived_500gev", "squared_amplitudes_500gev.json"),
    ] {
        let path = Path::new(ROOT).join("one_loop_squared/fixtures").join(file);
        let doc: Value = serde_json::from_str(&fs::read_to_string(&path)?)?;
        let k = &doc["kinematics"];
        let momenta: [[f64; 4]; 5] = serde_json::from_value(k["momenta"].clone())?;
        let point = PhaseSpacePoint::new(
            momenta,
            k["top_mass"].as_f64().ok_or("mt")?,
            k["higgs_mass"].as_f64().ok_or("mh")?,
        )
        .map_err(|e| e.to_string())?;
        out.push(Event {
            name,
            point,
            mu2: k["mu_squared"].as_f64().ok_or("mu2")?,
        });
    }
    Ok(out)
}

/// Closed quark loop: every loop edge is a quark. Heavy if it is the top.
fn classify(diagram: &feynkit_graph::FeynmanDiagram) -> Result<Content> {
    let r = route_diagram(diagram)?;
    let loop_pdgs: Vec<i64> = r
        .edges
        .iter()
        .filter(|e| e.slot.is_some())
        .map(|e| e.pdg.abs())
        .collect();
    if loop_pdgs.is_empty() {
        return Err("one-loop graph without loop edges".into());
    }
    Ok(if loop_pdgs.iter().all(|p| (1..=6).contains(p)) {
        if loop_pdgs.iter().all(|&p| p == 6) {
            Content::Heavy
        } else if loop_pdgs.iter().all(|&p| p < 6) {
            Content::Light
        } else {
            return Err("mixed closed quark loop".into());
        }
    } else {
        Content::Gauge
    })
}

/// Physical scale of the raw top-unit integral: −1/(16π² mt) (e^γ μ²/mt²)^ε,
/// exactly as `VirtualProjection::physical_scale`.
fn physical_scale(mt: f64, mu2: f64, n: usize) -> Vec<f64> {
    let log_scale = 0.577_215_664_901_532_9 + mu2.ln() - 2. * mt.ln();
    let mut scale = vec![-1. / (16. * PI * PI * mt)];
    for k in 1..=n {
        scale.push(scale[k - 1] * log_scale / k as f64);
    }
    scale
}

/// Ordered scalar coefficients [power − FIRST][column] with absolute errors.
struct Masters {
    source: String,
    order: Vec<ScalarSector>,
    last: i32,
    coefficients: Vec<Vec<ComplexFloat>>,
    errors: Vec<Vec<Float>>,
    // Only elementary epsilon^3 cells supplement the rectangular transported bank.
    elementary: BTreeMap<usize, (ComplexFloat, Float)>,
    seconds: f64,
    provenance: Value,
}

impl Masters {
    fn published(directory: &Path, order: &[ScalarSector]) -> Result<Self> {
        let t = Instant::now();
        for (name, expected) in [
            (
                "calc.wl",
                "707cee2bd37a045b1f4bf8166c17b8dabd094d094d6a1b1ff8f582eb75634e98",
            ),
            (
                "config",
                "a9d3d7f9a4f0fb16c3de3db853dbf9c797408d6c0229cc47fe102b55024f667c",
            ),
            (
                "results",
                "73c95118b0c3c38257227be57857bf76d55e948b3820b8b145c9c391b2b5aeef",
            ),
        ] {
            if format!("{:x}", Sha256::digest(fs::read(directory.join(name))?)) != expected {
                return Err(format!("published ancillary checksum differs for {name}").into());
            }
        }
        let b = PublishedBoundary::load(directory, order, 3).map_err(|e| e.to_string())?;
        let mut coefficients = vec![];
        let mut errors = vec![];
        for power in FIRST..=3 {
            coefficients.push(
                b.ordered
                    .iter()
                    .map(|s| s.coefficients[&power].clone())
                    .collect(),
            );
            errors.push(
                b.ordered
                    .iter()
                    .map(|s| s.comparison_errors[&power].clone())
                    .collect(),
            );
        }
        let digits: Vec<_> = b.ordered.iter().map(|s| s.verified_digits).collect();
        Ok(Self {
            source: "Buccioni et al. finite-epsilon AMFlow measurements at their exact ancillary point (exact anchor, no transport)".into(),
            order: order.to_vec(),
            last: 3,
            coefficients,
            errors,
            elementary: BTreeMap::new(),
            seconds: t.elapsed().as_secs_f64(),
            provenance: json!({"verified_digits_by_column": digits, "fit_report": b.report}),
        })
    }

    fn archived(path: &Path, point: &BankPoint) -> Result<Self> {
        let t = Instant::now();
        let data = fs::read(path)?;
        let digest = format!("{:x}", Sha256::digest(&data));
        // Original transport file, or the canonical JSON member extracted from the tracked archive.
        if digest != "cc99b968ba993da38241b9fd8992d6108e292c54e1ece8c5b02b68381ce69bf2"
            && digest != "8f299de304c059f449b46baa051f21ee7a3dd20f7b3bdeb11e53e1832b1192ec"
        {
            return Err("archived quark-channel scalar solution checksum differs".into());
        }
        let s = OrderedPhysicalSolution::read(data.as_slice())?;
        if s.channel.as_deref() != Some("qqbar") || s.event.as_deref() != Some("archived") {
            return Err("expected the archived quark-channel master solution".into());
        }
        if &s.point != point {
            return Err("archived master solution belongs to a different exact chart".into());
        }
        if s.first_power != FIRST {
            return Err("archived masters must start at epsilon^-2".into());
        }
        let raw: Value = serde_json::from_slice(&data)?;
        let oracle = Path::new(ROOT).join("benchmarks/oracle");
        let sha = format!(
            "{:x}",
            Sha256::digest(fs::read(oracle.join("ordered_elementary_positive.csv"))?)
        );
        if sha != "a0169617162ce0db8a7ed53e6090c841df5de46b4b50ce0b69baf6cc4f35b536"
            || s.last_power != 2
        {
            return Err("unexpected elementary supplement or transport depth".into());
        }
        let bank = ordered_scalar_bank::OrderedBank::load(&oracle)?
            .series("archived", "qqbar", &s.masters)?;
        let mut elementary = BTreeMap::new();
        for (j, key) in s
            .masters
            .iter()
            .enumerate()
            .filter(|(_, k)| k.masses.len() <= 2)
        {
            let v = bank[j]
                .coefficients
                .get(&3)
                .ok_or("missing elementary epsilon^3 value")?;
            let e = bank[j]
                .comparison_errors
                .get(&3)
                .ok_or("missing elementary epsilon^3 uncertainty")?;
            elementary.insert(j, (v.clone(), e.clone()));
            if key.masses.is_empty() {
                return Err("empty scalar master".into());
            }
        }
        if elementary.len() != 11 {
            return Err("expected eleven elementary qqbar columns".into());
        }
        let elementary_columns: Vec<_> = elementary.keys().copied().collect();
        Ok(Self {
            source: "native mass-ray RustFlow transport of the Buccioni boundary".into(),
            order: s.masters.clone(),
            last: s.last_power,
            coefficients: s.coefficients.clone(),
            errors: s.errors.clone(),
            elementary,
            seconds: t.elapsed().as_secs_f64(),
            provenance: json!({"verified_digits": s.verified_digits, "accepted_charts": s.accepted_charts,
                "construction_seconds": raw["construction_seconds"], "boundary_and_kernel_seconds": raw["boundary_and_kernel_seconds"],
                "transport_seconds": raw["transport_seconds"], "elementary_eps3": {"sha256": sha, "columns": elementary_columns, "path": "benchmarks/oracle/ordered_elementary_positive.csv"}}),
        })
    }

    /// Preserve every transported cell. Supply higher cells only where the actual
    /// reduced valuation demands them. No unknown coefficient is substituted.
    fn aligned(
        &self,
        order: &[ScalarSector],
        needed: &[Option<i32>],
    ) -> Result<(Vec<Vec<ComplexFloat>>, Vec<Vec<Float>>)> {
        let by: BTreeMap<_, _> = self.order.iter().enumerate().map(|(j, k)| (k, j)).collect();
        let cols: Vec<usize> = order
            .iter()
            .map(|k| {
                by.get(k)
                    .copied()
                    .ok_or("scalar master absent from the source")
            })
            .collect::<std::result::Result<_, _>>()?;
        let high = needed
            .iter()
            .flatten()
            .copied()
            .max()
            .unwrap_or(FIRST)
            .max(FIRST);
        let prec = Precision::decimal(32).map_err(|e| e.to_string())?;
        let mut values = Vec::new();
        let mut errors = Vec::new();
        for power in FIRST..=high {
            let mut v = Vec::new();
            let mut e = Vec::new();
            for (&j, &demand) in cols.iter().zip(needed) {
                let (value, error) = if power <= self.last {
                    let row = (power - FIRST) as usize;
                    (
                        self.coefficients[row][j].clone(),
                        self.errors[row][j].clone(),
                    )
                } else if power == 3 && self.elementary.contains_key(&j) {
                    self.elementary[&j].clone()
                } else if demand.is_some_and(|p| power <= p) {
                    return Err(format!(
                        "column {j} requires an unavailable epsilon^{power} master"
                    )
                    .into());
                } else {
                    // A proved inactive cell in the rectangular contraction interface.
                    (prec.zero(), prec.real(0))
                };
                v.push(value);
                e.push(error);
            }
            values.push(v);
            errors.push(e);
        }
        Ok((values, errors))
    }
}

/// One reduced linear combination of graph targets.
struct Projection<'a> {
    weights: MasterProjection<'a>,
    reduction_seconds: f64,
    graphs: usize,
}

fn project_targets<'a>(
    catalog: &'a SectorCatalog,
    point: &PhaseSpacePoint,
    targets: &[&HelicityTargets],
    last: i32,
    table: Option<&PointReductionTable>,
) -> Result<Projection<'a>> {
    let t = Instant::now();
    let mut weights = MasterProjection::new(catalog, point, last - FIRST)?;
    if let Some(table) = table {
        weights = weights.with_table(table, MissingTableRows::Error)?;
    }
    for x in targets {
        weights.add(x)?;
    }
    Ok(Projection {
        weights,
        reduction_seconds: t.elapsed().as_secs_f64(),
        graphs: targets.len(),
    })
}

struct Projected {
    first: i32,
    interference: Vec<C>,
    abs_error: Vec<f64>,
    scalar_error: Vec<f64>,
    projection_roundoff: Vec<f64>,
    numerator_sensitivity: Vec<f64>,
    spurious_below_first: f64,
    per_helicity_octet: Vec<Vec<C>>,
    required_master_power: i32,
    master_demands: Vec<Value>,
    numerator_holdout: Value,
    seconds: f64,
}

fn contract(
    pr: &Projection,
    masters: &Masters,
    born: &QqBorn,
    mt: f64,
    mu2: f64,
    last: i32,
) -> Result<Projected> {
    let t = Instant::now();
    let first_weight = pr.weights.first_weight_power().unwrap_or(0).min(0);
    let first_output = FIRST + first_weight;
    let valuations: Vec<_> = (0..pr.weights.masters.len())
        .map(|j| pr.weights.first_power_for_master(j))
        .collect();
    let needed: Vec<_> = valuations.iter().map(|v| v.map(|p| last - p)).collect();
    let sensitivity: Vec<_> = (0..pr.weights.masters.len())
        .map(|j| {
            pr.weights
                .first_sensitivity_power_for_master(j)
                .map(|p| last - p)
        })
        .collect();
    let combined: Vec<_> = needed
        .iter()
        .zip(&sensitivity)
        .map(|(&a, &b)| a.max(b))
        .collect();
    let required = combined.iter().flatten().copied().max().unwrap_or(FIRST);
    let mut demands = Vec::new();
    for (j, key) in pr.weights.masters.iter().enumerate() {
        let hash = format!(
            "{:x}",
            Sha256::digest(serde_json::to_vec(&serde_json::to_value(key)?)?)
        );
        demands.push(
            json!({"column": j, "key_sha256": hash, "lines": key.masses.len(),
            "first_weight_power": valuations[j], "highest_required_power": needed[j],
            "highest_power_for_numerator_sensitivity": sensitivity[j]}),
        );
    }
    let (coefficients, errors) = masters.aligned(&pr.weights.masters, &combined)?;
    let check = pr.weights.numerator_accuracy(1e-9)?;
    let numerator_holdout = json!({"sites": check.held_out_sites, "checked_graphs": check.checked_graphs, "unchecked_graphs": check.unchecked_graphs,
        "max_scaled_residual": check.measured_target_residual(),
        "meets_tolerance": (check.held_out_sites != 0).then_some(check.meets_requested_tolerance),
        "requested_tolerance": check.requested_relative_tolerance});
    let scale = physical_scale(mt, mu2, (last - first_output) as usize);
    let raw: RawAmplitude = pr.weights.project_scaled_values(
        &pr.weights.masters,
        &coefficients,
        &errors,
        FIRST,
        first_output,
        last,
        &scale,
    )?;
    let n = (last - FIRST + 1) as usize;
    let mut interference = vec![zero(); n];
    let mut abs_error = vec![0.; n];
    let mut scalar_error = vec![0.; n];
    let mut projection_roundoff = vec![0.; n];
    let mut numerator_sensitivity = vec![0.; n];
    let mut per_helicity_octet = vec![vec![zero(); n]; 16];
    let mut spurious = 0_f64;
    for (j, power) in (raw.first..=last).enumerate() {
        for (h, b) in born.helicities.iter().enumerate() {
            let a = raw.coefficients[j][h][0];
            if power < FIRST {
                spurious = spurious.max(abs(a));
                continue;
            }
            let i = (power - FIRST) as usize;
            let w = b.amplitude.conj() * 4.;
            interference[i] += w * a;
            per_helicity_octet[h][i] = a;
            scalar_error[i] += abs(w) * raw.scalar_abs_error[j][h][0];
            projection_roundoff[i] += abs(w) * raw.projection_roundoff_estimate[j][h][0];
            numerator_sensitivity[i] += abs(w) * raw.numerator_roundoff_sensitivity[j][h][0];
            abs_error[i] += abs(w)
                * (raw.scalar_abs_error[j][h][0]
                    + raw.projection_roundoff_estimate[j][h][0]
                    + raw.numerator_roundoff_sensitivity[j][h][0]);
        }
    }
    Ok(Projected {
        first: FIRST,
        interference,
        abs_error,
        scalar_error,
        projection_roundoff,
        numerator_sensitivity,
        spurious_below_first: spurious,
        per_helicity_octet,
        required_master_power: required,
        master_demands: demands,
        numerator_holdout,
        seconds: t.elapsed().as_secs_f64(),
    })
}

fn pj(p: &Projected) -> Value {
    json!({"first_power": p.first, "2<B|.>_hv": p.interference.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
        "abs_error": p.abs_error, "max_amplitude_below_eps^-2": p.spurious_below_first,
        "error_parts": {"scalar_master": p.scalar_error, "projection_roundoff_estimate": p.projection_roundoff,
            "numerator_roundoff_sensitivity": p.numerator_sensitivity},
        "master_demands": p.master_demands, "numerator_holdout": p.numerator_holdout,
        "highest_master_power_used": p.required_master_power, "contraction_seconds": p.seconds})
}

fn vec_c(v: &Value) -> Result<Vec<C>> {
    v.as_array()
        .ok_or("expected array")?
        .iter()
        .map(|x| {
            Ok(C::new(
                x[0].as_f64().ok_or("re")?,
                x[1].as_f64().ok_or("im")?,
            ))
        })
        .collect()
}

fn rel_dev(a: &[C], b: &[C], err: &[f64]) -> Value {
    let n = a.len().min(b.len());
    json!((0..n).map(|i| json!({"abs_dev": abs(a[i] - b[i]), "rel_dev": abs(a[i] - b[i]) / abs(b[i]).max(1e-300),
        "dev_over_native_abs_error": abs(a[i] - b[i]) / err.get(i).copied().unwrap_or(f64::NAN)})).collect::<Vec<_>>())
}

fn laurent_json(l: &Laurent, from: i32, to: i32) -> Value {
    json!((from..=to).map(|p| l.at(p).map(cj)).collect::<Vec<_>>())
}

struct EventInputs {
    targets: BTreeMap<&'static str, Vec<HelicityTargets>>,
    reports: Vec<Value>,
    numerator_seconds: BTreeMap<&'static str, f64>,
}

fn numerators(graphs: &[Graph], point: &PhaseSpacePoint, check: bool) -> Result<EventInputs> {
    let mut targets: BTreeMap<&'static str, Vec<HelicityTargets>> = BTreeMap::new();
    let mut reports = vec![];
    let mut secs: BTreeMap<&'static str, f64> = BTreeMap::new();
    for g in graphs {
        match g.content {
            Content::Light => {
                let t = Instant::now();
                let c = g.projector.at(point)?;
                *secs.entry("light_central").or_default() += t.elapsed().as_secs_f64();
                targets.entry("light_central").or_default().push(c);
                // Light graphs: D acts on tree top lines only (cheap, reported as a by-product).
                let t = Instant::now();
                let ins = g.projector.internal_mass_insertion(point, false)?;
                *secs.entry("light_insertion").or_default() += t.elapsed().as_secs_f64();
                targets.entry("light_D_total").or_default().push(ins.total);
            }
            Content::Gauge | Content::Heavy => {
                let tag = if g.content == Content::Gauge {
                    "gauge"
                } else {
                    "heavy"
                };
                let t = Instant::now();
                let ins = g.projector.internal_mass_insertion(point, check)?;
                *secs
                    .entry(if tag == "gauge" {
                        "gauge_insertion_with_checks"
                    } else {
                        "heavy_insertion_with_checks"
                    })
                    .or_default() += t.elapsed().as_secs_f64();
                let mut r = serde_json::to_value(&ins.report)?;
                r["content"] = json!(tag);
                r["central_target_count"] = json!(ins.central.terms.len());
                r["D_target_count"] = json!(ins.total.terms.len());
                r["central_numerator_holdout_scaled_error"] =
                    json!(ins.central.check.largest_scaled_error);
                reports.push(r);
                let key = |s: &str| -> &'static str {
                    match (tag, s) {
                        ("gauge", "central") => "gauge_central",
                        ("gauge", "numerator") => "gauge_D_numerator",
                        ("gauge", "tree") => "gauge_D_tree",
                        ("gauge", "dotted") => "gauge_D_dotted",
                        ("gauge", "total") => "gauge_D_total",
                        ("heavy", "central") => "heavy_central",
                        ("heavy", "total") => "heavy_D_total",
                        ("heavy", "numerator") => "heavy_D_numerator",
                        ("heavy", "tree") => "heavy_D_tree",
                        ("heavy", "dotted") => "heavy_D_dotted",
                        _ => unreachable!(),
                    }
                };
                targets.entry(key("central")).or_default().push(ins.central);
                targets
                    .entry(key("numerator"))
                    .or_default()
                    .push(ins.numerator);
                targets.entry(key("tree")).or_default().push(ins.tree);
                targets.entry(key("dotted")).or_default().push(ins.dotted);
                targets.entry(key("total")).or_default().push(ins.total);
            }
        }
    }
    Ok(EventInputs {
        targets,
        reports,
        numerator_seconds: secs,
    })
}

fn build() -> Result<(Vec<Graph>, SectorCatalog, f64)> {
    let t = Instant::now();
    let diagrams = generate_diagrams(Channel::Qqbar, 1, tt_h_model()?)?.diagrams;
    let routes = diagrams
        .iter()
        .map(route_diagram)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
    let mut graphs = vec![];
    for d in &diagrams {
        graphs.push(Graph {
            name: d.name().to_owned(),
            content: classify(d)?,
            projector: DiagramProjector::new(d, Channel::Qqbar)
                .map_err(|e| format!("{}: {e}", d.name()))?,
        });
    }
    Ok((graphs, catalog, t.elapsed().as_secs_f64()))
}

fn bank_point(p: &PhaseSpacePoint) -> Result<BankPoint> {
    Ok(BankPoint::from_point(p).map_err(|e| e.to_string())?)
}

/// Unique signed targets of the gauge D combination for an independent RustRed table.
fn manifest(event: &str, out: &Path) -> Result<()> {
    let (graphs, _, _) = build()?;
    let ev = events()?
        .into_iter()
        .find(|e| e.name == event)
        .ok_or("unknown event")?;
    let inputs = numerators(&graphs, &ev.point, false)?;
    let mut fams: BTreeMap<String, (Value, Value, std::collections::BTreeSet<Vec<i16>>)> =
        BTreeMap::new();
    for key in ["gauge_D_total", "gauge_central"] {
        for t in &inputs.targets[key] {
            let coords: Vec<Value> = t
                .coordinates
                .iter()
                .map(|c| match c {
                    Coordinate::Propagator(i) => json!({"propagator": i}),
                    Coordinate::Isp(i) => json!({"isp": i}),
                })
                .collect();
            let family = serde_json::to_value(&t.family)?;
            let id = format!("{family}|{}", Value::Array(coords.clone()));
            let e = fams
                .entry(id)
                .or_insert((family, Value::Array(coords), Default::default()));
            for k in t.terms.keys() {
                e.2.insert(k.clone());
            }
        }
    }
    let bp = bank_point(&ev.point)?;
    let mut coordinates = vec![bp.higgs_mass_squared.to_string()];
    coordinates.extend(bp.coordinates.iter().map(|x| x.to_string()));
    let families: Vec<Value> = fams
        .into_values()
        .map(|(f, c, t)| json!({"family": f, "coordinates": c, "targets": t.into_iter().collect::<Vec<_>>()}))
        .collect();
    let n: usize = families
        .iter()
        .map(|f| f["targets"].as_array().map_or(0, |a| a.len()))
        .sum();
    fs::write(
        out,
        serde_json::to_string(&json!({"channel": "qqbar",
            "point": {"id": event, "chart": ["h","s","t13","t14","t23","t24"], "coordinates": coordinates},
            "families": families}))?,
    )?;
    eprintln!("{event}: {n} signed targets in manifest {}", out.display());
    Ok(())
}

fn uv_assembly(
    ev: &Event,
    prior_ev: &Value,
    one_loop: [&Projected; 3],
    one_loop_mass: [Option<&Projected>; 3],
    last: i32,
) -> Result<Value> {
    let q = &prior_ev["qqbar"]["projections"];
    let hv =
        |name: &str| -> Result<f64> { Ok(q[name]["hv"][0].as_f64().ok_or("prior HV projection")?) };
    let (bb, bdb, d2b) = (hv("B")?, hv("DB")?, hv("D2B")?);
    let scheme = TwoLoopUvScheme::new(Channel::Qqbar, ev.point.top_mass(), ev.mu2)?;
    let lau = |p: &Projected, f: f64| {
        Laurent::new(
            FIRST,
            p.interference[..(last - FIRST + 1) as usize]
                .iter()
                .map(|z| *z * f)
                .collect(),
        )
    };
    let mut uv = UvProjection {
        born: Some(Laurent::exact(0, &[bb])),
        born_mass: Some(Laurent::exact(0, &[bdb])),
        born_second_mass: Some(Laurent::exact(0, &[d2b])),
        one_loop: [
            Some(lau(one_loop[0], 1.)),
            Some(lau(one_loop[1], 0.2)),
            Some(lau(one_loop[2], 1.)),
        ],
        one_loop_mass: [
            one_loop_mass[0].map(|p| lau(p, 1.)),
            one_loop_mass[1].map(|p| lau(p, 0.2)),
            one_loop_mass[2].map(|p| lau(p, 1.)),
        ],
    };
    let render = |u: &UvProjection| -> Value {
        let out = scheme.addition(u, NATIVE_LOOP);
        Value::Array(
            MONOMIALS
                .iter()
                .filter(|m| matches!(m, Monomial::Gauge | Monomial::Heavy | Monomial::Light))
                .map(|&m| {
                    let a = out.iter().find(|x| x.monomial == m).expect("monomial");
                    json!({"monomial": a.label,
                        "terms": a.terms.iter().map(|t| json!({"kind": t.kind, "absent": t.absent,
                            "value_eps-4_to_0": t.value.as_ref().map(|v| laurent_json(v, -4, 0)), "missing": t.missing})).collect::<Vec<_>>(),
                        "total_eps-4_to_0": a.total.as_ref().map(|v| laurent_json(v, -4, 0)), "missing": a.missing})
                })
                .collect(),
        )
    };
    let with = render(&uv);
    // Triangle responses of each UV monomial to the measured one-loop inputs.
    let response = |monomial: Monomial, slot: usize, mass: bool, errs: &[f64]| -> Vec<f64> {
        let mut out = vec![0_f64; 5];
        for (i, e) in errs.iter().enumerate().take((last - FIRST + 1) as usize) {
            let mut u = UvProjection::zeros();
            let mut v = vec![zero(); (last - FIRST + 1) as usize];
            v[i] = C::new(*e, 0.);
            let l = Laurent::new(FIRST, v);
            if mass {
                u.one_loop_mass[slot] = Some(l);
            } else {
                u.one_loop[slot] = Some(l);
            }
            let kind = if mass {
                Kind::OneLoopMassInsertion
            } else {
                Kind::OneLoopCouplingAndField
            };
            let r = scheme.addition(&u, NATIVE_LOOP);
            if let Some(t) = r
                .iter()
                .find(|x| x.monomial == monomial)
                .and_then(|x| x.term(kind).value.clone())
            {
                for p in -4..=0 {
                    out[(p + 4) as usize] += t.at(p).map_or(f64::NAN, abs);
                }
            }
        }
        out
    };
    let response_to_derivative = |monomial, slot: usize| -> Result<Vec<f64>> {
        let p =
            one_loop_mass[slot].ok_or("one-loop mass insertion absent from the UV error budget")?;
        Ok(response(monomial, slot, true, &p.abs_error))
    };
    let g_d = response_to_derivative(Monomial::Gauge, 0)?;
    let g_c = response(Monomial::Gauge, 0, false, &one_loop[0].abs_error);
    let h_d = response_to_derivative(Monomial::Heavy, 2)?;
    let h_g = response(Monomial::Heavy, 0, false, &one_loop[0].abs_error);
    let h_c = response(Monomial::Heavy, 2, false, &one_loop[2].abs_error);
    let gauge_sum: Vec<_> = (0..5).map(|i| g_d[i] + g_c[i]).collect();
    let heavy_sum: Vec<_> = (0..5).map(|i| h_d[i] + h_g[i] + h_c[i]).collect();
    let errors = json!({
        "orders": [-4, -3, -2, -1, 0],
        "gauge_total_from_D_M1_gauge_error": g_d, "gauge_total_from_M1_gauge_error": g_c,
        "heavy_total_from_D_M1_heavy_error": h_d, "heavy_total_from_M1_heavy_error": h_c,
        "heavy_total_from_M1_gauge_error": h_g, "gauge_conditional_sum": gauge_sum,
        "heavy_conditional_sum": heavy_sum,
        "note": "sum of absolute responses over one-loop input orders; fixed Born projections and exact convention factors; input errors combine scalar comparisons and roundoff estimates",
    });
    // Negative controls on the gauge total: D sign flipped, Yukawa also varied (D -> D + 1).
    let gauge_total = |u: &UvProjection| -> Option<Laurent> {
        scheme
            .addition(u, NATIVE_LOOP)
            .into_iter()
            .find(|x| x.monomial == Monomial::Gauge)
            .and_then(|x| x.total)
    };
    let good = gauge_total(&uv);
    let mut depth_controls = serde_json::Map::new();
    for (name, derivative) in [("M1_gauge", false), ("D_M1_gauge", true)] {
        let mut truncated = uv.clone();
        let input = if derivative {
            &mut truncated.one_loop_mass[0]
        } else {
            &mut truncated.one_loop[0]
        };
        *input = input.as_ref().map(|series| series.clone().truncate(0));
        let values = gauge_total(&truncated).map(|series| laurent_json(&series, -4, 0));
        depth_controls.insert(name.to_owned(), json!(values));
    }
    let mut controls = serde_json::Map::new();
    if let (Some(dm), Some(g)) = (one_loop_mass[0], good.clone()) {
        let base = uv.one_loop_mass[0].clone();
        uv.one_loop_mass[0] = Some(lau(dm, -1.));
        let flipped = gauge_total(&uv);
        uv.one_loop_mass[0] = Some(lau(dm, 1.).add(&lau(one_loop[0], 1.)));
        let yukawa = gauge_total(&uv);
        uv.one_loop_mass[0] = base;
        for (name, v) in [
            ("D_M1_gauge_sign_flipped", flipped),
            ("yukawa_also_varied_D+1", yukawa),
        ] {
            if let Some(v) = v {
                let d = v.add(&g.scale_real(-1.));
                controls.insert(name.into(), json!({"shift_of_gauge_total_eps-4_to_0": laurent_json(&d, -4, 0),
                    "rel_shift_at_eps0": d.at(0).map(abs).unwrap_or(f64::NAN) / g.at(0).map(abs).unwrap_or(f64::NAN)}));
            }
        }
    }
    let mut without = UvProjection { ..uv };
    without.one_loop_mass = [
        None,
        without.one_loop_mass[1].clone(),
        without.one_loop_mass[2].clone(),
    ];
    Ok(
        json!({"born_projections_from_prior": q, "born_inputs_hv_from_prior": {"2<B|B>": bb, "2<B|DB>": bdb, "2<B|D2B>": d2b, "source": "native_campaign_mass_second_derivative"},
        "one_loop_light_input": "native sum over the five generated light flavours divided by 5 (per-flavour coefficient)",
        "assembly": with, "assembly_without_D_M1_gauge": render(&without), "error_responses": errors,
        "negative_controls_gauge_total": controls, "gauge_total_if_input_stops_at_eps0": depth_controls}),
    )
}

fn run(
    out: &Path,
    prior_file: &Path,
    published: &Path,
    archived_masters: &Path,
    tables: [&Path; 2],
) -> Result<()> {
    let total = Instant::now();
    let prior: Value = serde_json::from_reader(fs::File::open(prior_file)?)?;
    let (graphs, catalog, setup) = build()?;
    let count = |c: Content| graphs.iter().filter(|g| g.content == c).count();
    eprintln!(
        "setup {setup:.2}s: {} gauge, {} light, {} heavy graphs",
        count(Content::Gauge),
        count(Content::Light),
        count(Content::Heavy)
    );
    let mut report = serde_json::Map::new();
    report.insert("graphs".into(), json!({
        "total": graphs.len(), "gauge": count(Content::Gauge), "light_all_five_flavours": count(Content::Light), "heavy": count(Content::Heavy),
        "selection": "gauge = loop contains a gluon or ghost edge; light/heavy = closed massless/top quark loop",
        "gauge_names": graphs.iter().filter(|g| g.content == Content::Gauge).map(|g| g.name.clone()).collect::<Vec<_>>(),
        "setup_seconds": setup}));
    for (ev, table_file) in events()?.into_iter().zip(tables) {
        let et = Instant::now();
        let born = QqBorn::from_point(&ev.point)?;
        let bp = bank_point(&ev.point)?;
        let prior_ev = &prior[ev.name];
        if prior_ev["top_mass"] != json!(ev.point.top_mass())
            || prior_ev["mu_squared"] != json!(ev.mu2)
            || prior_ev["momenta"] != json!(ev.point.momenta())
        {
            return Err(format!(
                "prior Born and closed-top input belongs to a different event: {}",
                ev.name
            )
            .into());
        }
        let mut e = serde_json::Map::new();
        // Masters.
        let masters = if ev.name == "authors_1tev" {
            Masters::published(
                published,
                &MasterProjection::new(&catalog, &ev.point, 0)?.masters,
            )?
        } else {
            Masters::archived(archived_masters, &bp)?
        };
        let used_last = 2;
        // Numerators (cold) and a hot repeat on one gauge graph.
        let t = Instant::now();
        let inputs = numerators(&graphs, &ev.point, true)?;
        let numerator_total = t.elapsed().as_secs_f64();
        let hot = {
            let g = graphs
                .iter()
                .find(|g| g.content == Content::Gauge)
                .ok_or("gauge")?;
            let t = Instant::now();
            let _ = g.projector.at(&ev.point)?;
            let central = t.elapsed().as_secs_f64();
            let t = Instant::now();
            let _ = g.projector.internal_mass_insertion(&ev.point, false)?;
            json!({"graph": g.name, "central_seconds": central, "insertion_seconds": t.elapsed().as_secs_f64()})
        };
        // Every projected column must supply the orders demanded by its reduced weights.
        let table = PointReductionTable::open(table_file)?;
        let mut results: BTreeMap<String, Projected> = BTreeMap::new();
        let mut reduction = serde_json::Map::new();
        let order = [
            "gauge_D_total",
            "gauge_central",
            "gauge_D_numerator",
            "gauge_D_tree",
            "gauge_D_dotted",
            "light_central",
            "light_D_total",
            "heavy_central",
            "heavy_D_total",
            "heavy_D_numerator",
            "heavy_D_tree",
            "heavy_D_dotted",
        ];
        for key in order {
            let refs: Vec<&HelicityTargets> = inputs.targets[key].iter().collect();
            let pr = project_targets(&catalog, &ev.point, &refs, used_last, None)?;
            let projected = contract(&pr, &masters, &born, ev.point.top_mass(), ev.mu2, used_last)?;
            reduction.insert(key.into(), json!({"graphs": pr.graphs, "unique_targets": pr.weights.unique_target_count(),
                "first_weight_power": pr.weights.first_weight_power(), "reduction_seconds": pr.reduction_seconds,
                "last_power": used_last}));
            results.insert(key.into(), projected);
        }
        // Linearity: total = numerator + tree + dotted, and hot contraction cost.
        let lin = {
            let n = results["gauge_D_total"].interference.len();
            let parts: Vec<C> = (0..n)
                .map(|i| {
                    ["gauge_D_numerator", "gauge_D_tree", "gauge_D_dotted"]
                        .iter()
                        .map(|k| results[*k].interference.get(i).copied().unwrap_or(zero()))
                        .fold(zero(), |a, b| a + b)
                })
                .collect();
            rel_dev(
                &results["gauge_D_total"].interference,
                &parts,
                &results["gauge_D_total"].abs_error,
            )
        };
        let hot_contraction = {
            let refs: Vec<&HelicityTargets> = inputs.targets["gauge_D_total"].iter().collect();
            let pr = project_targets(&catalog, &ev.point, &refs, used_last, None)?;
            let t = Instant::now();
            for _ in 0..10 {
                contract(&pr, &masters, &born, ev.point.top_mass(), ev.mu2, used_last)?;
            }
            t.elapsed().as_secs_f64() / 10.
        };
        // Independent reduction (RustRed table), strict, plus exact row comparison.
        {
            let refs: Vec<&HelicityTargets> = inputs.targets["gauge_D_total"].iter().collect();
            let t = Instant::now();
            let mut pr = project_targets(&catalog, &ev.point, &refs, used_last, Some(&table))?;
            let reduction_seconds = t.elapsed().as_secs_f64();
            let p = contract(&pr, &masters, &born, ev.point.top_mass(), ev.mu2, used_last)?;
            let t = Instant::now();
            let verified = pr.weights.verify_table()?;
            let verify_seconds = t.elapsed().as_secs_f64();
            e.insert("route_b_rustred_reduction".into(), json!({
                "table_targets": pr.weights.table_target_count(), "exact_targets": pr.weights.exact_target_count(),
                "rows_verified_equal_to_native_recurrence": verified, "verify_seconds": verify_seconds, "reduction_seconds": reduction_seconds,
                "projection": pj(&p), "vs_route_a": rel_dev(&p.interference, &results["gauge_D_total"].interference, &results["gauge_D_total"].abs_error)}));
        }
        // Central verification against the archived measured split.
        let pg = &prior_ev["qqbar_gauge_one_loop"]["projections_2<B|.>_hv"];
        let fixture = |k: &str| vec_c(&pg[k]);
        let prior_err: Vec<f64> = serde_json::from_value(
            prior_ev["qqbar_gauge_one_loop"]["gauge_bare_modelled_abs_error"].clone(),
        )?;
        let light5: Vec<C> = results["light_central"].interference.clone();
        let total_native: Vec<C> = (0..results["gauge_central"].interference.len())
            .map(|i| {
                results["gauge_central"].interference[i]
                    + light5[i]
                    + results["heavy_central"].interference[i]
            })
            .collect();
        let fl: Vec<C> = fixture("light_bare")?.iter().map(|z| *z * 5.).collect();
        let native_full_err: Vec<_> = (0..total_native.len())
            .map(|i| {
                results["gauge_central"].abs_error[i]
                    + results["heavy_central"].abs_error[i]
                    + results["light_central"].abs_error[i]
            })
            .collect();
        let central = json!({
            "fixed_event_reference": pg,
            "reference_errors": prior_ev["qqbar_gauge_one_loop"]["reference_errors"],
            "definition": "archived gauge = fixture bare (A+5L) - 5 light_bare - native closed-top M1_h (total-minus-light-minus-heavy)",
            "gauge_native_vs_archived": rel_dev(&results["gauge_central"].interference, &fixture("gauge_bare")?, &results["gauge_central"].abs_error),
            "archived_gauge_modelled_abs_error": prior_err,
            "total_native_vs_fixture_bare_total": rel_dev(&total_native, &fixture("fixture_bare_total")?, &native_full_err),
            "light5_native_vs_5_fixture_light": rel_dev(&light5, &fl, &results["light_central"].abs_error),
            "heavy_native_vs_closed_top": rel_dev(&results["heavy_central"].interference, &fixture("heavy_bare")?, &results["heavy_central"].abs_error),
        });
        // Closed-top control: native D M1_h vs archived independent λ-variation.
        let dm1h_prior = vec_c(
            &prior_ev["qqbar_gauge_one_loop"]["heavy_mass_insertion"]["D_M1h_hv_eps-2_to_2"],
        )?;
        let stencil: Vec<f64> = serde_json::from_value(
            prior_ev["qqbar_gauge_one_loop"]["heavy_mass_insertion"]["stencil_truncation_abs"]
                .clone(),
        )?;
        let heavy_control = json!({
            "independent_closed_top": prior_ev["qqbar_gauge_one_loop"]["heavy_mass_insertion"],
            "archived_lambda_projection": dm1h_prior.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
            "archived_lambda_steps": prior_ev["qqbar_gauge_one_loop"]["heavy_mass_insertion"]["lambda_steps"],
            "native_insertion_vs_archived_lambda_variation": rel_dev(&results["heavy_D_total"].interference, &dm1h_prior, &results["heavy_D_total"].abs_error),
            "archived_stencil_truncation_abs": stencil,
            "archived_lambda_distance_to_threshold": prior_ev["qqbar_gauge_one_loop"]["heavy_mass_insertion"]["lambda_distance_to_threshold"],
            "note": "independent route: fresh Feynman-parameter closed-top masters at internal mass λm (open line differentiated separately); the closed top loop is analytic in λ at M=m",
        });
        // Integrand checks.
        let mut worst = BTreeMap::<&str, f64>::new();
        for r in &inputs.reports {
            let c = &r["integrand_check"];
            for k in [
                "largest_scaled_error",
                "largest_scaled_error_central",
                "largest_step_difference",
            ] {
                let v = c[k].as_f64().unwrap_or(f64::NAN);
                let s = worst.entry(k).or_default();
                *s = s.max(v);
            }
            let v = r["numerator_degree_residual"].as_f64().unwrap_or(f64::NAN);
            let s = worst.entry("numerator_degree_residual").or_default();
            *s = s.max(v);
        }
        let uv = uv_assembly(
            &ev,
            prior_ev,
            [
                &results["gauge_central"],
                &results["light_central"],
                &results["heavy_central"],
            ],
            [
                Some(&results["gauge_D_total"]),
                Some(&results["light_D_total"]),
                Some(&results["heavy_D_total"]),
            ],
            used_last,
        )?;
        e.insert(
            "reduction_point".into(),
            json!({
                "h": bp.higgs_mass_squared.to_string(),
                "coordinates": bp.coordinates.each_ref().map(ToString::to_string),
            }),
        );
        e.insert("mu_squared".into(), json!(ev.mu2));
        e.insert("top_mass".into(), json!(ev.point.top_mass()));
        e.insert("momenta".into(), json!(ev.point.momenta()));
        e.insert("masters".into(), json!({"source": masters.source, "last_power": masters.last, "load_seconds": masters.seconds,
            "count": masters.order.len(), "provenance": masters.provenance}));
        e.insert("D_M1_gauge_hv".into(), pj(&results["gauge_D_total"]));
        e.insert("D_M1_gauge_parts_hv".into(), json!({"numerator": pj(&results["gauge_D_numerator"]), "tree": pj(&results["gauge_D_tree"]),
            "dotted": pj(&results["gauge_D_dotted"]), "linearity_total_vs_sum_of_parts": lin}));
        e.insert("D_M1_gauge_per_helicity_octet_amplitude".into(), json!(born.helicities.iter().zip(&results["gauge_D_total"].per_helicity_octet)
            .map(|(b, v)| json!({"helicities": b.helicities, "born": cj(b.amplitude), "D_M1_octet": v.iter().map(|z| cj(*z)).collect::<Vec<_>>()})).collect::<Vec<_>>()));
        e.insert("M1_gauge_hv".into(), pj(&results["gauge_central"]));
        e.insert("M1_light_all_five_hv".into(), pj(&results["light_central"]));
        e.insert("M1_heavy_hv".into(), pj(&results["heavy_central"]));
        e.insert(
            "D_M1_light_all_five_hv".into(),
            pj(&results["light_D_total"]),
        );
        e.insert("D_M1_heavy_hv".into(), pj(&results["heavy_D_total"]));
        e.insert("D_M1_heavy_parts_hv".into(), json!({"numerator": pj(&results["heavy_D_numerator"]), "tree": pj(&results["heavy_D_tree"]), "dotted": pj(&results["heavy_D_dotted"])}));
        e.insert("central_verification".into(), central);
        e.insert("closed_top_control".into(), heavy_control);
        e.insert("integrand_route_b1_worst".into(), json!(worst));
        e.insert("graph_reports".into(), json!(inputs.reports));
        e.insert("reduction".into(), Value::Object(reduction));
        e.insert("uv".into(), uv);
        e.insert("bare_two_loop_nh".into(), Value::Null);
        e.insert("renormalized_two_loop_nh".into(), Value::Null);
        e.insert("bare_two_loop_gauge".into(), Value::Null);
        e.insert("renormalized_two_loop_gauge".into(), Value::Null);
        e.insert("output_last_power".into(), json!(used_last));
        e.insert("seconds".into(), json!({"numerators_cold_all_graphs_with_checks": numerator_total, "numerator_parts": inputs.numerator_seconds,
            "hot_single_graph": hot, "hot_contraction_gauge_D": hot_contraction, "event_total": et.elapsed().as_secs_f64()}));
        eprintln!(
            "{}: D M1_gauge {:?} ({:.1}s)",
            ev.name,
            results["gauge_D_total"].interference,
            et.elapsed().as_secs_f64()
        );
        report.insert(ev.name.into(), Value::Object(e));
    }
    report.insert("total_seconds".into(), json!(total.elapsed().as_secs_f64()));
    fs::write(out, serde_json::to_string_pretty(&Value::Object(report))?)?;
    Ok(())
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [mode, event, out] if mode == "manifest" => manifest(event, Path::new(out)),
        [mode, out, prior, published, archived, table_1tev, table_500gev] if mode == "run" => {
            run(Path::new(out), Path::new(prior), Path::new(published), Path::new(archived),
                [Path::new(table_1tev), Path::new(table_500gev)])
        }
        _ => Err("usage: manifest EVENT OUT.json | run OUT.json PRIOR.json ONE_LOOP_AMFLOW ARCHIVED_MASTERS.json TABLE_1TEV.json TABLE_500GEV.json".into()),
    }
}
