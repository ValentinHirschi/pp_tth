use super::*;
use pp_tth::contraction::{
    TwoLoopGraphInfo, TwoLoopNumerator,
    kite::{
        KiteFrame, KiteProjection, SelfEnergyKind, angular_factors, gluon_self_energy_kind,
        vacuum_translation,
    },
};
use pp_tth::two_loop::inventory::{FullGrouping, generate_full_gg};
use serde::Deserialize;
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufRead, BufReader, BufWriter, Write},
    path::Path,
    sync::Arc,
};
type Terms = BTreeMap<[u8; 11], [ColourHelicities; 3]>;

fn literature_form_factor(kind: SelfEnergyKind, mu_squared_over_s: f64, power: i32) -> C64 {
    use std::f64::consts::PI;
    if !(-2..=0).contains(&power) {
        return C64::default();
    }
    // Davydychev, Osland and Tarasov, hep-ph/9801380, Eqs. (6.3), (6.7)
    // and (6.10), xi=0. The proper propagator insertion is -J^(2);
    // the serial insertion is [J^(1)]².
    let mut coefficient = match kind {
        SelfEnergyKind::Proper => [25. / 12., 583. / 72., 14311. / 432. - 1.2020569031595942],
        SelfEnergyKind::Iterated => [25. / 9., 310. / 27., 947. / 27.],
    };
    coefficient[2] -= coefficient[0] * PI.powi(2) / 6.;
    let log = C64::new(mu_squared_over_s.ln(), PI) * 2.;
    let scale = [C64::new(1., 0.), log, log * log * 0.5];
    let i = (power + 2) as usize;
    (0..=i).fold(C64::default(), |v, k| v + scale[k] * coefficient[i - k]) * 9.
}

fn read_table(
    source: &str,
) -> Result<pp_tth::contraction::kite::assembly::KiteMasterTable, String> {
    use pp_tth::contraction::kite::assembly::KiteMasterTable;
    if let Some(source) = source.strip_prefix("reflect:") {
        return read_table(source).map(KiteMasterTable::with_reflection);
    }
    if source == "-" {
        KiteMasterTable::from_reader(std::io::stdin().lock())
    } else if let Some(path) = source.strip_prefix("bubble-products:") {
        let targets: Vec<[i16; 5]> =
            serde_json::from_reader(BufReader::new(File::open(path).map_err(|e| e.to_string())?))
                .map_err(|e| e.to_string())?;
        KiteMasterTable::factorized_bubbles(targets)
    } else {
        KiteMasterTable::open(Path::new(source))
    }
}

pub(super) fn evaluate(
    default_point: &PhaseSpacePoint,
    model: Arc<feynkit_model::Model>,
    args: &[String],
    longitudinal: bool,
) -> Result<(), String> {
    use pp_tth::contraction::kite::NativeGluonSelfEnergy;
    #[derive(Deserialize)]
    struct Event {
        #[serde(rename = "external_momenta_GeV")]
        momenta: [[f64; 4]; 5],
        #[serde(rename = "top_mass_GeV")]
        mt: f64,
        #[serde(rename = "higgs_mass_GeV")]
        mh: f64,
    }
    if !(2..=4).contains(&args.len()) {
        return Err("expected proper or chain, table JSON path or -, optional event JSON and optional mu in GeV".into());
    }
    let kind = match args[0].as_str() {
        "proper" => SelfEnergyKind::Proper,
        "chain" => SelfEnergyKind::Iterated,
        _ => return Err("expected proper or chain as the gluon-propagator insertion".into()),
    };
    let table = read_table(&args[1])?;
    let supplied;
    let point = if let Some(file) = args.get(2).filter(|s| s.as_str() != "-") {
        let event: Event =
            serde_json::from_reader(BufReader::new(File::open(file).map_err(|e| e.to_string())?))
                .map_err(|e| e.to_string())?;
        supplied =
            PhaseSpacePoint::new(event.momenta, event.mt, event.mh).map_err(|e| e.to_string())?;
        &supplied
    } else {
        default_point
    };
    let mu = args
        .get(3)
        .map(|v| v.parse::<f64>())
        .transpose()
        .map_err(|e| e.to_string())?
        .unwrap_or(point.top_mass());
    if !(mu.is_finite() && mu > 0.) {
        return Err("expected a finite positive mu in GeV".into());
    }
    let start = Instant::now();
    let catalogue = generate_full_gg(model, 1, FullGrouping::Labelled)?;
    let native = NativeGluonSelfEnergy::from_diagrams(&catalogue.diagrams, kind)?;
    let prepared = start.elapsed().as_secs_f64();
    if longitudinal {
        let mut placements = Vec::new();
        let mut worst = 0_f64;
        for top in [true, false] {
            let rows = native.longitudinal(point, &table, top, mu * mu)?;
            let largest = rows.values().map(|r| r.individual_norm).fold(0., f64::max);
            if largest == 0. {
                return Err("every individual longitudinal probe vanished".into());
            }
            for r in rows.values() {
                worst = worst.max(r.largest_absolute / largest);
            }
            placements.push(json!({"Higgs_next_to_top":top,"components_per_order":12,"orders":rows,"largest_individual_scale_all_orders":largest}));
        }
        println!(
            "{}",
            json!({"subprocess":"gg -> ttH","insertion":kind,"point":point_identity(point),"probe":"incoming bases on both gluons are the dimensionless p1 and p2. The difference of same-state triples yields an incoming current parallel to q. Top and antitop Higgs emissions are tested separately so q.H is nonzero.","mu_squared_over_mt_squared":(mu/point.top_mass()).powi(2),"placements":placements,"max_absolute_normalized_to_largest_individual_scale":worst,"catalogue_and_selection_seconds":prepared,"total_seconds":start.elapsed().as_secs_f64()})
        );
        if worst > 1e-8 {
            return Err("longitudinal gluon two-point projection failed its cancellation".into());
        }
        return Ok(());
    }
    let result = native.project(point, &table)?;
    let amplitudes = result.amplitudes(mu * mu)?;
    let born = GgBorn::from_point(point)?;
    let factor = (16. * std::f64::consts::PI.powi(2)).powi(2);
    let current = born.helicities.each_ref().map(|h| h.three_gluon_current);
    let current_scale = current.iter().copied().map(norm).fold(0., f64::max);
    if current_scale == 0. {
        return Err("all three-gluon Born currents vanish at this event".into());
    }
    let mut check = BTreeMap::new();
    for (power, rows) in &amplitudes {
        let reference = literature_form_factor(kind, mu * mu / born.s_hat, *power);
        let mut max = 0_f64;
        for (row, h) in rows.iter().zip(current) {
            for (w, b) in row.iter().zip([h, -h, C64::default()]) {
                max = max.max(norm(*w * factor - b * reference));
            }
        }
        check.insert(*power, max / ((1. + norm(reference)) * current_scale));
    }
    println!(
        "{}",
        json!({"process":"gg -> ttH","insertion":kind,"point":point_identity(point),"renormalization_scale_GeV":mu,"couplings":"g_s=|Htt|=1","scheme":"bare Feynman-gauge HV graphs, MS-bar loop measure, physical +i0","graph_checks":result.checks,"unique_signed_targets":result.unique_targets,"amplitudes_GeV_inverse":amplitudes,"max_scaled_error_against_literature_all_48_per_power":check,"catalogue_and_selection_seconds":prepared,"total_seconds":start.elapsed().as_secs_f64()})
    );
    if check.values().any(|x| !x.is_finite() || *x > 1e-8) {
        return Err(
            "bare self-energy disagrees with the independent Feynman-gauge form factor".into(),
        );
    }
    Ok(())
}

fn write(path: &Path, value: &impl serde::Serialize) -> Result<(), String> {
    let mut out = BufWriter::new(File::create(path).map_err(|e| e.to_string())?);
    serde_json::to_writer(&mut out, value).map_err(|e| e.to_string())?;
    out.write_all(b"\n")
        .and_then(|_| out.flush())
        .map_err(|e| e.to_string())
}
fn digest(path: &Path) -> Result<String, String> {
    let mut hash = blake3::Hasher::new();
    hash.update_reader(File::open(path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    Ok(hash.finalize().to_string())
}
fn read_terms(weights: &Path) -> Result<Terms, String> {
    #[derive(Deserialize)]
    struct Row {
        powers: [u8; 11],
        epsilon_coefficients: [ColourHelicities; 3],
    }
    let mut terms = Terms::new();
    for line in BufReader::new(File::open(weights).map_err(|e| e.to_string())?).lines() {
        let row: Row =
            serde_json::from_str(&line.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        if terms.insert(row.powers, row.epsilon_coefficients).is_some() {
            return Err("duplicated input Cartesian monomial".into());
        }
    }
    Ok(terms)
}
pub(super) fn generate(
    p: &PhaseSpacePoint,
    model: Arc<feynkit_model::Model>,
    directory: &str,
    kind: SelfEnergyKind,
) -> Result<(), String> {
    let dir = Path::new(directory);
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let generated = generate_full_gg(model, 1, FullGrouping::Labelled)?;
    let mut count = 0;
    for g in &generated.diagrams {
        let info = TwoLoopGraphInfo::from_diagram(g)?;
        if gluon_self_energy_kind(&info) != Some(kind) {
            continue;
        }
        let id = &info.id;
        let graph_file = dir.join(format!("{id}.graph.jsonl"));
        let weight_file = dir.join(format!("{id}.weights.jsonl"));
        if let Some(translation) = vacuum_translation(&info) {
            if !graph_file.exists() {
                write(
                    &graph_file,
                    &json!({"stage":"scaleless_massless_vacuum","native_graph":info,"channel":"gg","point":point_identity(p),"translation_q_numerators_and_denominator":translation}),
                )?;
            }
            println!(
                "{}",
                json!({"id":id,"name":info.name,"scaleless_massless_vacuum":true,"translation":translation})
            );
            count += 1;
            continue;
        }
        if graph_file.is_file() && weight_file.is_file() {
            let existing: serde_json::Value = serde_json::from_reader(BufReader::new(
                File::open(&graph_file).map_err(|e| e.to_string())?,
            ))
            .map_err(|e| e.to_string())?;
            if existing["native_graph"]["id"] != *id || existing["point"] != point_identity(p) {
                return Err("cached native two-loop source has a different graph or event".into());
            }
            let err = check_source_witnesses(&existing, &read_terms(&weight_file)?)?;
            if let Some(expected) = existing["cartesian_weight_blake3"].as_str()
                && digest(&weight_file)? != expected
            {
                return Err("cached two-loop numerator digest mismatch".into());
            }
            println!(
                "{}",
                json!({"id":id,"name":info.name,"replayed_existing_native_D9_witness_error":err})
            );
            count += 1;
            continue;
        }
        eprintln!("contracting {} {}", info.name, id);
        let result = TwoLoopNumerator::from_diagram(g, Channel::Gg, p, 2500)?;
        let mut out = BufWriter::new(File::create(&weight_file).map_err(|e| e.to_string())?);
        for (powers, eps) in &result.coefficients {
            writeln!(
                out,
                "{}",
                json!({"powers":powers,"epsilon_coefficients":eps})
            )
            .map_err(|e| e.to_string())?;
        }
        out.flush().map_err(|e| e.to_string())?;
        write(
            &dir.join(format!("{id}.graph.jsonl")),
            &json!({"stage":"cartesian_and_transverse_polynomial","point":point_identity(p),"native_graph":info,"channel":"gg","check":result.check,"cartesian_weight_blake3":digest(&weight_file)?,"coefficient_monomials":result.coefficients.len()}),
        )?;
        println!(
            "{}",
            json!({"id":id,"name":info.name,"terms":result.coefficients.len(),"D9":result.check.max_scaled_error,"spin":result.check.max_coherent_spin_error,"colour":result.check.max_independent_colour_error})
        );
        if result.check.max_scaled_error > 1e-9
            || result.check.max_independent_colour_error > 1e-9
            || result.check.max_coherent_spin_error > 1e-9
        {
            return Err(format!(
                "native self energy {id} fails its external-state controls"
            ));
        }
        count += 1;
    }
    if count == 0 {
        return Err("no native pure-glue/ghost self-energy graphs".into());
    }
    eprintln!(
        "exported {count} {} pure-glue and ghost self-energy insertions",
        if kind == SelfEnergyKind::Proper {
            "proper"
        } else {
            "iterated"
        }
    );
    Ok(())
}

fn check_source_witnesses(source: &serde_json::Value, terms: &Terms) -> Result<f64, String> {
    if source["coefficient_monomials"].as_u64() != Some(terms.len() as u64) {
        return Err("Cartesian file length disagrees with the native graph certificate".into());
    }
    #[derive(Deserialize)]
    struct Probe {
        coordinates: [f64; 11],
        helicity_index: usize,
        colour_index: usize,
        directly_contracted: C64,
    }
    let checks: Vec<Probe> =
        serde_json::from_value(source["check"]["witnesses"].clone()).map_err(|e| e.to_string())?;
    if checks.is_empty() {
        return Err("missing independent native momentum witnesses".into());
    }
    let mut max = 0_f64;
    for w in checks {
        if w.helicity_index >= 16 || w.colour_index >= 3 {
            return Err("invalid external state in native D9 certificate".into());
        }
        let prediction = terms.iter().fold(C64::default(), |acc, (key, coeff)| {
            let monomial = (0..11).fold(1., |x, i| x * w.coordinates[i].powi(i32::from(key[i])));
            let at = coeff.iter().rev().fold(C64::default(), |x, row| {
                x * (-2.5) + row[w.helicity_index][w.colour_index]
            });
            acc + at * monomial
        });
        max =
            max.max(norm(prediction - w.directly_contracted) / (1. + norm(w.directly_contracted)));
    }
    if max > 1e-9 {
        return Err(format!(
            "Cartesian input disagrees with the native D9 witnesses by {max}"
        ));
    }
    Ok(max)
}

/// A two-orbit fourth-order spherical design. Its component moments are
/// <x_i²>=1/n, <x_i⁴>=3/[n(n+2)] and <x_i²x_j²>=1/[n(n+2)].
fn sphere(n: usize) -> Vec<(Vec<f64>, f64)> {
    let mut out = Vec::new();
    let nreal = n as f64;
    for i in 0..n {
        for sign in [-1., 1.] {
            let mut u = vec![0.; n];
            u[i] = sign;
            out.push((u, 1. / (nreal * (nreal + 2.))));
        }
    }
    for mask in 0..1usize << n {
        let u = (0..n)
            .map(|i| {
                if mask >> i & 1 == 0 {
                    1. / nreal.sqrt()
                } else {
                    -1. / nreal.sqrt()
                }
            })
            .collect();
        out.push((u, nreal / ((nreal + 2.) * (1usize << n) as f64)));
    }
    out
}
fn angular_check(
    frame: KiteFrame,
    terms: &Terms,
    projection: &KiteProjection,
    d: usize,
) -> serde_json::Value {
    let n = d - 1;
    let eps = (4. - d as f64) * 0.5;
    let (k0, l0, kr, la, lb) = (0.37_f64, -0.68_f64, 1.13_f64, -0.47_f64, 0.82_f64);
    let q = frame.rest_energy;
    let k2 = k0 * k0 - kr * kr;
    let l2 = l0 * l0 - la * la - lb * lb;
    let kl = k0 * l0 - kr * la;
    let denom = |[a, b, t]: [i16; 3]| {
        let (a, b, t) = (f64::from(a), f64::from(b), f64::from(t));
        a * a * k2 + b * b * l2 + 2. * a * b * kl + 2. * t * q * (a * k0 + b * l0) + t * t * q * q
    };
    let k = projection.route.k_prime;
    let l = projection.route.l_prime;
    let ds = [
        denom(k),
        denom([k[0], k[1], k[2] + 1]),
        denom(l),
        denom([l[0], l[1], l[2] + 1]),
        denom(std::array::from_fn(|i| k[i] - l[i])),
    ];
    let mut projected: ColourHelicities = Default::default();
    for (powers, kinds) in &projection.weights {
        let monomial = (0..5).fold(1., |v, i| {
            v * ds[i].powi(i32::from(projection.route.physical_powers[i] - powers[i]))
        });
        for (r, factors) in kinds.iter().zip(angular_factors(d as f64)) {
            for (ep, row) in r.iter().enumerate() {
                let c = monomial * factors * eps.powi(ep as i32);
                for (z, w) in projected.iter_mut().flatten().zip(row.iter().flatten()) {
                    *z += *w * c;
                }
            }
        }
    }
    let monomials = terms.keys().collect::<Vec<_>>();
    let mut moments = vec![0.; monomials.len()];
    let axes = sphere(n);
    let perpendicular = sphere(n - 1);
    for (u, wu) in &axes {
        let mut house = u.iter().map(|v| -v).collect::<Vec<_>>();
        house[n - 1] += 1.;
        let norm2 = house.iter().map(|v| v * v).sum::<f64>();
        for (v, wv) in &perpendicular {
            let dot = house.iter().zip(v).map(|(a, b)| a * b).sum::<f64>();
            let correction = if norm2 == 0. { 0. } else { 2. * dot / norm2 };
            let v = (0..n)
                .map(|i| v.get(i).copied().unwrap_or_default() - correction * house[i])
                .collect::<Vec<_>>();
            let ka = u.iter().map(|v| kr * v).collect::<Vec<_>>();
            let lbv = u
                .iter()
                .zip(v)
                .map(|(u, v)| la * u + lb * v)
                .collect::<Vec<_>>();
            let trans =
                |x: &[f64], y: &[f64]| x[3..].iter().zip(&y[3..]).map(|(a, b)| a * b).sum::<f64>();
            let k_event = frame.to_event([k0, ka[0], ka[1], ka[2]]);
            let l_event = frame.to_event([l0, lbv[0], lbv[1], lbv[2]]);
            let x = [
                k_event[0],
                k_event[1],
                k_event[2],
                k_event[3],
                l_event[0],
                l_event[1],
                l_event[2],
                l_event[3],
                trans(&ka, &ka),
                trans(&ka, &lbv),
                trans(&lbv, &lbv),
            ];
            let powers = x.map(|x| [1., x, x * x, x * x * x, x * x * x * x]);
            for (moment, key) in moments.iter_mut().zip(&monomials) {
                let v = (0..11).fold(wu * wv, |a, i| a * powers[i][usize::from(key[i])]);
                *moment += v;
            }
        }
    }
    let mut direct: ColourHelicities = Default::default();
    for ((_, rows), m) in terms.iter().zip(moments) {
        for (ep, row) in rows.iter().enumerate() {
            let factor = m * eps.powi(ep as i32);
            for (z, w) in direct.iter_mut().flatten().zip(row.iter().flatten()) {
                *z += *w * factor;
            }
        }
    }
    let scale = direct
        .iter()
        .flatten()
        .copied()
        .map(norm)
        .fold(1e-100, f64::max);
    let error = direct
        .iter()
        .flatten()
        .zip(projected.iter().flatten())
        .map(|(x, y)| norm(*x - *y))
        .fold(0., f64::max);
    json!({"spin_dimension":d,"spatial_dimension":n,"orthogonal_frames":axes.len()*perpendicular.len(),"native_loop_invariants":[k2,l2,kl,2.*k0*q,2.*l0*q],"scalar_denominators":ds,"complex_helicity_colours":48,"largest_amplitude":scale,"max_absolute":error,"max_scaled":error/scale.max(1.),"relative_to_direct_nonzero_norm":error/scale})
}

pub(super) fn project(
    p: &PhaseSpacePoint,
    source: &str,
    weights: &str,
    directory: &str,
) -> Result<(), String> {
    let start = Instant::now();
    let dir = Path::new(directory);
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let line = BufReader::new(File::open(source).map_err(|e| e.to_string())?)
        .lines()
        .map(|l| {
            l.map_err(|e| e.to_string()).and_then(|s| {
                serde_json::from_str::<serde_json::Value>(&s).map_err(|e| e.to_string())
            })
        })
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .find(|v| {
            v["stage"] == "cartesian_and_transverse_polynomial"
                || v["stage"] == "scaleless_massless_vacuum"
        })
        .ok_or("no complete native tensor in JSONL")?;
    let point_source = if let Some(origin) = line.get("point") {
        if origin != &point_identity(p) {
            return Err("source graph refers to another physical event".into());
        }
        "recorded physical event"
    } else {
        if point_identity(p) != point_identity(&super::physical_point(0)?) {
            return Err("legacy Cartesian source without kinematic identity only supports the archived first event".into());
        }
        "original 500 GeV archival source"
    };
    let graph: TwoLoopGraphInfo =
        serde_json::from_value(line["native_graph"].clone()).map_err(|e| e.to_string())?;
    if gluon_self_energy_kind(&graph).is_none() {
        return Err("expected a two-loop massless gluon-current self-energy insertion".into());
    }
    if let Some(translation) = vacuum_translation(&graph) {
        let evidence = json!({"native_id":graph.id,"native_name":graph.name,"point":point_identity(p),"scaleless_massless_vacuum":true,"translation_q_numerators_and_denominator":translation,"signed_targets":0});
        write(
            &dir.join(format!("{}.targets.json", graph.id)),
            &Vec::<[i16; 5]>::new(),
        )?;
        let mut packet = evidence.clone();
        packet["rows"] = json!([]);
        write(&dir.join(format!("{}.scalar.json", graph.id)), &packet)?;
        write(&dir.join(format!("{}.check.json", graph.id)), &evidence)?;
        println!("{evidence}");
        return Ok(());
    }
    let terms = read_terms(Path::new(weights))?;
    let hash = digest(Path::new(weights))?;
    if line["cartesian_weight_blake3"]
        .as_str()
        .is_some_and(|s| s != hash)
    {
        return Err("Cartesian numerator differs from the recorded data digest".into());
    }
    let cartesian_witness_error = check_source_witnesses(&line, &terms)?;
    let projection = KiteProjection::from_terms(&graph, p, &terms)?;
    let frame = KiteFrame::from_point(p)?;
    let checks = [6, 7].map(|d| angular_check(frame, &terms, &projection, d));
    let maximum = checks
        .iter()
        .filter_map(|c| c["max_scaled"].as_f64())
        .fold(0., f64::max);
    if maximum > 1e-9 {
        return Err(format!(
            "angular reduction disagrees with fourth-order spherical quadrature by {maximum}"
        ));
    }
    let id = &graph.id;
    let targets = projection.weights.keys().collect::<Vec<_>>();
    write(&dir.join(format!("{id}.targets.json")), &targets)?;
    let rows = projection
        .weights
        .iter()
        .map(|(powers, w)| json!({"powers":powers,"angular_epsilon_helicity_colour":w}))
        .collect::<Vec<_>>();
    write(
        &dir.join(format!("{id}.scalar.json")),
        &json!({"native_id":id,"native_name":graph.name,"point":point_identity(p),"source_point_provenance":point_source,"cartesian_weight_blake3":hash,"recomputed_native_witness_scaled_error":cartesian_witness_error,"route":projection.route,"rows":rows}),
    )?;
    let evidence = json!({"native_id":id,"native_name":graph.name,"point":point_identity(p),"source_point_provenance":point_source,"cartesian_weight_blake3":hash,"recomputed_native_witness_scaled_error":cartesian_witness_error,"route":projection.route,"cartesian_monomials":terms.len(),"signed_targets":targets.len(),"angular_checks":checks,"seconds":start.elapsed().as_secs_f64(),"native_D9":line["check"]["max_scaled_error"],"native_colour_holdout":line["check"]["max_independent_colour_error"],"native_coherent_spin_holdout":line["check"]["max_coherent_spin_error"]});
    write(&dir.join(format!("{id}.check.json")), &evidence)?;
    println!("{evidence}");
    Ok(())
}

pub(super) fn integrate(
    point: &PhaseSpacePoint,
    directory: &str,
    table_path: &str,
    selection: &str,
) -> Result<(), String> {
    use pp_tth::amplitude::{GG_COLOUR_GRAM, colour_inner_product};
    use pp_tth::contraction::kite::{
        FactoredKiteWeights,
        assembly::{IntegratedKite, KiteDimensionSample},
    };
    use std::collections::BTreeSet;
    use std::f64::consts::PI;
    #[derive(Deserialize)]
    struct Signed {
        powers: [i16; 5],
        angular_epsilon_helicity_colour: FactoredKiteWeights,
    }
    #[derive(Deserialize)]
    struct Packet {
        point: serde_json::Value,
        native_id: String,
        native_name: String,
        rows: Vec<Signed>,
    }
    let table = read_table(table_path)?;
    let expected_count = match selection {
        "full" => 28,
        "chain" => 8,
        _ => 1,
    };
    let complete = matches!(selection, "full" | "chain");
    let mut files = Vec::new();
    for entry in std::fs::read_dir(directory).map_err(|e| e.to_string())? {
        let path = entry.map_err(|e| e.to_string())?.path();
        let n = path.file_name().unwrap_or_default().to_string_lossy();
        if n.ends_with(".scalar.json") && (complete || n == format!("{selection}.scalar.json")) {
            files.push(path);
        }
    }
    files.sort();
    if files.len() != expected_count {
        return Err(format!(
            "wrong number of signed gluon self-energy packets for {selection}: {}",
            files.len()
        ));
    }
    let born = GgBorn::from_point(point)?;
    let mt = point.top_mass();
    let s = born.s_hat / (mt * mt);
    let mut reduced = IntegratedKite::default();
    let mut samples = if complete {
        Vec::new()
    } else {
        [(17, 4), (23, 5), (31, 5)]
            .into_iter()
            .map(|q| KiteDimensionSample::new(rug::Rational::from(q), s))
            .collect()
    };
    let mut ids = BTreeSet::new();
    let mut targets = BTreeSet::new();
    let start = Instant::now();
    let mut graphs = Vec::new();
    for file in files {
        let packet: Packet = serde_json::from_reader(BufReader::new(
            File::open(&file).map_err(|e| e.to_string())?,
        ))
        .map_err(|e| e.to_string())?;
        if packet.point != point_identity(point) {
            return Err(
                "signed self-energy packet and physical readout refer to different events".into(),
            );
        }
        if !ids.insert(packet.native_id.clone()) {
            return Err("repeated native graph in self-energy sum".into());
        }
        let count = packet.rows.len();
        for row in packet.rows {
            targets.insert(row.powers);
            for sample in &mut samples {
                sample.add(&table, row.powers, &row.angular_epsilon_helicity_colour)?;
            }
            reduced.add(&table, s, row.powers, &row.angular_epsilon_helicity_colour)?;
        }
        graphs.push(json!({"id":packet.native_id,"name_at_one_active_light_species":packet.native_name,"signed_targets":count}));
    }
    if complete {
        let catalogue: serde_json::Value = serde_json::from_str(include_str!(
            "../../benchmarks/two-loop-gluon-self-energy.json"
        ))
        .map_err(|e| e.to_string())?;
        let name = if selection == "chain" {
            "iterated"
        } else {
            "proper"
        };
        let expected = catalogue["catalogue"]["graphs"][name]
            .as_array()
            .ok_or("missing gluon-propagator topology census")?
            .iter()
            .map(|r| {
                r["native_id"]
                    .as_str()
                    .ok_or("missing native ID in topology census")
                    .map(str::to_string)
            })
            .collect::<Result<BTreeSet<_>, _>>()?;
        if expected != ids {
            return Err("integrated packets differ from the physical five-flavour gluon-propagator topology census".into());
        }
    }
    let sampled=samples.iter().map(|x|json!({"D":x.dimension().to_string(),"P_and_S_over_s_native_coefficients":x.coefficients()})).collect::<Vec<_>>();
    let loop_factor = C64::new(0., -1.) / ((16. * PI * PI).powi(2) * mt);
    let kind = if selection == "chain" {
        SelfEnergyKind::Iterated
    } else {
        SelfEnergyKind::Proper
    };
    let current = born.helicities.each_ref().map(|h| h.three_gluon_current);
    let current_norm = current.iter().map(|z| 2. * z.norm_squared()).sum::<f64>();
    let mut report = Vec::new();
    let mut largest_literature = 0_f64;
    let mut largest_primitive = 0_f64;
    let current_scale =
        current.iter().copied().map(norm).fold(0., f64::max) / (16. * PI * PI).powi(2);
    if current_scale == 0. {
        return Err("all s-channel Born currents vanish at this event".into());
    }
    let series = reduced.laurent(s, 1.)?;
    let individual = if complete {
        serde_json::Value::Null
    } else {
        let archived = point_identity(point) == point_identity(&physical_point(0)?);
        super::kite_checks::compare(selection, s, &samples, &series, archived)?
    };
    for (power, raw) in series {
        let amplitude = raw.map(|r| r.map(|z| z * loop_factor));
        let mut inner = C64::default();
        let mut interference = C64::default();
        let mut colour_error = 0_f64;
        let mut maximum = 0_f64;
        for h in 0..16 {
            inner += current[h].conj() * (amplitude[h][0] - amplitude[h][1]);
            colour_error = colour_error
                .max(norm(amplitude[h][0] + amplitude[h][1]))
                .max(norm(amplitude[h][2]));
            maximum = maximum.max(amplitude[h].into_iter().map(norm).fold(0., f64::max));
            let left = [
                born.helicities[h].amplitudes[0],
                born.helicities[h].amplitudes[1],
                C64::default(),
            ];
            interference += colour_inner_product(&left, &GG_COLOUR_GRAM, &amplitude[h]);
        }
        let ratio = inner / current_norm * (16. * PI * PI).powi(2);
        let reference = literature_form_factor(kind, 1. / s, power);
        let mut maxim = 0_f64;
        for (h, w) in amplitude.iter().enumerate() {
            for (a, b) in w.iter().zip([current[h], -current[h], C64::default()]) {
                maxim = maxim.max(norm(*a - b * reference / (16. * PI * PI).powi(2)));
            }
        }
        let literature_error = norm(ratio - reference) / (1. + norm(reference));
        largest_literature = largest_literature.max(literature_error);
        let primitive_error = maxim / (current_scale * (1. + norm(reference)));
        largest_primitive = largest_primitive.max(primitive_error);
        report.push(json!({"power":power,"amplitudes_GeV_inverse":amplitude,"unaveraged_Born_interference":interference,"two_Re_spin_colour_summed_GeV_minus2":2.*interference.re,"complex_commutator_fit_stripped_of_loop_measure":ratio,"literature_full_pure_gauge":reference,"literature_fit_scaled_error":literature_error,"max_absolute_against_literature_all_48":maxim,"direct_literature_all_48_scaled":primitive_error,"native_maximum_GeV_inverse":maximum,"max_absolute_colour_commutator_residual":colour_error}));
    }
    println!(
        "{}",
        json!({"subprocess":"gg -> ttH","selection":selection,"graphs":graphs,"unique_signed_targets":targets.len(),"signed_rows_with_repetitions":reduced.targets,"first_master_weight":reduced.first_master_weight(),"unexpanded_master_weights":sampled,"individual_covariant_projector":individual,"s_over_mt_squared":s,"mu_squared_over_mt_squared":1.,"numerator_phase_and_two_loop_measure":"native times -i/[(16 pi²)² mt]","scalar_normalization":"two unit loop measures d^Dk/(i pi^(D/2)) with exp(2 gamma_E epsilon); physical +i0","benchmark":"Davydychev, Osland, Tarasov, hep-ph/9801380, Eqs. (6.3), (6.7) and (6.10) at xi=0","benchmark_url":"https://arxiv.org/pdf/hep-ph/9801380#page=10","full_gauge_comparison_required":complete,"max_literature_form_factor_scaled_error":largest_literature,"max_direct_literature_all_48_scaled":largest_primitive,"seconds":start.elapsed().as_secs_f64(),"coefficients":report})
    );
    if complete && largest_literature.max(largest_primitive) > 1e-8 {
        return Err(
            "complete pure-glue/ghost self energy failed its independent two-loop form factor"
                .into(),
        );
    }
    Ok(())
}
