//! Physical D099 pentagon and all its scalar pinches, with an external numeric control.
use pp_tth::families::{Family, Mass, Propagator, ScalarSector};
use pp_tth::kinematics::{Orientation, PhaseSpacePoint};
use pp_tth::master_bank::{BankPoint, PhysicalConnection, SectorCatalog};
use pp_tth::transport::CausalDomain;
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::{fs, path::Path, time::Instant};
use symbolica::domains::float::Complex;
use symbolica::prelude::*;
use symbolica_amflow::{Error, FlowOptions, LaurentExpansion, Precision, Result, RunContext};

fn family() -> Family {
    let shifts = [
        [0; 4],
        [0, 0, 1, 0],
        [-1, 0, 1, 0],
        [0, 1, 0, -1],
        [0, 0, 0, -1],
    ];
    Family {
        propagators: shifts
            .into_iter()
            .enumerate()
            .map(|(i, shift)| Propagator {
                mass: if i == 0 { Mass::Zero } else { Mass::Top },
                shift,
            })
            .collect(),
    }
}

fn paper_point() -> BankPoint {
    let transfer = |a, b| Rational::from(1) - Rational::from((a, b));
    BankPoint {
        higgs_mass_squared: Rational::from((12, 23)),
        coordinates: [
            Rational::from((778, 21)),
            transfer(390511, 14448),
            transfer(184, 25),
            transfer(119, 16),
            transfer(143162, 8925),
        ],
    }
}

const STEPS: [(i64, i64); 3] = [(0, 1), (1, 100), (1, 50)];

fn displacement(step: &Rational, five: bool) -> Vec<Rational> {
    if five {
        [(1, 1), (-1, 10), (1, 10), (1, 20), (-1, 5)]
            .map(|w| step * &Rational::from(w))
            .to_vec()
    } else {
        vec![step.clone()]
    }
}

fn spec(five: bool) -> Result<Value> {
    let anchor = paper_point();
    let mut points = Vec::new();
    for step in STEPS.map(Rational::from) {
        let mut x = anchor.coordinates.clone();
        for (coord, shift) in x.iter_mut().zip(displacement(&step, five)) {
            *coord += shift;
        }
        let event = PhaseSpacePoint::from_invariants(
            x.clone().map(|s| s.to_f64()),
            1.,
            anchor.higgs_mass_squared.to_f64().sqrt(),
            Orientation::Positive,
        )
        .map_err(|e| Error::InvalidInput(e.to_string()))?;
        points.push(
            json!({"ds":step.to_string(), "coordinates":x.map(|s|s.to_string()),
            "four_momenta_mt_units":event.momenta()}),
        );
    }
    let keys: BTreeSet<_> = family()
        .pinches()
        .iter()
        .map(ScalarSector::from_family)
        .filter(|k| !k.is_scaleless())
        .collect();
    let mut result = json!({"family":"gg_D099", "h":anchor.higgs_mass_squared.to_string(),
        "sectors":keys, "points":points});
    if five {
        result["chart"] = json!("five-dimensional");
    }
    Ok(result)
}

#[derive(Deserialize)]
struct Row {
    key: ScalarSector,
    /// Each row is [real, imaginary, absolute uncertainty], from ε^-2 to ε^0.
    orders: [[String; 3]; 3],
}

fn reference(
    rows: Vec<Row>,
    precision: Precision,
) -> Result<BTreeMap<ScalarSector, LaurentExpansion>> {
    let mut result = BTreeMap::new();
    for row in rows {
        let mut coefficients = BTreeMap::new();
        let mut comparison_errors = BTreeMap::new();
        for (power, [re, im, err]) in (-2..=0).zip(row.orders) {
            let value = precision.parse(&re, &im)?;
            let error = precision.parse(&err, "0")?.re;
            let weight = precision.norm(&value).to_f64().max(1.);
            if !precision.finite(&value)
                || !error.is_finite()
                || error.to_f64() < 0.
                || error.to_f64() > 1e-12 * weight
            {
                return Err(Error::Accuracy(
                    "pentagon external reference lacks 12 digits".into(),
                ));
            }
            coefficients.insert(power, value);
            comparison_errors.insert(power, error);
        }
        let series = LaurentExpansion {
            coefficients,
            comparison_errors,
            verified_digits: Some(12),
            working_bits: precision.bits,
            samples: 0,
            validation_samples: 0,
            refinements: 0,
        };
        if result.insert(row.key, series).is_some() {
            return Err(Error::InvalidInput(
                "duplicate pentagon reference sector".into(),
            ));
        }
    }
    Ok(result)
}

pub fn benchmark(five: bool) -> Result<()> {
    let args: Vec<_> = std::env::args_os().skip(2).collect();
    let geometry = spec(five)?;
    if args.len() == 1 && args[0] == "spec" {
        println!("{geometry}");
        return Ok(());
    }
    if args.is_empty() || args.len() > 2 {
        return Err(Error::InvalidInput(
            "usage: pentagon[5d] spec | pentagon[5d] oracle.json [native_boundary_directory | --kernel-cache=directory]".into(),
        ));
    }
    let err = |e: serde_json::Error| Error::InvalidInput(e.to_string());
    let mut oracle: Value = serde_json::from_slice(&fs::read(&args[0])?).map_err(err)?;
    if oracle["spec"] != geometry || (!five && oracle["proof"]["landau_disk_radius"] != "1/40") {
        return Err(Error::InvalidInput(
            "wrong pentagon reference geometry".into(),
        ));
    }
    let p = Precision { bits: 113 };
    let mut refs = Vec::new();
    for rows in oracle["values"]
        .as_array_mut()
        .ok_or_else(|| Error::InvalidInput("missing pentagon rows".into()))?
    {
        refs.push(reference(
            serde_json::from_value(rows.take()).map_err(err)?,
            p,
        )?);
    }
    if refs.len() != STEPS.len() {
        return Err(Error::InvalidInput(
            "wrong number of pentagon endpoints".into(),
        ));
    }
    let anchor = paper_point();
    let dir = [1, 0, 0, 0, 0].map(Rational::from);
    let catalog = SectorCatalog::from_families([family()]);
    let domain = five.then(|| CausalDomain::new(&catalog)).transpose()?;
    let local_cache = args
        .get(1)
        .and_then(|v| v.to_str())
        .and_then(|v| v.strip_prefix("--kernel-cache="))
        .map(Path::new);
    let now = Instant::now();
    let connection = match (five, local_cache) {
        (true, Some(path)) => PhysicalConnection::standard_cached(path, &catalog, anchor.clone())?,
        (false, Some(path)) => {
            PhysicalConnection::new_cached(path, &catalog, anchor.clone(), vec![dir])?
        }
        (true, None) => PhysicalConnection::standard(&catalog, anchor.clone())?,
        (false, None) => PhysicalConnection::new(&catalog, anchor.clone(), vec![dir])?,
    };
    let connection_seconds = now.elapsed().as_secs_f64();
    let keys = connection.masters.clone();
    let top = keys
        .iter()
        .position(|k| k.masses.len() == 5)
        .ok_or_else(|| Error::IncompleteReduction("missing pentagon corner".into()))?;
    let options = FlowOptions {
        digits: 12,
        workers: 1,
        ..Default::default()
    };
    let warm = FlowOptions {
        digits: 8,
        guard_digits: 5,
        workers: 1,
        ..Default::default()
    };
    let ctx = RunContext::default();
    let now = Instant::now();
    let (bank, origin, hit) = if let Some(path) = args.get(1).filter(|_| local_cache.is_none()) {
        let (bank, hit) = connection.prepare_cached(Path::new(path), 2, &options, &ctx)?;
        (bank, "native RustFlow AMF", Some(hit))
    } else {
        let series = keys
            .iter()
            .map(|k| {
                refs[0].get(k).cloned().ok_or_else(|| {
                    Error::IncompleteReduction("oracle missing a D099 source corner".into())
                })
            })
            .collect::<Result<Vec<_>>>()?;
        (
            connection.prepare_supplied(&anchor, &keys, series, 0, &options, &ctx)?,
            "binary128 OneLOop with direct COLLIER and rerouting checks",
            None,
        )
    };
    let prepare_seconds = now.elapsed().as_secs_f64();
    let mut endpoints = Vec::new();
    for (i, step) in STEPS.into_iter().map(Rational::from).enumerate() {
        let end = displacement(&step, five);
        let path_start = Instant::now();
        let (detour, certificate, real_certificate, real_seconds) = if let Some(domain) = &domain {
            let target = anchor.displaced(&bank.connection.directions, &end)?;
            let real = domain.certify_real(&anchor, &target)?;
            let real_seconds = path_start.elapsed().as_secs_f64();
            let cert = domain.route(&anchor, &target, 0.001)?;
            let exact = |v| Rational::from(rug::Rational::from_f64(v).unwrap());
            let detour = cert
                .waypoints
                .iter()
                .map(|point| {
                    point
                        .iter()
                        .zip(&anchor.coordinates)
                        .map(|(p, x)| Complex::new(exact(p[0]) - x, exact(p[1])))
                        .collect()
                })
                .collect();
            (detour, Some(cert), Some(real), real_seconds)
        } else {
            let midpoint = Complex::new(&step / &Rational::from(2), &step / &Rational::from(4));
            (vec![vec![midpoint]], None, None, 0.)
        };
        let path_seconds = path_start.elapsed().as_secs_f64() - real_seconds;
        let routes = [("real", vec![]), ("complex", detour)];
        let mut previous = None;
        for (name, waypoints) in routes.into_iter().take(if i == 0 { 1 } else { 2 }) {
            let now = Instant::now();
            let solved = bank.evaluate(&end, &waypoints, &warm, &ctx)?;
            let seconds = now.elapsed().as_secs_f64();
            let mut max_absolute = 0f64;
            let mut max_scaled = 0f64;
            let mut max_route_difference = 0f64;
            let mut pentagon = Vec::new();
            let mut numerical_digest = blake3::Hasher::new();
            let mut exact_digest = blake3::Hasher::new();
            for (j, key) in keys.iter().enumerate() {
                let reference = refs[i].get(key).ok_or_else(|| {
                    Error::IncompleteReduction("oracle missing endpoint corner".into())
                })?;
                for power in -2..=0 {
                    let e = (power + 2) as usize;
                    let got = &solved.coefficients[e][j];
                    let want = &reference.coefficients[&power];
                    for number in [
                        &got.re,
                        &got.im,
                        &solved.errors[e][j],
                        &solved.transport_errors[e][j],
                    ] {
                        numerical_digest.update(number.to_string().as_bytes());
                        numerical_digest.update(&[0]);
                        // Symbolica's Display rounds to significant decimal digits.
                        // The raw hexadecimal spelling round-trips at the stated precision.
                        let raw = number.as_raw();
                        exact_digest.update(&raw.prec().to_le_bytes());
                        exact_digest.update(raw.to_string_radix(16, None).as_bytes());
                        exact_digest.update(&[0]);
                    }
                    let delta = p.norm(&p.sub(got, want)).to_f64();
                    let error = solved.errors[e][j].to_f64();
                    let ref_error = reference.comparison_errors[&power].to_f64();
                    let scale = p.norm(want).to_f64().max(1.);
                    if delta > error + ref_error || delta > 1e-8 * scale {
                        return Err(Error::Accuracy(format!(
                            "D099 {name} ds={step}, column {j}, epsilon^{power}: difference {delta:e} exceeds accuracy"
                        )));
                    }
                    if let Some(prev) = &previous {
                        let v: &pp_tth::transport::MasterSolution = prev;
                        let twin = p.norm(&p.sub(&v.coefficients[e][j], got)).to_f64();
                        if twin
                            > v.transport_errors[e][j].to_f64()
                                + solved.transport_errors[e][j].to_f64()
                        {
                            return Err(Error::Accuracy(format!(
                                "D099 real/complex disagreement at {j}, epsilon^{power}"
                            )));
                        }
                        max_route_difference = max_route_difference.max(twin);
                    }
                    max_absolute = max_absolute.max(delta);
                    max_scaled = max_scaled.max(delta / scale);
                    if j == top {
                        pentagon.push(json!({"power":power, "value":[got.re.to_string(),got.im.to_string()],
                            "oracle":[want.re.to_string(),want.im.to_string()],
                            "absolute_error":error,"reference_error":ref_error,"absolute_difference":delta}));
                    }
                }
            }
            endpoints.push(json!({"ds":step.to_string(),"displacements":end.iter().map(|x|x.to_string()).collect::<Vec<_>>(),
                "route":name,"absolute_causal_route": if name=="complex" {certificate.as_ref()} else {real_certificate.as_ref()},
                "causal_construction_seconds":if name=="complex" {path_seconds} else {real_seconds},
                "imaginary_waypoint_displacements":waypoints.iter().map(|p|p.iter().map(|v|v.im.to_string()).collect::<Vec<_>>()).collect::<Vec<_>>(),
                "kernel_seconds":seconds,"charts":solved.diagnostics.steps,"verified_digits":solved.verified_digits,
                "ordered_values_and_errors_blake3":numerical_digest.finalize().to_hex().to_string(),
                "ordered_precision_and_exact_hex_blake3":exact_digest.finalize().to_hex().to_string(),
                "complex_values_checked":keys.len()*3,"maximum_absolute_difference":max_absolute,
                "maximum_scaled_difference":max_scaled,"maximum_real_complex_difference":max_route_difference,"pentagon":pentagon}));
            previous = Some(solved);
        }
    }
    let out = json!({"process":"gg ttH D099 five-line scalar and its full differential closure",
        "measure":"d^Dk/(i pi^(D/2)), D=4-2epsilon, mt^2=1, Feynman +i0",
        "source":origin,"native_cache_hit":hit,"master_count":keys.len(),"points":geometry["points"],"h":geometry["h"],
        "physical_chart_dimensions":bank.connection.directions.len(),
        "restored_derivative_rows":bank.connection.restored_derivative_rows,
        "prepared_kernel_cache_hit":bank.preparation().kernel_cache_hit, "prepared_kernel_cache_key":bank.preparation().kernel_cache_key,
        "landau_and_phase_space":oracle["proof"],"external_library_checks":oracle["independent"],
        "connection_seconds":connection_seconds,"source_preparation_seconds":prepare_seconds,
        "kernel_preparation_seconds":bank.preparation().physical_connection.as_secs_f64(),"endpoints":endpoints});
    println!("{}", serde_json::to_string_pretty(&out).map_err(err)?);
    Ok(())
}
