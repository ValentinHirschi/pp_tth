use pp_tth::families::{Family, Inventory, Mass, Propagator};
use pp_tth::master_bank::{BankPoint, PhysicalConnection, SectorCatalog};
use serde_json::{Value, json};
use std::time::Instant;
use symbolica::prelude::{Rational, RealLike};
use symbolica_amflow::{FlowOptions, Precision, RunContext};

fn ratio(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}
fn paper1() -> BankPoint {
    BankPoint {
        higgs_mass_squared: ratio(12, 23),
        coordinates: [
            ratio(778, 21),
            Rational::from(1) - ratio(390511, 14448),
            Rational::from(1) - ratio(184, 25),
            Rational::from(1) - ratio(119, 16),
            Rational::from(1) - ratio(143162, 8925),
        ],
    }
}
fn prop(mass: Mass, shift: [i16; 4]) -> Propagator {
    Propagator { mass, shift }
}

pub fn run(input: &Value, kind: &str, mode: &str) -> Result<Value, String> {
    let anchor = paper1();
    let mut directions = vec![[1, 0, 0, 0, 0].map(Rational::from)];
    let catalog = match kind {
        "qqbar" | "gg" | "qqbar-full" | "gg-full" => {
            let channel = kind.trim_end_matches("-full");
            if channel != kind {
                directions = (0..5)
                    .map(|i| std::array::from_fn(|j| Rational::from(i64::from(i == j))))
                    .collect();
            }
            let inventory: Inventory =
                serde_json::from_value(input["channels"][channel]["inventory"].clone())
                    .map_err(|e| e.to_string())?;
            SectorCatalog::new(&inventory)
        }
        "bubbles" => {
            let inventory: Inventory =
                serde_json::from_value(input["channels"]["qqbar"]["inventory"].clone())
                    .map_err(|e| e.to_string())?;
            SectorCatalog::from_families(
                inventory
                    .pinches()
                    .into_iter()
                    .filter(|f| f.propagators.len() <= 2),
            )
        }
        "gg-pentagon" => SectorCatalog::from_families([Family {
            propagators: vec![
                prop(Mass::Zero, [0; 4]),
                prop(Mass::Top, [0, 0, 1, 0]),
                prop(Mass::Top, [-1, 0, 1, 0]),
                prop(Mass::Top, [0, 1, 0, -1]),
                prop(Mass::Top, [0, 0, 0, -1]),
            ],
        }]),
        "mixed-triangle" => {
            directions = vec![
                [0, 1, 0, 0, 0].map(Rational::from),
                [0, 0, 0, 0, 1].map(Rational::from),
            ];
            SectorCatalog::from_families([Family {
                propagators: vec![
                    prop(Mass::Zero, [0; 4]),
                    prop(Mass::Top, [-1, 0, 1, 0]),
                    prop(Mass::Top, [0, 1, 0, -1]),
                ],
            }])
        }
        "heavy-triangle" => {
            directions = vec![
                [1, -1, 0, 0, 0].map(Rational::from),
                [0, -1, 0, 0, 0].map(Rational::from),
            ];
            SectorCatalog::from_families([Family {
                propagators: vec![
                    prop(Mass::Top, [0; 4]),
                    prop(Mass::Top, [1, 1, 0, 0]),
                    prop(Mass::Top, [0, 0, 1, 1]),
                ],
            }])
        }
        "light-bubble" => SectorCatalog::from_families([Family {
            propagators: vec![prop(Mass::Zero, [0; 4]), prop(Mass::Zero, [1, 1, 0, 0])],
        }]),
        "tadpole" => SectorCatalog::from_families([Family {
            propagators: vec![prop(Mass::Top, [0; 4])],
        }]),
        _ => {
            return Err(
                "expected gg, qqbar, gg-full, qqbar-full, gg-pentagon, bubbles, mixed-triangle, heavy-triangle, light-bubble or tadpole"
                    .into(),
            );
        }
    };
    let nvar = directions.len();
    let start = Instant::now();
    let connection = match std::env::var_os("PP_TTH_BENCH_CACHE") {
        Some(path) => PhysicalConnection::new_cached(
            std::path::Path::new(&path),
            &catalog,
            anchor.clone(),
            directions.clone(),
        ),
        None => PhysicalConnection::new(&catalog, anchor.clone(), directions.clone()),
    }
    .map_err(|e| e.to_string())?;
    let mut out = json!({"selection":kind,"coordinates":anchor.coordinates.map(|x|x.to_string()),"h":anchor.higgs_mass_squared.to_string(),"directions":directions.iter().map(|a|a.clone().map(|x|x.to_string())).collect::<Vec<_>>(),"connection_seconds":start.elapsed().as_secs_f64(),"masters":connection.masters.len(),"epsilon_shear":connection.epsilon_shear,
        "restored_raw_derivative_rows":connection.restored_derivative_rows,"cumulative_raw_derivative_seconds":connection.cumulative_raw_derivatives.as_secs_f64(),"scalar_geometry_seconds":connection.scalar_geometry.as_secs_f64(),"scalar_derivatives_seconds":connection.scalar_derivatives.as_secs_f64(),
        "amf_parent_sizes":connection.source_plan.groups.iter().map(|g|g.parent.masses.len()).collect::<Vec<_>>(),
        "amf_group_sizes":connection.source_plan.groups.iter().map(|g|g.targets.len()).collect::<Vec<_>>()});
    if mode == "connection" {
        return Ok(out);
    }
    if mode != "validate" && mode != "amf" {
        return Err("expected connection, amf or validate".into());
    }
    let ctx = RunContext {
        progress: Some(std::sync::Arc::new(|event| match event {
            symbolica_amflow::Progress::Stage { name }
                if name.starts_with("ttH native AMF group") =>
            {
                eprintln!("{name}")
            }
            symbolica_amflow::Progress::Sample { index, total }
                if index == 0 || (index + 1) % 8 == 0 || index + 1 == total =>
            {
                eprintln!("AMF ε sample {}/{total}", index + 1)
            }
            _ => (),
        })),
        ..Default::default()
    };
    let mut opts = FlowOptions {
        digits: 12,
        workers: 1,
        ..Default::default()
    };
    if let Some(dir) = std::env::var_os("PP_TTH_BENCH_CACHE") {
        let directory = std::path::PathBuf::from(dir);
        opts.cache_directory = Some(directory.join("analytic"));
        opts.sample_cache_directory = Some(directory.join("samples"));
    }
    let start = Instant::now();
    let (bank, hit) = if let Some(dir) = std::env::var_os("PP_TTH_BENCH_CACHE") {
        connection.prepare_cached(&std::path::PathBuf::from(dir), 2, &opts, &ctx)
    } else {
        connection.prepare(2, &opts, &ctx).map(|b| (b, false))
    }
    .map_err(|e| e.to_string())?;
    out["source_cache_hit"] = json!(hit);
    out["source_seconds"] = json!(start.elapsed().as_secs_f64());
    out["source_digits"] = json!(bank.preparation().source_verified_digits);
    out["groups_seconds"] = json!(
        bank.groups
            .iter()
            .map(|g| g.wall.as_secs_f64())
            .collect::<Vec<_>>()
    );
    out["source_group_reused_columns"] = json!(
        bank.groups
            .iter()
            .map(|g| g.reused_columns)
            .collect::<Vec<_>>()
    );
    let warm = FlowOptions {
        digits: 8,
        guard_digits: 5,
        workers: 1,
        ..Default::default()
    };
    let delta: Vec<_> = (0..nvar)
        .map(|i| ratio(if i % 2 == 0 { 1 } else { -1 }, 50))
        .collect();
    let start = Instant::now();
    let endpoint = bank
        .evaluate(&delta, &[], &warm, &ctx)
        .map_err(|e| e.to_string())?;
    out["warm_seconds"] = json!(start.elapsed().as_secs_f64());
    out["warm_digits"] = json!(endpoint.verified_digits);
    out["warm_charts"] = json!(endpoint.diagnostics.steps);
    out["epsilon_zero"] = json!(
        endpoint.coefficients[2]
            .iter()
            .map(|c| [c.re.to_string(), c.im.to_string()])
            .collect::<Vec<_>>()
    );
    if mode == "validate" {
        let target = bank
            .connection
            .anchor
            .displaced(&directions, &delta)
            .map_err(|e| e.to_string())?;
        let check = bank
            .connection
            .source_plan
            .solve(
                &target.higgs_mass_squared,
                &target.coordinates,
                2,
                &opts,
                &ctx,
            )
            .map_err(|e| e.to_string())?;
        let p = Precision::decimal(42).map_err(|e| e.to_string())?;
        let mut worst = 0f64;
        let mut worst_scaled = 0f64;
        for (k, row) in endpoint.coefficients.iter().enumerate() {
            let order = k as i32 - 2;
            for (c, val) in row.iter().enumerate() {
                let base = &check.ordered[c];
                let reference = &base.coefficients[&order];
                let abs = p.norm(&p.sub(val, reference)).to_f64();
                let scale = p.norm(reference).to_f64().max(1.);
                let bound = endpoint.errors[k][c].to_f64()
                    + base.comparison_errors[&order].to_f64()
                    + scale
                        * 10f64
                            .powi(-(base.verified_digits.ok_or("unverified endpoint AMF")? as i32));
                if abs > bound {
                    return Err(format!(
                        "bank endpoint ε^{order} column {c}: difference {abs:e} > combined uncertainty {bound:e}"
                    ));
                }
                worst = worst.max(abs);
                worst_scaled = worst_scaled.max(abs / scale);
            }
        }
        let reused = check.groups.iter().map(|g| g.reused_columns).sum::<usize>();
        out["endpoint_native_seconds"] = json!(check.wall.as_secs_f64());
        out["endpoint_reused_scalar_columns"] = json!(reused);
        if reused == 0 {
            out["fresh_amf_seconds"] = json!(check.wall.as_secs_f64());
        }
        out["max_complex_abs_difference"] = json!(worst);
        out["max_scaled_difference"] = json!(worst_scaled);
    }
    Ok(out)
}
