//! Compare individual native projections with an independently traced, covariant
//! two-point numerator, before the 28 graphs are summed.
use super::*;
use pp_tth::contraction::kite::assembly::KiteDimensionSample;
use std::{collections::BTreeMap, f64::consts::PI, path::Path};

pub(super) fn compare(
    id: &str,
    s: f64,
    samples: &[KiteDimensionSample],
    series: &BTreeMap<i32, ColourHelicities>,
    archived: bool,
) -> Result<serde_json::Value, String> {
    let ghost = match id {
        "2ac4f3a1d55ebb01a1e2c504525a9d54" => false,
        "4dbcab2dd46b31f984a78fa2171fabd0" => true,
        _ => return Ok(serde_json::Value::Null),
    };
    // The external multipliers can also be inferred from the ratio P/U,
    // without any use of the independent external-spin reference.
    let normalized = |d: f64| {
        if ghost {
            [
                -1. / (4. * (d - 4.) * (d - 1.)),
                (d * d - 2. * d - 2.) / (3. * (d - 4.).powi(2) * (d - 1.)),
            ]
        } else {
            [
                (23. * d * d - 117. * d + 107.) / (2. * (d - 4.) * (d - 1.)),
                2. * (6. * d.powi(3) - 71. * d * d + 196. * d - 74.)
                    / (3. * (d - 4.).powi(2) * (d - 1.)),
            ]
        }
    };
    let mut multipliers: ColourHelicities = Default::default();
    let mut native = Vec::new();
    for (i, sample) in samples.iter().enumerate() {
        let d = sample.dimension().to_f64();
        let f = normalized(d);
        let rows = sample.coefficients();
        if i == 0 {
            let denominator = f[0] * f[0] + f[1] * f[1];
            for h in 0..16 {
                for c in 0..3 {
                    multipliers[h][c] = (rows[0][h][c] * f[0] + rows[1][h][c] * f[1]) / denominator;
                }
            }
        }
        native.push((f, rows));
    }
    let expected_file = Path::new("benchmarks/two-loop-gluon-kite-witness.json");
    let independent = if archived {
        let witness: serde_json::Value = serde_json::from_str(include_str!(
            "../../benchmarks/two-loop-gluon-kite-witness.json"
        ))
        .map_err(|e| e.to_string())?;
        let witness = if ghost {
            &witness["ghost_kite"]
        } else {
            &witness
        };
        let states = witness["W_T_multipliers_at_archived_mt_1"]
            .as_array()
            .ok_or("missing independent signed external states at archived event")?;
        if witness["graph"] != id || states.len() != 16 {
            return Err("wrong independent self-energy phase/colour reference".into());
        }
        let mut external: ColourHelicities = Default::default();
        for (i, state) in states.iter().enumerate() {
            external[i] = serde_json::from_value(state["ordered_native_raw_multiplier"].clone())
                .map_err(|e| e.to_string())?;
        }
        Some(external)
    } else {
        None
    };
    let external = independent.as_ref().unwrap_or(&multipliers);
    let mut master_error = 0_f64;
    let mut master_relative = 0_f64;
    for (f, rows) in &native {
        for m in 0..2 {
            let scale = external
                .iter()
                .flatten()
                .map(|v| norm(*v * f[m]))
                .fold(1., f64::max);
            for (a, b) in rows[m].iter().flatten().zip(external.iter().flatten()) {
                let delta = norm(*a - *b * f[m]);
                master_error = master_error.max(delta);
                master_relative = master_relative.max(delta / scale);
            }
        }
    }
    let z3 = 1.2020569031595942;
    let euclidean = if ghost {
        [
            -1. / 48.,
            -19. / 96.,
            (-627. + 2. * PI * PI + 144. * z3) / 576.,
        ]
    } else {
        [
            247. / 24.,
            5531. / 144.,
            (92075. - 3024. * z3 - 1482. * PI * PI) / 864.,
        ]
    };
    let log = C64::new(-s.ln(), PI) * 2.;
    let evolution = [C64::new(1., 0.), log, log * log * 0.5];
    let mut poles_finite = 0_f64;
    let mut per_order = Vec::new();
    for (&power, row) in series {
        let f = if (-2..=0).contains(&power) {
            let n = (power + 2) as usize;
            (0..=n).fold(C64::default(), |z, k| z + evolution[k] * euclidean[n - k])
        } else {
            C64::default()
        };
        let scale = external
            .iter()
            .flatten()
            .map(|v| norm(*v * f))
            .fold(1., f64::max);
        let diff = row
            .iter()
            .flatten()
            .zip(external.iter().flatten())
            .map(|(a, b)| norm(*a - *b * f))
            .fold(0., f64::max);
        poles_finite = poles_finite.max(diff / scale);
        per_order.push(json!({"epsilon":power,"analytic_transverse_scalar":f,"max_difference_all_48":diff,"scaled_error":diff/scale}));
    }
    let out = json!({"independent_projectors":"benchmarks/two-loop-gluon-kite-projectors.json","independent_external_phase_and_colour":independent.is_some(),"external_state_file":expected_file,"master_columns_probed":2,"complex_entries_at_three_dimensions":native.len()*2*48,"max_master_absolute_error":master_error,"max_master_scaled_error":master_relative,"max_pole_finite_scaled_error":poles_finite,"pole_finite":per_order});
    if master_relative > 1e-8 || poles_finite > 1e-8 {
        return Err(format!(
            "signed native two-loop integrals disagree with the independent covariant projector: {out}"
        ));
    }
    Ok(out)
}
