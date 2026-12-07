//! Signed, unaveraged double-light bare and UV-renormalized interferences.
//! Read a measured physical RustFlow boundary, or run an independent gamma
//! and external-spin cross-check with benchmarks/validate-two-loop-light-squared.py.
#[allow(dead_code)]
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "support/massless_bubble.rs"]
mod massless_bubble;

use controls::{Event, Result};
use pp_tth::{
    amplitude::{C64, GgBorn, QqBorn},
    kinematics::{Orientation, PhaseSpacePoint},
    two_loop::double_polarization::{
        MasslessBubbleSpectrum,
        light_squared::{LightSquaredProjection, LightSquaredResult},
    },
    two_loop_ir::full_gluon::gluon_flavour_components,
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, time::Instant};

fn number(v: &Value) -> Result<f64> {
    Ok(v.as_str()
        .ok_or("expected a rational string")?
        .parse::<rug::Rational>()?
        .to_f64())
}

fn measured_bubble() -> Result<MasslessBubbleSpectrum> {
    let data: Value = serde_json::from_str(include_str!("../benchmarks/transport/bubble.json"))?;
    let row = &data["warm"]["cases"][0];
    let x = number(&row["x"])?;
    let mut coefficients = [C64::new(0., 0.); 4];
    let mut errors = [0.; 4];
    let mut found = [false; 5];
    for q in row["coefficients"]
        .as_array()
        .ok_or("missing native spectrum")?
    {
        let n = q["power"].as_i64().ok_or("missing power")?;
        if !(-2..=2).contains(&n) {
            return Err("unexpected native power".into());
        }
        let value = C64::new(
            q["re"].as_str().ok_or("missing real")?.parse()?,
            q["im"].as_str().ok_or("missing imaginary")?.parse()?,
        );
        let bound = q["absolute_error_bound"]
            .as_f64()
            .ok_or("missing native error")?;
        found[(n + 2) as usize] = true;
        if n == -2 {
            if value.norm_squared().sqrt() > bound {
                return Err("unresolved native double pole".into());
            }
        } else {
            coefficients[(n + 1) as usize] = value;
            errors[(n + 1) as usize] = bound;
        }
    }
    if found.contains(&false) {
        return Err("incomplete native spectrum".into());
    }
    Ok(MasslessBubbleSpectrum::from_coefficients(
        x,
        coefficients,
        errors,
    )?)
}

fn physical_events() -> Result<Vec<Event>> {
    let mut events = controls::events()?;
    let data: Value = serde_json::from_str(include_str!(
        "../benchmarks/oracle/two_loop/amplitude_points.json"
    ))?;
    for i in 1..=4 {
        let name = format!("chen{i}");
        let q = &data["points"][&name];
        let x = q["native_chart"]
            .as_array()
            .ok_or("missing Chen chart")?
            .iter()
            .map(number)
            .collect::<Result<Vec<_>>>()?
            .try_into()
            .map_err(|_| "five invariants required")?;
        let mass_ratio = number(&q["higgs_mass_squared_over_mt_squared"])?;
        events.push(Event {
            name,
            point: PhaseSpacePoint::from_invariants(
                x,
                1.,
                mass_ratio.sqrt(),
                Orientation::Negative,
            )?,
            mu_squared: number(&q["mu_squared_over_mt_squared"])?,
            paper: None,
        });
    }
    let boosted: Value = serde_json::from_str(include_str!(
        "../benchmarks/oracle/two_loop_gg/boosted_born.json"
    ))?;
    for q in boosted["events"]
        .as_array()
        .ok_or("missing boosted events")?
    {
        let p: [[f64; 4]; 5] = serde_json::from_value(q["momenta_E_px_py_pz_GeV"].clone())?;
        let mt = q["mt_GeV"].as_f64().ok_or("missing mt")?;
        let mh = q["mH_GeV"].as_f64().ok_or("missing Higgs mass")?;
        events.push(Event {
            name: q["point"].as_str().ok_or("missing boosted name")?.into(),
            point: PhaseSpacePoint::new(p.map(|v| v.map(|c| c / mt)), 1., mh / mt)?,
            mu_squared: 1.,
            paper: None,
        });
    }
    Ok(events)
}

fn scaled<const N: usize>(
    a: &LightSquaredResult<N>,
    b: &LightSquaredResult<N>,
    factor: f64,
) -> Result<f64> {
    let mut max = 0_f64;
    let mut check = |x: C64, y: C64| {
        let change = (x * factor - y).norm_squared().sqrt() / y.norm_squared().sqrt().max(1e-20);
        max = max.max(change);
    };
    for (x, y) in a.helicities.iter().zip(&b.helicities) {
        for n in 0..6 {
            for j in 0..N {
                check(x.bare_amplitude[n][j], y.bare_amplitude[n][j]);
                check(
                    x.renormalized_amplitude[n][j],
                    y.renormalized_amplitude[n][j],
                );
            }
            check(x.bare_interference[n], y.bare_interference[n]);
            check(
                x.renormalized_interference[n],
                y.renormalized_interference[n],
            );
        }
    }
    for (x, y) in [
        (&a.cdr_bare_interference, &b.cdr_bare_interference),
        (
            &a.cdr_renormalized_interference,
            &b.cdr_renormalized_interference,
        ),
    ] {
        for n in 0..6 {
            check(x[n], y[n]);
        }
    }
    if max > 1e-10 {
        return Err(format!("flavour multiplicity failed at {max}").into());
    }
    Ok(max)
}

fn error_discs<const N: usize>(
    nominal: &LightSquaredResult<N>,
    changed: &LightSquaredResult<N>,
) -> Result<f64> {
    let mut largest = 0_f64;
    let mut check = |x: C64, y: C64, err: f64| -> Result<()> {
        let delta = (x - y).norm_squared().sqrt();
        let rounding = 256. * f64::EPSILON * x.norm_squared().sqrt().max(y.norm_squared().sqrt());
        if delta > err * (1. + 1e-9) + rounding {
            return Err(format!("source error {delta:e} exceeds {err:e}").into());
        }
        if err > 0. {
            largest = largest.max(delta / err);
        }
        Ok(())
    };
    for ren in [false, true] {
        let (bound, hv, hw, cdr, cw) = if ren {
            (
                &nominal.renormalized_scalar_abs_errors,
                &nominal.renormalized_interference,
                &changed.renormalized_interference,
                &nominal.cdr_renormalized_interference,
                &changed.cdr_renormalized_interference,
            )
        } else {
            (
                &nominal.bare_scalar_abs_errors,
                &nominal.bare_interference,
                &changed.bare_interference,
                &nominal.cdr_bare_interference,
                &changed.cdr_bare_interference,
            )
        };
        for i in 0..6 {
            check(hv[i], hw[i], bound.hv_interference[i])?;
            check(cdr[i], cw[i], bound.cdr_interference[i])?;
            for (k, (h, v)) in nominal
                .helicities
                .iter()
                .zip(&changed.helicities)
                .enumerate()
            {
                let (a, b, z, w) = if ren {
                    (
                        &h.renormalized_amplitude[i],
                        &v.renormalized_amplitude[i],
                        h.renormalized_interference[i],
                        v.renormalized_interference[i],
                    )
                } else {
                    (
                        &h.bare_amplitude[i],
                        &v.bare_amplitude[i],
                        h.bare_interference[i],
                        v.bare_interference[i],
                    )
                };
                check(z, w, bound.helicity_interference[k][i])?;
                for j in 0..N {
                    check(a[j], b[j], bound.helicity_amplitude[k][i])?;
                }
            }
        }
    }
    Ok(largest)
}

fn main() -> Result<()> {
    let then = Instant::now();
    let projection = LightSquaredProjection::prepare()?;
    let weight_seconds = then.elapsed().as_secs_f64();
    let source = measured_bubble()?;
    let inflated = [1e-5, 2e-5, 4e-5, 8e-5];
    let trial_source = MasslessBubbleSpectrum::from_coefficients(
        source.s_over_mt_squared,
        source.coefficients,
        inflated,
    )?;
    let moved_source = MasslessBubbleSpectrum::from_coefficients(
        source.s_over_mt_squared,
        array::from_fn(|j| {
            let a = j as f64 + 0.25;
            source.coefficients[j] + C64::new(a.sin(), a.cos()) * (0.875 * inflated[j])
        }),
        [0.; 4],
    )?;
    let mut rows = Vec::new();
    let stripped = (16. * PI * PI).powi(2);
    for e in physical_events()? {
        let bq = QqBorn::from_point(&e.point)?;
        let bg = GgBorn::from_point(&e.point)?;
        let x = bq.s_hat / bq.top_mass.powi(2);
        let start = Instant::now();
        let bubble = source.at_virtuality(x)?;
        let evolution_seconds = start.elapsed().as_secs_f64();
        let max_bubble = bubble
            .coefficients
            .iter()
            .zip(massless_bubble::light_bubble(x).coefficients)
            .map(|(a, b)| (*a - b).norm_squared().sqrt())
            .fold(0_f64, f64::max);
        if max_bubble > 3e-12 {
            return Err("native endpoint failed independent analytic bubble".into());
        }
        let start = Instant::now();
        let q = projection.qqbar(&bq, &bubble, e.mu_squared, 1)?;
        let qq_seconds = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let g = projection.gg(&bg, &bubble, e.mu_squared, 1)?;
        let gg_seconds = start.elapsed().as_secs_f64();
        let mut scaling = 0_f64;
        for n in [0, 5] {
            let f = f64::from(n).powi(2);
            scaling = scaling.max(scaled(
                &q,
                &projection.qqbar(&bq, &bubble, e.mu_squared, n)?,
                f,
            )?);
            scaling = scaling.max(scaled(
                &g,
                &projection.gg(&bg, &bubble, e.mu_squared, n)?,
                f,
            )?);
        }
        let trial = trial_source.at_virtuality(x)?;
        let moved = moved_source.at_virtuality(x)?;
        let coverage = error_discs(
            &projection.qqbar(&bq, &trial, e.mu_squared, 1)?,
            &projection.qqbar(&bq, &moved, e.mu_squared, 1)?,
        )?
        .max(error_discs(
            &projection.gg(&bg, &trial, e.mu_squared, 1)?,
            &projection.gg(&bg, &moved, e.mu_squared, 1)?,
        )?);
        let ir = gluon_flavour_components(&e.point, e.mu_squared, None, None)?;
        let mut ir_diff = 0_f64;
        for n in 0..4 {
            let c = ir.cdr_spin_sum[3][n].ok_or("missing gg CDR quadratic IR pole")?;
            ir_diff = ir_diff.max(
                (g.cdr_renormalized_interference[n] * stripped - c)
                    .norm_squared()
                    .sqrt(),
            );
            for ((_, ref_h), h) in ir.hv_helicities.iter().zip(&g.helicities) {
                let r = ref_h[3][n].ok_or("missing gg HV quadratic IR pole")?;
                ir_diff = ir_diff.max(
                    (h.renormalized_interference[n] * stripped - r)
                        .norm_squared()
                        .sqrt(),
                );
            }
            if q.cdr_renormalized_interference[n].norm_squared().sqrt() * stripped
                > 1e-10 * bq.spin_colour_sum
            {
                return Err("quark-channel UV-renormalized poles did not cancel".into());
            }
        }
        if ir_diff > 1e-10 * bg.spin_colour_sum {
            return Err(format!("{} IR operator residual {ir_diff}", e.name).into());
        }
        rows.push(json!({"point":e.name,"momenta":e.point.momenta(),"top_mass":e.point.top_mass(),"s_over_mt_squared":x,"mu_squared_over_mt_squared":e.mu_squared/bq.top_mass.powi(2),
            "qqbar_born":bq.spin_colour_sum,"gg_born":bg.spin_colour_sum,"qqbar":q,"gg":g,
            "seconds":{"bubble_evolution":evolution_seconds,"qqbar_projection":qq_seconds,"gg_projection":gg_seconds},
            "max_absolute_native_bubble_analytic_difference":max_bubble,"max_scaled_flavour_difference":scaling,
            "max_fraction_of_input_error_bound_exercised":coverage,"max_stripped_gg_ir_residual_over_born":ir_diff/bg.spin_colour_sum}));
    }
    println!(
        "{}",
        serde_json::to_string(
            &json!({"schema":"pp-tth-two-loop-light-squared-v1","source":"benchmarks/transport/bubble.json",
        "source_s_over_mt_squared":source.s_over_mt_squared,"weight_preparation_seconds":weight_seconds,"points":rows})
        )?
    );
    Ok(())
}
