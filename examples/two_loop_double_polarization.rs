//! Mixed n_l n_h two-loop amplitudes. Evaluate both channels on eight events
//! and compare the complete qq̄ coefficient to the published two-loop answer.
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "two_loop_double_polarization/error_controls.rs"]
mod error_controls;
#[path = "two_loop_double_polarization/independent_bank.rs"]
mod independent_bank;
#[path = "support/closed_top_integrals.rs"]
mod integrals;
#[path = "support/ordered_fermion_masters.rs"]
mod ordered_fermion_masters;

use controls::{Event, Result, Row, check, events, read_csv};
use pp_tth::{
    amplitude::{C64, GgBorn, QqBorn},
    transport::ClosedTopPoint,
    two_loop::double_polarization::{
        MassiveGluonSpectrum, MasslessBubbleSpectrum, MixedFermionProjection, POWERS,
        QqMixedFermions,
    },
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, time::Instant};
use symbolica::prelude::Rational;

const EULER: f64 = 0.577_215_664_901_532_9;
#[path = "support/massless_bubble.rs"]
mod massless_bubble;
use massless_bubble::light_bubble;

fn massive_gg(s: f64) -> Result<MassiveGluonSpectrum> {
    let mut old = integrals::on_shell_gluon_spectra(s, 96);
    for n in [192, 384, 768, 1536] {
        let new = integrals::on_shell_gluon_spectra(s, n);
        let converged = new
            .iter()
            .flatten()
            .zip(old.iter().flatten())
            .all(|(v, w)| (*v - *w).norm_squared().sqrt() < 3e-12 * (1. + v.norm_squared().sqrt()));
        if converged {
            return Ok(MassiveGluonSpectrum {
                s_over_mt_squared: s,
                coefficients: array::from_fn(|n| new[n + 1]),
                absolute_errors: array::from_fn(|n| {
                    array::from_fn(|j| (new[n + 1][j] - old[n + 1][j]).norm_squared().sqrt())
                }),
            });
        }
        old = new;
    }
    Err("on-shell gluon triangle quadrature failed convergence".into())
}

fn paper(e: &Event, b: &QqBorn, v: &QqMixedFermions, published: &[Row]) -> Result<Vec<Value>> {
    let mut result = Vec::new();
    let l = (4. * PI).ln() - EULER - (e.mu_squared / b.top_mass.powi(2)).ln();
    let mut change = [1.; 6];
    for j in 1..6 {
        change[j] = change[j - 1] * (2. * l) / j as f64;
    }
    // 2 C_F N_c T_F³ = 1 at N_c=3.  The paper uses [αs/(2π)]².
    let normalization = (8. * PI * PI).powi(2);
    for r in published
        .iter()
        .filter(|r| r["point"] == e.name && r["structure"] == "lh")
    {
        let power: i32 = r["epsilon_power"].parse()?;
        let k = (power + 4) as usize;
        let bare = r["scheme"] == "bare";
        let cdr = if bare {
            &v.cdr_bare_interference
        } else {
            &v.cdr_renormalized_interference
        };
        let native = if bare {
            (0..=k).map(|j| change[j] * cdr[k - j].re).sum::<f64>()
        } else {
            cdr[k].re
        };
        let computed = native * normalization;
        let expected: f64 = r["value"].parse()?;
        let error: f64 = r["absolute_error"].parse()?;
        let label = format!("{} C_lh {} ε^{power}", e.name, r["scheme"]);
        let residual = check(&label, computed, expected, 3. * error + 4e-12, 3e-14)?;
        result.push(
            json!({"scheme":r["scheme"],"power":power,"calculated":computed,"published":expected,
            "published_absolute_uncertainty":error,"absolute_difference":residual}),
        );
    }
    if result.len() != 6 {
        return Err(format!("{} needs six published coefficients", e.name).into());
    }
    Ok(result)
}

fn near_complex(got: C64, expected: C64, scale: f64) -> Result<f64> {
    let residual = (got - expected).norm_squared().sqrt();
    if !residual.is_finite() || residual > 3e-12 * scale + 1e-29 {
        return Err(format!("complex spectrum differs by {residual:e}, scale {scale:e}").into());
    }
    Ok(residual)
}

fn main() -> Result<()> {
    let bank_path = std::env::args().nth(1);
    let start = Instant::now();
    let projection = MixedFermionProjection::prepare()?;
    let prepare_seconds = start.elapsed().as_secs_f64();
    let published = read_csv("oracle/two_loop/agarwal_components.csv")?;
    let mut rows = Vec::new();
    for e in events()? {
        let start = Instant::now();
        let qq = QqBorn::from_point(&e.point)?;
        let gg = GgBorn::from_point(&e.point)?;
        let born_seconds = start.elapsed().as_secs_f64();
        let [s, u, h] = qq.closed_top_invariants;
        let point = ClosedTopPoint {
            s: Rational::try_from(s)?,
            u: Rational::try_from(u)?,
            h: Rational::try_from(h)?,
        };
        let start = Instant::now();
        let heavy = integrals::adaptive_closed_top_spectra(&point, [s, u, h])?;
        let top_gluons = massive_gg(s)?;
        let ps = light_bubble(s);
        let pu = ps.at_virtuality(u)?;
        let independent_u = light_bubble(u);
        for (a, b) in pu.coefficients.iter().zip(independent_u.coefficients) {
            near_complex(*a, b, 1. + b.norm_squared().sqrt())?;
        }
        let spacelike = ps.at_virtuality(-0.7 * s)?;
        let euclidean = light_bubble(-0.7 * s);
        let mut continuation_error = 0.0_f64;
        for (a, b) in spacelike.coefficients.iter().zip(euclidean.coefficients) {
            continuation_error =
                continuation_error.max(near_complex(*a, b, 1. + b.norm_squared().sqrt())?);
        }
        let scalar_seconds = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let qq1 = projection.qqbar(&qq, &ps, &pu, &heavy, e.mu_squared, 1)?;
        let qq_seconds = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let gg1 = projection.gg_open_line(&gg, &ps, &top_gluons, e.mu_squared, 1)?;
        let gg_seconds = start.elapsed().as_secs_f64();
        let qq5 = projection.qqbar(&qq, &ps, &pu, &heavy, e.mu_squared, 5)?;
        let gg5 = projection.gg_open_line(&gg, &ps, &top_gluons, e.mu_squared, 5)?;
        let mut scaling = 0.0_f64;
        for i in 0..16 {
            let a = &qq1.helicities[i];
            let b = &qq5.helicities[i];
            let c = &gg1.helicities[i];
            let d = &gg5.helicities[i];
            for n in 0..6 {
                for (one, five) in [
                    (a.bare_amplitude[n], b.bare_amplitude[n]),
                    (a.renormalized_amplitude[n], b.renormalized_amplitude[n]),
                    (c.bare_amplitudes[n][0], d.bare_amplitudes[n][0]),
                    (c.bare_amplitudes[n][1], d.bare_amplitudes[n][1]),
                ] {
                    scaling =
                        scaling.max(near_complex(one * 5., five, five.norm_squared().sqrt())?);
                }
                near_complex(
                    c.bare_amplitudes[n][0],
                    -c.bare_amplitudes[n][1],
                    gg.spin_colour_sum.sqrt(),
                )?;
            }
        }
        let leading = 4. * qq.spin_colour_sum * (0.5 * 4. / (3. * 16. * PI * PI)).powi(2);
        near_complex(qq1.bare_interference[2], C64::new(leading, 0.), leading)?;
        let zero = C64::default();
        for i in 0..4 {
            near_complex(qq1.renormalized_interference[i], zero, leading)?;
        }
        for i in 0..3 {
            near_complex(
                gg1.bare_interference[i],
                zero,
                gg.spin_colour_sum / (16. * PI * PI).powi(2),
            )?;
        }
        let table = if e.paper.is_some() {
            paper(&e, &qq, &qq1, &published)?
        } else {
            Vec::new()
        };
        let error_controls = error_controls::run(
            &projection,
            &qq,
            &gg,
            &ps,
            &heavy,
            &top_gluons,
            e.mu_squared,
        )?;
        rows.push(json!({"point":e.name,"s_u_h_over_mt_squared":[s,u,h],"top_mass":qq.top_mass,"mu_squared":e.mu_squared,
            "timelike_to_spacelike_bubble_max_difference":continuation_error,"uncertainty_controls":error_controls,
            "qq_cdr_bare_per_pair":qq1.cdr_bare_interference,"qq_cdr_uv_ren_per_pair":qq1.cdr_renormalized_interference,
            "gg_open_H_cdr_bare_per_pair":gg1.cdr_bare_interference,
            "scalar_abs_bounds":{"qq_cdr_bare":qq1.bare_scalar_abs_errors.cdr_interference,"qq_cdr_ren":qq1.renormalized_scalar_abs_errors.cdr_interference,
            "gg_cdr_bare":gg1.bare_scalar_abs_errors.cdr_interference,"qq_hv_bare":qq1.bare_scalar_abs_errors.hv_interference,
            "qq_hv_ren":qq1.renormalized_scalar_abs_errors.hv_interference,"gg_hv_bare":gg1.bare_scalar_abs_errors.hv_interference},
            "qq_born":qq.spin_colour_sum,"gg_born":gg.spin_colour_sum,"qq_bare_per_pair":qq1.bare_interference,
            "qq_uv_ren_per_pair":qq1.renormalized_interference,"gg_open_H_bare_per_pair":gg1.bare_interference,
            "qq_bare_five_light":qq5.bare_interference, "qq_uv_ren_five_light":qq5.renormalized_interference,
            "gg_open_H_bare_five_light":gg5.bare_interference,"all_fixed_helicities_five_flavour_scaling_residual":scaling,
            "paper_C_lh":table,"seconds":{"born_both_channels":born_seconds,"converged_scalar_parameters":scalar_seconds,
            "qq_16_helicities_bare_and_ren":qq_seconds, "gg_16_helicities_bare":gg_seconds}}));
    }
    let ancillary = bank_path
        .as_deref()
        .map(|path| independent_bank::compare(&projection, path))
        .transpose()?;
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
        "qq_scope":"complete n_l n_h amplitude with the Higgs on the open or closed top line",
        "gg_scope":"bare reducible n_l n_h class with the Higgs on the open top line, including both gluon Ward completions",
        "archived_scale":"μ²=1 GeV² in the five massive physical benchmarks is a deliberate running-scale stress test; paper points use μ²=s/4.","observable":"2<Born|M2>, unaveraged complex spin and SU(3) colour interference, unit g_s and Htt, n_h=1, HV",
        "scalar_source":"raw timelike +i0 Feynman parameters, two nested quadratures, exact Gamma-function bubble, unit internal top mass",
        "reference":"https://arxiv.org/abs/2402.03301, Appendix A.6 Tables 1 and 2, conventional dimensional regularization",
        "dimensional_trace_preparation_seconds":prepare_seconds,"epsilon_powers":POWERS,"points":rows,"independent_published_scalar_bank":ancillary}))?
    );
    Ok(())
}
