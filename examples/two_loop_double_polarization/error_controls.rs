use super::{
    C64, GgBorn, MassiveGluonSpectrum, MasslessBubbleSpectrum, MixedFermionProjection, QqBorn,
    Result, Value, json,
};
use pp_tth::amplitude::ClosedTopScalars;
use std::array;

/// Give every scalar coefficient a deliberately resolvable complex disk.
/// Exercise the same signed variations across both virtualities, all
/// helicities, triangle currents and both epsilon schemes.
pub(super) fn run(
    proj: &MixedFermionProjection,
    qq: &QqBorn,
    gg: &GgBorn,
    light: &MasslessBubbleSpectrum,
    heavy: &ClosedTopScalars,
    ggheavy: &MassiveGluonSpectrum,
    mu: f64,
) -> Result<Value> {
    let [s, u, _] = qq.closed_top_invariants;
    let radius = |z: C64| 1e-3 * (1. + z.norm_squared().sqrt());
    let l = MasslessBubbleSpectrum::from_coefficients(
        s,
        light.coefficients,
        light.coefficients.map(radius),
    )?;
    let lu = l.at_virtuality(u)?;
    let h = ClosedTopScalars {
        invariants: heavy.invariants,
        coefficients: heavy.coefficients.clone(),
        absolute_errors: heavy
            .coefficients
            .iter()
            .enumerate()
            .map(|(k, row)| if k == 0 { [0.; 5] } else { row.map(radius) })
            .collect(),
    };
    let g = MassiveGluonSpectrum {
        s_over_mt_squared: s,
        coefficients: ggheavy.coefficients,
        absolute_errors: ggheavy.coefficients.map(|r| r.map(radius)),
    };
    let q = proj.qqbar(qq, &l, &lu, &h, mu, 5)?;
    let g0 = proj.gg_open_line(gg, &l, &g, mu, 5)?;
    let independent =
        MasslessBubbleSpectrum::from_coefficients(u, lu.coefficients, lu.absolute_errors())?;
    let separate = proj.qqbar(qq, &l, &independent, &h, mu, 5)?;
    let mut correlation_ratio = 1.0_f64;
    for n in 0..6 {
        let a = q.bare_scalar_abs_errors.cdr_interference[n];
        let b = separate.bare_scalar_abs_errors.cdr_interference[n];
        if a > b * (1. + 1e-13) + 1e-30 {
            return Err("shared light-source enclosure exceeds independent-cell enclosure".into());
        }
        if b > 0. {
            correlation_ratio = correlation_ratio.min(a / b);
        }
    }
    let mut largest = 0.0_f64;
    let mut checks = 0;
    let mut check = |a: C64, b: C64, bound: f64| -> Result<()> {
        let residual = (a - b).norm_squared().sqrt();
        let rounding = 5e-14 * (a.norm_squared().sqrt() + b.norm_squared().sqrt()) + 1e-29;
        if !bound.is_finite() || residual > bound + rounding {
            return Err(format!(
                "scalar absolute-error bound {bound:e} fails perturbation {residual:e}"
            )
            .into());
        }
        if bound > rounding {
            largest = largest.max(residual / bound);
        }
        checks += 1;
        Ok(())
    };
    for scenario in 0..5 {
        let phase = |i: usize| {
            let t = (1 + scenario) as f64 * (i as f64 + 0.3) * 1.127;
            C64::new(t.cos(), t.sin())
        };
        let ls = MasslessBubbleSpectrum::from_coefficients(
            s,
            array::from_fn(|i| l.coefficients[i] + phase(i) * l.absolute_errors()[i]),
            [0.; 4],
        )?;
        let shifted_h = ClosedTopScalars {
            invariants: h.invariants,
            coefficients: h
                .coefficients
                .iter()
                .enumerate()
                .map(|(n, row)| {
                    array::from_fn(|i| row[i] + phase(4 + n * 5 + i) * h.absolute_errors[n][i])
                })
                .collect(),
            absolute_errors: vec![[0.; 5]; 5],
        };
        let shifted_g = MassiveGluonSpectrum {
            s_over_mt_squared: s,
            coefficients: array::from_fn(|n| {
                array::from_fn(|i| {
                    g.coefficients[n][i] + phase(10 + n * 3 + i) * g.absolute_errors[n][i]
                })
            }),
            absolute_errors: [[0.; 3]; 4],
        };
        let qs = proj.qqbar(qq, &ls, &ls.at_virtuality(u)?, &shifted_h, mu, 5)?;
        let gs = proj.gg_open_line(gg, &ls, &shifted_g, mu, 5)?;
        for n in 0..6 {
            for (a, b, bound) in [
                (
                    qs.bare_interference[n],
                    q.bare_interference[n],
                    q.bare_scalar_abs_errors.hv_interference[n],
                ),
                (
                    qs.renormalized_interference[n],
                    q.renormalized_interference[n],
                    q.renormalized_scalar_abs_errors.hv_interference[n],
                ),
                (
                    qs.cdr_bare_interference[n],
                    q.cdr_bare_interference[n],
                    q.bare_scalar_abs_errors.cdr_interference[n],
                ),
                (
                    qs.cdr_renormalized_interference[n],
                    q.cdr_renormalized_interference[n],
                    q.renormalized_scalar_abs_errors.cdr_interference[n],
                ),
                (
                    gs.bare_interference[n],
                    g0.bare_interference[n],
                    g0.bare_scalar_abs_errors.hv_interference[n],
                ),
                (
                    gs.cdr_bare_interference[n],
                    g0.cdr_bare_interference[n],
                    g0.bare_scalar_abs_errors.cdr_interference[n],
                ),
            ] {
                check(a, b, bound)?;
            }
            for i in 0..16 {
                check(
                    qs.helicities[i].bare_amplitude[n],
                    q.helicities[i].bare_amplitude[n],
                    q.bare_scalar_abs_errors.helicity_amplitude[i][n],
                )?;
                check(
                    qs.helicities[i].renormalized_amplitude[n],
                    q.helicities[i].renormalized_amplitude[n],
                    q.renormalized_scalar_abs_errors.helicity_amplitude[i][n],
                )?;
                check(
                    qs.helicities[i].bare_interference[n],
                    q.helicities[i].bare_interference[n],
                    q.bare_scalar_abs_errors.helicity_interference[i][n],
                )?;
                check(
                    qs.helicities[i].renormalized_interference[n],
                    q.helicities[i].renormalized_interference[n],
                    q.renormalized_scalar_abs_errors.helicity_interference[i][n],
                )?;
                check(
                    gs.helicities[i].bare_amplitudes[n][0],
                    g0.helicities[i].bare_amplitudes[n][0],
                    g0.bare_scalar_abs_errors.helicity_amplitude[i][n],
                )?;
                check(
                    gs.helicities[i].bare_interference[n],
                    g0.helicities[i].bare_interference[n],
                    g0.bare_scalar_abs_errors.helicity_interference[i][n],
                )?;
            }
        }
    }
    let mut wrong = h;
    wrong.coefficients[0][0] = C64::new(0., 0.1);
    if proj.qqbar(qq, &l, &lu, &wrong, mu, 1).is_ok() {
        return Err("incompatible double-pole input accepted".into());
    }
    Ok(
        json!({"complex_perturbation_checks":checks,"maximum_actual_over_bound":largest,
        "smallest_shared_over_independent_cdr_bound":correlation_ratio,"incompatible_massive_double_pole_rejected":true}),
    )
}
