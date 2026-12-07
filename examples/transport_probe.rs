//! Measure native AMF preparation separately from unseen physical endpoints.
//! Run with `SYMBOLICA_HIDE_BANNER=1` in release mode for JSON on standard output.
//! `bubble [cache-directory]` can persist the verified AMF source.
use pp_tth::transport::{BubbleRoute, GluonTriangle, MasslessBubble, TrianglePoint};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};
use std::time::Instant;
use symbolica::prelude::*;
use symbolica_amflow::stage_timing::{self, StageTimes};
use symbolica_amflow::{ComplexFloat, Error, FlowOptions, Precision, Progress, Result, RunContext};

// Independent Feynman-parameter solution for p^2=x>0:
// Γ(ε)Γ(1−ε)^2/Γ(2−2ε) exp[−ε(log x − iπ)].
fn analytic(x: &Rational, p: Precision) -> Result<[ComplexFloat; 5]> {
    let from_mpfr = |value: rug::Float| p.parse(&value.to_string_radix(10, None), "0");
    let pi = from_mpfr(rug::Float::with_val(p.bits, rug::float::Constant::Pi))?;
    let gamma = from_mpfr(rug::Float::with_val(p.bits, rug::float::Constant::Euler))?;
    let zeta_three = from_mpfr(rug::Float::with_val(p.bits, 3).zeta())?;
    let l = p.add(
        &p.sub(&p.sub(&p.i(2), &gamma), &p.log(&p.rational(x))),
        &p.mul(&p.complex(0, 1), &pi),
    );
    let u2 = p.sub(&p.i(2), &p.scale(&p.powi(&pi, 2), 1, 12));
    let u3 = p.scale(&p.sub(&p.i(8), &p.scale(&zeta_three, 7, 1)), 1, 3);
    Ok([
        p.zero(),
        p.i(1),
        l.clone(),
        p.add(&p.scale(&p.powi(&l, 2), 1, 2), &u2),
        p.add(&p.add(&p.scale(&p.powi(&l, 3), 1, 6), &p.mul(&l, &u2)), &u3),
    ])
}

fn stages(timings: &StageTimes) -> Value {
    let entries = timings
        .stages()
        .filter(|(_, _, n)| *n > 0)
        .map(|(stage, seconds, calls)| (stage.name(), json!({"seconds":seconds,"calls":calls})))
        .collect::<BTreeMap<_, _>>();
    json!({"wall_seconds":timings.total_seconds(),"unattributed_seconds":timings.unattributed_seconds(),"stages_exclusive":entries})
}

fn main() -> Result<()> {
    match std::env::args().nth(1).as_deref() {
        Some("triangle") => triangle_benchmark(),
        None | Some("bubble") => bubble_benchmark(),
        _ => Err(Error::InvalidInput("expected bubble or triangle".into())),
    }
}

fn counting_context() -> (RunContext, Arc<AtomicUsize>) {
    let samples = Arc::new(AtomicUsize::new(0));
    let count = Arc::clone(&samples);
    let verbose = std::env::var_os("PP_TTH_TRANSPORT_PROGRESS").is_some();
    let ctx = RunContext {
        progress: Some(Arc::new(move |e| {
            if let Progress::Sample { index, total } = e {
                count.fetch_add(1, Ordering::Relaxed);
                if verbose && (index % 8 == 0 || index + 1 == total) {
                    eprintln!("AMF epsilon sample {}/{total}", index + 1);
                }
            }
        })),
        ..Default::default()
    };
    (ctx, samples)
}

fn bubble_benchmark() -> Result<()> {
    let (ctx, samples) = counting_context();
    let boundary_options = FlowOptions {
        digits: 22,
        workers: 1,
        ..Default::default()
    };
    let warm_options = FlowOptions {
        digits: 16,
        guard_digits: 4,
        series_order: 80,
        workers: 1,
        ..Default::default()
    };
    let p = Precision::decimal(65)?;
    let anchor = Rational::from(16);
    let start = Instant::now();
    let cache = std::env::args_os().nth(2).map(std::path::PathBuf::from);
    let (bubble, prep_stages) = stage_timing::collect(|| match cache.as_deref() {
        Some(directory) => {
            MasslessBubble::prepare_cached(anchor.clone(), directory, &boundary_options, &ctx)
        }
        None => MasslessBubble::prepare(anchor.clone(), &boundary_options, &ctx)
            .map(|source| (source, false)),
    });
    let (bubble, cache_hit) = bubble?;
    let prepare_seconds = start.elapsed().as_secs_f64();
    let source = bubble.preparation().clone();
    let (bubble, reload_seconds) = if let Some(directory) = cache.as_deref() {
        let start = Instant::now();
        let (restored, hit) =
            MasslessBubble::prepare_cached(anchor.clone(), directory, &boundary_options, &ctx)?;
        if !hit || restored.preparation().source_verified_digits != source.source_verified_digits {
            return Err(Error::Cache("bubble AMF snapshot failed to reopen".into()));
        }
        (restored, Some(start.elapsed().as_secs_f64()))
    } else {
        (bubble, None)
    };
    let mut rows = Vec::new();
    for (n, d) in [
        (63, 4),
        (65, 4),
        (67, 4),
        (25, 2),
        (37, 2),
        (89, 4),
        (25, 1),
        (32, 1),
    ] {
        let target = Rational::from((n, d));
        let expected = analytic(&target, p)?;
        for (route, name) in [
            (BubbleRoute::Real, "real"),
            (
                BubbleRoute::UpperHalfPlane {
                    height: Rational::from((1, 2)),
                },
                "complex",
            ),
        ] {
            let (values, timings) = stage_timing::collect(|| {
                bubble.evaluate(&target, &route, &warm_options, &RunContext::default())
            });
            let values = values?;
            let projection = Instant::now();
            let resolved: Vec<_> = (-2..=2)
                .map(|order| {
                    (
                        values.coefficient(order).unwrap(),
                        values.error(order).unwrap(),
                    )
                })
                .collect();
            let project_seconds = projection.elapsed().as_secs_f64();
            let mut coeffs = Vec::new();
            for ((power, want), (got, bound)) in (-2..=2).zip(&expected).zip(&resolved) {
                let delta = p.norm(&p.sub(got, want));
                if delta > **bound {
                    return Err(Error::Accuracy(format!(
                        "bubble {target} {name} epsilon^{power}: |transport-reference|={delta} exceeds {bound}"
                    )));
                }
                coeffs.push(json!({
                    "power": power,
                    "re": got.re.to_string(),
                    "im": got.im.to_string(),
                    "absolute_error_bound": bound.to_f64(),
                    "analytic_abs_difference": delta.to_f64()
                }));
            }
            let diag = &values.solution.diagnostics;
            rows.push(json!({
                "x": target.to_string(),
                "route": name,
                "complex_midpoint_im_x": if name=="complex" { 0.5 } else { 0.0 },
                "chart_count": diag.steps,
                "rejected_charts": diag.rejected_steps,
                "largest_taylor_order": diag.series_order,
                "working_bits": values.solution.working_bits,
                "verified_digits": values.solution.verified_digits,
                "precision_escalations": diag.precision_escalations,
                "path_selection_seconds": values.path_setup.as_secs_f64(),
                "kernel_transport_seconds": values.integration.as_secs_f64(),
                "scalar_projection_seconds": project_seconds,
                "stage_timings": stages(&timings),
                "coefficients": coeffs
            }));
        }
    }
    let report = json!({
        "process": "q qbar -> t tbar H, light-quark s-channel vacuum polarization scalar bubble",
        "basis": ["I(1,1)"],
        "basis_measure": "d^D l/(i pi^(D/2)), x=s_hat/mt^2, propagators +i0, no exp(gamma epsilon)",
        "orders": [-2,-1,0,1,2],
        "cold": {
            "cache_hit": cache_hit,
            "verified_cache_reopen_seconds": reload_seconds,
            "anchor_x": anchor.to_string(),
            "prepare_seconds": prepare_seconds,
            "amf_seconds": source.amf.as_secs_f64(),
            "compilation_seconds": source.physical_connection.as_secs_f64(),
            "source_verified_digits": source.source_verified_digits,
            "source_working_bits": source.source_bits,
            "fit_samples": source.fit_samples,
            "validation_samples": source.validation_samples,
            "sample_events": samples.load(Ordering::Relaxed),
            "refinements": source.refinements,
            "stage_timings": stages(&prep_stages)
        },
        "warm": {
            "digits": warm_options.digits,
            "guard_digits": warm_options.guard_digits,
            "workers": 1,
            "series_order": warm_options.series_order,
            "cases": rows
        }
    });
    println!(
        "{}",
        serde_json::to_string_pretty(&report).expect("finite benchmark metadata")
    );
    Ok(())
}

/// Construct exact 2→3 kinematics in the ttbar rest frame, in units mt=1.
/// The top has direction (0,sinθ,cosθ), the Higgs travels along +x, and
/// p1=(e,0,0,e); p2=P−p1 has p2²=0 by our choice e=P²/(2P0).
fn physical_triangle_point(
    top_boost: (i64, i64),
    higgs_boost: (i64, i64),
    cos_theta: (i64, i64),
) -> TrianglePoint {
    let mt = Rational::from(1);
    let mh = Rational::from((1250, 1733));
    let two = Rational::from(2);
    let pair = |v: Rational| ((v.clone() + &mt / &v) / &two, (v.clone() - &mt / &v) / &two);
    let (e_t, k_t) = pair(Rational::from(top_boost));
    let (e_h, k_h) = pair(Rational::from(higgs_boost));
    let p0 = &two * &e_t + &mh * &e_h;
    let px = &mh * &k_h;
    let e = (&p0 * &p0 - &px * &px) / (&two * &p0);
    let kz = k_t * Rational::from(cos_theta);
    let a = mt.clone() - &two * &e * (&e_t - &kz);
    let b = mt - two * ((&p0 - &e) * &e_t - &e * &kz);
    TrianglePoint { a, b }
}

// Gauss-Legendre quadrature on [0,1]. The independently parameterized
// triangle has a smooth integrand after x1=r(1-z), x2=r z, r=y^8.
fn gauss_rule(n: usize) -> Vec<(f64, f64)> {
    let mut rule = Vec::with_capacity(n);
    for root in 0..n {
        let mut x = (std::f64::consts::PI * (root as f64 + 0.75) / (n as f64 + 0.5)).cos();
        loop {
            let (mut prev, mut curr) = (1.0, x);
            for j in 2..=n {
                let next = ((2 * j - 1) as f64 * x * curr - (j - 1) as f64 * prev) / j as f64;
                (prev, curr) = (curr, next);
            }
            let deriv = n as f64 * (prev - x * curr) / (1. - x * x);
            let step = curr / deriv;
            if step.abs() < 4. * f64::EPSILON {
                rule.push(((1. + x) * 0.5, 1. / ((1. - x * x) * deriv * deriv)));
                break;
            }
            x -= step;
        }
    }
    rule
}

fn parameter_triangle(target: &TrianglePoint, h: &Rational, n: usize) -> [f64; 5] {
    let mut sums = [0.; 5];
    let rule = gauss_rule(n);
    let (a, b, h) = (target.a.to_f64(), target.b.to_f64(), h.to_f64());
    for &(z, wz) in &rule {
        let az = (1. - z) * a + z * b;
        for &(y, wy) in &rule {
            let r = y.powi(8);
            // F/r = G; from −Γ(1+ε)∫dr dz / G * (rG)^(−ε).
            let g = 1. - (1. - r) * az - h * r * z * (1. - z);
            let weight = wz * wy * 8. * y.powi(7) / g;
            let l = (r * g).ln() + 0.577_215_664_901_532_9;
            sums[2] -= weight;
            sums[3] += weight * l;
            sums[4] -= weight * (l * l * 0.5 + std::f64::consts::PI.powi(2) / 12.);
        }
    }
    sums
}

// Same ordered basis as the modular map. The bubble parameter polynomial is
// F=x*m1²+(1-x)*m2²-s*x*(1-x); its expansion is Γ(ε)∫dx exp(−ε log F).
fn parameter_basis(target: &TrianglePoint, h: &Rational, n: usize) -> [[f64; 5]; 5] {
    const GAMMA: f64 = 0.577_215_664_901_532_9;
    const ZETA3: f64 = 1.202_056_903_159_594_2;
    let pi2_12 = std::f64::consts::PI.powi(2) / 12.;
    let rule = gauss_rule(n);
    let bubble = |s: f64, equal_mass: bool| {
        let mut c = [0., 1., 0., 0., 0.];
        for &(y, w) in &rule {
            let x = y.powi(8);
            let f = (if equal_mass { 1. } else { x }) - s * x * (1. - x);
            let l = -GAMMA - f.ln();
            let weight = w * 8. * y.powi(7);
            c[2] += weight * l;
            c[3] += weight * (l * l / 2. + pi2_12);
            c[4] += weight * (l * l * l / 6. + l * pi2_12 - ZETA3 / 3.);
        }
        c
    };
    // The unit-mass tadpole is Γ(1+ε)/(ε(1−ε)).
    let tad0 = 1. - GAMMA;
    let tad1 = tad0 + GAMMA.powi(2) / 2. + pi2_12;
    let tad2 = tad1 - GAMMA.powi(3) / 6. - GAMMA * pi2_12 - ZETA3 / 3.;
    [
        parameter_triangle(target, h, n),
        bubble(target.a.to_f64(), false),
        bubble(target.b.to_f64(), false),
        bubble(h.to_f64(), true),
        [0., 1., tad0, tad1, tad2],
    ]
}

fn triangle_benchmark() -> Result<()> {
    let fresh_amf = match std::env::args().nth(3).as_deref() {
        None | Some("fresh") => true,
        Some("parameters") => false,
        _ => {
            return Err(Error::InvalidInput(
                "expected triangle [cache-directory] [fresh|parameters]".into(),
            ));
        }
    };
    let p = Precision::decimal(60)?;
    let h = Rational::from((1562500, 3003289));
    let anchor = physical_triangle_point((3, 2), (2, 1), (3, 5));
    let targets = [
        physical_triangle_point((8, 5), (9, 4), (3, 5)),
        physical_triangle_point((5, 3), (3, 2), (4, 5)),
    ];
    let (ctx, _) = counting_context();
    let amf = FlowOptions {
        digits: 16,
        workers: 1,
        ..Default::default()
    };
    let warm = FlowOptions {
        digits: 10,
        guard_digits: 5,
        series_order: 72,
        workers: 1,
        ..Default::default()
    };
    let start = Instant::now();
    let cache = std::env::args_os().nth(2).map(std::path::PathBuf::from);
    let (triangle, cache_hit) = match cache.as_deref() {
        Some(directory) => {
            GluonTriangle::prepare_cached(h.clone(), anchor.clone(), directory, &amf, &ctx)?
        }
        None => (
            GluonTriangle::prepare(h.clone(), anchor.clone(), &amf, &ctx)?,
            false,
        ),
    };
    let prepare = start.elapsed();
    let source = triangle.preparation().clone();
    let bind = triangle.bind_reconstruction;
    let (triangle, reload_seconds) = if let Some(directory) = cache.as_deref() {
        let start = Instant::now();
        let (restored, hit) =
            GluonTriangle::prepare_cached(h.clone(), anchor.clone(), directory, &amf, &ctx)?;
        if !hit || restored.preparation().source_verified_digits != source.source_verified_digits {
            return Err(Error::Cache(
                "triangle AMF snapshot failed to reopen".into(),
            ));
        }
        (restored, Some(start.elapsed().as_secs_f64()))
    } else {
        (triangle, None)
    };
    let mut cases = Vec::new();
    for (index, target) in targets.iter().enumerate() {
        let start = Instant::now();
        let check = if fresh_amf {
            Some(triangle.direct_amf(target, &amf, &ctx)?)
        } else {
            None
        };
        let fresh_seconds = check.as_ref().map(|_| start.elapsed().as_secs_f64());
        let param = parameter_basis(target, &h, 64);
        let param_refined = parameter_basis(target, &h, 96);
        let mut routes = Vec::new();
        for (route, name) in [
            (BubbleRoute::Real, "real"),
            (
                BubbleRoute::UpperHalfPlane {
                    height: Rational::from((1, 16)),
                },
                "complex",
            ),
        ] {
            let (solution, timings) =
                stage_timing::collect(|| triangle.evaluate(target, &route, &warm, &ctx));
            let solution = solution?;
            let mut triangle_values = Vec::new();
            let mut param_diff: f64 = 0.;
            let mut largest_diff: f64 = 0.;
            let mut max_normalized_diff: f64 = 0.;
            for (i, (values, errors)) in solution
                .coefficients
                .iter()
                .zip(&solution.errors)
                .enumerate()
            {
                let power = i as i32 - 2;
                for (j, (value, error)) in values.iter().zip(errors).enumerate() {
                    let want = param_refined[j][i];
                    let quadrature_delta = (value.re.to_f64() - want).hypot(value.im.to_f64());
                    let quadrature_tol =
                        error.to_f64() + 1e-12 * want.abs().max(1.) + (param[j][i] - want).abs();
                    if quadrature_delta > quadrature_tol {
                        return Err(Error::Accuracy(format!(
                            "triangle case {index} {name}, master {j}, epsilon^{power} differs from independent Feynman parameters by {quadrature_delta:e}"
                        )));
                    }
                    param_diff = param_diff.max(quadrature_delta);
                    let mut amf_diff = None;
                    if let Some(direct) = &check {
                        let fresh = &direct[j];
                        let reference = &fresh.coefficients[&power];
                        let abs_delta = p.norm(&p.sub(value, reference)).to_f64();
                        let scale = p.norm(reference).to_f64().max(1.);
                        let direct_digits = fresh
                            .verified_digits
                            .ok_or_else(|| Error::Accuracy("fresh AMF is unverified".into()))?;
                        let bound = error.to_f64()
                            + fresh.comparison_errors[&power].to_f64()
                            + 10f64.powi(-(direct_digits as i32)) * scale;
                        if abs_delta > bound {
                            return Err(Error::Accuracy(format!(
                                "triangle case {index} {name}, master {j}, epsilon^{power} differs from fresh AMF by {abs_delta:e} (combined error {bound:e})"
                            )));
                        }
                        largest_diff = largest_diff.max(abs_delta);
                        max_normalized_diff = max_normalized_diff.max(abs_delta / scale);
                        amf_diff = Some(abs_delta);
                    }
                    if j == triangle.triangle_column() {
                        triangle_values.push(json!({
                            "power":power,
                            "re":value.re.to_string(),
                            "im":value.im.to_string(),
                            "absolute_error_bound":error.to_f64(),
                            "delta_from_fresh_amf":amf_diff,
                            "independent_parameter_integral":want,
                            "delta_from_parameter_integral":quadrature_delta,
                        }));
                    }
                }
            }
            let diag = &solution.diagnostics;
            routes.push(json!({
                "route": name,
                "chart_count": diag.steps,
                "rejected_charts": diag.rejected_steps,
                "largest_taylor_order": diag.series_order,
                "precision_escalations": diag.precision_escalations,
                "working_bits": solution.working_bits,
                "verified_digits": solution.verified_digits,
                "timings": stages(&timings),
                "largest_parameter_abs_difference_all_masters": param_diff,
                "largest_abs_difference_all_masters": check.as_ref().map(|_|largest_diff),
                "largest_scaled_difference_all_masters": check.as_ref().map(|_|max_normalized_diff),
                "triangle": triangle_values
            }));
        }
        cases.push(json!({"a":target.a.to_string(),"b":target.b.to_string(),"fresh_amf_seconds":fresh_seconds,"routes":routes}));
    }
    let report = json!({
        "process": "two-variable [0,2,3] pinch of genuine gg -> ttH pentagon",
        "derivatives": "50 rational coefficients from reconstructed finite-field RustRed a and b matrices",
        "invariants": "u=pt-p1, v=p2-ptbar, a=u^2/mt^2, b=v^2/mt^2, h=(u-v)^2/mt^2",
        "h": h.to_string(),
        "anchor": {
            "a": anchor.a.to_string(),
            "b": anchor.b.to_string()
        },
        "orders": [-2,-1,0,1,2],
        "basis": triangle.basis().iter().map(|m| &m.0).collect::<Vec<_>>(),
        "cold": {
            "cache_hit": cache_hit,
            "verified_cache_reopen_seconds": reload_seconds,
            "prepare_seconds": prepare.as_secs_f64(),
            "modular_map_binding_seconds": bind.as_secs_f64(),
            "amf_seconds": source.amf.as_secs_f64(),
            "compilation_seconds": source.physical_connection.as_secs_f64(),
            "source_digits": source.source_verified_digits,
            "fit_samples": source.fit_samples,
            "validation_samples": source.validation_samples,
            "refinements": source.refinements,
            "workers": amf.workers
        },
        "warm": {
            "digits": warm.digits,
            "workers": warm.workers,
            "complex_midpoint_im_a_and_b": "1/16",
            "cases": cases
        }
    });
    println!(
        "{}",
        serde_json::to_string_pretty(&report).expect("finite benchmark metadata")
    );
    Ok(())
}
