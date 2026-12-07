//! Closed-top q q̄ projected virtual validation. Default scalar source is
//! independent OneLOop at ε⁰. `--direct --point=paper1` solves all five
//! masters with genuine RustFlow AMF, `--boundary-cache=DIR` uses its two-
//! invariant physical DE through ε² at the physical and published mass ratios.
//! `--quadrature` uses an independent timelike parameter
//! integral through ε². `--group=physical|paper` selects events.
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "support/closed_top_integrals.rs"]
mod parameter_integrals;
use controls::{Event, Result, Row, check, events, read_csv};
use pp_tth::{
    amplitude::{C64, ClosedTopScalars, QqBorn, QqHeavyQuarkLoop, QqHeavyQuarkProjection},
    renormalization::TopCoupling,
    transport::{ClosedTopFlow, ClosedTopPoint, TransportRoute},
};
use serde_json::{Value, json};
use std::{array, collections::BTreeMap, f64::consts::PI, path::Path, time::Instant};
use symbolica::prelude::Rational;
use symbolica_amflow::{FlowOptions, RunContext};
const EULER: f64 = 0.577_215_664_901_532_9;

fn contour(point: &ClosedTopPoint, inv: [f64; 3]) -> Result<ClosedTopScalars> {
    let mut prior = parameter_integrals::closed_top_parameter_spectra(point, 96);
    let order = [4, 1, 2, 3, 0]; // parameter integral uses C0,Bs,Bu,Bh,A0
    for n in [192, 384, 768, 1536] {
        let fine = parameter_integrals::closed_top_parameter_spectra(point, n);
        let mut solved = true;
        let mut coefficients = Vec::new();
        let mut absolute_errors = Vec::new();
        for power in 0..5 {
            let row = order.map(|i| fine[i][power]);
            let errors = order.map(|i| (fine[i][power] - prior[i][power]).norm_squared().sqrt());
            solved &= row
                .iter()
                .zip(&errors)
                .all(|(v, e)| *e < 3e-12 * (1.0 + v.norm_squared().sqrt()));
            coefficients.push(row);
            absolute_errors.push(errors);
        }
        if solved {
            return Ok(ClosedTopScalars {
                invariants: inv,
                coefficients,
                absolute_errors,
            });
        }
        prior = fine;
    }
    Err("timelike parameter integral failed the nested quadrature check".into())
}

fn reference_scalars(invariants: [f64; 3], data: &Row) -> Result<ClosedTopScalars> {
    let pole = [1., 1., 1., 1., 0.].map(|x| C64::new(x, 0.));
    let value = |name: &str| -> Result<C64> {
        Ok(C64::new(
            data[&format!("{name}_re")].parse()?,
            data[&format!("{name}_im")].parse()?,
        ))
    };
    let normalized = [
        C64::new(data["A0"].parse()?, 0.),
        value("Bs")?,
        value("Bu")?,
        value("Bh")?,
        value("C")?,
    ];
    // OneLOop uses exp(γ ε) at mt=μ=1 through the finite part.
    let finite = array::from_fn(|i| normalized[i] - pole[i] * EULER);
    Ok(ClosedTopScalars {
        invariants,
        coefficients: vec![[C64::default(); 5], pole, finite],
        absolute_errors: vec![[0.; 5]; 3],
    })
}

fn madloop(name: &str, b: &QqBorn, v: &QqHeavyQuarkLoop, rows: &[Row]) -> Result<Value> {
    let mut count = 0;
    let mut max_abs = 0.0_f64;
    let mut max_rel = 0.0_f64;
    for row in rows.iter().filter(|r| r["point"] == name) {
        let h = &row["helicity"];
        let (norm, bare, ren) = if h == "sum" {
            (
                b.spin_colour_sum,
                &v.bare_interference,
                &v.renormalized_interference,
            )
        } else {
            let i = h.bytes().fold(0, |i, c| 2 * i + usize::from(c == b'+'));
            (
                b.helicities[i].colour_sum,
                &v.helicities[i].bare_interference,
                &v.helicities[i].renormalized_interference,
            )
        };
        for (scheme, values) in [("bare", bare), ("ren", ren)] {
            for (n, pow) in ["m2", "m1", "0"].into_iter().enumerate() {
                for (part, got) in [("re", values[n].re), ("im", values[n].im)] {
                    let expected: f64 = row[&format!("heavy_{scheme}_{part}_eps_{pow}")].parse()?;
                    let delta = check(
                        &format!("{name} {h} {scheme} {part} {pow}"),
                        got,
                        expected,
                        2e-12 * norm,
                        3e-9,
                    )?;
                    max_abs = max_abs.max(delta);
                    if expected.abs() > 1e-10 * norm {
                        max_rel = max_rel.max(delta / expected.abs());
                    }
                }
            }
        }
        count += 1;
    }
    if count != 17 {
        return Err(format!("{name} missing MadLoop helicities").into());
    }
    Ok(json!({"rows":count,"max_absolute":max_abs,"max_relative_above_1e-10_born":max_rel}))
}

fn paper(e: &Event, b: &QqBorn, v: &QqHeavyQuarkLoop, row: &Row) -> Result<Value> {
    let shift = (4.0 * PI).ln() - EULER - (e.mu_squared / b.top_mass.powi(2)).ln();
    let exp = [
        1.,
        shift,
        shift * shift / 2.,
        shift.powi(3) / 6.,
        shift.powi(4) / 24.,
    ];
    // CDR adds the D−4 exchanged vector directions. Only the metric current
    // survives outside four dimensions; the momentum current has ε-independent spin sums.
    let cdr = |n: usize, ren: bool| {
        let mut x = if ren {
            v.renormalized_interference[n].re
        } else {
            v.bare_interference[n].re
        };
        if n > 0 {
            let mut w = v.bare_weights[n - 1];
            if ren {
                w[0].re += v.counterterm[n - 1];
            }
            x += 2.
                * (b.cdr_spin_colour_sum_eps * w[0].re + b.cdr_born_triangle_metric_eps * w[1].re);
        }
        x
    };
    let raw = |n: usize| 4. * PI * PI * (0..=n).map(|j| exp[j] * cdr(n - j, false)).sum::<f64>();
    let mut values = vec![
        ("B_h_m1", raw(1)),
        ("B_h_0", raw(2)),
        ("ren_B_h_0", 4. * PI * PI * cdr(2, true)),
    ];
    if v.epsilon_powers.contains(&1) {
        values.push(("B_h_1", raw(3)));
    }
    let mut checked = BTreeMap::new();
    for (label, got) in values {
        let reference: f64 = row[label].parse()?;
        // In Table 2 the printed uncertainty of B_h[+1] is 2e−10,
        // 6e−11 and 4e−11, respectively. Allow three times the tabulated numerical uncertainty.
        let abs_tol = match (label, e.name.as_str()) {
            ("B_h_1", "paper1") => 6e-10,
            ("B_h_1", "paper2") => 1.8e-10,
            ("B_h_1", "paper3") => 1.2e-10,
            _ => 2e-10,
        };
        let delta = check(label, got, reference, abs_tol, 5e-12)?;
        checked.insert(label, json!({"computed":got,"absolute_difference":delta}));
    }
    Ok(json!(checked))
}

fn main() -> Result<()> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let option = |key: &str| {
        args.iter()
            .find_map(|v| v.strip_prefix(key))
            .map(str::to_owned)
    };
    let cache = option("--boundary-cache=");
    let selected = option("--point=");
    let group = option("--group=");
    let direct = args.iter().any(|s| s == "--direct");
    let quadrature = args.iter().any(|s| s == "--quadrature");
    if usize::from(direct) + usize::from(quadrature) + usize::from(cache.is_some()) > 1
        || group
            .as_deref()
            .is_some_and(|g| !matches!(g, "paper" | "physical"))
    {
        return Err("choose one scalar source and select group paper or physical".into());
    }
    let mode = if direct {
        "direct AMF"
    } else if quadrature {
        "independent timelike Feynman parameters"
    } else if cache.is_some() {
        "native five-master physical transport at fixed Higgs mass ratio"
    } else {
        "independent OneLOop scalar control"
    };
    let all = events()?;
    let numerical = read_csv("oracle/qq_heavy.csv")?;
    let scalar_data = read_csv("oracle/closed-top-scalars.csv")?;
    let context = RunContext::default();
    let mut kernels = BTreeMap::new();
    let mut results = Vec::new();
    for e in all {
        if selected.as_ref().is_some_and(|v| v != &e.name)
            || group
                .as_deref()
                .is_some_and(|g| (g == "paper") != e.paper.is_some())
        {
            continue;
        }
        let start = Instant::now();
        let born = QqBorn::from_point(&e.point)?;
        let born_s = start.elapsed().as_secs_f64();
        let inv = born.closed_top_invariants;
        let h = if e.paper.is_some() {
            Rational::from((12, 23))
        } else {
            Rational::from((1_562_500, 3_003_289))
        };
        let target = ClosedTopPoint {
            s: Rational::try_from(inv[0])?,
            u: Rational::try_from(inv[1])?,
            h: h.clone(),
        };
        let reference = reference_scalars(
            inv,
            scalar_data
                .iter()
                .find(|r| r["point"] == e.name)
                .ok_or("missing OneLOop row")?,
        )?;
        let opt = FlowOptions {
            digits: 12,
            guard_digits: 4,
            workers: 1,
            ..Default::default()
        };
        let mut preparation = None;
        let mut preparation_s = 0.0;
        let mut kernel = None;
        let start = Instant::now();
        let calculated = if direct {
            Some(ClosedTopScalars::from_direct(
                &target.direct_amf(2, &opt, &context)?,
                2,
            )?)
        } else if quadrature {
            Some(contour(&target, inv)?)
        } else if let Some(dir) = &cache {
            if !kernels.contains_key(&h) {
                let anchor = ClosedTopPoint {
                    s: Rational::from(16),
                    u: Rational::from(8),
                    h: h.clone(),
                };
                let boundary_opt = FlowOptions {
                    digits: 20,
                    workers: 1,
                    ..Default::default()
                };
                let (flow, hit) =
                    ClosedTopFlow::prepare_cached(anchor, Path::new(dir), &boundary_opt, &context)?;
                preparation_s = start.elapsed().as_secs_f64();
                let source = flow.preparation();
                preparation = Some(json!({"hit":hit,"seconds":preparation_s,
                    "native_amf_seconds":source.amf.as_secs_f64(),"connection_compile_seconds":source.physical_connection.as_secs_f64(),
                    "source_verified_digits":source.source_verified_digits}));
                kernels.insert(h.clone(), flow);
            }
            let live = kernels[&h].evaluate(&target, &TransportRoute::Real, &opt, &context)?;
            kernel = Some(json!({
                "route":"real", "charts":live.solution.diagnostics.steps,
                "working_bits":live.solution.working_bits, "verified_digits":live.solution.verified_digits
            }));
            Some(ClosedTopScalars::from_transport(&live, 2)?)
        } else {
            None
        };
        let scalars = calculated.as_ref().unwrap_or(&reference);
        let master_s = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let projection = QqHeavyQuarkProjection::prepare(inv)?;
        let coefficient_s = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let virtuals = projection.evaluate(&born, scalars, e.mu_squared, TopCoupling::Decoupled)?;
        let projection_s = start.elapsed().as_secs_f64();
        let mut one_loop_delta = 0.0_f64;
        for (row, expected) in scalars.coefficients.iter().zip(&reference.coefficients) {
            for (got, want) in row.iter().zip(expected) {
                one_loop_delta =
                    one_loop_delta.max(check("OneLOop real", got.re, want.re, 2e-11, 3e-12)?);
                one_loop_delta =
                    one_loop_delta.max(check("OneLOop imaginary", got.im, want.im, 2e-11, 3e-12)?);
            }
        }
        let native_vs_contour = if direct || cache.is_some() {
            let control = contour(&target, inv)?;
            let mut master_delta = 0.0_f64;
            for (got, want) in scalars.coefficients.iter().zip(&control.coefficients) {
                for (a, b) in got.iter().zip(want) {
                    master_delta = master_delta.max(check("master Re", a.re, b.re, 3e-10, 1e-10)?);
                    master_delta = master_delta.max(check("master Im", a.im, b.im, 3e-10, 1e-10)?);
                }
            }
            let want =
                projection.evaluate(&born, &control, e.mu_squared, TopCoupling::Decoupled)?;
            let mut max_normalized = 0.0_f64;
            for (i, h) in virtuals.helicities.iter().enumerate() {
                let norm = born.helicities[i].colour_sum;
                for (a, b) in h
                    .bare_interference
                    .iter()
                    .zip(&want.helicities[i].bare_interference)
                {
                    for (val, reference) in [(a.re, b.re), (a.im, b.im)] {
                        let diff = check(
                            "native vs contour 2⟨Born|loop⟩",
                            val,
                            reference,
                            1e-10 * norm,
                            2e-9,
                        )?;
                        if norm > 0. {
                            max_normalized = max_normalized.max(diff / norm);
                        }
                    }
                }
            }
            Some(
                json!({"master_max_absolute":master_delta,"interference_max_abs_over_born":max_normalized,
                "through_epsilon":2}),
            )
        } else {
            None
        };
        let mg = madloop(&e.name, &born, &virtuals, &numerical)?;
        let published = e
            .paper
            .as_ref()
            .map(|p| paper(&e, &born, &virtuals, p))
            .transpose()?;
        results.push(json!({"point":e.name,"heavy_bare":virtuals.bare_interference,"heavy_decoupled":virtuals.renormalized_interference,
            "s_u_h_over_mt_squared":inv, "kernel":kernel, "master_max_absolute_vs_OneLOop_through_finite":calculated.is_some().then_some(one_loop_delta),
            "madloop":mg,"published":published,"native_vs_contour":native_vs_contour,"seconds":{"masters_including_preparation":master_s,
            "masters_excluding_preparation":master_s-preparation_s,
            "born_and_currents":born_s,"rational_weights":coefficient_s,
            "full_helicity_projection":projection_s},"boundary":preparation}));
    }
    if results.is_empty() {
        return Err("no matching point".into());
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"sector":"qqbar closed top","scalar_source":mode,"points":results})
        )?
    );
    Ok(())
}
