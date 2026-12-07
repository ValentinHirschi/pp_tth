//! Replay the public API against the independently assembled bare spectrum.
use super::{Parents, full_comparison, ordered_scalar_bank};
use pp_tth::{
    amplitude::{C64, GgBorn},
    families::ScalarSector,
    master_bank::BankPoint,
    two_loop::closed_higgs_three_gluon::{ClosedHiggsHelicity, LIGHT_POLE, MixedDepth},
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, path::Path, time::Instant};
const TABLE: &str = include_str!("../../benchmarks/closed-higgs-three-gluon-helicities.csv");
type Reference = BTreeMap<(String, String), BTreeMap<String, C64>>;
pub(super) fn reference() -> Result<Reference, String> {
    let mut lines = TABLE.lines();
    let header: Vec<_> = lines
        .next()
        .ok_or("empty commutator measurements")?
        .split(',')
        .collect();
    let mut out = Reference::new();
    for row in lines {
        let values: Vec<_> = row.split(',').collect();
        if values.len() != header.len() {
            return Err("invalid commutator CSV width".into());
        }
        let mut cells = BTreeMap::new();
        for j in (2..values.len()).step_by(2) {
            if values[j].is_empty() {
                continue;
            }
            let name = header[j].strip_suffix("_re").ok_or("missing real label")?;
            if header[j + 1] != format!("{name}_im") {
                return Err("wrong imaginary label".into());
            }
            let number = |i: usize| values[i].parse::<f64>().map_err(|e| e.to_string());
            cells.insert(name.to_owned(), C64::new(number(j)?, number(j + 1)?));
        }
        if out
            .insert((values[0].to_owned(), values[1].to_owned()), cells)
            .is_some()
        {
            return Err("duplicate reference".into());
        }
    }
    Ok(out)
}
fn components(row: &ClosedHiggsHelicity) -> [(&'static str, Option<C64>); 7] {
    [
        ("one_loop_finite", Some(row.one_loop_finite)),
        ("one_loop_epsilon_one", row.one_loop_epsilon_one),
        ("bare_single", Some(row.bare_single)),
        ("bare_finite", row.bare_finite),
        ("ren_single", Some(row.renormalized_single)),
        ("ren_finite", row.renormalized_finite),
        ("hard_finite", Some(row.hard_finite)),
    ]
}
fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
pub(super) fn verify(
    parents: &Parents,
    keys: &[ScalarSector],
    contour_csv: &Path,
) -> Result<Value, String> {
    let oracle = Path::new("benchmarks/oracle");
    let source = ordered_scalar_bank::OrderedBank::load(oracle)?;
    let contour = ordered_scalar_bank::OrderedBank::load_paths(
        &oracle.join("ordered_scalar_bank.csv"),
        &oracle.join("ordered_scalar_errors.csv"),
        Some(contour_csv),
    )?;
    let source_digest = {
        use sha2::{Digest, Sha256};
        format!(
            "{:x}",
            Sha256::digest(std::fs::read(contour_csv).map_err(|e| e.to_string())?)
        )
    };
    let controls = reference()?;
    let mut events = full_comparison::physical_events_with_charts()?;
    let (at, point) = full_comparison::published_event()?;
    events.push(("authors".into(), point, at));
    let mut output = Vec::new();
    for (name, point, at) in events {
        let anchor = name == "authors";
        let depth = MixedDepth::AllFinite;
        let mut values = contour.series(&name, "gg", keys)?;
        source.supplement_elementary(&name, "gg", keys, &mut values, 1)?;
        let start = Instant::now();
        let mt = point.top_mass();
        let result = parents.evaluate_mixed(&point, &at, keys, &values, mt * mt, depth)?;
        let elapsed = start.elapsed().as_secs_f64();
        let born = GgBorn::from_point(&point)?;
        let mut maximum = 0_f64;
        let mut cells = 0;
        let mut fixed = Vec::new();
        let mut total_ren_error = 0_f64;
        let mut signed_sum = BTreeMap::<String, C64>::new();
        for ((row, b), errors) in result
            .helicities
            .iter()
            .zip(&born.helicities)
            .zip(&result.scalar_errors)
        {
            let signed = row.signed_interference(b)?;
            let label: String = signed
                .helicities
                .map(|v| if v < 0 { '-' } else { '+' })
                .into_iter()
                .collect();
            let reference = &controls[&(name.to_owned(), label.to_owned())];
            let [ba, bb] = b.amplitudes;
            let unit = C64::new(1., 0.);
            let zero = C64::new(0., 0.);
            let factor = 2.
                * norm(pp_tth::amplitude::colour_inner_product(
                    &[ba, bb, zero],
                    &pp_tth::amplitude::GG_COLOUR_GRAM,
                    &[unit, -unit, zero],
                ));
            let ren_error = errors
                .bare_or_renormalized_finite
                .ok_or("no finite uncertainty")?
                * factor;
            total_ren_error += ren_error;
            fixed.push(json!({"helicity":label,"amplitude":row,"signed":signed,"amplitude_scalar_error":errors,
                                 "signed_bare_or_uv_finite_scalar_error":ren_error}));
            for (k, value) in components(&signed) {
                let v = value
                    .ok_or("the complete massive source must determine every Laurent order")?;
                *signed_sum.entry(k.to_owned()).or_default() += v;
                if let Some(&expected) = reference.get(k) {
                    let diff = norm(v - expected);
                    let scale = norm(expected).max(b.colour_sum * 1e-10);
                    if diff > 2e-7 * scale {
                        return Err(format!(
                            "public commutator mismatch at {name}/{k}: {diff:e} on {scale:e}"
                        ));
                    }
                    maximum = maximum.max(diff);
                    cells += 1;
                } else if anchor {
                    return Err(format!("missing independent physical anchor {k}"));
                }
            }
        }
        for (k, &v) in &signed_sum {
            let Some(&expected) = controls[&(name.to_owned(), "sum".into())].get(k) else {
                continue;
            };
            if norm(v - expected) > 2e-7 * norm(expected).max(born.spin_colour_sum * 1e-10) {
                return Err(format!("signed spin sum differs on {name}/{k}"));
            }
        }
        let mut report = json!({"point":name,"compared_complex_helicity_coefficients":cells,"maximum_absolute_difference_GeV_minus2":maximum,
            "native_scalar_last_orders":result.required_scalar_powers,"signed_sum":signed_sum,"helicities":fixed,"seconds":elapsed,
            "scalar_source_sha256":source_digest,"max_numerator_holdout":result.maximum_numerator_holdout,
            "signed_bare_or_uv_finite_spin_sum_scalar_error":total_ren_error});
        if name == "archived" {
            let beta = 0.19_f64;
            let gamma = (1. - beta * beta).sqrt().recip();
            let momenta = point
                .momenta()
                .map(|[e, x, y, z]| [gamma * (e + beta * x), gamma * (x + beta * e), y, z]);
            let boosted = pp_tth::kinematics::PhaseSpacePoint::new(momenta, mt, point.higgs_mass())
                .map_err(|e| e.to_string())?;
            let boosted_born = GgBorn::from_point(&boosted)?;
            let matrix = parents.evaluate_mixed(&boosted, &at, keys, &values, mt * mt, depth)?;
            let mut sums = BTreeMap::<String, C64>::new();
            for (v, b) in matrix.helicities.iter().zip(&boosted_born.helicities) {
                for (k, value) in components(&v.signed_interference(b)?) {
                    *sums.entry(k.to_owned()).or_default() +=
                        value.ok_or("missing boosted coefficient")?;
                }
            }
            let mut worst = 0_f64;
            for (k, &v) in &signed_sum {
                let d = norm(sums[k] - v) / norm(v).max(1e-25);
                if d > 2e-7 {
                    return Err(format!("transverse boost changes spin-summed {k} by {d:e}"));
                }
                worst = worst.max(d);
            }
            report["transverse_boost_beta"] = json!(beta);
            report["maximum_relative_spin_colour_sum_boost_residual"] = json!(worst);
        }
        if anchor {
            let shifted =
                parents.evaluate_mixed(&point, &at, keys, &values, 4. * mt * mt, depth)?;
            let mut worst = 0_f64;
            let l = 4_f64.ln();
            for (v, w) in result.helicities.iter().zip(shifted.helicities) {
                let shift = v.one_loop_finite * (LIGHT_POLE * l);
                let differences = [
                    (w.one_loop_finite, v.one_loop_finite),
                    (
                        w.one_loop_epsilon_one.unwrap(),
                        v.one_loop_epsilon_one.unwrap() + v.one_loop_finite * l,
                    ),
                    (w.hard_finite, v.hard_finite + shift),
                    (w.bare_finite.unwrap(), v.bare_finite.unwrap() + shift * 2.),
                    (
                        w.renormalized_finite.unwrap(),
                        v.renormalized_finite.unwrap(),
                    ),
                ];
                for (measured, predicted) in differences {
                    let d = norm(measured - predicted) / norm(predicted).max(1e-14);
                    if d > 2e-7 {
                        return Err(format!("incorrect closed-Higgs scale dependence: {d:e}"));
                    }
                    worst = worst.max(d);
                }
            }
            let mut wrong: BankPoint = at.clone();
            wrong.coordinates[0] += symbolica::domains::rational::Rational::from(1);
            if parents
                .evaluate_mixed(&point, &wrong, keys, &values, mt * mt, depth)
                .is_ok()
            {
                return Err("inconsistent scalar and physical charts accepted".into());
            }
            report["maximum_relative_scale_change_residual"] = json!(worst);
            report["wrong_scalar_chart_rejected"] = json!(true);
        }
        output.push(report);
    }
    Ok(json!(output))
}
