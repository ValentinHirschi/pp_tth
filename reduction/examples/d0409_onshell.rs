//! Signed on-shell massive bubble with the analytically integrated D0409 e9 massless subloop.
use rug::{Float, Rational as Q, float::Constant, ops::Pow};
use serde_json::{Value, json};
use std::collections::BTreeMap;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_e12/series.rs"]
mod series;
use series::*;
const BITS: u32 = 320;
const WORD: [i32; 5] = [2, 0, 1, 0, 0];
// Gamma(1+s epsilon)^m for canonical T1[1] in the raw loop measure.
const T1: [(i32, i32); 6] = [(1, 1), (2, 1), (-1, 2), (-4, 1), (-2, -1), (-3, -1)];

fn gamma(n: i32, slope: i32, epsilon: &Q) -> Float {
    Float::with_val(BITS, Q::from(n) + epsilon.clone() * slope).gamma()
}
fn canonical(epsilon: &Q) -> Float {
    T1.iter().fold(Float::with_val(BITS, 1), |v, &(s, m)| {
        v * gamma(1, s, epsilon).pow(m)
    })
}
fn bubble(epsilon: &Q) -> Float {
    gamma(0, 1, epsilon) * gamma(1, -1, epsilon).square() / gamma(2, -2, epsilon)
}
fn prefactor(epsilon: &Q) -> Q {
    -Q::from(1)
        / (4i32
            * epsilon.clone().square()
            * (1i32 - 2i32 * epsilon.clone())
            * (1i32 + 4i32 * epsilon.clone()))
}
fn relative(a: &Float, b: &Float) -> Float {
    Float::with_val(BITS, a - b).abs() / b.clone().abs()
}
fn beta_integral(a: f64, b: f64) -> f64 {
    // Euler's Beta integral after x=t^32/[t^32+(1-t)^32]. Both transformed endpoint limits are zero.
    let n = 1 << 15;
    let mut sum = 0.;
    for j in 1..n {
        let t = j as f64 / n as f64;
        let left = t.powi(32);
        let right = (1. - t).powi(32);
        let total = left + right;
        let f = 32. * (left / total).powf(a) * (right / total).powf(b) / (t * (1. - t));
        sum += if j % 2 == 0 { 2. * f } else { 4. * f };
    }
    sum / (3. * n as f64)
}
fn normalization_checks() -> Result<Vec<Value>, String> {
    let mut rows = vec![];
    for epsilon in [
        Q::from((-1, 3)),
        Q::from((-2, 7)),
        Q::from((3, 17)),
        Q::from((2, 19)),
    ] {
        // Integrating the massless subloop leaves a central index 2+epsilon.
        let raw = -bubble(&epsilon) * gamma(1, 2, &epsilon) * gamma(-1, -4, &epsilon)
            / gamma(1, -3, &epsilon);
        let predicted = canonical(&epsilon) * Float::with_val(BITS, prefactor(&epsilon));
        let gamma_error = relative(&raw, &predicted).to_f64();
        if gamma_error > 1e-88 {
            return Err(format!(
                "failed signed gamma recurrence at {epsilon}: {gamma_error}"
            ));
        }
        let mut row = json!({"epsilon":epsilon.to_string(),"signed_value_from_two_integrated_loops":raw.to_string_radix(10,Some(45)),"T1_1_times_rational":predicted.to_string_radix(10,Some(45)),"relative_gamma_discrepancy":gamma_error});
        let a = 2. + epsilon.to_f64();
        let b = -1. - 4. * epsilon.to_f64();
        if b > 0. && 1. + 2. * epsilon.to_f64() > 0. {
            let off = -bubble(&epsilon) * gamma(1, 2, &epsilon) / gamma(2, 1, &epsilon);
            let integrated = off.to_f64() * beta_integral(a, b);
            let error = (integrated / raw.to_f64() - 1.).abs();
            if error > 2e-13 {
                return Err(format!("independent outer integration differs by {error}"));
            }
            row["outer_Feynman_parameter_quadrature"] =
                json!({"panels":32768,"value":integrated,"relative_discrepancy":error});
        }
        rows.push(row);
    }
    Ok(rows)
}
fn gamma_series() -> Vec<Q> {
    let max = 4;
    let mut log = vec![Q::new(); max + 1];
    log[1] = -Float::with_val(BITS, Constant::Euler)
        .to_rational()
        .unwrap()
        * T1.iter().map(|&(s, m)| s * m).sum::<i32>();
    for (n, coefficient) in log.iter_mut().enumerate().skip(2) {
        let power: i32 = T1.iter().map(|&(s, m)| m * (-s).pow(n as u32)).sum();
        *coefficient = Float::with_val(BITS, n as u32)
            .zeta()
            .to_rational()
            .unwrap()
            * power
            / n as u32;
    }
    let mut out = vec![Q::from(1)];
    for n in 1..=max {
        let next = (1..=n).fold(Q::new(), |sum, j| {
            sum + log[j].clone() * &out[n - j] * j as u32
        }) / n as u32;
        out.push(next);
    }
    out
}
fn project(
    source: &Value,
    table: &Value,
    analytic: &[Q],
    baseline: Option<&Value>,
) -> Result<Value, String> {
    if table["graph"] != "D0409"
        || source["graph"] != table["graph_stable_id"]
        || source["helicity_index"] != 5
        || source["ordered_colour"] != 0
        || source["event"] != table["native_event"]["coordinates"]
        || source["outer_order"] != json!(["e8", "e5", "e6", "e7", "e12"])
        || baseline.is_some_and(|b| b["event"] != source["event"])
    {
        return Err("expected the published D0409 helicity-5, colour-0 point and e9 basis".into());
    }
    let t = source["terms"]
        .as_array()
        .ok_or("missing e9 terms")?
        .iter()
        .find(|v| v["powers"] == json!(WORD))
        .ok_or("missing [2,0,1,0,0]")?;
    let d = strings(&t["denominator"])?;
    if d.first().is_none_or(|c| c == &0) {
        return Err("source weight does not have assumed regular leading order".into());
    }
    let rational_prefactor_denominator = vec![Q::from(-4), Q::from(-8), Q::from(32)];
    let den = poly::mul(&d, &rational_prefactor_denominator);
    let mut weights = BTreeMap::<i32, C>::new();
    for (i, k) in ["real_numerator", "imaginary_numerator"].iter().enumerate() {
        for (e, c) in laurent(&strings(&t[k])?, &den, 2)? {
            weights.entry(e).or_insert_with(zero)[i] = c;
        }
    }
    let root = table["canonical"]
        .as_array()
        .ok_or("missing canonical master rows")?
        .iter()
        .find(|r| r["published_row"] == 1)
        .ok_or("T1[1] missing")?;
    let cells = root["coefficients"]
        .as_array()
        .ok_or("T1[1] Laurent data missing")?;
    let mut gammas = vec![];
    for (i, v) in analytic.iter().enumerate() {
        let s = cells
            .iter()
            .find(|c| c["weight"] == i)
            .ok_or("transported weight missing")?;
        let delta = two(s, "re", "im")?;
        let delta = [delta[0].clone() - v, delta[1].clone()];
        let err = decimal(strv(&s["absolute_error"])?)?;
        if delta.iter().any(|d| d.clone().abs() > err) {
            return Err(format!(
                "gamma expansion differs from T1[1] at epsilon power {i}"
            ));
        }
        gammas.push(json!({"weight":i,"analytic":display_precision(&[v.clone(),Q::new()])[0],"signed_transport_minus_gamma":f64c(&delta),"transport_envelope":err.to_f64()}));
    }
    let mut result = vec![];
    for n in -4..=0 {
        let (mut main, mut alt, mut exact, mut err) = (zero(), zero(), zero(), Q::new());
        for (order, w) in &weights {
            let index = n - order;
            if index < 0 {
                continue;
            }
            let c = cells
                .iter()
                .find(|c| c["weight"] == index)
                .ok_or("T1[1] weight missing")?;
            add(&mut main, &mul(w, &two(c, "re", "im")?));
            add(&mut alt, &mul(w, &two(c, "alternate_re", "alternate_im")?));
            add(
                &mut exact,
                &mul(w, &[analytic[index as usize].clone(), Q::new()]),
            );
            err +=
                (w[0].clone().abs() + w[1].clone().abs()) * decimal(strv(&c["absolute_error"])?)?;
        }
        let diff = [main[0].clone() - &alt[0], main[1].clone() - &alt[1]];
        let mut r = json!({"epsilon":n,"increment":f64c(&main),"increment_decimal":display_precision(&main),"direct_gamma":display_precision(&exact),"alternate":display_precision(&alt),"signed_s4_minus_s0":f64c(&diff),"dual_transport_error":err.to_f64(),"structural_zero_from_valuation":n< -2});
        if let Some(b) = baseline {
            let cell = b["known_physical_subcomponent"]
                .as_array()
                .ok_or("missing baseline Laurent data")?
                .iter()
                .find(|x| x["epsilon_power"] == n)
                .ok_or("missing baseline order")?;
            let pair: [f64; 2] =
                serde_json::from_value(cell["combined"].clone()).map_err(|e| e.to_string())?;
            r["archived_23"] = json!(pair);
            r["archived_23_plus_this_increment"] =
                json!([pair[0] + main[0].to_f64(), pair[1] + main[1].to_f64()]);
        }
        result.push(r);
    }
    Ok(
        json!({"source_weight":t,"needed_T1_1_order":2,"transported_T1_1_vs_analytic":gammas,"Laurent":result}),
    )
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 5 && args.len() != 7 {
        return Err("usage: d0409_onshell e9-weighted.json matched-masters.json independent-sources.json known-23.json output.json [affine-e9.json difference-e9.json]".into());
    }
    let e9 = read(&args[0])?;
    let mut table = read(&args[1])?;
    attach_alternate(&mut table, &read(&args[2])?)?;
    let b = read(&args[3])?;
    let a = gamma_series();
    let primary = project(&e9, &table, &a, Some(&b))?;
    let mut output = json!({"schema":"pp-tth.d0409.e9.onshell-massive-increment.v1","event":table["native_event"],"graph":"D0409","helicity_index":e9["helicity_index"],"ordered_colour":e9["ordered_colour"],"measure":table["measure"],"outer_order":e9["outer_order"],"outer_word":WORD,"central":"X=k^2 on native edge 8, with B(1,1;X) factored out of the source","heavy":"T2=D2=(k+pt)^2-1 on native edge 6, pt^2=1","canonical_master":1,"canonical_exact":table["independent_exact_subtopologies"]["T1_1"],"signed_master_ratio":{"numerator":[-1],"denominator":[0,0,4,8,-32]},"euler_integral":"Integrate the massless B(1,1) analytically. The remaining outer denominator powers are 2+epsilon and 1. Its Feynman polynomial at pt^2=1 is (1-x)^2, so the Euler integral is Beta(2+epsilon,-1-4epsilon). The Wick sign for c=2 is (-1)^3.","independent_checks":normalization_checks()?,"scope":"One additional e9 word in the published single-face projection for the oriented D0409 numerator. The higher poles of the entire graph require the remaining signed contacts and daughters.","pinned_input":primary});
    if args.len() == 7 {
        output["affine_input"] = project(&read(&args[5])?, &table, &a, None)?;
        output["exact_source_difference"] = project(&read(&args[6])?, &table, &a, None)?;
    }
    let mut raw = serde_json::to_vec_pretty(&output).map_err(|e| e.to_string())?;
    raw.push(b'\n');
    std::fs::write(&args[4], raw).map_err(|e| e.to_string())?;
    println!("{}", output["pinned_input"]["Laurent"][4]);
    Ok(())
}
