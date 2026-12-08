//! Convolve the complete signed S209 reduction with the physical massless T1[4] sunset and an independent analytic gamma interpolation.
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
const PREC: u32 = 448;
fn analytic(e: &Q, s: &Q) -> C {
    let g = |j: i32| Float::with_val(PREC, Q::from(1) + e.clone() * j).gamma();
    let log_s = Float::with_val(PREC, s).ln();
    let theta: Float = Float::with_val(PREC, e) * 2 * Float::with_val(PREC, Constant::Pi);
    let phase: Float = Float::with_val(PREC, e) * (-2) * log_s;
    let magnitude: Float = -g(2) * g(-1).pow(3) / g(-3) * phase.exp() / 2;
    [
        (magnitude.clone() * theta.clone().cos())
            .to_rational()
            .unwrap(),
        (magnitude * theta.sin()).to_rational().unwrap(),
    ]
}
fn gamma_taylor(s: &Q, max: usize) -> Vec<C> {
    // Direct gamma values at nonzero signed real regulators give the first Taylor terms independently of the two transported paths.
    let nodes = (-12..=12)
        .filter(|j| *j != 0)
        .map(|j| Q::from((j, 262144)))
        .collect::<Vec<_>>();
    let mut out = vec![zero(); max + 1];
    for (i, e) in nodes.iter().enumerate() {
        let val = analytic(e, s);
        let mut num = poly::one();
        let mut den = Q::from(1);
        for (k, x) in nodes.iter().enumerate() {
            if k != i {
                num = poly::mul(&num, &vec![-x.clone(), Q::from(1)]);
                den *= e.clone() - x;
            }
        }
        for (j, y) in out.iter_mut().enumerate() {
            let q = num[j].clone() / &den;
            y[0] += val[0].clone() * &q;
            y[1] += val[1].clone() * q;
        }
    }
    out
}
fn original(v: &Value, order: i32) -> Result<C, String> {
    let a = v["known_physical_subcomponent"]
        .as_array()
        .ok_or("23-term source missing")?
        .iter()
        .find(|c| c["epsilon_power"] == order)
        .ok_or("absent 23-term weight")?;
    let pair: [f64; 2] =
        serde_json::from_value(a["combined"].clone()).map_err(|e| e.to_string())?;
    Ok(pair.map(|a| Q::from_f64(a).unwrap()))
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 7 {
        return Err("usage: d0409_sunset_value 209-fit.json matched-masters.json source-companion.json ten-directions.json original23.json direct145-heldout.json output.json".into());
    }
    let fit = read(&args[0])?;
    let mut masters = read(&args[1])?;
    attach_alternate(&mut masters, &read(&args[2])?)?;
    let ten = read(&args[3])?;
    let baseline = read(&args[4])?;
    let reference = read(&args[5])?;
    let event = &masters["native_event"]["coordinates"];
    if event != &fit["event"]
        || event != &baseline["event"]
        || event != &ten["event"]["coordinates"]
        || event != &reference["event"]
    {
        return Err("mismatched native points in signed sunset convolution".into());
    }
    if reference["paper_sector"] != 145
        || reference["prime"] != fit["independent_field"]["prime"]
        || reference["epsilon"] != fit["independent_field"]["epsilon"]
    {
        return Err("independent original-row reference is misrouted".into());
    }
    for j in 0..2 {
        let r = &reference["physical_components"][j]["raw_master_coefficients"];
        if r.as_array().is_none_or(|x| x.len() != 1)
            || r[0][0] != 4
            || r[0][1] != fit["independent_field"]["raw_145_weights"][j]
        {
            return Err(
                "uncut signed sunset weight disagrees with independent field derivative".into(),
            );
        }
    }
    let s = q(strv(&fit["s"])?)?;
    let conversion = vec![
        Q::new(),
        Q::from(2),
        Q::from(-13),
        Q::from(27),
        Q::from(-18),
    ];
    let raw = fit["raw_sunset_source_coefficients"]
        .as_array()
        .ok_or("missing two signed scalar coefficients")?;
    let mut weights = BTreeMap::<i32, C>::new();
    let mut prefactors = vec![];
    for (j, f) in raw.iter().enumerate() {
        let n = strings(&f["numerator"])?
            .into_iter()
            .map(|q| q * &s)
            .collect::<Vec<_>>();
        let d = poly::mul(&strings(&f["denominator"])?, &conversion);
        for (k, q) in laurent(&n, &d, 0)? {
            weights.entry(k).or_insert_with(zero)[j] = q;
        }
        prefactors.push(json!({"numerator":poly::text(&n),"denominator":poly::text(&d)}));
    }
    let max = -*weights.keys().next().ok_or("empty total sunset weight")?;
    let analytic = gamma_taylor(&s, max as usize);
    let row = masters["canonical"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["published_row"] == 4)
        .ok_or("T1[4] missing")?;
    let terms = row["coefficients"].as_array().unwrap();
    let mut gamma_check = vec![];
    for (i, y) in analytic.iter().enumerate() {
        let c = terms
            .iter()
            .find(|v| v["weight"] == i)
            .ok_or("transported T1[4] depth insufficient")?;
        let t = two(c, "re", "im")?;
        let diff = [t[0].clone() - &y[0], t[1].clone() - &y[1]];
        let err = decimal(strv(&c["absolute_error"])?)?;
        if diff.iter().any(|x| x.clone().abs() > err) {
            return Err(format!(
                "direct gamma expansion outside transported uncertainty at power {i}"
            ));
        }
        gamma_check.push(json!({"weight":i,"direct_gamma":display_precision(y),"transport_minus_analytic":f64c(&diff),"source_error":err.to_f64()}));
    }
    let mut result = vec![];
    for k in -max..=0 {
        let (mut a, mut b, mut g, mut err) = (zero(), zero(), zero(), Q::new());
        for (&j, c) in &weights {
            if j > k {
                continue;
            }
            let idx = k - j;
            let z = terms.iter().find(|v| v["weight"] == idx).unwrap();
            add(&mut a, &mul(c, &two(z, "re", "im")?));
            add(&mut b, &mul(c, &two(z, "alternate_re", "alternate_im")?));
            add(&mut g, &mul(c, &analytic[idx as usize]));
            err +=
                (c[0].clone().abs() + c[1].clone().abs()) * decimal(strv(&z["absolute_error"])?)?;
        }
        let d = [a[0].clone() - &b[0], a[1].clone() - &b[1]];
        let gamma = [a[0].clone() - &g[0], a[1].clone() - &g[1]];
        let t = ten["sum"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["epsilon"] == k)
            .ok_or("ten-direction order missing")?;
        let ttl = &t["decimal"];
        let mut subtotal = original(&baseline, k)?;
        add(
            &mut subtotal,
            &[decimal(strv(&ttl[0])?)?, decimal(strv(&ttl[1])?)?],
        );
        add(&mut subtotal, &a);
        result.push(json!({"epsilon":k,"increment":f64c(&a),"decimal":display_precision(&a),"alternate":display_precision(&b),"signed_s4_minus_s0":f64c(&d),"signed_s4_minus_analytic_gamma":f64c(&gamma),"two_source_transport_error_bound":err.to_f64(),"archived_23_plus_ten_directions_plus_this_209_increment":f64c(&subtotal)}));
    }
    let output = json!({"schema":"pp-tth.d0409.s215-descendant-209.physical.v1","source_primitive_words":fit["source_targets"],"event":masters["native_event"],"measure":masters["measure"],"ordered_colour":0,"native_helicity":5,"raw_to_canonical_witness":fit["native_routing"],"physical_canonical_input":4,"highest_required_epsilon_weight":max,"canonical_source_coefficients":prefactors,"independent_ordinary_weights_at_unused_prime":fit["independent_field"],"analytic_master":"-1/2 exp[-2 epsilon (log(s)-i*pi)] Gamma(1+2epsilon) Gamma(1-epsilon)^3/Gamma(1-3epsilon)","gamma_control":"Direct MPFR gamma function at 24 symmetric nonzero real regulators and exact rational Lagrange coefficients, 448-bit arithmetic","canonical_master_checks":gamma_check,"laurent":result,"remaining_proper_event_words":{"before_this_branch":4023,"exactly_scaleless":691,"fully_reduced_massless_209":317,"unresolved_non_scaleless_candidates":3015},"scope":"Increment only from the 317 distinct mask209 words induced by the preceding transfer of 1,593 edge12 S215 proper terms. T1[4] also had a separate direct source in the original 23 terms. Other signed proper words, fractional faces and native contacts remain."});
    let mut out = serde_json::to_vec_pretty(&output).map_err(|e| e.to_string())?;
    out.push(b'\n');
    std::fs::write(&args[6], out).map_err(|e| e.to_string())?;
    println!("{}", output["laurent"][max as usize]);
    Ok(())
}
