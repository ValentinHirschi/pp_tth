//! Evaluate the independent numerator choice for the complete D0409 sector 215.
use rug::Rational as Q;
use serde_json::{Value, json};
#[allow(dead_code)]
#[path = "d0409_e12/series.rs"]
mod series;
use series::*;
fn pair(v: &Value, as_rational: bool) -> Result<C, String> {
    let mut p = zero();
    for (i, k) in p.iter_mut().enumerate() {
        *k = if as_rational {
            q(strv(&v[i])?)?
        } else {
            decimal(strv(&v[i])?)?
        };
    }
    Ok(p)
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 9 {
        return Err("usage: d0409_full_affine pinned-physical.json difference-physical.json pinned-pole.json difference-pole.json pinned-field.json affine-field.json difference-field.json direct-ordinary-check.json output.json".into());
    }
    let pinned = read(&a[0])?;
    let diff = read(&a[1])?;
    let op = read(&a[2])?;
    let dp = read(&a[3])?;
    let old = read(&a[4])?;
    let new = read(&a[5])?;
    let delta = read(&a[6])?;
    let control = read(&a[7])?;
    if pinned["event"] != diff["event"]
        || pinned["event"]["coordinates"] != op["event"]
        || op["event"] != dp["event"]
        || old["event"] != op["event"]
        || !diff["all_S215_proper_treated_in_one_IBP_system"]
            .as_bool()
            .unwrap_or(false)
    {
        return Err("source choice or event mismatch".into());
    }
    let p = old["prime"].as_u64().ok_or("missing prime")?;
    let vals = |v: &Value| -> Result<Vec<u64>, String> {
        v["weights_real_imaginary"]
            .as_array()
            .ok_or("missing raw weights")?
            .iter()
            .map(|x| {
                x.as_u64()
                    .filter(|r| *r < p)
                    .ok_or_else(|| "invalid residue".into())
            })
            .collect()
    };
    let rows = [vals(&old)?, vals(&new)?, vals(&delta)?];
    for x in [&new, &delta] {
        for key in ["prime", "epsilon", "event", "names", "source_targets"] {
            if x[key] != old[key] {
                return Err(format!("superposition input disagreement in {key}"));
            }
        }
    }
    if control["matched_full_Rust_probe"] != true
        || control["verified_exact_regulator_coefficients"] != 52
        || control["prime"] != old["prime"]
        || control["epsilon"] != old["epsilon"]
        || rows.iter().any(|v| v.len() != 52)
        || vals(&control)? != rows[2]
        || !(0..52).all(|j| (rows[0][j] + rows[2][j]) % p == rows[1][j])
    {
        return Err("ordinary source superposition failed".into());
    }
    let mut leading = pair(&op["complete_signed_sector215_pole"]["exact"], true)?;
    let correction = pair(&dp["complete_signed_sector215_pole"]["exact"], true)?;
    add(&mut leading, &correction);
    let mut series = vec![];
    for saved in pinned["laurent"]
        .as_array()
        .ok_or("pinned Laurent series absent")?
    {
        let k = saved["epsilon"].as_i64().ok_or("missing epsilon power")?;
        let other = diff["laurent"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["epsilon"] == k)
            .ok_or("missing alternate order")?;
        if [saved, other].iter().any(|x| {
            x["missing_master_orders"]
                .as_array()
                .is_none_or(|m| !m.is_empty())
        }) {
            return Err("incomplete canonical transport for affine source".into());
        }
        let (f, g) = (
            &saved["full_90_source_S215_oriented_component"],
            &other["full_90_source_S215_oriented_component"],
        );
        let mut v = pair(&f["decimal"], false)?;
        add(&mut v, &pair(&g["decimal"], false)?);
        let mut alternate = pair(&f["alternate_decimal"], false)?;
        add(&mut alternate, &pair(&g["alternate_decimal"], false)?);
        let err = f["two_source_master_error_bound"]
            .as_f64()
            .ok_or("missing pinned error")?
            + g["two_source_master_error_bound"]
                .as_f64()
                .ok_or("missing difference error")?;
        if k == -4
            && (0..2).any(|i| {
                (v[i].clone() - &leading[i]).abs()
                    > Q::from_f64(err).unwrap() + Q::from((1, 10i64.pow(17))).square()
            })
        {
            return Err("exact and transported quartic coefficient disagree".into());
        }
        let signed = [v[0].clone() - &alternate[0], v[1].clone() - &alternate[1]];
        series.push(json!({"epsilon":k,"pinned":f["decimal"],"affine_minus_pinned":g["decimal"],"affine":display_precision(&v),"affine_independent_transport":display_precision(&alternate),"affine_signed_transport_difference":display_precision(&signed),"conservative_two_source_master_error":err}));
    }
    let out = json!({"schema":"pp-tth.d0409.complete-sector215.affine-numerator.v1","event":pinned["event"],"native_helicity":5,"ordered_colour":0,"measure":pinned["measure"],"source":"The native D6,D8 affine spin-dimension fit is added through the directly reduced exact difference to the pinned spin-dimension interpolation. The graph, bare mass convention and selected single-face S215 stay fixed.","source_difference_raw_directions":26,"non_scaleless_original_proper_sources":delta["source_targets"],"single_field_superposition":{"prime":p,"epsilon":old["epsilon"],"matched_real_imaginary_directions":52,"independent_uncut_equation_verification":control["verified_exact_regulator_coefficients"]},"literal_published_Insertion_checks":diff["literal_paper_Insertion_checks"],"published_weight_zero_poles":{"pinned":op["complete_signed_sector215_pole"],"difference":dp["complete_signed_sector215_pole"],"affine":{"exact":leading.each_ref().map(ToString::to_string),"value":f64c(&leading),"is_exactly_zero":leading==zero()}},"laurent":series,"scope":"Complete bare single-face contribution to D0409 from the e12/paper-215 branch. The source sensitivity is an input comparison; the propagated scalar error only measures the canonical transport."});
    let mut bytes = serde_json::to_vec_pretty(&out).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    std::fs::write(&a[8], bytes).map_err(|e| e.to_string())?;
    println!("{}", out["laurent"].as_array().unwrap().last().unwrap());
    Ok(())
}
