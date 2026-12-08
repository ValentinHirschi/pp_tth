//! Combine the two exhaustive daughters of the signed edge-12 chart, preserving numerator and scalar-source choices.
use serde_json::{Value, json};
#[allow(dead_code)]
#[path = "d0409_e12/series.rs"]
mod series;
use series::*;
fn pair(v: &Value) -> Result<C, String> {
    Ok([decimal(strv(&v[0])?)?, decimal(strv(&v[1])?)?])
}
fn plus(mut a: C, b: &C) -> C {
    add(&mut a, b);
    a
}
fn minus(a: &C, b: &C) -> C {
    [a[0].clone() - &b[0], a[1].clone() - &b[1]]
}
fn cell(v: &Value, k: i32) -> Result<&Value, String> {
    let c = v["laurent"]
        .as_array()
        .ok_or("missing Laurent series")?
        .iter()
        .find(|r| r["epsilon"] == k)
        .ok_or("missing required order")?;
    if c.get("missing_master_orders")
        .is_some_and(|a| a.as_array().is_none_or(|a| !a.is_empty()))
    {
        return Err(format!("missing master input for epsilon^{k}"));
    }
    Ok(c)
}
fn encode(c: &C) -> Value {
    json!({"exact":c.each_ref().map(ToString::to_string),"value":f64c(c),"is_exactly_zero":*c==zero()})
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 8 {
        return Err("usage: d0409_e12_complete pinned-S95.json differential-S95.json pinned-S215.json affine-S215.json pinned-S95-pole.json differential-S95-pole.json pinned-S215-pole.json output.json".into());
    }
    let s = read(&a[0])?;
    let ds = read(&a[1])?;
    let u = read(&a[2])?;
    let au = read(&a[3])?;
    let sp = read(&a[4])?;
    let dsp = read(&a[5])?;
    let up = read(&a[6])?;
    if [&ds, &u, &au]
        .iter()
        .any(|v| v["event"] != s["event"] || v["measure"] != s["measure"])
        || [&sp, &dsp, &up]
            .iter()
            .any(|v| v["event"] != s["event"]["coordinates"])
    {
        return Err(
            "inconsistent kinematics or normalization between the two physical daughters".into(),
        );
    }
    let p95 = pair(&sp["complete_signed_sector95_pole"]["exact"])?;
    let d95 = pair(&dsp["complete_signed_sector95_pole"]["exact"])?;
    let p215 = pair(&up["complete_signed_sector215_pole"]["exact"])?;
    let a215 = pair(&au["published_weight_zero_poles"]["affine"]["exact"])?;
    let pole = plus(p95.clone(), &p215);
    let alternate_pole = plus(plus(p95, &d95), &a215);
    let mut out = vec![];
    for k in -4..=0 {
        let s = &cell(&s, k)?["full_180_source_S95_oriented_component"];
        let ds = &cell(&ds, k)?["full_180_source_S95_oriented_component"];
        let u = &cell(&u, k)?["full_90_source_S215_oriented_component"];
        let au = cell(&au, k)?;
        let pinned = plus(pair(&s["decimal"])?, &pair(&u["decimal"])?);
        let affine = plus(
            plus(pair(&s["decimal"])?, &pair(&ds["decimal"])?),
            &pair(&au["affine"])?,
        );
        let change = plus(pair(&ds["decimal"])?, &pair(&au["affine_minus_pinned"])?);
        let other = plus(
            pair(&s["alternate_decimal"])?,
            &pair(&u["alternate_decimal"])?,
        );
        let other_affine = plus(
            plus(
                pair(&s["alternate_decimal"])?,
                &pair(&ds["alternate_decimal"])?,
            ),
            &pair(&au["affine_independent_transport"])?,
        );
        let err = |v: &Value, k: &str| {
            v[k].as_f64()
                .ok_or_else(|| "missing canonical transport bound".to_string())
        };
        let bound =
            err(s, "two_source_master_error_bound")? + err(u, "two_source_master_error_bound")?;
        let bound_affine = err(s, "two_source_master_error_bound")?
            + err(ds, "two_source_master_error_bound")?
            + err(au, "conservative_two_source_master_error")?;
        out.push(json!({"epsilon":k,"pinned_sector95":s["decimal"],"pinned_sector215":u["decimal"],"pinned":display_precision(&pinned),"pinned_independent_transport":display_precision(&other),"pinned_signed_transport_difference":display_precision(&minus(&pinned,&other)),"pinned_conservative_master_error":bound,"affine_minus_pinned":display_precision(&change),"affine":display_precision(&affine),"affine_independent_transport":display_precision(&other_affine),"affine_signed_transport_difference":display_precision(&minus(&affine,&other_affine)),"affine_conservative_master_error":bound_affine}));
    }
    let report = json!({"schema":"pp-tth.d0409.complete-edge12-contact-chart.v1","event":s["event"],"measure":s["measure"],"graph":"D0409","graph_id":"03d24d5e579365973675dfdb14728450","native_helicity":5,"ordered_colour":0,"observable":"Bare oriented numerator with the full eight-propagator contribution induced onto edge 12, plus native contact monomials in D8 on the same single-face chart. The two daughter sectors and all of their proper integrals enter. Other numerator coordinates/contact monomials and the other eight-line branch enter the complete graph.","raw_inputs_by_T1_sector":{"95":180,"215":90},"max_required_canonical_epsilon_order":4,"quartic_pole_from_published_rational_boundary":{"pinned":encode(&pole),"affine":encode(&alternate_pole),"source_difference":encode(&minus(&alternate_pole,&pole))},"laurent":out,"numerics":"Native binary64 source values are represented exactly by dyadic rationals. Both spin fits are retained. Scalar bounds are conservative sums of the separately transported daughter bounds; the input difference is a diagnostic of numerator sensitivity."});
    let mut bytes = serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    std::fs::write(&a[7], bytes).map_err(|e| e.to_string())?;
    println!("{}", report["laurent"].as_array().unwrap().last().unwrap());
    Ok(())
}
