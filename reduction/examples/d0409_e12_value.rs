//! Convolve the two physical canonical master pairs with their exact D0409 weights.
use rug::Rational as Q;
use serde_json::json;
use std::collections::BTreeMap;
#[path = "d0409_e12/series.rs"]
mod series;
use series::*;
#[derive(Clone)]
struct Prediction {
    primary: C,
    alternate: C,
    error: Q,
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if !(4..=5).contains(&args.len()) {
        return Err("usage: d0409_e12_value sector95-canonical.json sector215-fit.json matched-masters.json output.json [independent-sources.json]".into());
    }
    let a = read(&args[0])?;
    let b = read(&args[1])?;
    let mut masters = read(&args[2])?;
    if let Some(path) = args.get(4) {
        attach_alternate(&mut masters, &read(path)?)?;
    }
    let event = &masters["native_event"]["coordinates"];
    if *event != a["event"] || *event != b["event"] {
        return Err("native 500 GeV event mismatch".into());
    }
    if b["complete"] != true {
        return Err("sector-215 coefficient table is incomplete".into());
    }
    let mut w: BTreeMap<u64, BTreeMap<i32, C>> = BTreeMap::new();
    for t in a["canonical_terms"]
        .as_array()
        .ok_or("95 canonical terms missing")?
    {
        let id = t["T1_row"].as_u64().unwrap();
        let r = w.entry(id).or_default();
        for j in 0..2 {
            let c = &t["coefficient"][j];
            for (e, x) in laurent(&strings(&c["numerator"])?, &strings(&c["denominator"])?, 0)? {
                r.entry(e).or_insert_with(zero)[j] = x;
            }
        }
    }
    for t in b["terms"]
        .as_array()
        .ok_or("215 canonical weights missing")?
    {
        let (id, k) = match t["raw_basis"].as_str() {
            Some("undotted_215") => (85, 4),
            Some("paper_mu11_over_D7_215") => (86, 3),
            _ => return Err("unknown 215 master".into()),
        };
        let j = if t["component"] == "real" { 0 } else { 1 };
        for (e, x) in laurent(&strings(&t["numerator"])?, &strings(&t["denominator"])?, k)? {
            w.entry(id).or_default().entry(e).or_insert_with(zero)[j] = x;
        }
    }
    let records = masters["canonical"]
        .as_array()
        .ok_or("missing canonical published rows")?;
    let alternate_available = records
        .iter()
        .flat_map(|r| r["coefficients"].as_array().into_iter().flatten())
        .all(|v| v["alternate_re"].is_string() && v["alternate_im"].is_string());
    let targets = masters["six_line_targets"]
        .as_array()
        .ok_or("physical root factors missing")?;
    let mut rows = vec![];
    let mut sums = BTreeMap::<(u16, i32), (Prediction, Vec<(u64, i32)>)>::new();
    for (&id, weights) in &w {
        let r = records
            .iter()
            .find(|t| t["published_row"] == id)
            .ok_or("missing physical master row")?;
        let t = targets
            .iter()
            .find(|t| t["master"] == id)
            .ok_or("missing raw root")?;
        let root = two(t, "root_re", "root_im")?;
        let rinv = inv(&root);
        let max = -(weights.keys().next().copied().unwrap_or(0));
        let mut contributions = vec![];
        for order in -max..=0 {
            let mut pred = Prediction {
                primary: zero(),
                alternate: zero(),
                error: Q::new(),
            };
            let mut missing = vec![];
            for (&k, z) in weights {
                let m = order - k;
                if m < 0 {
                    continue;
                }
                let c = mul(z, &rinv);
                let data = r["coefficients"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|v| v["weight"] == m);
                if let Some(v) = data {
                    let primary = two(v, "re", "im")?;
                    if alternate_available {
                        let alt = two(v, "alternate_re", "alternate_im")?;
                        add(&mut pred.alternate, &mul(&c, &alt));
                    }
                    add(&mut pred.primary, &mul(&c, &primary));
                    let err = decimal(strv(&v["absolute_error"])?)?;
                    pred.error += (c[0].clone().abs() + c[1].clone().abs()) * err;
                } else {
                    missing.push((id, m));
                }
            }
            for sector in [if id < 80 { 95 } else { 215 }, 0] {
                let entry = sums.entry((sector, order)).or_insert_with(|| {
                    (
                        Prediction {
                            primary: zero(),
                            alternate: zero(),
                            error: Q::new(),
                        },
                        vec![],
                    )
                });
                add(&mut entry.0.primary, &pred.primary);
                add(&mut entry.0.alternate, &pred.alternate);
                entry.0.error += &pred.error;
                entry.1.extend(&missing);
            }
            contributions.push(json!({"epsilon_power":order,"known_part":f64c(&pred.primary),"alternate_known_part":alternate_available.then(||f64c(&pred.alternate)), "source_difference":alternate_available.then(||f64c(&[pred.primary[0].clone()-&pred.alternate[0],pred.primary[1].clone()-&pred.alternate[1]])),"absolute_propagated_transport_error_bound":pred.error.to_f64(),"missing_canonical_cells":missing}));
        }
        rows.push(json!({"master":id,"required_canonical_weight_for_finite":max,"physical_root":f64c(&root),"laurent_weight_before_root":weights.iter().map(|(k,c)|(*k,f64c(c))).collect::<Vec<_>>(),"contribution":contributions}));
    }
    let combined=sums.into_iter().map(|((sector,order),(p,missing))|{
        let mut result=json!({"sector":sector,"epsilon_power":order,"known_part":f64c(&p.primary),"alternate_known_part":alternate_available.then(||f64c(&p.alternate)),"source_difference":alternate_available.then(||f64c(&[p.primary[0].clone()-&p.alternate[0],p.primary[1].clone()-&p.alternate[1]])),"absolute_propagated_transport_error_bound":p.error.to_f64(),"missing_canonical_cells":missing});
        if alternate_available{result["primary_decimal"]=json!(display_precision(&p.primary));result["alternate_decimal"]=json!(display_precision(&p.alternate));}
        result
    }).collect::<Vec<_>>();
    let result = json!({"schema":"pp-tth.d0409.e12.matched-physical-components.v1","event":event,"helicity_index":5,"ordered_colour":0,"measure":masters["measure"],"sources":masters["sources"],"scope":"Canonical six-line component of the D8 contact plus D8-pinched contribution from the eight-line face; sector 0 denotes the sum over the four canonical masters. Proper-sector coefficients and the separate D5-pinched branch require additional integral values.","reported_numerics":"Numerical source decimal strings and exact numerator weights are combined in GMP rational arithmetic, then rounded to binary64. Absolute errors propagate the two-source transport envelope with an L1 coefficient bound; they omit native numerator/interpolation uncertainty.","masters":rows,"sector_sums":combined});
    let mut bytes = serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    std::fs::write(&args[3], bytes).map_err(|e| e.to_string())?;
    println!(
        "{}",
        result["sector_sums"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|x| x["epsilon_power"] == 0)
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join("\n")
    );
    Ok(())
}
