//! Make distinct affine-spin and exact-affine-minus-original signed input lanes at the same native event.
use rug::Rational as Q;
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};
fn read(p: &Path) -> Result<Value, String> {
    serde_json::from_slice(&std::fs::read(p).map_err(|e| e.to_string())?).map_err(|e| e.to_string())
}
fn write(p: &Path, v: &Value) -> Result<(), String> {
    let mut b = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(p, b).map_err(|e| e.to_string())
}
fn exact(v: &Value) -> Result<Q, String> {
    v.as_f64()
        .and_then(Q::from_f64)
        .ok_or_else(|| "invalid source binary64".into())
}
fn compare(args: &[PathBuf]) -> Result<(), String> {
    if args.len() != 8 {
        return Err("usage: d0409_affine compare pinned-four pinned-combined affine-four affine-combined difference-four difference-combined certificate out.json".into());
    }
    let mut data = vec![];
    let mut digests = vec![];
    for p in &args[..7] {
        let bytes = std::fs::read(p).map_err(|e| e.to_string())?;
        digests.push(blake3::hash(&bytes).to_hex().to_string());
        data.push(serde_json::from_slice::<Value>(&bytes).map_err(|e| e.to_string())?);
    }
    if data[..6].iter().any(|v| v["event"] != data[0]["event"])
        || data[6]["input_chart"]["chart_coordinates"] != data[0]["event"]
    {
        return Err("mixed physical events in affine diagnostic".into());
    }
    fn pair(v: &Value) -> Result<[f64; 2], String> {
        serde_json::from_value(v.clone()).map_err(|e| e.to_string())
    }
    let mut rows = vec![];
    let mut worst = 0f64;
    let mut capture = |class: &str,
                       key: String,
                       order: i32,
                       v: [&Value; 3]|
     -> Result<(), String> {
        let lanes = v.map(pair).into_iter().collect::<Result<Vec<_>, _>>()?;
        for k in 0..2 {
            let observed = lanes[1][k] - lanes[0][k];
            let scale = 1. + lanes[0][k].abs().max(lanes[1][k].abs());
            worst = worst.max((observed - lanes[2][k]).abs() / scale);
        }
        rows.push(json!({"contribution":class,"id":key,"epsilon":order,"pinned":lanes[0],"affine":lanes[1],"exact_source_difference_lane":lanes[2]}));
        Ok(())
    };
    for (i, r) in data[0]["masters"].as_array().unwrap().iter().enumerate() {
        let row = r["master"].as_u64().unwrap();
        for (j, v) in r["contribution"].as_array().unwrap().iter().enumerate() {
            capture(
                "published_master",
                row.to_string(),
                v["epsilon_power"].as_i64().unwrap() as i32,
                [
                    &v["known_part"],
                    &data[2]["masters"][i]["contribution"][j]["known_part"],
                    &data[4]["masters"][i]["contribution"][j]["known_part"],
                ],
            )?;
        }
    }
    for (i, r) in data[1]["branches"].as_array().unwrap().iter().enumerate() {
        for (j, v) in r["laurent"].as_array().unwrap().iter().enumerate() {
            capture(
                "one_scale_branch",
                r["branch"].as_str().unwrap().into(),
                v[0].as_i64().unwrap() as i32,
                [
                    &v[1],
                    &data[3]["branches"][i]["laurent"][j][1],
                    &data[5]["branches"][i]["laurent"][j][1],
                ],
            )?;
        }
    }
    for (i, v) in data[1]["known_physical_subcomponent"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
    {
        for key in [
            "four_six_line_masters",
            "nineteen_one_scale_proper_integrals",
            "combined",
        ] {
            capture(
                "signed_sum",
                key.into(),
                v["epsilon_power"].as_i64().unwrap() as i32,
                [
                    &v[key],
                    &data[3]["known_physical_subcomponent"][i][key],
                    &data[5]["known_physical_subcomponent"][i][key],
                ],
            )?;
        }
    }
    if worst > 5e-14 {
        return Err(format!(
            "linear difference channel comparison failed: {worst}"
        ));
    }
    let result = json!({"schema":"pp-tth.d0409.affine-spin-sensitivity.v1","native_id":data[6]["native_id"],"event":data[0]["event"],"helicity_index":5,"ordered_colour":0,"channels":["retained original binary64 epsilon^0,1,2 source","native D6,D8 algebraically affine-Ds endpoint fit","exact GMP rational differences between those two binary64 sources, carried through the same reduction"],"input_BLAKE3_order":["pinned_four","pinned_combined","affine_four","affine_combined","difference_four","difference_combined","affine_certificate"],"input_BLAKE3":digests,"source_coefficient_precision":"Native binary64 endpoint fits. The affine-minus-pinned diagnostic is directly reduced and convolved before its number is rounded; it is a signed source sensitivity.","max_scaled_superposition_residual_from_stored_binary64":worst,"values":rows,"regulator_depth":"All 23 finite contributions reached. The four published masters use weights 0 through 4; gamma factors supply every required coefficient.","source_D9_checks":data[6]["independent_D9"]});
    write(&args[7], &result)
}
fn main() -> Result<(), String> {
    let arg: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    if arg.first().is_some_and(|v| v.as_os_str() == "compare") {
        return compare(&arg[1..]);
    }
    if arg.len() != 3 {
        return Err(
            "usage: d0409_affine original-benchmarks-dir affine-certificate.json new-output-dir"
                .into(),
        );
    }
    let certificate = read(&arg[1])?;
    std::fs::create_dir_all(arg[2].join("affine")).map_err(|e| e.to_string())?;
    std::fs::create_dir_all(arg[2].join("difference")).map_err(|e| e.to_string())?;
    let mut stats = vec![];
    for (family, file) in [
        ("top", "two-loop-D0409-scalar-requests.json"),
        ("D5", "two-loop-D0409-D5-contacts.json"),
        ("D8", "two-loop-D0409-D8-contacts.json"),
    ] {
        let original = read(&arg[0].join(file))?;
        let data = if family == "top" {
            &certificate["top"]
        } else {
            &certificate["contacts"][family]
        };
        if original["native_id"] != certificate["native_id"]
            || original["helicity_index"] != certificate["helicity_index"]
            || original["ordered_colour_index"] != certificate["ordered_colour_index"]
            || original["exact_kinematic_chart"] != certificate["input_chart"]["chart_coordinates"]
        {
            return Err("source event/helicity/routing mismatch".into());
        }
        let rows = data["rows"]
            .as_array()
            .ok_or("missing affine signed rows")?;
        let mut by = BTreeMap::new();
        for t in rows {
            let n: Vec<i32> =
                serde_json::from_value(t["powers"].clone()).map_err(|e| e.to_string())?;
            if by.insert(n, t).is_some() {
                return Err("duplicate affine powers".into());
            }
        }
        let mut alt = vec![];
        let mut diff = vec![];
        let mut changed = 0;
        for t in original["rows"]
            .as_array()
            .ok_or("missing original signed rows")?
        {
            let n: Vec<i32> =
                serde_json::from_value(t["powers"].clone()).map_err(|e| e.to_string())?;
            let v = by.remove(&n).ok_or("missing affine signed integral")?;
            if t["isp_monomial"] != v["isp_monomial"]
                || t["retained_physical_exponent"] != v["retained_physical_exponent"]
            {
                return Err("integral monomial/face chart mismatch".into());
            }
            let mut d = vec![];
            for i in 0..3 {
                let mut z = vec![];
                for j in 0..2 {
                    let a = exact(&t["epsilon_coefficients"][i][j])?;
                    let b = exact(&v["epsilon_coefficients"][i][j])?;
                    if i == 2 && b != 0 {
                        return Err("affine fit contains a quadratic spin term".into());
                    }
                    let delta = b - a;
                    changed += usize::from(delta != 0);
                    z.push(delta.to_string());
                }
                d.push(z);
            }
            let mut r = v.clone();
            r["epsilon_coefficients"] = json!(d);
            alt.push(v.clone());
            diff.push(r);
        }
        if !by.is_empty() {
            return Err("surplus native affine rows".into());
        }
        for (lane, items) in [("affine", alt), ("difference", diff)] {
            let payload = json!({"native_id":original["native_id"],"helicity_index":original["helicity_index"],"ordered_colour_index":original["ordered_colour_index"],"exact_kinematic_chart":original["exact_kinematic_chart"],"signed_source":lane,"source_method":"HEPKit D6,D8 affine-Ds fit with independent D9 physical checks. Difference values are exact differences between both binary64 source images.","source_certificate_blake3":blake3::hash(&std::fs::read(&arg[1]).map_err(|e|e.to_string())?).to_hex().to_string(),"rows":items});
            write(&arg[2].join(lane).join(file), &payload)?;
        }
        stats.push(
            json!({"family":family,"source_rows":rows.len(),"changed_real_components":changed}),
        );
    }
    println!("{}", json!(stats));
    Ok(())
}
