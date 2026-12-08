//! Convert the complete physical edge-9 branch from ordinary native reductions to the published T2 normalization.
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
#[path = "d0409_lower/paper_insertions.rs"]
mod insertions;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_e12/series.rs"]
mod series;
#[allow(dead_code)]
#[path = "d0409_e12/weight.rs"]
mod weight;
use series::*;
use weight::Frac;
type Pair = [Frac; 2];
struct Link {
    raw: String,
    row: usize,
    n: Vec<Q>,
    d: Vec<Q>,
    root: &'static str,
}
fn factors(p: usize, coeffs: &[(i32, i32)]) -> Vec<Q> {
    let mut x = vec![Q::new(); p];
    x.push(Q::from(1));
    for &(a, b) in coeffs {
        x = poly::mul(&x, &vec![Q::from(a), Q::from(b)]);
    }
    x
}
fn links(chart: &[Q]) -> Vec<Link> {
    let (v12, v23, v34, v45, v15, m, h) = (
        &chart[0], &chart[1], &chart[2], &chart[3], &chart[4], &chart[5], &chart[6],
    );
    let one = Q::from(1);
    let simple = &[(1, -2)][..];
    let sunset = &[(1, -2), (1, -3), (2, -3)][..];
    let mut out = vec![];
    let mut push = |raw: &str, row, n: Vec<Q>, power, shift: &[(i32, i32)], geometry: Q, root| {
        out.push(Link {
            raw: raw.into(),
            row,
            n,
            d: factors(power, shift)
                .into_iter()
                .map(|v| v * &geometry)
                .collect(),
            root,
        });
    };
    let unit = vec![one.clone()];
    push(
        "S50_unit",
        1,
        vec![v45.clone()],
        1,
        sunset,
        one.clone(),
        "one",
    );
    let v = h.clone() + v23;
    push("S52_36", 2, unit.clone(), 2, &[], v.clone() + m, "one");
    push(
        "S52_56",
        2,
        vec![m.clone() * 2],
        2,
        &[],
        (v.clone() + m) * &v,
        "one",
    );
    push("S52_56", 3, vec![Q::from(-1)], 2, &[], v, "one");
    push(
        "S56_unit",
        4,
        vec![m.clone(), m.clone() * -4],
        2,
        sunset,
        one.clone(),
        "one",
    );
    push(
        "S53_5",
        5,
        unit.clone(),
        3,
        &[],
        h.clone() - v15 + v23,
        "one",
    );
    push("S54_5", 6, unit.clone(), 3, &[], one.clone(), "sqrtG3");
    push("S57_5", 7, unit.clone(), 3, &[], v34.clone(), "one");
    push("S58_5", 8, unit.clone(), 3, &[], one.clone(), "sqrtG4");
    let g = h.clone() + m + v12;
    push(
        "S58_4",
        8,
        vec![h.clone() + v12 + v45],
        2,
        simple,
        g.clone() * 2,
        "sqrtG4",
    );
    push("S58_4", 9, unit.clone(), 2, simple, g, "one");
    push("S60_5", 10, unit.clone(), 3, &[], one.clone(), "sqrtG2");
    push(
        "S60_3plus4",
        10,
        unit.clone(),
        2,
        simple,
        one.clone(),
        "sqrtG2",
    );
    push(
        "S60_3plus4",
        11,
        unit.clone(),
        2,
        simple,
        one.clone(),
        "sqrtC1",
    );
    push("S55_unit", 12, unit.clone(), 3, simple, v15.clone(), "one");
    push(
        "S59_unit",
        13,
        unit.clone(),
        3,
        simple,
        h.clone() + v12 - v34,
        "one",
    );
    push(
        "S61_unit",
        14,
        unit.clone(),
        3,
        simple,
        one.clone(),
        "sqrtG5",
    );
    push(
        "S61_5",
        15,
        unit.clone(),
        3,
        &[],
        (h.clone() + v23) * v34,
        "one",
    );
    push(
        "S62_unit",
        16,
        unit.clone(),
        3,
        simple,
        one.clone(),
        "sqrtG1",
    );
    push("S62_5", 17, unit.clone(), 3, &[], one.clone(), "sqrtC2");
    push(
        "S63_unit",
        18,
        unit.clone(),
        3,
        simple,
        (h.clone() + v12) * v15,
        "one",
    );
    push("S63_mu5", 19, unit, 3, &[], one, "sqrtD5");
    out
}
fn rational(t: &Value) -> Result<Frac, String> {
    Ok(Frac::new(
        strings(&t["numerator"])?,
        strings(&t["denominator"])?,
    ))
}
fn terms(v: &Value) -> Result<BTreeMap<String, Pair>, String> {
    let mut r = BTreeMap::<String, Pair>::new();
    let mut seen = BTreeSet::new();
    for t in v["terms"].as_array().ok_or("missing native terms")? {
        let k = strv(&t["raw_master"])?;
        let j = match strv(&t["component"])? {
            "real" => 0,
            "imaginary" => 1,
            _ => return Err("incorrect lane".into()),
        };
        if !seen.insert((k.to_owned(), j)) {
            return Err("repeated physical term".into());
        }
        r.entry(k.into())
            .or_insert_with(|| [Frac::zero(), Frac::zero()])[j] = rational(t)?;
    }
    if r.len() != 19 || seen.len() != 38 || v["full_e9_T2_projection"] != true {
        return Err("expected all nineteen native directions".into());
    }
    Ok(r)
}
fn roots(geometry: &Value, extras: &Value) -> Result<BTreeMap<String, C>, String> {
    let mut h = BTreeMap::new();
    for v in extras["roots"].as_array().ok_or("missing physical roots")? {
        h.insert(strv(&v["root"])?.into(), two(v, "re", "im")?);
    }
    for (n, r) in [(78, "sqrtC2"), (79, "sqrtD5")] {
        let t = geometry["six_line_targets"]
            .as_array()
            .ok_or("missing roots cross-check")?
            .iter()
            .find(|v| v["master"] == n)
            .ok_or("missing T1 root on the shared crossed event")?;
        h.insert(r.into(), two(t, "root_re", "root_im")?);
    }
    Ok(h)
}
fn encode(w: &Pair) -> Value {
    json!(
        w.each_ref()
            .map(|c| json!({"numerator":poly::text(&c.n),"denominator":poly::text(&c.d)}))
    )
}
fn save(p: &str, v: &Value) -> Result<(), String> {
    let mut b = serde_json::to_vec_pretty(v).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(p, b).map_err(|e| e.to_string())
}
fn project(a: &[String]) -> Result<(), String> {
    if a.len() != 8 {
        return Err("project needs W-fit mu-fit native-input event-T1.json signed-roots.json T2/basis.m weight-zero.m out.json".into());
    }
    let wf = read(&a[0])?;
    let mf = read(&a[1])?;
    let source = read(&a[2])?;
    let geometry = read(&a[3])?;
    let root = read(&a[4])?;
    let event = &geometry["native_event"]["coordinates"];
    if [&wf, &mf, &source].iter().any(|v| &v["event"] != event)
        || geometry["top_crossed_paper_chart"] != root["top_crossed_paper_chart"]
        || source["witness"]["parent"] != "T2"
    {
        return Err("different e9 crossing or event".into());
    }
    let mut w = terms(&wf)?;
    let m = terms(&mf)?;
    // The imaginary calibration lane is the independently submitted unit six-line corner.
    for (k, z) in &m {
        let expected = Frac::q(Q::from(i32::from(k == "S63_unit")));
        if !z[1].minus(&expected).is_zero() {
            return Err("ordinary unit-corner calibration failed".into());
        }
    }
    let before = w.clone();
    let wx = w.remove("S63_X").ok_or("missing ordinary k^2 pivot")?;
    let mx = &m["S63_X"][0];
    if mx.is_zero() {
        return Err("mu11/rho5 does not separate the two six-line masters".into());
    }
    let b = wx.each_ref().map(|c| c.quotient(mx));
    for (k, val) in &mut w {
        for j in 0..2 {
            val[j] = val[j].minus(&b[j].product(&m[k][0]));
        }
    }
    w.insert("S63_mu5".into(), b.clone());
    for (k, old) in &before {
        for j in 0..2 {
            let x = if k == "S63_X" {
                Frac::zero()
            } else {
                w[k][j].clone()
            };
            if !old[j].minus(&x.plus(&b[j].product(&m[k][0]))).is_zero() {
                return Err("symbolic full-tail pivot identity failed".into());
            }
        }
    }
    let chart = geometry["top_crossed_paper_chart"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| q(strv(v)?))
        .collect::<Result<Vec<_>, _>>()?;
    let lm = links(&chart);
    let mut env = roots(&geometry, &root)?;
    for (k, v) in ["v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"]
        .iter()
        .zip(&chart)
    {
        env.insert(k.to_string(), [v.clone(), Q::new()]);
    }
    let basis = std::fs::read_to_string(&a[5]).map_err(|e| e.to_string())?;
    let forms = basis
        .lines()
        .map(str::trim)
        .filter(|l| l.starts_with("Topology[{"))
        .collect::<Vec<_>>();
    if forms.len() != 19 {
        return Err("wrong literal T2 family".into());
    }
    let (ins, orig) = insertions::check(&forms, &env, &lm)?;
    let mut bank = BTreeMap::<usize, (&str, Pair)>::new();
    for l in &lm {
        let val = &w[&l.raw];
        let c = Frac::new(l.n.clone(), l.d.clone());
        let (root, r) = bank
            .entry(l.row)
            .or_insert_with(|| (l.root, [Frac::zero(), Frac::zero()]));
        if *root != l.root {
            return Err("inconsistent sheet in canonical row".into());
        }
        for j in 0..2 {
            r[j] = r[j].plus(&c.product(&val[j]));
        }
    }
    let mut max_depth = 0;
    let mut leading = zero();
    let weight0 = std::fs::read_to_string(&a[6]).map_err(|e| e.to_string())?;
    let mut literal = BTreeMap::new();
    for line in weight0.split("master[T2,").skip(1) {
        let (n, x) = line
            .split_once(",0]->")
            .ok_or("malformed T2 weight-zero constant")?;
        let literal_r = x
            .split(|c: char| !c.is_ascii_digit() && c != '-' && c != '/')
            .next()
            .unwrap();
        literal.insert(
            n.parse::<usize>().map_err(|e| e.to_string())?,
            q(literal_r)?,
        );
    }
    if literal.len() != 19 {
        return Err("missing T2 exact boundary data".into());
    }
    let mut canonical = vec![];
    for (&r, (root, pair)) in &bank {
        for (j, c) in pair.iter().enumerate() {
            let coefficients = laurent(&c.n, &c.d, 0)?;
            if let Some((&k, _)) = coefficients.first_key_value() {
                max_depth = max_depth.max(-k);
            }
            if let Some(x) = coefficients.get(&-4) {
                let q = x.clone() * &literal[&r];
                if q != 0 && *root != "one" {
                    return Err("surviving algebraic root in T2 leading pole".into());
                }
                leading[j] += q;
            }
        }
        canonical.push(json!({"T2_row":r,"divide_by":root,"coefficient":encode(pair),"published_weight_zero":literal[&r].to_string()}));
    }
    if max_depth > 4 {
        return Err(format!(
            "T2 requires weight {max_depth}, extend exact leading-pole convolution"
        ));
    }
    let result = json!({"schema":"pp-tth.d0409.complete-e9.t2-projection.v1","event":event,"route":source["witness"],"top_crossed_paper_chart":geometry["top_crossed_paper_chart"],"native_weights":source["fractional_input_blake3"],"raw_six_line_pivot_Mu11_over_rho5_X":{"numerator":poly::text(&mx.n),"denominator":poly::text(&mx.d)},"normalization":"The ordinary real calibration lane is native mu11/rho5, with p1 shift and physical external Gram projection. Its full row solve includes every induced lower direction. The imaginary calibration is the independent six-line unit integral.","exact_full_tail_pivot_lane_identities":38,"literal_T2_basis_blake3":blake3::hash(basis.as_bytes()).to_hex().to_string(),"literal_T2_Insertion_checks":ins,"published_insertions":orig,"maximum_canonical_weight_needed":max_depth,"canonical":canonical,"root_values":roots(&geometry,&root)?.into_iter().map(|(r,v)|(r,v.each_ref().map(ToString::to_string))).collect::<BTreeMap<_,_>>(),"published_weight_zero_blake3":blake3::hash(weight0.as_bytes()).to_hex().to_string(),"exact_quartic_pole":{"exact":leading.each_ref().map(ToString::to_string),"value":f64c(&leading),"is_exactly_zero":leading==zero()}});
    save(&a[7], &result)?;
    println!(
        "{} native ordinary lanes and {ins} literal basis checks; maximum canonical Taylor order {max_depth}; quartic pole {:?}",
        38,
        f64c(&leading)
    );
    Ok(())
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    match a.first().map(String::as_str) {
        Some("project") => project(&a[1..]),
        Some("physical") => physical(&a[1..]),
        Some("combine") => combine(&a[1..]),
        Some("check-linearity") => check_linearity(&a[1..]),
        _ => Err("usage: d0409_t2_value project|physical|combine|check-linearity ...".into()),
    }
}
fn check_linearity(a: &[String]) -> Result<(), String> {
    if a.len() != 6 {
        return Err("check-linearity needs three raw fits and three canonical projections, each in pinned, difference, absolute-affine order".into());
    }
    let files = a.iter().map(|p| read(p)).collect::<Result<Vec<_>, _>>()?;
    if files.iter().any(|f| f["event"] != files[0]["event"]) {
        return Err("linearity inputs have different events".into());
    }
    let check = |p: &Frac, d: &Frac, full: &Frac| p.plus(d).minus(full).is_zero();
    let raw = files[..3]
        .iter()
        .map(terms)
        .collect::<Result<Vec<_>, _>>()?;
    for (name, original) in &raw[0] {
        let difference = raw[1].get(name).ok_or("missing difference raw master")?;
        let affine = raw[2]
            .get(name)
            .ok_or("missing absolute affine raw master")?;
        for j in 0..2 {
            if !check(&original[j], &difference[j], &affine[j]) {
                return Err(format!(
                    "raw source superposition failed on {name}, lane {j}"
                ));
            }
        }
    }
    let forms = files[3..]
        .iter()
        .map(|v| {
            let mut entries = BTreeMap::new();
            for row in v["canonical"].as_array().ok_or("missing T2 projections")? {
                let k = row["T2_row"].as_u64().ok_or("invalid T2 row")?;
                if entries.insert(k, row).is_some() {
                    return Err("duplicate T2 row");
                }
            }
            if entries.keys().copied().ne(1..=19) {
                return Err("incomplete T2 basis");
            }
            Ok(entries)
        })
        .collect::<Result<Vec<_>, _>>()?;
    for (k, p) in &forms[0] {
        let d = forms[1][k];
        let full = forms[2][k];
        if [d, full].iter().any(|r| r["divide_by"] != p["divide_by"]) {
            return Err(format!("inconsistent radical at T2[{k}]"));
        }
        for j in 0..2 {
            if !check(
                &rational(&p["coefficient"][j])?,
                &rational(&d["coefficient"][j])?,
                &rational(&full["coefficient"][j])?,
            ) {
                return Err(format!(
                    "canonical source superposition failed on T2[{k}], lane {j}"
                ));
            }
        }
    }
    println!(
        "38 raw and 38 canonical rational functions of epsilon reproduce the independently fitted absolute affine source"
    );
    Ok(())
}
fn combine(a: &[String]) -> Result<(), String> {
    if a.len() != 5 {
        return Err("combine needs pinned-e9.json e9-difference.json complete-e12.json signed-source-partition.json output.json".into());
    }
    let p = read(&a[0])?;
    let d = read(&a[1])?;
    let t = read(&a[2])?;
    let partition = read(&a[3])?;
    let event = &t["event"]["coordinates"];
    if [&p, &d]
        .iter()
        .any(|v| &v["event"]["coordinates"] != event || v["measure"] != t["measure"])
        || &partition["kinematics"]["coordinates"] != event
        || partition["fresh_native_ordinary_operator_checks"] != 168
        || partition["native_nonzero_words"]["in_selected_union"] != 105
        || partition["weighted_checks"]
            .as_array()
            .is_none_or(|v| v.len() != 8)
    {
        return Err("joint-source partition controls or event inconsistent".into());
    }
    for v in partition["weighted_checks"].as_array().unwrap() {
        let prime = v["prime"].as_u64().unwrap();
        for j in 0..2 {
            if (v["e9"][j].as_u64().unwrap() + v["e12"][j].as_u64().unwrap()) % prime
                != v["single_native_source"][j].as_u64().unwrap()
            {
                return Err("relative sign or source partition failed".into());
            }
        }
    }
    let pair =
        |x: &Value| -> Result<C, String> { Ok([decimal(strv(&x[0])?)?, decimal(strv(&x[1])?)?]) };
    let sum = |mut a: C, b: &C| {
        add(&mut a, b);
        a
    };
    let difference = |a: &C, b: &C| [a[0].clone() - &b[0], a[1].clone() - &b[1]];
    let p9 = pair(&p["quartic_pole"]["exact"])?;
    let d9 = pair(&d["quartic_pole"]["exact"])?;
    let also = &t["quartic_pole_from_published_rational_boundary"];
    let q0 = sum(p9.clone(), &pair(&also["pinned"]["exact"])?);
    let q1 = sum(sum(p9, &d9), &pair(&also["affine"]["exact"])?);
    let exact = |c: &C| json!({"exact":c.each_ref().map(ToString::to_string),"value":f64c(c),"is_exactly_zero":*c==zero()});
    let mut rows = vec![];
    for k in -4..=0 {
        let row = |v: &Value| -> Result<Value, String> {
            v["laurent"]
                .as_array()
                .ok_or("missing Laurent tower")?
                .iter()
                .find(|r| r["epsilon"] == k)
                .cloned()
                .ok_or("incomplete physical Laurent input".into())
        };
        let a = row(&p)?;
        let b = row(&d)?;
        let c = row(&t)?;
        let a9 = pair(&a["decimal"])?;
        let delta9 = pair(&b["decimal"])?;
        let affine9 = sum(a9.clone(), &delta9);
        let old = sum(a9, &pair(&c["pinned"])?);
        let new = sum(affine9.clone(), &pair(&c["affine"])?);
        let shift = sum(delta9, &pair(&c["affine_minus_pinned"])?);
        let old_alt = sum(
            pair(&a["alternate_decimal"])?,
            &pair(&c["pinned_independent_transport"])?,
        );
        let new_alt = sum(
            sum(
                pair(&a["alternate_decimal"])?,
                &pair(&b["alternate_decimal"])?,
            ),
            &pair(&c["affine_independent_transport"])?,
        );
        let err = |x: &Value, k: &str| {
            x[k].as_f64()
                .ok_or_else(|| "missing transport bound".to_string())
        };
        let os = err(&a, "transport_error_bound")? + err(&c, "pinned_conservative_master_error")?;
        let ns = err(&a, "transport_error_bound")?
            + err(&b, "transport_error_bound")?
            + err(&c, "affine_conservative_master_error")?;
        rows.push(json!({"epsilon":k,"e9_pinned":a["decimal"],"e12_pinned":c["pinned"],"pinned_selected_sum":display_precision(&old),"e9_affine":display_precision(&affine9),"e12_affine":c["affine"],"affine_selected_sum":display_precision(&new),"e9_affine_minus_pinned":b["decimal"],"sum_affine_minus_pinned":display_precision(&shift),"pinned_independent":display_precision(&old_alt),"affine_independent":display_precision(&new_alt),"pinned_signed_transport_difference":display_precision(&difference(&old,&old_alt)),"affine_signed_transport_difference":display_precision(&difference(&new,&new_alt)),"pinned_master_error_bound":os,"affine_master_error_bound":ns}));
    }
    let out = json!({"schema":"pp-tth.d0409.two-exclusive-contact-faces.physical.v1","event":t["event"],"measure":t["measure"],"graph":"03d24d5e579365973675dfdb14728450","native_helicity":5,"ordered_colour":0,"e9_canonical_physical_terms":{"pinned":p["canonical"],"affine_minus_pinned":d["canonical"]},"e9_independent_master_sources":p["master_sources"],"e9_physical_root_controls":{"components":p["signed_radical_components_checked"],"maximum_difference":p["max_absolute_radical_component_difference"]},"e9_transported_minus_published_quartic_pole":{"pinned":p["transport_minus_exact_quartic_pole"],"affine_minus_pinned":d["transport_minus_exact_quartic_pole"]},"upper_ordinary_families":{"e9":"T2 mask 63, physical top-antitop exchange","e12":"T1 masks 95 and 215, physical top-antitop exchange"},"signed_source_partition":partition,"quartic_poles":{"pinned":exact(&q0),"affine":exact(&q1)},"laurent":rows,"scope":"All monomials in the shared eight-line source and the D5-only and D8-only native contact sources. The remaining native contact monomials and other graphs enter the amplitude; this sum keeps the original orientation and ordered colour."});
    save(&a[4], &out)?;
    println!("{}", out["laurent"].as_array().unwrap().last().unwrap());
    Ok(())
}
fn physical(a: &[String]) -> Result<(), String> {
    if a.len() != 3 {
        return Err(
            "physical needs canonical-projection.json two-source-T2-event.json output.json".into(),
        );
    }
    let f = read(&a[0])?;
    let t = read(&a[1])?;
    if t["graph_stable_id"] != "03d24d5e579365973675dfdb14728450"
        || f["event"] != t["native_event"]["coordinates"]
        || f["top_crossed_paper_chart"] != t["top_crossed_paper_chart"]
        || f["route"]["parent"] != "T2"
        || f["route"] != t["native_routing_witness"]
    {
        return Err("T2 master transport and numerator have different physical events or signed propagator maps".into());
    }
    let mut sources = t["sources"]
        .as_array()
        .filter(|rows| rows.len() == 2)
        .ok_or("both T2 transport sources are required")?
        .clone();
    for (source, label) in sources.iter_mut().zip(["s4", "s0"]) {
        if source["source"] != label || source["all_physical_destination_sheets_checked"] != true {
            return Err(format!("missing physical transport certificate for {label}"));
        }
        // The master table records elapsed time. The derived coefficient depends only on its data.
        let fields = source.as_object_mut().ok_or("invalid T2 source record")?;
        fields.remove("preparation_seconds");
        fields.remove("transport_seconds");
    }
    let mut max_root_difference = Q::new();
    let mut seen_roots = BTreeSet::new();
    for entry in t["physical_roots"]
        .as_array()
        .ok_or("missing signed T2 roots")?
    {
        let k = strv(&entry["root"])?;
        if !seen_roots.insert(k) {
            return Err(format!("repeated signed T2 radical {k}"));
        }
        let z = two(entry, "re", "im")?;
        let fitted = &f["root_values"][k];
        if !fitted.is_array() {
            return Err(format!("different root {k}"));
        }
        for j in 0..2 {
            let delta = (z[j].clone() - decimal(strv(&fitted[j])?)?).abs();
            if delta > max_root_difference {
                max_root_difference = delta;
            }
        }
    }
    let root_count = seen_roots.len();
    if root_count != 8 || max_root_difference > decimal("1e-70")? {
        return Err("T2 physical radical values differ from the projection sheets".into());
    }
    let rows = t["canonical"]
        .as_array()
        .ok_or("paired T2 physical values missing")?;
    let canonical = f["canonical"]
        .as_array()
        .ok_or("missing canonical reduction")?;
    for (input, key) in [(rows, "published_row"), (canonical, "T2_row")] {
        if input.iter().map(|r| r[key].as_u64()).ne((1..=19).map(Some)) {
            return Err("T2 transport and reduction must both use the full ordered basis".into());
        }
    }
    for row in rows {
        if row["coefficients"]
            .as_array()
            .is_none_or(|v| v.iter().map(|r| r["weight"].as_u64()).ne((0..=4).map(Some)))
        {
            return Err("expected each master through canonical weight four".into());
        }
    }
    let mut sums = BTreeMap::<i32, (C, C, Q)>::new();
    let mut components = vec![];
    for w in canonical {
        let i = w["T2_row"].as_u64().unwrap();
        let master = rows
            .iter()
            .find(|r| r["published_row"] == i)
            .ok_or_else(|| format!("T2[{i}] absent from physical archive"))?;
        let r = strv(&w["divide_by"])?;
        let root = if r == "one" {
            [Q::from(1), Q::new()]
        } else {
            let v = &f["root_values"][r];
            inv(&[decimal(strv(&v[0])?)?, decimal(strv(&v[1])?)?])
        };
        let mut coef = BTreeMap::<i32, C>::new();
        for (j, z) in w["coefficient"].as_array().unwrap().iter().enumerate() {
            let c = rational(z)?;
            for (k, y) in laurent(&c.n, &c.d, 0)? {
                coef.entry(k).or_insert_with(zero)[j] = y;
            }
        }
        let mut tower = vec![];
        for k in -4..=0 {
            let (mut v, mut other, mut bound) = (zero(), zero(), Q::new());
            for (&j, c) in &coef {
                let weight = k - j;
                if weight < 0 {
                    continue;
                }
                let cell = master["coefficients"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|z| z["weight"] == weight)
                    .ok_or_else(|| format!("missing T2[{i}] canonical weight {weight}"))?;
                let z = mul(&root, c);
                add(&mut v, &mul(&z, &two(cell, "re", "im")?));
                add(
                    &mut other,
                    &mul(&z, &two(cell, "alternate_re", "alternate_im")?),
                );
                bound += (z[0].clone().abs() + z[1].clone().abs())
                    * decimal(strv(&cell["absolute_error"])?)?;
            }
            let s = sums.entry(k).or_insert_with(|| (zero(), zero(), Q::new()));
            add(&mut s.0, &v);
            add(&mut s.1, &other);
            s.2 += &bound;
            tower.push(json!({"epsilon":k,"primary":display_precision(&v),"alternate":display_precision(&other),"bound":bound.to_f64()}));
        }
        components.push(json!({"T2_row":i,"laurent":tower}));
    }
    let (primary, alternate, leading_bound) = sums.get(&-4).ok_or("missing fourth-order pole")?;
    let pole = &f["exact_quartic_pole"]["exact"];
    let expected = [q(strv(&pole[0])?)?, q(strv(&pole[1])?)?];
    let checked_quartic = [primary, alternate].map(|physical| {
        [
            physical[0].clone() - &expected[0],
            physical[1].clone() - &expected[1],
        ]
    });
    if checked_quartic
        .iter()
        .flatten()
        .any(|x| x.clone().abs() > *leading_bound)
    {
        return Err("transported fourth-order pole differs from the exact rational boundary beyond its error estimate".into());
    }
    let values=sums.into_iter().map(|(k,(v,b,err))|json!({"epsilon":k,"decimal":display_precision(&v),"alternate_decimal":display_precision(&b),"signed_source_difference":display_precision(&[v[0].clone()-&b[0],v[1].clone()-&b[1]]),"transport_error_bound":err.to_f64()})).collect::<Vec<_>>();
    let doc = json!({"schema":"pp-tth.d0409.complete-e9.physical.v1","event":t["native_event"],"measure":t["measure"],"source":"Bare oriented D0409 helicity 5, ordered colour 0. Complete positive e9 daughter of the native eight-line Euler identity and the single-contact D5 numerator. D8-only and mixed native contacts are treated separately.","route":f["route"],"maximum_required_canonical_weight":f["maximum_canonical_weight_needed"],"canonical":components,"laurent":values,"quartic_pole":f["exact_quartic_pole"],"transport_minus_exact_quartic_pole":checked_quartic.each_ref().map(display_precision),"master_sources":sources,"signed_radical_components_checked":2*root_count,"max_absolute_radical_component_difference":max_root_difference.to_f64()});
    save(&a[2], &doc)?;
    println!("{}", doc["laurent"].as_array().unwrap().last().unwrap());
    Ok(())
}
