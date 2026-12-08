//! Physical Laurent contraction for every remaining ordinary S215 descendant with original T1 insertions.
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
use series::*;
struct Link {
    raw: String,
    row: usize,
    n: Vec<Q>,
    d: Vec<Q>,
    root: &'static str,
}
fn scalar(k: i32) -> Vec<Q> {
    vec![Q::from(k)]
}
fn powers(degree: usize, coeff: i32) -> Vec<Q> {
    let mut p = vec![Q::new(); degree];
    p.push(Q::from(coeff));
    p
}
fn times(x: Vec<Q>, a: Q) -> Vec<Q> {
    x.into_iter().map(|v| v * &a).collect()
}
fn make_links(chart: &[Q], sector95: bool) -> Vec<Link> {
    let (v12, v23, v34, v45, v15, m, h) = (
        &chart[0], &chart[1], &chart[2], &chart[3], &chart[4], &chart[5], &chart[6],
    );
    let mut links = vec![];
    let f = vec![Q::from(1), Q::from(-2)];
    let ef = |k| poly::mul(&powers(k, 1), &f);
    let mut push = |raw: &str, row, n, d, root| {
        links.push(Link {
            raw: raw.into(),
            row,
            n,
            d,
            root,
        })
    };
    for (rawa, rawb, a, b, v) in [
        ("S82_27", "S82_57", 5, 6, v15.clone()),
        ("S84_37", "S84_57", 7, 8, v34.clone()),
        ("S146_28", "S146_58", 9, 10, h.clone() + v23),
    ] {
        push(
            rawa,
            a,
            scalar(1),
            times(powers(2, 1), m.clone() + &v),
            "one",
        );
        push(
            rawb,
            a,
            vec![m.clone() * 2],
            times(powers(2, 1), (m.clone() + &v) * &v),
            "one",
        );
        push(rawb, b, scalar(-1), times(powers(2, 1), v), "one");
    }
    push(
        "S85_5",
        17,
        scalar(1),
        times(powers(3, 1), h.clone() + v12 - v34),
        "one",
    );
    push("S147_5", 22, scalar(1), powers(3, 1), "sqrtG3");
    for (a, b, ra, rb, root) in [
        ("S86_5", "S86_2plus3", 18, 19, "sqrtG5"),
        ("S150_5", "S150_2plus3", 25, 26, "sqrtG2"),
    ] {
        push(a, ra, scalar(1), powers(3, 1), root);
        push(b, ra, scalar(1), ef(2), root);
        push(b, rb, scalar(1), ef(2), "sqrtC1");
    }
    push("S149_5", 23, scalar(1), powers(3, 1), "sqrtG4");
    let b = h.clone() + m + v12;
    push(
        "S149_3",
        23,
        vec![h.clone() + v12 + v45],
        times(ef(2), b.clone() * 2),
        "sqrtG4",
    );
    push("S149_3", 24, scalar(1), times(ef(2), b), "one");
    let sden = vec![
        Q::new(),
        Q::from(2),
        Q::from(-13),
        Q::from(27),
        Q::from(-18),
    ];
    push("S145_unit", 4, vec![v45.clone()], sden.clone(), "one");
    push(
        "S148_unit",
        1,
        vec![m.clone(), m.clone() * -4],
        poly::mul(&powers(1, 1), &sden),
        "one",
    );
    for (sec, a, b, unit, dotted, root, geom) in [
        (
            87,
            39,
            40,
            Q::from(1),
            (h.clone() + v12) * v15,
            "sqrtG1",
            true,
        ),
        (151, 53, 54, Q::from(1), Q::from(1), "sqrtG1", true),
        (
            211,
            68,
            69,
            -h.clone() + v15 - v23 + v45,
            v15.clone() * v45,
            "one",
            false,
        ),
        (
            213,
            70,
            71,
            v34.clone() + v45,
            v34.clone() * v45,
            "one",
            false,
        ),
        (
            214,
            72,
            73,
            h.clone() - v15 + v23 + v34,
            (h.clone() + v23) * v34,
            "one",
            false,
        ),
    ] {
        push(
            &format!("S{sec}_unit"),
            a,
            scalar(1),
            times(if geom { ef(3) } else { powers(4, 1) }, unit),
            root,
        );
        push(
            &format!("S{sec}_5"),
            b,
            scalar(1),
            times(powers(3, 1), dotted),
            if sec == 151 { "sqrtC2" } else { "one" },
        );
    }
    if sector95 {
        push(
            "S89_unit",
            20,
            scalar(1),
            poly::mul(&ef(2), &vec![Q::from(1), Q::from(-3)]),
            "one",
        );
        push(
            "S90_5",
            21,
            scalar(1),
            times(powers(3, 1), h.clone() - v15 + v23),
            "one",
        );
        for (sector, a, b, root, dotted) in [
            (91, 41, 42, "sqrtG3", v15.clone() * v45),
            (93, 43, 44, "sqrtG4", v34.clone() * v45),
            (94, 45, 46, "sqrtG2", (h.clone() + v23) * v34),
        ] {
            push(&format!("S{sector}_unit"), a, scalar(1), ef(3), root);
            push(
                &format!("S{sector}_5"),
                b,
                scalar(1),
                times(powers(3, 1), dotted),
                "one",
            );
        }
    }
    links
}
#[derive(Clone)]
struct Prediction {
    a: C,
    b: C,
    bound: Q,
}
impl Prediction {
    fn new() -> Self {
        Self {
            a: zero(),
            b: zero(),
            bound: Q::new(),
        }
    }
    fn add(&mut self, other: &Self) {
        add(&mut self.a, &other.a);
        add(&mut self.b, &other.b);
        self.bound += &other.bound;
    }
    fn encode(&self) -> Value {
        json!({"decimal":display_precision(&self.a),"value":f64c(&self.a),"alternate_decimal":display_precision(&self.b),"signed_source_difference":f64c(&[self.a[0].clone()-&self.b[0],self.a[1].clone()-&self.b[1]]),"two_source_master_error_bound":self.bound.to_f64()})
    }
}
fn prediction(v: &Value, a: &str, b: &str, err: &str) -> Result<Prediction, String> {
    let r = |k: &str| -> Result<C, String> {
        Ok([decimal(strv(&v[k][0])?)?, decimal(strv(&v[k][1])?)?])
    };
    Ok(Prediction {
        a: r(a)?,
        b: r(b)?,
        bound: Q::from_f64(v[err].as_f64().ok_or("absent prior error")?).unwrap(),
    })
}
fn master(
    row: &Value,
    weights: &BTreeMap<i32, C>,
    k: i32,
) -> Result<(Prediction, Vec<i32>), String> {
    let mut result = Prediction::new();
    let mut missing = vec![];
    let cells = row["coefficients"]
        .as_array()
        .ok_or("missing matched coefficients")?;
    for (&j, w) in weights {
        let n = k - j;
        if n < 0 || w == &zero() {
            continue;
        }
        let Some(c) = cells.iter().find(|v| v["weight"] == n) else {
            missing.push(n);
            continue;
        };
        add(&mut result.a, &mul(w, &two(c, "re", "im")?));
        add(
            &mut result.b,
            &mul(w, &two(c, "alternate_re", "alternate_im")?),
        );
        result.bound +=
            (w[0].clone().abs() + w[1].clone().abs()) * decimal(strv(&c["absolute_error"])?)?;
    }
    Ok((result, missing))
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if !matches!(a.len(), 10 | 11) {
        return Err("usage: d0409_deep_value deep-fit.json matched.json alternate.json roots.json T1/basis.m four-sectors.json massless19.json ten-lower.json sunset209.json output.json [additional-matched-physical-T1.json]".into());
    }
    let fit = read(&a[0])?;
    let mut table = read(&a[1])?;
    attach_alternate(&mut table, &read(&a[2])?)?;
    let sector95 = fit["complete_S95_proper"].as_bool().unwrap_or(false);
    let mut checked_shared_t1 = 0;
    if sector95 {
        let supplement = read(
            a.get(10)
                .ok_or("independent archived T1 table required for sector 95")?,
        )?;
        if ["top_crossed_paper_chart", "measure"]
            .iter()
            .any(|k| table[k] != supplement[k])
            || ["coordinates", "chart"]
                .iter()
                .any(|k| table["native_event"][k] != supplement["native_event"][k])
        {
            return Err(
                "physical chart or measure differs between the two canonical exports".into(),
            );
        }
        let rows = |v: &Value, n: usize| -> Result<Vec<Value>, String> {
            v["canonical"]
                .as_array()
                .ok_or("missing T1 rows")?
                .iter()
                .find(|r| r["published_row"] == n)
                .and_then(|v| v["coefficients"].as_array())
                .cloned()
                .ok_or_else(|| format!("missing common T1[{n}]"))
        };
        for n in [
            5, 6, 7, 8, 17, 18, 19, 20, 21, 39, 40, 41, 42, 43, 44, 45, 46, 78, 79,
        ] {
            let a = rows(&table, n)?;
            let b = rows(&supplement, n)?;
            for j in 0..5 {
                if a[j]["weight"] != j || b[j]["weight"] != j {
                    return Err("wrong common Laurent order".into());
                }
                for (re, im) in [("re", "im"), ("alternate_re", "alternate_im")] {
                    if two(&a[j], re, im)? != two(&b[j], re, im)? {
                        return Err(format!(
                            "inconsistent common physical scalar T1[{n}] at weight {j}"
                        ));
                    }
                    checked_shared_t1 += 1;
                }
            }
        }
    }
    let roots = read(&a[3])?;
    let t4 = read(&a[5])?;
    let previous = read(&a[6])?;
    let ten = read(&a[7])?;
    let sunset = read(&a[8])?;
    let event = &table["native_event"]["coordinates"];
    if &fit["event"] != event
        || roots["top_crossed_paper_chart"] != table["top_crossed_paper_chart"]
        || &ten["event"]["coordinates"] != event
        || &previous["event"] != event
        || &sunset["event"]["coordinates"] != event
        || &t4["event"] != event
    {
        return Err("different physical inputs in complete S215 evaluation".into());
    }
    let basis = std::fs::read_to_string(&a[4]).map_err(|e| e.to_string())?;
    let lines = basis
        .lines()
        .map(str::trim)
        .filter(|v| v.starts_with("Topology[{"))
        .collect::<Vec<_>>();
    let chart = table["top_crossed_paper_chart"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| q(strv(v)?))
        .collect::<Result<Vec<_>, _>>()?;
    let mut env = BTreeMap::<String, C>::new();
    for (k, v) in ["v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"]
        .into_iter()
        .zip(&chart)
    {
        env.insert(k.into(), [v.clone(), Q::new()]);
    }
    for v in roots["roots"].as_array().ok_or("signed roots missing")? {
        env.insert(strv(&v["root"])?.into(), two(v, "re", "im")?);
    }
    let all_proper = fit["all_original_S215_proper"].as_bool().unwrap_or(false);
    let c2 = table["six_line_targets"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["master"] == 78)
        .ok_or("missing sqrtC2 for upper sectors")?;
    env.insert("sqrtC2".into(), two(c2, "root_re", "root_im")?);
    let names = fit["terms"]
        .as_array()
        .ok_or("missing raw input terms")?
        .iter()
        .map(|v| v["raw_master"].as_str().unwrap())
        .collect::<BTreeSet<_>>();
    let links = make_links(&chart, sector95)
        .into_iter()
        .filter(|l| names.contains(l.raw.as_str()))
        .collect::<Vec<_>>();
    if links.iter().map(|l| &l.raw).collect::<BTreeSet<_>>().len() != names.len() {
        return Err("unmatched raw directions in physical convolution".into());
    }
    let (checks, defs) = insertions::check(&lines, &env, &links)?;
    let mut weights = BTreeMap::<usize, BTreeMap<i32, C>>::new();
    let terms = fit["terms"]
        .as_array()
        .ok_or("unavailable exact signed maps")?;
    let enc=make_links(&chart,sector95).into_iter().filter(|l|!sector95||names.contains(l.raw.as_str())).map(|link|json!({"raw":link.raw,"canonical":link.row,"numerator":poly::text(&link.n),"denominator":poly::text(&link.d),"also_divide_by_root":link.root,"used_in_this_fit":names.contains(link.raw.as_str())})).collect::<Vec<_>>();
    for link in &links {
        let ri = if link.root == "one" {
            [Q::from(1), Q::new()]
        } else {
            inv(&env[link.root])
        };
        for (j, key) in ["real", "imaginary"].into_iter().enumerate() {
            let t = terms
                .iter()
                .find(|t| t["raw_master"] == link.raw && t["component"] == key)
                .ok_or("missing raw direction")?;
            let n = poly::mul(&strings(&t["numerator"])?, &link.n);
            let d = poly::mul(&strings(&t["denominator"])?, &link.d);
            for (k, c) in laurent(&n, &d, 0)? {
                let mut z = zero();
                z[j] = c;
                add(
                    weights
                        .entry(link.row)
                        .or_default()
                        .entry(k)
                        .or_insert_with(zero),
                    &mul(&z, &ri),
                );
            }
        }
    }
    for w in weights.values_mut() {
        w.retain(|_, c| c != &zero());
    }
    weights.retain(|_, v| !v.is_empty());
    let rows = table["canonical"].as_array().unwrap();
    let findrow = |i: usize| -> Result<&Value, String> {
        rows.iter()
            .find(|v| v["published_row"] == i)
            .ok_or_else(|| format!("missing physical canonical row {i}"))
    };
    let mut totals = BTreeMap::<i32, Prediction>::new();
    let mut cells = vec![];
    let mut absent = BTreeMap::<i32, Vec<(usize, i32)>>::new();
    let depth = weights
        .values()
        .filter_map(|v| v.keys().next())
        .map(|j| -*j)
        .max()
        .ok_or("missing weights")?;
    for (&row, w) in &weights {
        let mut tower = vec![];
        let start = *w.keys().next().unwrap();
        for k in -depth..=0 {
            let (v, missing) = master(findrow(row)?, w, k)?;
            totals.entry(k).or_insert_with(Prediction::new).add(&v);
            absent
                .entry(k)
                .or_default()
                .extend(missing.iter().map(|&j| (row, j)));
            tower.push(json!({"epsilon":k,"label":if missing.is_empty(){"complete"}else{"known part"},"missing_canonical_orders":missing,"physical":v.encode()}));
        }
        cells.push(json!({"canonical":row,"weight_pole_order":-start,"contributions":tower}));
    }
    let branch = previous["branches"]
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["branch"] == "D8-e12-215")
        .unwrap();
    let mut direct = BTreeMap::<i32, C>::new();
    for (j, w) in branch["rational_weights"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
    {
        for (k, v) in laurent(&strings(&w["numerator"])?, &strings(&w["denominator"])?, 0)? {
            direct.entry(k).or_insert_with(zero)[j] = v * (-2);
        }
    }
    let mut physical = vec![];
    for (k, r) in &totals {
        let mut all = r.clone();
        let (d, missing) = master(findrow(4)?, &direct, *k)?;
        if !missing.is_empty() {
            return Err("direct S215 sunset missing master input".into());
        }
        if !all_proper && !sector95 {
            all.add(&d);
        }
        if let Some(v) =
            t4["sector_sums"].as_array().unwrap().iter().find(|v| {
                v["sector"] == (if sector95 { 95 } else { 215 }) && v["epsilon_power"] == *k
            })
        {
            all.add(&prediction(
                v,
                "primary_decimal",
                "alternate_decimal",
                "absolute_propagated_transport_error_bound",
            )?);
        }
        if !all_proper
            && !sector95
            && let Some(v) = ten["sum"]
                .as_array()
                .unwrap()
                .iter()
                .find(|v| v["epsilon"] == *k)
        {
            all.add(&prediction(
                v,
                "decimal",
                "alternate_decimal",
                "transport_error_bound",
            )?);
        }
        if !all_proper
            && !sector95
            && let Some(v) = sunset["laurent"]
                .as_array()
                .unwrap()
                .iter()
                .find(|v| v["epsilon"] == *k)
        {
            all.add(&prediction(
                v,
                "decimal",
                "alternate",
                "two_source_transport_error_bound",
            )?);
        }
        let mut entry = json!({"epsilon":k,"missing_master_orders":absent[k],"signed_lower_source_contribution":r.encode()});
        entry[if sector95 {
            "full_180_source_S95_oriented_component"
        } else {
            "full_90_source_S215_oriented_component"
        }] = all.encode();
        physical.push(entry);
    }
    let mut output = json!({"schema":"pp-tth.d0409.complete-sector215.physical.v1","all_S215_proper_treated_in_one_IBP_system":all_proper,"event":table["native_event"],"measure":table["measure"],"source":"Native D0409 e12 single-face sector 215 only; all 90 weighted input integrals, including two six-line canonical contributions, 136 proved scaleless proper words, the original one-scale word, and the complete signed transfer of the other 1593 original proper words.","native_helicity":5,"ordered_colour":0,"deeply_reduced_words":fit["source_targets"],"highest_canonical_order_needed":depth,"source_crossing":table["native_routing_witness"],"canonical_rows":cells,"sqrt_sheet_source":roots,"paper_basis_blake3":blake3::hash(basis.as_bytes()).to_hex().to_string(),"literal_paper_Insertion_checks":checks,"literal_paper_definitions":defs,"linear_map_from_raw_directions_to_published_T1":enc,"additional_symmetries":{"mask145_to_paper56":"K=k+p1+p2, L=l+p1, Q=p1+p2. The three active massless propagators are K²,L²,(K+L−Q)² with Q²=s=v45.","mask148_to_paper50":"K=k+pt, L=l+p1, Q=pt. The active propagators are K²−1,L²,(K+L−Q)² with Q²=mt²=1. This is precisely the single-mass on-shell sunset normalized as published T1[1]."},"laurent":physical,"floating_source":"Each printed native binary64 input is an exact dyadic in the algebra. Numerical residues are retained unthresholded; the scalar transport bound does not include native numerator or whole-graph uncertainty."});
    if sector95 {
        let values = output.as_object_mut().unwrap();
        values.remove("all_S215_proper_treated_in_one_IBP_system");
        values.remove("additional_symmetries");
        output["schema"] = json!("pp-tth.d0409.complete-sector95.physical.v1");
        output["source"] = json!(
            "Native D0409 e12 single-face sector 95, its 180 weighted source targets, two six-line canonical coefficients and every one of its 226 projected proper outer tensor integrals. The physical ordinary embedding dots inner e9. The loop transformation l -> -l-k-p1 places each positive central power on inner e11 instead and preserves every quadratic spectator."
        );
        output["physical_fractional_words"] = json!(226);
        output["scaleless_fractional_words"] = json!(8);
        output["raw_ordinary_targets_including_dot_exchange_controls"] =
            fit["source_targets"].clone();
        output["shared_canonical_complex_cells_checked"] = json!(checked_shared_t1);
        output["further_T1_scalar_inputs"] = json!(
            "The D0409 and D0937 exported scalar tables at the identical top-crossed event agree for all 19 required T1 rows through weight four on both independent physical paths. The canonical values from the D0409 table enter this calculation."
        );
    }
    let mut encoded = serde_json::to_vec_pretty(&output).map_err(|e| e.to_string())?;
    encoded.push(b'\n');
    std::fs::write(&a[9], encoded).map_err(|e| e.to_string())?;
    println!("{}", output["laurent"]);
    Ok(())
}
