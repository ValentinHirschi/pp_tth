//! Restore all 90 D0409 edge-9 words and the published T2 transverse numerator to native ordinary integrals.
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};
#[allow(dead_code)]
#[path = "d0409_bubble/algebra.rs"]
mod algebra;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_bubble/project.rs"]
mod project;
#[allow(dead_code)]
#[path = "d0409_e12/weight.rs"]
mod weight;
use weight::Frac;
type Powers = [i16; 11];
type IntegralWeights = BTreeMap<Powers, [Frac; 2]>;
#[derive(Deserialize)]
struct Row {
    powers: [i16; 5],
    real_numerator: Vec<String>,
    imaginary_numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Deserialize)]
struct Projection {
    schema: String,
    graph: String,
    event: [String; 6],
    terms: Vec<Row>,
}
fn two_point_ratio(c: i16) -> Frac {
    (0..c).fold(Frac::one(), |r, j| {
        r.product(&Frac::new(
            vec![Q::from(j - 1), Q::from(2)],
            vec![Q::from(j + 1)],
        ))
    })
}
fn native([c, a, b, f, g]: [i16; 5], line: usize) -> Powers {
    let mut n = [a, b, f, c.min(0), 0, 1, 1, g, 0, 0, 0];
    n[line] += c.max(0);
    n
}
fn transverse(chart: &project::Chart) -> Result<algebra::Polynomial, String> {
    use algebra::*;
    // Solve G u = 2 k.p as four independent polynomial right-hand sides.
    let mut g = chart.gram.clone();
    let mut u = chart.longitudinal.clone();
    for i in 0..4 {
        let pivot = (i..4)
            .find(|&j| g[j][i] != 0)
            .ok_or("singular native external Gram")?;
        g.swap(i, pivot);
        u.swap(i, pivot);
        let inv = g[i][i].clone().recip();
        for x in &mut g[i] {
            *x *= &inv;
        }
        u[i] = scal(&u[i], inv);
        for j in 0..4 {
            if i == j {
                continue;
            }
            let factor = g[j][i].clone();
            let tmp = scal(&u[i], factor.clone());
            add_into(&mut u[j], &tmp, &Q::from(-1));
            for k in 0..4 {
                let value = g[i][k].clone() * &factor;
                g[j][k] -= value;
            }
        }
    }
    let mut gram = atom(0, 1);
    for i in 0..4 {
        let mut check = Polynomial::new();
        for (j, p) in u.iter().enumerate() {
            add_into(&mut check, p, &chart.gram[i][j]);
        }
        if check != chart.longitudinal[i] {
            return Err("exact Gram linear solve failed".into());
        }
        add_into(
            &mut gram,
            &product(&u[i], &chart.longitudinal[i], [1, 1]),
            &Q::from((-1, 4)),
        );
    }
    Ok(gram)
}
fn witness(v: &Value) -> Result<Value, String> {
    let gr = v["eight_line_fixed_label_families"]
        .as_array()
        .ok_or("missing graph families")?
        .iter()
        .filter_map(|t| t["graphs"].as_array())
        .flatten()
        .find(|g| g["name"] == "D0409")
        .ok_or("D0409 absent from graph archive")?;
    let w = &gr["signed_witness"];
    if gr["id"] != "03d24d5e579365973675dfdb14728450"
        || w["parent"] != "T2"
        || w["native_mask"] != 235
        || w["paper_mask"] != 63
        || w["top_exchange"] != true
        || w["beam_exchange"] != false
    {
        return Err("wrong graph/support or external crossing".into());
    }
    let mut got = w["edges"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            (
                r["edge"].as_i64().unwrap(),
                r["rho"].as_i64().unwrap(),
                r["sign"].as_i64().unwrap(),
            )
        })
        .collect::<Vec<_>>();
    got.sort_unstable();
    if got
        != [
            (5, 3, -1),
            (6, 4, -1),
            (7, 2, -1),
            (10, 5, -1),
            (11, 6, -1),
            (12, 1, 1),
        ]
    {
        return Err("signed e9 paper denominators differ".into());
    }
    Ok(w.clone())
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 3 {
        return Err(
            "usage: d0409_t2_input e9-weighted.json eight-line-classification.json output-dir"
                .into(),
        );
    }
    let bytes = std::fs::read(&a[0]).map_err(|e| e.to_string())?;
    let bank: Projection = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    if bank.graph != "03d24d5e579365973675dfdb14728450"
        || !matches!(
            bank.schema.as_str(),
            "pp-tth.d0409.e9-composed-scalar.v1" | "pp-tth.d0409.next-e9-daughter-composed-scalar.v1"
        )
    {
        return Err("incorrect e9 scalar projection".into());
    }
    let signed = witness(
        &serde_json::from_slice(&std::fs::read(&a[1]).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?,
    )?;
    let ev = bank.event.each_ref().map(|s| algebra::q(s).unwrap());
    let mu = transverse(&project::Chart::new(&ev))?;
    let mut sources = Vec::new();
    for (name, line) in [("edge10", 5), ("edge11", 6)] {
        let mut w = IntegralWeights::new();
        for row in &bank.terms {
            let c = row.powers[0];
            let p = two_point_ratio(c.max(0));
            let d = poly::from_strings(&row.denominator)?;
            let real = Frac::new(poly::from_strings(&row.real_numerator)?, d.clone()).quotient(&p);
            let imag = Frac::new(poly::from_strings(&row.imaginary_numerator)?, d).quotient(&p);
            if w.insert(native(row.powers, line), [real, imag]).is_some() {
                return Err("non-injective physical e9 word embedding".into());
            }
        }
        sources.push((format!("physical-{name}"), w));
        let mut m = IntegralWeights::new();
        for (key, coef) in &mu {
            if key[5] != 0 || key[6] != 0 {
                return Err("extraneous inner form in mu11".into());
            }
            let mut powers = [
                1 - i16::from(key[1]),
                1 - i16::from(key[2]),
                1 - i16::from(key[3]),
                -i16::from(key[0]),
                0,
                1,
                1,
                1 - i16::from(key[4]),
                0,
                0,
                0,
            ];
            powers[line] += 1;
            m.insert(powers, [Frac::q(coef.clone()), Frac::zero()]);
        }
        m.entry(native([0, 1, 1, 1, 1], line))
            .or_insert_with(|| [Frac::zero(), Frac::zero()])[1] = Frac::one();
        sources.push((format!("mu-{name}"), m));
    }
    let union = sources
        .iter()
        .flat_map(|(_, v)| v.keys().copied())
        .collect::<BTreeSet<_>>();
    let dir = Path::new(&a[2]);
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    for (name, v) in sources {
        let z = [Frac::zero(), Frac::zero()];
        let entries=union.iter().map(|n|{
            let c=v.get(n).unwrap_or(&z); json!({"powers":n,"coefficient":c.each_ref().map(|r|json!({"numerator":poly::text(&r.n),"denominator":poly::text(&r.d)}))})
        }).collect::<Vec<_>>();
        let obj = json!({"schema":"pp-tth.d0409.e9.native-t2-source.v1","name":name,"event":bank.event,"witness":signed,"fractional_input_blake3":blake3::hash(&bytes).to_hex().to_string(),"physical_words":bank.terms.len(),"union_native_words":entries.len(),"measure":"bare native two-loop, mt^2=1","mu_definition":"T2 mu11=k^2-(2k.p)^T G_external^(-1)(2k.p)/4; rho5=e10. Real calibration source is mu11/rho5 times the unit six-line corner and the imaginary calibration source is its undotted unit corner. Inner exchange moves only the dot.","terms":entries});
        let mut b = serde_json::to_vec(&obj).map_err(|e| e.to_string())?;
        b.push(b'\n');
        std::fs::write(dir.join(format!("{name}.json")), b).map_err(|e| e.to_string())?;
    }
    println!(
        "{} physical fractional words and {} native targets in the shared two-route and mu calibration source",
        bank.terms.len(),
        union.len()
    );
    Ok(())
}
