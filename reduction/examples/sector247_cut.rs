//! Project native mask-215 words onto the two fixed-basis T1 masters modulo proper sectors.
//! Inputs are the selected words, archived chart, and signed D0409 corner recurrence.
#[allow(dead_code)]
#[path = "two_loop_s95_fibre/expression.rs"]
mod expression;
#[path = "two_loop_s95_fibre/fibre.rs"]
mod fibre;
#[path = "two_loop_s95_fibre/outer.rs"]
mod outer;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_e12/weight.rs"]
mod weight;

use fibre::{Fibre, Integral};
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use weight::Frac;

fn read(path: &str) -> Result<Value, String> {
    let f = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    serde_json::from_reader(BufReader::new(flate2::read::GzDecoder::new(f)))
        .map_err(|e| e.to_string())
}
fn rational(v: &Value) -> Result<Q, String> {
    v.as_str()
        .ok_or("expected rational string")?
        .parse()
        .map_err(|_| "invalid rational".into())
}
fn polynomial(v: &Value) -> Result<Vec<Q>, String> {
    v.as_array()
        .ok_or("expected polynomial")?
        .iter()
        .map(rational)
        .collect()
}
fn circuit(nodes: &[Value], chart: &[Q]) -> Result<Vec<Frac>, String> {
    let d = Frac::new(vec![Q::from(4), Q::from(-2)], poly::one());
    let mut vars = vec![d];
    vars.extend(chart[1..].iter().cloned().map(Frac::q));
    let mut out: Vec<Frac> = Vec::with_capacity(nodes.len());
    for r in nodes {
        let ix = |j: usize| r[j].as_u64().unwrap() as usize;
        let x = match r[0].as_str().ok_or("invalid circuit operation")? {
            "Q" => Frac::q(rational(&r[1])?),
            "var" => vars[ix(1)].clone(),
            "+" => out[ix(1)].plus(&out[ix(2)]),
            "*" => out[ix(1)].product(&out[ix(2)]),
            "inv" => Frac::one().quotient(&out[ix(1)]),
            "neg" => Frac::zero().minus(&out[ix(1)]),
            op => return Err(format!("unknown operation {op}")),
        };
        out.push(x);
    }
    Ok(out)
}

type Corners = BTreeMap<i8, [Frac; 2]>;
fn archived_corners(archive: &Value) -> Result<Corners, String> {
    let mut out = Corners::new();
    for r in archive["rows"].as_array().ok_or("missing recurrence")? {
        let n: [i8; 5] = serde_json::from_value(r["target"].clone()).map_err(|e| e.to_string())?;
        if n[1..] != [1; 4] {
            return Err("expected four spectators".into());
        }
        let mut pair = [Frac::zero(), Frac::zero()];
        for term in r["terms"].as_array().ok_or("missing terms")? {
            let m: [i8; 5] =
                serde_json::from_value(term["powers"].clone()).map_err(|e| e.to_string())?;
            if m[1..] == [1; 4] {
                let i = match m[0] {
                    -1 => 0,
                    0 => 1,
                    _ => return Err("unreduced corner".into()),
                };
                pair[i] = Frac::new(
                    polynomial(&term["numerator"])?,
                    polynomial(&term["denominator"])?,
                );
            }
        }
        out.insert(n[0], pair);
    }
    Ok(out)
}

/// K_perp² = Y - LᵀG⁻¹L/4 on the four-spectator cut, where L_i = 2 K·p_i.
fn transverse(chart: &[Q], gram: [[Q; 4]; 4], rules: &Corners) -> Result<[Frac; 2], String> {
    let mut a = gram.map(|row| row.to_vec());
    for (i, row) in a.iter_mut().enumerate() {
        row.extend((0..4).map(|j| Q::from(i32::from(i == j))));
    }
    for i in 0..4 {
        let j = (i..4)
            .find(|&j| a[j][i] != 0)
            .ok_or("singular external Gram matrix")?;
        a.swap(i, j);
        let diag = a[i][i].clone();
        for x in &mut a[i] {
            *x /= &diag;
        }
        let row = a[i].clone();
        for (j, r) in a.iter_mut().enumerate() {
            if i == j {
                continue;
            }
            let factor = r[i].clone();
            for (x, y) in r.iter_mut().zip(&row) {
                *x -= Q::from(&factor * y);
            }
        }
    }
    let l = [
        [Q::new(), Q::from(-1)],
        [Q::from(1) - &chart[2], Q::new()],
        [chart[5].clone() - 1, Q::new()],
        [Q::new(), Q::from(1)],
    ];
    let mut powers = [Q::new(), Q::from(1), Q::new()];
    for i in 0..4 {
        for j in 0..4 {
            for u in 0..2 {
                for v in 0..2 {
                    powers[u + v] -= Q::from(&l[i][u] * &l[j][v]) * &a[i][4 + j] / 4;
                }
            }
        }
    }
    let mut out = [Frac::zero(), Frac::zero()];
    for (i, c) in powers.into_iter().enumerate() {
        // The dimension shift and dotted central line give (2ε-1) K_perp² / Y.
        let mu = Frac::new(vec![-c.clone(), c * 2], poly::one());
        for (z, r) in out.iter_mut().zip(&rules[&(1 - i as i8)]) {
            *z = z.plus(&mu.product(r));
        }
    }
    Ok(out)
}

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [words, plans, recurrence, path] = args.as_slice() else {
        return Err(
            "usage: sector247_cut WEIGHTS.json.gz PLANS.json.gz S95-RECURRENCE.json.gz OUTPUT.json"
                .into(),
        );
    };
    let data = read(words)?;
    let labels: Vec<Integral> =
        serde_json::from_value(data["words"].clone()).map_err(|e| e.to_string())?;
    let event = read(plans)?["event"].clone();
    let chart: Vec<Q> = event
        .as_array()
        .ok_or("event")?
        .iter()
        .map(rational)
        .collect::<Result<_, _>>()?;
    let table = read(recurrence)?;
    if chart.len() != 6 || table["event"]["coordinates"] != event {
        return Err("wrong recurrence chart".into());
    }
    let rules = archived_corners(&table)?;
    let mut fibre = Fibre::new(chart[0].clone());
    let gram_points: [Q; 6] =
        std::array::from_fn(|i| if i == 0 { Q::from(3) } else { chart[i].clone() });
    let vals = fibre.arena.q_values(&gram_points)?;
    let gram = fibre.gram.map(|r| r.map(|i| vals[i].clone()));
    let mu = transverse(&chart, gram, &rules)?;
    let mut raw = vec![];
    for n in &labels {
        let mut row = fibre.reduce(n)?;
        row.retain(|n, _| n[1..] == [1; 4]);
        raw.push(row);
    }
    let (nodes, indices) = fibre
        .arena
        .portable(raw.iter().flat_map(|r| r.values().copied()));
    let values = circuit(&nodes, &chart)?;
    let e3 = vec![Q::new(), Q::new(), Q::new(), Q::from(1)];
    let norm78 = Frac::new(poly::mul(&e3, &vec![Q::from(1), Q::from(-2)]), poly::one());
    let norm79 = Frac::new(e3, poly::one());
    let mut result = vec![];
    for (word, row) in labels.iter().zip(raw) {
        let mut corners = [Frac::zero(), Frac::zero()];
        for (n, expr) in row {
            let c = &values[indices[&expr]];
            if c.is_zero() {
                continue;
            }
            for (z, r) in corners
                .iter_mut()
                .zip(rules.get(&n[0]).ok_or("missing cut recurrence")?)
            {
                *z = z.plus(&c.product(r));
            }
        }
        let wmu = corners[0].quotient(&mu[0]);
        let undotted = corners[1].minus(&wmu.product(&mu[1]));
        let kernels = [undotted.quotient(&norm78), wmu.quotient(&norm79)];
        result.push(json!([
            word,
            kernels.map(|f| json!([poly::text(&f.n), poly::text(&f.d)]))
        ]));
    }
    let mut file = BufWriter::new(File::create(path).map_err(|e| e.to_string())?);
    serde_json::to_writer(&mut file, &json!({"event":event,"kernels":result}))
        .map_err(|e| e.to_string())?;
    file.write_all(b"\n").map_err(|e| e.to_string())
}
