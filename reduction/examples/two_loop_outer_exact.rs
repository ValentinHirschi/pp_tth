//! Independent rational evaluation of the explicit spectator-pinch identity for the scalar corner.
use pp_tth_reduction::two_loop_nf::pentagon::PentagonRoute;
use rug::{Integer, Rational as Q};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::PathBuf,
};

type Key = [i16; 5];
type Row = BTreeMap<Key, Q>;
fn u(c: i16) -> Key {
    [c, 1, 1, 1, 1]
}
fn add(r: &mut Row, n: Key, v: Q) {
    *r.entry(n).or_insert_with(|| Q::from(0)) += v;
}
struct Recurrence {
    z: [Q; 4],
    w: [Q; 4],
    l: Q,
    m: Q,
    n: Q,
}
impl Recurrence {
    fn from_chart(
        [h, s, t13, t14, t23, t24]: [Q; 6],
        route: PentagonRoute,
    ) -> Result<Self, String> {
        let zero = Q::from(0);
        let one = Q::from(1);
        let mut g: [[Q; 4]; 4] = std::array::from_fn(|_| std::array::from_fn(|_| zero.clone()));
        for (i, j, x) in [
            (0, 1, s.clone()),
            (0, 2, one.clone() - &t13),
            (0, 3, one.clone() - &t14),
            (1, 2, one.clone() - &t23),
            (1, 3, one.clone() - &t24),
            (2, 3, h + 2 - &s - &t13 - &t14 - &t23 - &t24),
            (2, 2, Q::from(2)),
            (3, 3, Q::from(2)),
        ] {
            g[i][j] = x / 2;
            g[j][i] = g[i][j].clone();
        }
        let mut props = vec![([0; 4], 0)];
        props.extend(route.lines().map(|(r, p)| (r, i16::from(p == 6))));
        let y: Vec<Vec<Q>> = props
            .iter()
            .map(|(r, m)| {
                props
                    .iter()
                    .map(|(t, n)| {
                        let diff: [i16; 4] = std::array::from_fn(|i| r[i] - t[i]);
                        let mut v = Q::from(m + n);
                        for i in 0..4 {
                            for j in 0..4 {
                                v -= g[i][j].clone() * (diff[i] * diff[j]);
                            }
                        }
                        v
                    })
                    .collect()
            })
            .collect();
        let mut mat: Vec<Vec<Q>> = (1..=4)
            .map(|i| {
                let mut row = y[i][1..].to_vec();
                row.push(y[i][0].clone());
                row.push(one.clone());
                row
            })
            .collect();
        for k in 0..4 {
            let i = (k..4)
                .find(|&i| mat[i][k] != 0)
                .ok_or("singular exact modified Cayley block")?;
            mat.swap(k, i);
            let den = mat[k][k].clone();
            for v in &mut mat[k][k..] {
                *v /= &den;
            }
            let pivot = mat[k].clone();
            for (i, row) in mat.iter_mut().enumerate() {
                if i != k {
                    let a = row[k].clone();
                    for (v, w) in row[k..].iter_mut().zip(&pivot[k..]) {
                        *v -= a.clone() * w;
                    }
                }
            }
        }
        let z: [Q; 4] = std::array::from_fn(|i| mat[i][4].clone());
        let w: [Q; 4] = std::array::from_fn(|i| mat[i][5].clone());
        let l = (0..4).map(|i| y[0][i + 1].clone() * &z[i]).sum();
        if l == 0 {
            return Err("singular central exact Gram pivot".into());
        }
        Ok(Self {
            m: z.iter().cloned().sum(),
            n: w.iter().cloned().sum(),
            l,
            z,
            w,
        })
    }
    fn equations(&self, e: &Q, min_c: i16, max_c: i16) -> Result<Vec<Row>, String> {
        let d: Q = Q::from(4) - e.clone() * 2i16;
        let mut basis: BTreeMap<i16, Row> = BTreeMap::from([
            (-1, Row::from([(u(-1), Q::from(1))])),
            (0, Row::from([(u(0), Q::from(1))])),
        ]);
        let directions = (0..max_c)
            .map(|c| (c, 1i16))
            .chain((min_c..-1).rev().map(|target| (target + 1, -1i16)));
        for (c, step) in directions {
            let a = e.clone() + c;
            let leading = a.clone() * &self.l;
            let middle: Q = (d.clone() - a.clone() * 2i16 - 4i16) * (Q::from(1) - &self.m);
            let lower: Q = -(d.clone() - &a - 4i16) * &self.n;
            let (pivot, terms) = if step == 1 {
                (leading, [(c, middle), (c - 1, lower)])
            } else {
                (lower, [(c + 1, leading), (c, middle)])
            };
            if pivot == 0 {
                return Err("singular dimension for exact central-power recurrence".into());
            }
            let mut row = Row::new();
            for (key, coef) in terms {
                let v = -coef / &pivot;
                for (&n, w) in &basis[&key] {
                    add(&mut row, n, v.clone() * w);
                }
            }
            for j in 1..5 {
                for (index, weight) in [
                    (c, -self.z[j - 1].clone() / &pivot),
                    (c - 1, -self.w[j - 1].clone() / &pivot),
                ] {
                    let mut scalar = u(index + 1);
                    scalar[j] = 0;
                    add(&mut row, scalar, weight.clone() * (e.clone() + index));
                    for i in 1..5 {
                        if i != j {
                            let mut n = u(index);
                            n[j] = 0;
                            n[i] += 1;
                            add(&mut row, n, weight.clone());
                        }
                    }
                }
            }
            row.retain(|_, v| v != &0);
            basis.insert(c + step, row);
        }
        Ok((min_c..=max_c).map(|i| basis.remove(&i).unwrap()).collect())
    }
}
// Degree bounds follow from the three-term recurrence in either direction.
fn factors(c: i16) -> Vec<(i32, i32)> {
    if c > 0 {
        (0..i32::from(c)).map(|j| (j, 1)).collect()
    } else {
        (1..-i32::from(c)).map(|j| (j, -3)).collect()
    }
}
fn denominator(e: &Q, c: i16) -> Q {
    factors(c)
        .into_iter()
        .fold(Q::from(1), |prod, (j, k)| prod * (e.clone() * k + j))
}
fn denominator_polynomial(c: i16) -> Vec<String> {
    let mut r = vec![Q::from(1)];
    for (j, m) in factors(c) {
        let mut next = vec![Q::from(0); r.len() + 1];
        for (k, coef) in r.into_iter().enumerate() {
            next[k] += coef.clone() * j;
            next[k + 1] += coef * m;
        }
        r = next;
    }
    r.iter().map(ToString::to_string).collect()
}
fn polynomial(xs: &[Q], ys: &[Q]) -> Vec<Q> {
    let mut r = vec![Q::from(0); xs.len()];
    for i in 0..xs.len() {
        let mut basis = vec![Q::from(1)];
        let mut den = Q::from(1);
        for j in 0..xs.len() {
            if i != j {
                den *= xs[i].clone() - &xs[j];
                let mut next = vec![Q::from(0); basis.len() + 1];
                for (k, v) in basis.into_iter().enumerate() {
                    next[k] -= v.clone() * &xs[j];
                    next[k + 1] += v;
                }
                basis = next;
            }
        }
        for (out, a) in r.iter_mut().zip(basis) {
            *out += a * &ys[i] / &den;
        }
    }
    while r.len() > 1 && r.last() == Some(&Q::from(0)) {
        r.pop();
    }
    r
}
fn coefficients(v: &Value) -> Result<Vec<Q>, String> {
    v.as_array()
        .ok_or("missing polynomial")?
        .iter()
        .map(|v| {
            v.as_str()
                .ok_or("invalid rational")?
                .parse()
                .map_err(|_| "bad rational coefficient".to_string())
        })
        .collect()
}
fn multiply_polynomials(a: &[Q], b: &[Q]) -> Vec<Q> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![Q::from(0); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            r[i + j] += x.clone() * y;
        }
    }
    while r.last().is_some_and(|x| x == &0) {
        r.pop();
    }
    r
}
fn rows(v: &Value) -> Result<BTreeMap<(Key, Key), (Vec<Q>, Vec<Q>)>, String> {
    let mut result = BTreeMap::new();
    for row in v.as_array().ok_or("missing scalar rows")? {
        let key: Key = serde_json::from_value(row["target"].clone()).map_err(|e| e.to_string())?;
        for term in row["terms"].as_array().ok_or("missing scalar terms")? {
            let signed: Key =
                serde_json::from_value(term["powers"].clone()).map_err(|e| e.to_string())?;
            let n = coefficients(&term["numerator"])?;
            let d = coefficients(&term["denominator"])?;
            if d.iter().all(|v| v == &0) || result.insert((key, signed), (n, d)).is_some() {
                return Err("duplicate term or vanishing denominator".into());
            }
        }
    }
    Ok(result)
}
fn verify_native(s: &str, point: &Value, analytic: &Value) -> Result<usize, String> {
    let doc: Value = serde_json::from_slice(&fs::read(s).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    if doc["variable"] != "epsilon" {
        return Err("wrong native variable".into());
    }
    let ev = doc["entries"]
        .as_array()
        .ok_or("missing native events")?
        .iter()
        .find(|v| v["event"] == point["id"] && v["chart"] == point["coordinates"])
        .ok_or("native file has no matching exact event")?;
    let left = rows(analytic)?;
    let right = rows(&ev["rows"])?;
    if !left.keys().eq(right.keys()) {
        return Err("native and exact signed coefficients have different support".into());
    }
    for (n, (a, b)) in &left {
        let (c, d) = &right[n];
        if multiply_polynomials(a, d) != multiply_polynomials(b, c) {
            return Err(format!(
                "native and exact rational functions differ at {n:?}"
            ));
        }
    }
    Ok(left.len())
}
fn finite_residue(v: &Q, p: u64) -> Result<u64, String> {
    let modulus = Integer::from(p);
    let inverse = v
        .denom()
        .clone()
        .invert(&modulus)
        .map_err(|_| "unusable prime for exact rational denominator")?;
    (v.numer().clone() * inverse)
        .modulo(&modulus)
        .to_u64()
        .ok_or("noncanonical modular residue".into())
}
fn verify_finite(path: &str, point: &Value, analytic: &Value) -> Result<Value, String> {
    let data: Value = serde_json::from_slice(&fs::read(path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let exact = rows(analytic)?;
    let demanded: BTreeSet<_> = exact.keys().map(|x| x.0).collect();
    let raw_targets: Vec<Key> =
        serde_json::from_value(data["targets"].clone()).map_err(|e| e.to_string())?;
    let top_basis: BTreeSet<Key> =
        serde_json::from_value(data["undotted_top_basis"].clone()).map_err(|e| e.to_string())?;
    let mut checked = 0;
    let mut samples = 0;
    for sample in data["samples"]
        .as_array()
        .ok_or("missing numeric IBP samples")?
    {
        if sample["chart"] != point["coordinates"] || sample["event"] != point["id"] {
            continue;
        }
        let d: Q = sample["d"]
            .as_str()
            .ok_or("missing dimension")?
            .parse()
            .map_err(|_| "invalid dimension")?;
        let e: Q = (Q::from(4) - d) / 2i16;
        let p = sample["prime"].as_u64().ok_or("missing prime")?;
        let columns: Vec<Key> =
            serde_json::from_value(sample["labels"].clone()).map_err(|e| e.to_string())?;
        let raw: Vec<Vec<u64>> = serde_json::from_value(sample["target_coefficients"].clone())
            .map_err(|e| e.to_string())?;
        for &key in &demanded {
            let idx = raw_targets.iter().position(|x| *x == key);
            if idx.is_none() && !top_basis.contains(&key) {
                return Err(format!("numeric audit does not include {key:?}"));
            }
            if exact.keys().any(|(t, n)| *t == key && !columns.contains(n)) {
                return Err("numeric audit is missing a nonzero exact column".into());
            }
            for (j, &n) in columns.iter().enumerate() {
                let residue = if let Some((num, den)) = exact.get(&(key, n)) {
                    let eval = |v: &Vec<Q>| v.iter().rev().fold(Q::from(0), |a, b| a * &e + b);
                    let de = eval(den);
                    if de == 0 {
                        return Err("exceptional finite dimension".into());
                    }
                    finite_residue(&(eval(num) / de), p)?
                } else {
                    0
                };
                let observed = idx.map_or_else(|| u64::from(n == key), |i| raw[i][j]);
                if residue != observed {
                    return Err(format!(
                        "exact scalar polynomial disagrees with direct numeric IBP for {key:?}->{n:?} at {p}"
                    ));
                }
                checked += 1;
            }
        }
        samples += 1;
    }
    if samples == 0 {
        return Err("no matching finite-field samples".into());
    }
    Ok(
        json!({"samples":samples,"target_rows":demanded.len(),"cells_including_basis_identities":checked}),
    )
}
fn main() -> Result<(), String> {
    let mut a: Vec<_> = std::env::args().skip(1).collect();
    let mut lo = 1i16;
    let mut hi = 2i16;
    for (key, slot) in [("--min-c", &mut lo), ("--max-c", &mut hi)] {
        if let Some(i) = a.iter().position(|v| v == key) {
            *slot = a
                .get(i + 1)
                .ok_or("missing central power")?
                .parse()
                .map_err(|_| "invalid central power")?;
            a.drain(i..i + 2);
        }
    }
    let finite = if let Some(i) = a.iter().position(|v| v == "--finite-ibp") {
        let path = a.get(i + 1).ok_or("missing finite-field data")?.clone();
        a.drain(i..i + 2);
        Some(path)
    } else {
        None
    };
    let (min_c, max_c) = (lo, hi);
    if min_c > max_c {
        return Err("empty central power range".into());
    }
    if !(4..=5).contains(&a.len()) {
        return Err("usage: two_loop_outer_exact input-manifest qqbar|qqbar-crossed|gg|d0409-95 regulator output.json [native-fit.json] [--min-c N] [--max-c N] [--finite-ibp output.json]".into());
    }
    let route = match a[1].as_str() {
        "qqbar" => PentagonRoute::Quark,
        "qqbar-crossed" => PentagonRoute::QuarkCrossed,
        "gg" => PentagonRoute::Gg,
        "d0409-95" => PentagonRoute::D0409Paper95,
        _ => return Err("unknown outer channel".into()),
    };
    let doc: Value = serde_json::from_slice(&fs::read(&a[0]).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let chart: Vec<Q> = doc["point"]["coordinates"]
        .as_array()
        .ok_or("missing external chart")?
        .iter()
        .map(|x| {
            x.as_str()
                .ok_or("missing rational")?
                .parse()
                .map_err(|_| "invalid rational")
        })
        .collect::<Result<_, _>>()?;
    let rec = Recurrence::from_chart(
        chart.try_into().map_err(|_| "expected six coordinates")?,
        route,
    )?;
    let e = a[2].parse::<Q>().map_err(|e| e.to_string())?;
    let at = rec.equations(&e, min_c, max_c)?;
    let max_degree = (min_c..=max_c).map(|c| factors(c).len()).max().unwrap() as i32;
    let mut xs: Vec<_> = (1..=max_degree + 2)
        .map(|k| Q::from((-k, 2 * max_degree + 19)))
        .collect();
    xs.extend([Q::from((-2, 9)), e.clone()]);
    let values = xs
        .iter()
        .map(|x| rec.equations(x, min_c, max_c))
        .collect::<Result<Vec<_>, _>>()?;
    let mut out = vec![];
    for (i, c) in (min_c..=max_c).enumerate() {
        let probes = factors(c).len() + 1;
        let keys: BTreeSet<_> = values.iter().flat_map(|r| r[i].keys().copied()).collect();
        let mut terms = vec![];
        for n in keys {
            let field_values: Vec<_> = values
                .iter()
                .zip(&xs)
                .map(|(r, x)| {
                    r[i].get(&n).cloned().unwrap_or_else(|| Q::from(0)) * denominator(x, c)
                })
                .collect();
            let poly = polynomial(&xs[..probes], &field_values[..probes]);
            for (x, v) in xs.iter().zip(&field_values) {
                if poly.iter().rev().fold(Q::from(0), |a, b| a * x + b) != *v {
                    return Err("exact Laurent coefficient check failed".into());
                }
            }
            terms.push(json!({"powers":n,"numerator":poly.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator":denominator_polynomial(c),"value_at_regulator":at[i].get(&n).cloned().unwrap_or_else(||Q::from(0)).to_string()}));
        }
        out.push(json!({"target":u(c),"terms":terms}));
    }
    let native_checked = a
        .get(4)
        .map(|s| verify_native(s, &doc["point"], &json!(out)))
        .transpose()?;
    let finite_checked = finite
        .as_ref()
        .map(|p| verify_finite(p, &doc["point"], &json!(out)))
        .transpose()?;
    let val = json!({"schema":"pp-tth-fractional-outer-closed-recurrence-v1","method":"explicit modified Cayley three-term recurrence over rationals","native_Q_epsilon_coefficients_checked":native_checked,"native_finite_IBP_validation":finite_checked,"sector":a[1],"event":doc["point"],"regulator":e.to_string(),"variable":"epsilon","d":"4-2*epsilon","L":rec.l.to_string(),"M":rec.m.to_string(),"N":rec.n.to_string(),"rows":out});
    let path = PathBuf::from(&a[3]);
    let tmp = path.with_extension(format!("tmp-{}", std::process::id()));
    fs::write(
        &tmp,
        serde_json::to_vec_pretty(&val).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    fs::rename(tmp, path).map_err(|e| e.to_string())
}
