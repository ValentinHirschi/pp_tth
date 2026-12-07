//! Exact rational prefactors and analytic gamma functions for the one-scale proper sectors on both D0409 faces.
use rug::{Float, Rational as Q, float::Constant, ops::Pow};
use serde_json::{Value, json};
use std::{collections::BTreeMap, path::Path};
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_e12/weight.rs"]
mod weight;
use weight::Frac;
type Pair = [Frac; 2];
type C = [Q; 2];
const BITS: u32 = 320;
const G1: [(i32, i32); 3] = [(2, 1), (-1, 3), (-3, -1)];
const G2: [(i32, i32); 5] = [(2, 1), (1, 1), (-1, 2), (-2, 1), (-3, -1)];
fn q(s: &str) -> Result<Q, String> {
    Q::parse(s).map(Q::from).map_err(|e| e.to_string())
}
fn fl(q: &Q) -> Float {
    Float::with_val(BITS, q)
}
fn cm(a: &C, b: &C) -> C {
    [
        a[0].clone() * &b[0] - a[1].clone() * &b[1],
        a[0].clone() * &b[1] + a[1].clone() * &b[0],
    ]
}
fn ca(a: &mut C, b: &C) {
    a[0] += &b[0];
    a[1] += &b[1];
}
fn c0() -> C {
    [Q::new(), Q::new()]
}
fn cv(a: &C) -> [f64; 2] {
    a.each_ref().map(|v| v.to_f64())
}
fn parse(v: &Value) -> Result<Vec<Q>, String> {
    v.as_array()
        .ok_or("expected a rational polynomial")?
        .iter()
        .map(|x| q(x.as_str().ok_or("expected rational string")?))
        .collect()
}
fn weight(t: &Value) -> Result<Pair, String> {
    if let Some(v) = t.get("coefficient") {
        let parse_one = |i: usize| -> Result<Frac, String> {
            Ok(Frac::new(
                parse(&v[i]["numerator"])?,
                parse(&v[i]["denominator"])?,
            ))
        };
        Ok([parse_one(0)?, parse_one(1)?])
    } else {
        let d = parse(&t["denominator"])?;
        Ok([
            Frac::new(parse(&t["real_numerator"])?, d.clone()),
            Frac::new(parse(&t["imaginary_numerator"])?, d),
        ])
    }
}
fn encode(w: &Pair) -> Value {
    json!(w.each_ref().map(|c|json!({"numerator":poly::text(&c.n),"denominator":poly::text(&c.d),"pole_order":c.pole()})))
}
fn int_power(q: &Q, n: i32) -> Q {
    let a = q.clone().pow(n.unsigned_abs());
    if n < 0 { a.recip() } else { a }
}
fn gamma_shift(n: i32, a: i32) -> Frac {
    let mut f = Frac::one();
    for i in if n > 1 { 1..n } else { n..1 } {
        let t = Frac::new(vec![Q::from(i), Q::from(a)], poly::one());
        f = if n > 1 { f.product(&t) } else { f.quotient(&t) };
    }
    f
}
// Each triple denotes the integer shift, regulator slope and signed multiplicity of a gamma factor.
fn params(kind: &str, c: i32) -> Vec<(i32, i32, i32)> {
    let mut out = vec![(0, 1, 1), (1, -1, 2), (2, -2, -1)];
    match kind {
        "95-triangle" => out.extend([(c, 2, 1), (1 - c, -2, 2), (2 - c, -3, -1)]),
        "9-triangle" => out.extend([
            (c, 2, 1),
            (0, -1, 1),
            (1 - c, -2, 1),
            (c, 1, -1),
            (2 - c, -3, -1),
        ]),
        "9-bubble" => out.extend([
            (c - 1, 2, 1),
            (2 - c, -2, 1),
            (1, -1, 1),
            (c, 1, -1),
            (3 - c, -3, -1),
        ]),
        _ => unreachable!(),
    }
    out
}
fn rat(kind: &str, c: i32, s: &Q) -> Frac {
    let exp = if kind == "9-bubble" { 1 - c } else { -c };
    let mut out = Frac::q(int_power(s, exp));
    for (n, a, m) in params(kind, c) {
        let f = gamma_shift(n, a);
        for _ in 0..m.unsigned_abs() {
            out = if m > 0 {
                out.product(&f)
            } else {
                out.quotient(&f)
            };
        }
    }
    out
}
fn gammas(factors: &[(i32, i32, i32)], e: &Q) -> Float {
    let mut v = Float::with_val(BITS, 1);
    for &(n, a, m) in factors {
        let arg = Q::from(n) + e.clone() * a;
        let fac = fl(&arg).gamma().pow(m);
        v *= fac;
    }
    v
}
fn base(kind: &str) -> &'static [(i32, i32)] {
    if kind == "95-triangle" { &G2 } else { &G1 }
}
fn gamma_test(s: &Q) -> Result<usize, String> {
    let mut checked = 0;
    for kind in ["95-triangle", "9-triangle", "9-bubble"] {
        for c in -3..=3 {
            for e in [Q::from((-2, 13)), Q::from((3, 17))] {
                let exp = if kind == "9-bubble" { 1 - c } else { -c };
                let a = gammas(&params(kind, c), &e) * fl(&int_power(s, exp));
                let f = base(kind)
                    .iter()
                    .map(|&(a, m)| (1, a, m))
                    .collect::<Vec<_>>();
                let b = gammas(&f, &e) * fl(&rat(kind, c, s).at(&e));
                let err =
                    Float::with_val(BITS, &a - &b).abs() / a.abs().max(&Float::with_val(BITS, 1));
                if err.to_f64() > 1e-85 {
                    return Err(format!("gamma recurrence failed {kind} {c}"));
                }
                checked += 1;
            }
        }
    }
    Ok(checked)
}
fn beta(a: f64, b: f64) -> f64 {
    let n = 12288;
    let f = |t: f64| {
        let m = 16.;
        let u = t.powf(m);
        let v = (1. - t).powf(m);
        m * (u / (u + v)).powf(a) * (v / (u + v)).powf(b) / (t * (1. - t))
    };
    let mut out = 0.;
    for i in 1..n {
        out += if i % 2 == 0 { 2. } else { 4. } * f(i as f64 / n as f64);
    }
    out / (3. * n as f64)
}
fn spacelike_test() -> Result<Vec<Value>, String> {
    let mut out = vec![];
    for e in [Q::from((1, 6)), Q::from((1, 4))] {
        let x = e.to_f64();
        // Both loops converge here for c=0. The two independent external directions are null and s=-1.
        let numeric = fl(&(e.clone() * 2)).gamma().to_f64()
            * beta(1. - x, 1. - x)
            * beta(x, 2. - 4. * x)
            * beta(1. - 2. * x, 1. - 2. * x);
        let exact = gammas(&params("95-triangle", 0), &e).to_f64();
        let err = (numeric / exact - 1.).abs();
        if err > 1e-10 {
            return Err(format!("convergent Feynman parameters differ by {err}"));
        }
        out.push(json!({"epsilon":e.to_string(),"s":-1,"integral_from_direct_Feynman_parameters":numeric,"integral_from_gamma":exact,"relative_discrepancy":err}));
    }
    Ok(out)
}
fn laurent(f: &Frac) -> BTreeMap<i32, Q> {
    let k = f.pole();
    let mut v: Vec<Q> = vec![];
    for j in 0..=k {
        let mut a = f.n.get(j).cloned().unwrap_or_default();
        for l in 1..=j {
            if let Some(d) = f.d.get(k + l) {
                a -= d.clone() * &v[j - l];
            }
        }
        v.push(a / &f.d[k]);
    }
    v.into_iter()
        .enumerate()
        .map(|(i, q)| (i as i32 - k as i32, q))
        .collect()
}
fn series(g: &[(i32, i32)], s: &Q, max: usize) -> Vec<C> {
    let mut log = vec![c0(); max + 1];
    if max >= 1 {
        log[1][0] = -2 * fl(s).ln().to_rational().unwrap();
        log[1][1] = 2 * Float::with_val(BITS, Constant::Pi).to_rational().unwrap();
        let slope: i32 = g.iter().map(|(a, m)| a * m).sum();
        log[1][0] -= Float::with_val(BITS, Constant::Euler)
            .to_rational()
            .unwrap()
            * slope;
    }
    for (n, cell) in log.iter_mut().enumerate().skip(2) {
        let z = Float::with_val(BITS, n as u32)
            .zeta()
            .to_rational()
            .unwrap();
        let m: i64 = g
            .iter()
            .map(|&(a, m)| i64::from(m) * i64::from(-a).pow(n as u32))
            .sum();
        cell[0] = z * m / (n as u32);
    }
    let mut v = vec![[Q::from(1), Q::new()]];
    for i in 1..=max {
        let mut c = c0();
        for k in 1..=i {
            let mut z = cm(&log[k], &v[i - k]);
            for b in &mut z {
                *b *= k as u32;
            }
            ca(&mut c, &z);
        }
        for b in &mut c {
            *b /= i as u32;
        }
        v.push(c);
    }
    v
}
fn contribution(w: &Pair, g: &[(i32, i32)], s: &Q) -> BTreeMap<i32, C> {
    let z = w.each_ref().map(laurent);
    let max = w.iter().map(|r| r.pole()).max().unwrap();
    let master = series(g, s, max);
    let mut out = BTreeMap::new();
    for k in -(max as i32)..=0 {
        let mut c = c0();
        for n in -(max as i32)..=k {
            let v = z.each_ref().map(|a| a.get(&n).cloned().unwrap_or_default());
            ca(&mut c, &cm(&v, &master[(k - n) as usize]));
        }
        out.insert(k, c);
    }
    out
}
// Direct MPFR gamma evaluations followed by rational Lagrange differentiation, independent of the log-zeta series.
fn local_check(
    w: &Pair,
    g: &[(i32, i32)],
    s: &Q,
    analytic: &BTreeMap<i32, C>,
) -> Result<f64, String> {
    let k = w.iter().map(|c| c.pole()).max().unwrap();
    let nodes = (-10..=10)
        .filter(|j| *j != 0)
        .map(|j| Q::from((j, 32768)))
        .collect::<Vec<_>>();
    let factors = g.iter().map(|&(a, m)| (1, a, m)).collect::<Vec<_>>();
    let pi = Float::with_val(BITS, Constant::Pi);
    let log_s = fl(s).ln();
    let mut series = vec![c0(); k + 1];
    for (i, e) in nodes.iter().enumerate() {
        let theta: Float = fl(e) * 2 * &pi;
        let real_log: Float = fl(e) * (-2i32) * &log_s;
        let scale: Float = real_log.exp() * gammas(&factors, e) * fl(&int_power(e, k as i32));
        let phase = [
            (scale.clone() * theta.clone().cos()).to_rational().unwrap(),
            (scale * theta.sin()).to_rational().unwrap(),
        ];
        let value = cm(&w.each_ref().map(|c| c.at(e)), &phase);
        let mut basis = poly::one();
        let mut den = Q::from(1);
        for (j, z) in nodes.iter().enumerate() {
            if i != j {
                basis = poly::mul(&basis, &vec![-z.clone(), Q::from(1)]);
                den *= e.clone() - z;
            }
        }
        for (j, c) in series.iter_mut().enumerate() {
            let a = basis[j].clone() / &den;
            for u in 0..2 {
                c[u] += value[u].clone() * &a;
            }
        }
    }
    let mut worst = 0f64;
    for (j, c) in series.iter().enumerate() {
        let expected = &analytic[&(j as i32 - k as i32)];
        for u in 0..2 {
            let err =
                (c[u].clone() - &expected[u]).abs() / (Q::from(1) + expected[u].clone().abs());
            worst = worst.max(err.to_f64());
        }
    }
    if worst > 1e-32 {
        return Err(format!(
            "real-regulator MPFR finite-difference check differs by {worst}"
        ));
    }
    Ok(worst)
}
fn read(p: &str) -> Result<Value, String> {
    serde_json::from_slice(&std::fs::read(Path::new(p)).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if !(5..=6).contains(&args.len()) {
        return Err("usage: d0409_e12_massless e9-weighted.json e12-95-canonical.json e12-215-exact-proper.json matched-masters.json out.json [four-master-components.json]".into());
    }
    let e9 = read(&args[0])?;
    let s95 = read(&args[1])?;
    let s215 = read(&args[2])?;
    let matched = read(&args[3])?;
    let ev = &s95["event"];
    if ev != &s215["event"] || ev != &matched["native_event"]["coordinates"] || ev != &e9["event"] {
        return Err("different physical events".into());
    }
    let chart = ev
        .as_array()
        .unwrap()
        .iter()
        .map(|s| q(s.as_str().unwrap()))
        .collect::<Result<Vec<_>, _>>()?;
    let (_, s, t13, t14, t23, t24) = (
        &chart[0], &chart[1], &chart[2], &chart[3], &chart[4], &chart[5],
    );
    let mut sums: BTreeMap<&str, Pair> = BTreeMap::new();
    let mut audit = vec![];
    for (branch, rows) in [("D5-e9", &e9["terms"]), ("D8-e12-95", &s95["proper_terms"])] {
        let is95 = branch == "D8-e12-95";
        let r = sums
            .entry(branch)
            .or_insert_with(|| [Frac::zero(), Frac::zero()]);
        for t in rows.as_array().unwrap() {
            let k: Vec<i32> =
                serde_json::from_value(t["powers"].clone()).map_err(|e| e.to_string())?;
            if k[1] > 0 || k[2] > 0 {
                continue;
            }
            let c = k[0];
            let mut rational = Frac::zero();
            if k[3] > 0 && k[4] > 0 {
                if k[3..] != [1, 1] || k[1] + k[2] < -1 {
                    return Err(format!("unsupported one-scale numerator {k:?}"));
                }
                let kind = if is95 { "95-triangle" } else { "9-triangle" };
                if k[1] == 0 && k[2] == 0 {
                    rational = rat(kind, c, s);
                } else {
                    let first = k[1] == -1;
                    let constant = if first {
                        t24.clone() - 1
                    } else {
                        t13.clone() - 1
                    };
                    let (u, v) = if first {
                        (
                            (t24.clone() - 1 + if is95 { Q::new() } else { s.clone() }) / s,
                            (s.clone() + t14 - 1) / s,
                        )
                    } else {
                        (
                            (Q::from(1) - t23 - if is95 { s.clone() } else { Q::new() }) / s,
                            (Q::from(1) - t13) / s,
                        )
                    };
                    let x = if is95 {
                        Q::from(1) + &u - &v
                    } else {
                        Q::from(1) - &u
                    };
                    rational = rat(kind, c - 1, s)
                        .product(&Frac::q(x))
                        .plus(&rat(kind, c, s).product(&Frac::q(constant)));
                    if !is95 {
                        rational = rational.plus(&rat("9-bubble", c, s).product(&Frac::q(u - v)));
                    }
                }
            } else if !is95 && k[3] == 1 && k[4] == 0 {
                rational = rat("9-bubble", c, s);
            }
            let w = weight(t)?;
            for j in 0..2 {
                r[j] = r[j].plus(&w[j].product(&rational));
            }
            audit.push(json!({"branch":branch,"powers":k,"scaleless":rational.is_zero(),"rational_numerator":poly::text(&rational.n),"rational_denominator":poly::text(&rational.d)}));
        }
    }
    let mut scaleless = 0;
    let mut recognized = 0;
    for t in s215["terms"].as_array().unwrap() {
        let n: Vec<i32> = serde_json::from_value(t["powers"].clone()).map_err(|e| e.to_string())?;
        if n[6] <= 0 {
            scaleless += 1;
            continue;
        }
        if n == [0, 0, 1, 0, 1, 1, 2, 0, 0, 0, 0] {
            let f = Frac::new(
                vec![Q::from((-1, 2)) / s],
                vec![Q::new(), Q::new(), Q::new(), Q::from(1)],
            );
            sums.insert("D8-e12-215", weight(t)?.each_ref().map(|w| w.product(&f)));
            recognized += 1;
        }
    }
    if scaleless != 136 || recognized != 1 {
        return Err("unexpected sector-215 gamma selection".into());
    }
    let mut combined = BTreeMap::<i32, C>::new();
    let mut values = vec![];
    for (branch, w) in &sums {
        let g = if *branch == "D8-e12-95" {
            &G2[..]
        } else {
            &G1[..]
        };
        let v = contribution(w, g, s);
        let independent = local_check(w, g, s, &v)?;
        for (&k, c) in &v {
            ca(combined.entry(k).or_insert_with(c0), c);
        }
        values.push(json!({"branch":branch,"gamma_slopes_multiplicities":g,"common_factor":"exp(-2 epsilon (ln(s)-i*pi))","direct_MPFR_regulator_checks":20,"max_independent_scaled_Laurent_difference":independent,"rational_weights":encode(w),"laurent":v.iter().map(|(k,c)|(*k,cv(c))).collect::<Vec<_>>()}));
    }
    let transport = matched["canonical"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["published_row"] == 4)
        .ok_or("missing independent canonical T1[4]")?;
    let simple = series(&G1, s, 4);
    let mut control = vec![];
    for (i, v) in simple.iter().enumerate() {
        let row = &transport["coefficients"][i];
        let c = cv(v).map(|x| -0.5 * x);
        let other = [
            row["re"]
                .as_str()
                .unwrap()
                .parse::<f64>()
                .map_err(|e| e.to_string())?,
            row["im"]
                .as_str()
                .unwrap()
                .parse::<f64>()
                .map_err(|e| e.to_string())?,
        ];
        let diff = (c[0] - other[0]).hypot(c[1] - other[1]);
        if diff > 1e-10 * (1. + c[0].hypot(c[1])) {
            return Err("T1[4] independent physical master disagrees".into());
        }
        control.push(json!({"epsilon":i,"computed_gamma":c,"transport":other,"binary64_absolute_difference":diff}));
    }
    let mut result = json!({"schema":"pp-tth.d0409.two-single-pinches.one-scale.v1","event":ev,"working_bits":BITS,"derivation":"Integrate the massless inner bubble, then the one-scale outer massless triangle/bubble in Feynman parameters. A single massive spectator appearing in a numerator is projected onto the two beam momenta by covariance. The six-line-215 proper integral (00101120000) equals T1[4]/(s epsilon^3), using a bubble with indices (1,2) and then a triangle.","complex_convention":"s>0, log(-s-i0)=ln(s)-i*pi, paper unscaled two-loop measure","checks":{"gamma_recurrence_assignments":gamma_test(s)?,"independently_integrated_euclidean_Feynman_parameters":spacelike_test()?,"published_T1_row4":control},"scaleless_215":scaleless,"one_scale_215":recognized,"outer_terms":audit,"branches":values,"combined_laurent":combined.iter().map(|(k,c)|(*k,cv(c))).collect::<Vec<_>>()});
    if let Some(file) = args.get(5) {
        let primary = read(file)?;
        if &primary["event"] != ev {
            return Err("four-master contribution refers to another event".into());
        }
        let central = primary["sector_sums"]
            .as_array()
            .ok_or("four-master summary missing")?;
        let mut signed = vec![];
        for (&k, c) in &combined {
            let z = central
                .iter()
                .find(|r| r["sector"] == 0 && r["epsilon_power"] == k)
                .ok_or("four-master Laurent order missing")?;
            let left: [f64; 2] =
                serde_json::from_value(z["known_part"].clone()).map_err(|e| e.to_string())?;
            let right = cv(c);
            signed.push(json!({"epsilon_power":k,"four_six_line_masters":left,"nineteen_one_scale_proper_integrals":right,"combined":[left[0]+right[0],left[1]+right[1]],"transport_error_bound_on_four_masters":z["absolute_propagated_transport_error_bound"]}));
        }
        result["known_physical_subcomponent"] = json!(signed);
        result["remaining_signed_integrals_for_the_two_single_pinches"] = json!({"D5_full_spectator":2,"D5_proper":82,"D8_sector95_proper":205,"D8_sector215_proper":1593,"additional_native_graph_sectors":true});
    }
    let mut b = serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(&args[4], b).map_err(|e| e.to_string())?;
    println!("{}", result["combined_laurent"]);
    Ok(())
}
