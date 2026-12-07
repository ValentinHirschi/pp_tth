//! Massless tensor bubble and exact fractional outer reductions for native D0409 sector 95.
#[path = "d0409_bubble/algebra.rs"]
mod algebra;
#[path = "d0409_bubble/feynman.rs"]
mod feynman;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[path = "d0409_bubble/project.rs"]
mod project;
#[path = "d0409_e12/weight.rs"]
mod weight;
use feynman::Test;
use project::{Chart, Outer, Projector};
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    time::Instant,
};
use weight::Frac;
type Powers = [i16; 11];
type Complex = [Frac; 2];
type Frame = BTreeMap<Outer, Complex>;
type Real = BTreeMap<Outer, Frac>;
#[derive(Deserialize)]
struct Input {
    event: [String; 6],
    terms: Vec<Term>,
}
#[derive(Deserialize)]
struct Term {
    powers: Powers,
    paper_sector: u16,
    denominator: Vec<String>,
    real_numerator: Vec<String>,
    imaginary_numerator: Vec<String>,
}
#[derive(Deserialize)]
struct Rec {
    event: Event,
    rows: Vec<Rule>,
    regulator: String,
}
#[derive(Deserialize)]
struct Event {
    coordinates: [String; 6],
}
#[derive(Deserialize)]
struct Rule {
    target: Outer,
    terms: Vec<Sub>,
}
#[derive(Deserialize)]
struct Sub {
    powers: Outer,
    numerator: Vec<String>,
    denominator: Vec<String>,
    value_at_regulator: String,
}
fn read(p: &Path) -> Result<Vec<u8>, String> {
    std::fs::read(p).map_err(|e| format!("{}: {e}", p.display()))
}
fn write(p: &Path, v: &Value) -> Result<(), String> {
    let mut x = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    x.push(b'\n');
    std::fs::write(p, x).map_err(|e| e.to_string())
}
fn unit(k: Outer) -> bool {
    k[1..] == [1; 4]
}
fn outer(c: i8) -> Outer {
    [c, 1, 1, 1, 1]
}
fn addc(bank: &mut Frame, n: Outer, weight: &Complex, scale: &Frac) {
    if scale.is_zero() {
        return;
    }
    let row = bank
        .entry(n)
        .or_insert_with(|| [Frac::zero(), Frac::zero()]);
    for j in 0..2 {
        row[j] = row[j].plus(&weight[j].product(scale));
    }
}
fn clean(v: &mut Frame) {
    v.retain(|_, w| w.iter().any(|x| !x.is_zero()));
}
fn add_real(r: &mut Real, n: Outer, w: &Frac) {
    let a = r.entry(n).or_insert_with(Frac::zero);
    *a = a.plus(w);
}
fn fractions(w: &Complex) -> Value {
    json!(w.each_ref().map(|f|json!({"numerator":poly::text(&f.n),"denominator":poly::text(&f.d),"pole_order":f.pole()})))
}
fn output(frame: &Frame) -> Value {
    json!(
        frame
            .iter()
            .map(|(n, w)| json!({"powers":n,"coefficient":fractions(w)}))
            .collect::<Vec<_>>()
    )
}
fn rule_rows(table: Rec, chart: &[String; 6]) -> Result<BTreeMap<Outer, Real>, String> {
    if table.event.coordinates != *chart {
        return Err("sector 95 outer archive needs the original event".into());
    }
    let e = algebra::q(&table.regulator)?;
    let mut result = BTreeMap::new();
    for r in table.rows {
        let mut values = Real::new();
        for v in r.terms {
            let c = Frac::new(
                poly::from_strings(&v.numerator)?,
                poly::from_strings(&v.denominator)?,
            );
            if c.at(&e) != algebra::q(&v.value_at_regulator)? {
                return Err("outer rule regulator check failed".into());
            }
            if unit(v.powers) && ![-1, 0].contains(&v.powers[0]) {
                return Err("unresolved outer pivot".into());
            }
            if values.insert(v.powers, c).is_some() {
                return Err("duplicate outer term".into());
            }
        }
        result.insert(r.target, values);
    }
    Ok(result)
}
fn substitute(input: &Frame, rules: &BTreeMap<Outer, Real>) -> Result<Frame, String> {
    let mut out = Frame::new();
    for (&n, w) in input {
        if unit(n) {
            for (&k, f) in rules
                .get(&n)
                .ok_or_else(|| format!("no fractional outer row {n:?}"))?
            {
                addc(&mut out, k, w, f);
            }
        } else {
            addc(&mut out, n, w, &Frac::one());
        }
    }
    clean(&mut out);
    Ok(out)
}
fn chart95(values: &[Q; 6]) -> Chart {
    use algebra::*;
    let mut c = Chart::new(values);
    let [_, _, t13, _, _, t24] = values;
    let (y, t1, t2, t3, t4) = (atom(0, 1), atom(1, 1), atom(2, 1), atom(3, 1), atom(4, 1));
    c.longitudinal = [
        sum(&[(&t3, 1), (&y, -1)]),
        sum(&[(&t2, 1), (&t4, -1), (&term(ZERO, Q::from(1) - t13), 1)]),
        sum(&[(&t3, 1), (&t1, -1), (&term(ZERO, t24.clone() - 1), 1)]),
        sum(&[(&y, 1), (&t4, -1)]),
    ];
    c.offset = std::array::from_fn(|_| Q::new());
    c
}
fn inverse_gram(g: &[[Q; 4]; 4]) -> Result<[[Q; 4]; 4], String> {
    let mut a = g.clone();
    let mut b = std::array::from_fn(|i| std::array::from_fn(|j| Q::from(i32::from(i == j))));
    for i in 0..4 {
        let j = (i..4)
            .find(|&j| a[j][i] != 0)
            .ok_or("singular external Gram matrix")?;
        a.swap(i, j);
        b.swap(i, j);
        let z = a[i][i].clone();
        for k in 0..4 {
            a[i][k] /= &z;
            b[i][k] /= &z;
        }
        for j in 0..4 {
            if i == j {
                continue;
            }
            let v = a[j][i].clone();
            for k in 0..4 {
                let aa = a[i][k].clone() * &v;
                let bb = b[i][k].clone() * &v;
                a[j][k] -= aa;
                b[j][k] -= bb;
            }
        }
    }
    Ok(b)
}
// Exact scalar representation of mu11 divided by native D7 in the undotted six-line corner.
fn mu95(chart: &Chart, rules: &BTreeMap<Outer, Real>) -> Result<Real, String> {
    use algebra::*;
    let inv = inverse_gram(&chart.gram)?;
    let mut mu = atom(0, 1);
    for i in 0..4 {
        for j in 0..4 {
            let pair = product(&chart.longitudinal[i], &chart.longitudinal[j], [1, 1]);
            add_into(&mut mu, &pair, &(-inv[i][j].clone() / 4));
        }
    }
    let mut out = Real::new();
    for (k, q) in mu {
        let n: Outer = std::array::from_fn(|i| 1 - k[i]);
        let coeff = Frac::new(vec![-q.clone(), q * 2], poly::one()); // (3-d)*mu/Y; base originally no Y denominator
        if unit(n) {
            for (&t, w) in rules
                .get(&n)
                .ok_or_else(|| format!("missing outer rule for mu11 {n:?}"))?
            {
                add_real(&mut out, t, &coeff.product(w));
            }
        } else {
            add_real(&mut out, n, &coeff);
        }
    }
    out.retain(|_, c| !c.is_zero());
    Ok(out)
}
fn shift_test(chart: &Chart, points: &[(&str, [i32; 5])]) -> Result<usize, String> {
    let inv = inverse_gram(&chart.gram)?;
    let parallel = |v: &[Q; 4]| -> Q {
        (0..4)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| v[i].clone() * &v[j] * &inv[i][j] / 4)
            .sum()
    };
    for (_, p) in points {
        let value = |pol: &algebra::Polynomial| -> Q {
            pol.iter()
                .map(|(m, c)| {
                    let mut v = c.clone();
                    for i in 0..5 {
                        for _ in 0..m[i] {
                            v *= p[i];
                        }
                    }
                    v
                })
                .sum()
        };
        let k_shift = chart.longitudinal.each_ref().map(value);
        let k = std::array::from_fn(|i| k_shift[i].clone() - chart.gram[i][3].clone() * 2);
        if Q::from(p[0]) - parallel(&k_shift) != Q::from(p[4]) - parallel(&k) {
            return Err("loop shift changed the evanescent Gram projector".into());
        }
    }
    Ok(points.len())
}
fn promotion_test(
    old: &Frame,
    proper: &Frame,
    mu: &Real,
    weights: [&Complex; 2],
) -> Result<usize, String> {
    for (i, num, den) in [(0, -2, 7), (1, 3, 17)] {
        let eps = Q::from((num, den));
        let value = |n: &Outer| {
            let a = n
                .iter()
                .enumerate()
                .map(|(k, &x)| (k as i64 + 3) * i64::from(x) * (i + 1))
                .sum::<i64>();
            Q::from((a * a + a + 13, (a + 9) * (a + 9) + 1))
        };
        let master_mu: Q = mu.iter().map(|(n, c)| c.at(&eps) * value(n)).sum();
        for j in 0..2 {
            let before: Q = old.iter().map(|(n, w)| w[j].at(&eps) * value(n)).sum();
            let tail: Q = proper.iter().map(|(n, w)| w[j].at(&eps) * value(n)).sum();
            let after = tail
                + weights[0][j].at(&eps) * value(&outer(0))
                + weights[1][j].at(&eps) * &master_mu;
            if before != after {
                return Err(format!(
                    "canonical promotion lost an outer coefficient at {eps}"
                ));
            }
        }
    }
    Ok(4)
}
fn main() -> Result<(), String> {
    let args = std::env::args_os()
        .skip(1)
        .map(PathBuf::from)
        .collect::<Vec<_>>();
    if args.len() < 2 {
        return Err("usage: d0409_e12_bubble weighted-daughters.json output-dir [sector95-seven-corners.json]".into());
    }
    let started = Instant::now();
    let raw = read(&args[0])?;
    let bank: Input = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let vals = bank.event.each_ref().map(|s| algebra::q(s).unwrap());
    let chart = chart95(&vals);
    let mut tests = vec![];
    let assignments = [
        ("37/10", [7, 0, 0, 0, 0]),
        ("29/7", [-2, 3, -5, 11, -7]),
        ("17/5", [13, -1, 7, 4, 5]),
    ];
    let shift_checks = shift_test(&chart, &assignments)?;
    for (d, x) in assignments {
        tests.push(Test::new(algebra::q(d)?, x.map(Q::from), &chart));
    }
    let mut projects = BTreeMap::new();
    let mut frame = Frame::new();
    let mut checks = 0;
    let mut inputs = 0;
    let mut cs = BTreeSet::new();
    for row in bank.terms.into_iter().filter(|r| r.paper_sector == 95) {
        let n = row.powers;
        let caps = [n[4] as i8, n[6] as i8];
        if n[5] != 0 || n[..4] != [1; 4] || n[7] > 0 {
            return Err("bad native 95 indices".into());
        }
        let dirs = [(-n[8]) as u8, (-n[9]) as u8, (-n[10]) as u8, 0];
        let rank = usize::from(dirs.iter().sum::<u8>());
        let tensor = projects
            .entry(caps)
            .or_insert_with(|| Projector::new(caps, &chart))
            .expand(dirs);
        for t in &mut tests {
            let rhs = t.expected(dirs, caps);
            if t.actual(&tensor, rank) != rhs {
                return Err(format!("sector95 exact beta control differs for {n:?}"));
            }
            checks += 1;
        }
        let den = poly::from_strings(&row.denominator)?;
        let weights = [
            Frac::new(poly::from_strings(&row.real_numerator)?, den.clone()),
            Frac::new(poly::from_strings(&row.imaginary_numerator)?, den),
        ];
        let h = (0..rank / 2).map(|j| 2 * j as i32 - 1).collect::<Vec<_>>();
        let d = poly::factors(&h);
        for (mut k, p) in tensor {
            k[0] += n[7] as i8 - 1;
            if unit(k) {
                cs.insert(k[0]);
            }
            addc(
                &mut frame,
                k,
                &weights,
                &Frac::new(poly::affine_d(&p), d.clone()),
            );
        }
        inputs += 1;
    }
    clean(&mut frame);
    let meta = json!({"schema":"pp-tth.d0409.e12-paper95.v1","event":bank.event,"source_blake3":blake3::hash(&raw).to_hex().to_string(),"variable":"epsilon","d":"4-2*epsilon","inputs":inputs,"exact_feynman_parameter_comparisons":checks,"test_d_outer_assignments":assignments,
        "route":"K=k+p1, q=l, A=q^2=D5, B=(q+K)^2=D7, central Y=K^2=D8, spectator ordering D1,D2,D3,D4. The undotted B(1,1;Y) multiplies each outer integral.",
        "full_spectator_c_before_sums":cs,"full_spectator_c_after_sums":frame.keys().filter(|&&n|unit(n)).map(|n|n[0]).collect::<Vec<_>>(),"raw_outer_integrals":frame.len()});
    let mut before = meta.clone();
    before["terms"] = output(&frame);
    write(
        &args[1].join("two-loop-gg-d0409-e12-95-weighted-outer.json"),
        &before,
    )?;
    if let Some(input) = args.get(2) {
        let archive = read(input)?;
        let rules = rule_rows(
            serde_json::from_slice(&archive).map_err(|e| e.to_string())?,
            &bank.event,
        )?;
        let old_basis = substitute(&frame, &rules)?;
        let mut solved = old_basis.clone();
        let full = solved
            .keys()
            .filter(|&&n| unit(n))
            .copied()
            .collect::<Vec<_>>();
        let mu = mu95(&chart, &rules)?;
        let pivot = mu.get(&outer(-1)).ok_or("mu11 does not separate U-1")?;
        let old = solved
            .remove(&outer(-1))
            .ok_or("no full-spectator U-1 physical projection")?;
        let wmu = old.each_ref().map(|w| w.quotient(pivot));
        for (&n, v) in &mu {
            if n != outer(-1) {
                addc(&mut solved, n, &wmu, &v.product(&Frac::q(Q::from(-1))));
            }
        }
        let undot = solved
            .remove(&outer(0))
            .unwrap_or_else(|| [Frac::zero(), Frac::zero()]);
        clean(&mut solved);
        let promotion_checks = promotion_test(&old_basis, &solved, &mu, [&undot, &wmu])?;
        let e3 = poly::Poly::from([Q::new(), Q::new(), Q::new(), Q::from(1)]);
        let canonical78den = Frac::new(poly::mul(&e3, &vec![Q::from(1), Q::from(-2)]), poly::one());
        let canonical79den = Frac::new(e3, poly::one());
        let f78 = undot.each_ref().map(|w| w.quotient(&canonical78den));
        let f79 = wmu.each_ref().map(|w| w.quotient(&canonical79den));
        let mut report = meta;
        report["mu_loop_shift_rational_checks"] = json!(shift_checks);
        report["weighted_basis_change_rational_checks"] = json!(promotion_checks);
        report["outer_recurrence_blake3"] = json!(blake3::hash(&archive).to_hex().to_string());
        report["full_spectators_after_recurrence"] = json!(full);
        report["basis_matching"] = json!(
            "Paper mu11 equals Y minus one quarter (2K.p)^T G_external^{-1}(2K.p), including every proper outer sector. The dot z5 is D7, hence mu11/D7 reduces with (3-d)/Y in the inner bubble."
        );
        report["raw_undotted_corner_coefficient"] = fractions(&undot);
        report["raw_mu11_dot_corner_coefficient"] = fractions(&wmu);
        report["canonical_terms"] = json!([{"T1_row":78,"divide_by":"sqrtC2","coefficient":fractions(&f78)},{"T1_row":79,"divide_by":"sqrtD5","coefficient":fractions(&f79)}]);
        report["unresolved_proper_outer_integrals"] = json!(solved.len());
        report["proper_terms"] = output(&solved);
        write(
            &args[1].join("two-loop-gg-d0409-e12-95-canonical.json"),
            &report,
        )?;
    }
    println!(
        "{}",
        json!({"inputs":inputs,"verified_exact_tensor_moments":checks,"outer_integrals":frame.len(),"central_range":cs,"seconds":started.elapsed().as_secs_f64()})
    );
    Ok(())
}
