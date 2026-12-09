//! Native mask 215 (paper T1 sector 95) of D0937/D0939 and D0496: all-spin exact outer reduction.
//!
//! Reuses, unchanged, the tracked five-invariant S95 bubble fibre (`two_loop_s95_fibre`), the
//! D0409 sector-95 Cayley/mu11 algebra and the archived sector-95 outer recurrence at the
//! identical event. The fibre circuit is rebuilt with the archived binary64 Higgs mass ratio
//! and evaluated exactly over Q(epsilon); a control substitutes the decimal-rational mass ratio.
//!
//! Output for every requested weight column: a file in the D0409 schema
//! `pp-tth.d0409.e12-paper95.v1` holding the T1[78], T1[79] coefficients and every proper outer
//! integral. The shared `d0409_s95_input` ordinary source generator and `d0409_deep` fitter
//! consume the resulting files.
//!
//! See reduction/sector215_upstream/METHOD.md. The archived recurrence must carry the
//! identical event (it is rejected otherwise) and its rows, which equal the fibre's own Cayley rules
//! cell by cell, are the ones substituted.  The outer report additionally lists every structural
//! proper outer label so that labels with zero weight in all columns can be audited downstream.
#![allow(clippy::needless_range_loop)]
#[path = "d0409_bubble/algebra.rs"]
#[allow(dead_code)]
mod algebra;
#[path = "two_loop_s95_fibre/control.rs"]
#[allow(dead_code)]
mod control;
#[path = "two_loop_s95_fibre/corners.rs"]
#[allow(dead_code)]
mod corners;
#[path = "two_loop_s95_fibre/expression.rs"]
#[allow(dead_code)]
mod expression;
#[path = "d0409_bubble/feynman.rs"]
#[allow(dead_code)]
mod feynman;
#[path = "two_loop_s95_fibre/fibre.rs"]
#[allow(dead_code)]
mod fibre;
#[path = "two_loop_s95_fibre/outer.rs"]
#[allow(dead_code)]
mod outer;
#[path = "d0409_outer_weights/poly.rs"]
#[allow(dead_code)]
mod poly;
#[path = "d0409_bubble/project.rs"]
#[allow(dead_code)]
mod project;
#[path = "d0409_e12/s95_promotion.rs"]
mod s95_promotion;
#[path = "d0409_e12/weight.rs"]
#[allow(dead_code)]
mod weight;

use project::{Chart, Outer};
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::time::Instant;
use weight::Frac;

use s95_promotion::{addc, fractions, mu95, outer as outer_c, unit};
type Complex = [Frac; 2];
type Frame = BTreeMap<Outer, Complex>;
type Real = BTreeMap<Outer, Frac>;

fn q(s: &str) -> Result<Q, String> {
    Q::parse(s).map(Q::from).map_err(|e| format!("{s}: {e}"))
}
fn read_json(path: &str) -> Result<Value, String> {
    let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let mut buf = vec![];
    if path.ends_with(".gz") {
        flate2::read::GzDecoder::new(f)
            .read_to_end(&mut buf)
            .map_err(|e| e.to_string())?;
    } else {
        std::io::BufReader::new(f)
            .read_to_end(&mut buf)
            .map_err(|e| e.to_string())?;
    }
    serde_json::from_slice(&buf).map_err(|e| format!("{path}: {e}"))
}
fn write(path: &str, v: &Value) -> Result<(), String> {
    let mut x = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    x.push(b'\n');
    std::fs::write(path, x).map_err(|e| format!("{path}: {e}"))
}
fn strings(v: &Value) -> Result<Vec<String>, String> {
    v.as_array()
        .ok_or("expected array")?
        .iter()
        .map(|x| {
            x.as_str()
                .map(str::to_string)
                .ok_or("expected string".to_string())
        })
        .collect()
}
fn frac_eq(a: &Frac, b: &Frac) -> bool {
    a.n == b.n && a.d == b.d
}

/// Values of the portable fibre circuit over Q(epsilon); kinematics stay exact rationals.
#[derive(Clone)]
enum Val {
    C(Q),
    F(Frac),
}
impl Val {
    fn frac(&self) -> Frac {
        match self {
            Val::C(c) => Frac::q(c.clone()),
            Val::F(f) => f.clone(),
        }
    }
}
fn evaluate_circuit(circuit: &[Value], vars: &[Val]) -> Result<Vec<Val>, String> {
    let mut out: Vec<Val> = Vec::with_capacity(circuit.len());
    for r in circuit {
        let op = r[0].as_str().ok_or("bad op")?;
        let ix = |j: usize| r[j].as_u64().unwrap() as usize;
        let v = match op {
            "Q" => Val::C(q(r[1].as_str().ok_or("bad Q")?)?),
            "var" => vars[ix(1)].clone(),
            "+" => match (&out[ix(1)], &out[ix(2)]) {
                (Val::C(a), Val::C(b)) => Val::C(Q::from(a + b)),
                (a, b) => Val::F(a.frac().plus(&b.frac())),
            },
            "*" => match (&out[ix(1)], &out[ix(2)]) {
                (Val::C(a), Val::C(b)) => Val::C(Q::from(a * b)),
                (Val::C(a), Val::F(b)) | (Val::F(b), Val::C(a)) => {
                    if *a == 0 {
                        Val::C(Q::new())
                    } else {
                        Val::F(Frac {
                            n: b.n.iter().map(|x| x.clone() * a).collect(),
                            d: b.d.clone(),
                        })
                    }
                }
                (Val::F(a), Val::F(b)) => Val::F(a.product(b)),
            },
            "neg" => match &out[ix(1)] {
                Val::C(a) => Val::C(-a.clone()),
                Val::F(a) => Val::F(Frac {
                    n: a.n.iter().map(|x| -x.clone()).collect(),
                    d: a.d.clone(),
                }),
            },
            "inv" => match &out[ix(1)] {
                Val::C(a) => {
                    if *a == 0 {
                        return Err("singular kinematic pivot".into());
                    }
                    Val::C(a.clone().recip())
                }
                Val::F(a) => {
                    if a.is_zero() {
                        return Err("identically vanishing regulator pivot".into());
                    }
                    Val::F(Frac::one().quotient(a))
                }
            },
            _ => return Err(format!("unknown op {op}")),
        };
        out.push(v);
    }
    Ok(out)
}

// ---- D0409 sector-95 algebra (verbatim logic of reduction/examples/d0409_e12_bubble.rs) ----
fn rule_rows(table: &Value, event: &[String]) -> Result<BTreeMap<Outer, Real>, String> {
    if strings(&table["event"]["coordinates"])? != event {
        return Err("sector 95 outer archive needs the original event".into());
    }
    let e = q(table["regulator"].as_str().ok_or("regulator")?)?;
    let mut result = BTreeMap::new();
    for r in table["rows"].as_array().ok_or("rows")? {
        let target: Outer =
            serde_json::from_value(r["target"].clone()).map_err(|e| e.to_string())?;
        let mut values = Real::new();
        for v in r["terms"].as_array().ok_or("terms")? {
            let p: Outer =
                serde_json::from_value(v["powers"].clone()).map_err(|e| e.to_string())?;
            let c = Frac::new(
                poly::from_strings(&strings(&v["numerator"])?)?,
                poly::from_strings(&strings(&v["denominator"])?)?,
            );
            if c.at(&e) != q(v["value_at_regulator"].as_str().ok_or("value")?)? {
                return Err("outer rule regulator check failed".into());
            }
            if unit(p) && ![-1, 0].contains(&p[0]) {
                return Err("unresolved outer pivot".into());
            }
            if values.insert(p, c).is_some() {
                return Err("duplicate outer term".into());
            }
        }
        result.insert(target, values);
    }
    Ok(result)
}

/// Contract one column: C_k = sum_w W_w M_{w,k} with a common denominator, normalized once.
fn contract(
    column: &Value,
    words: usize,
    scaled: &[BTreeMap<Outer, poly::Poly>],
    common: &poly::Poly,
) -> Result<Frame, String> {
    let mut num: BTreeMap<Outer, [poly::Poly; 2]> = BTreeMap::new();
    let mut dens: Option<poly::Poly> = None;
    let mut parsed = vec![];
    for t in column["terms"].as_array().ok_or("terms")? {
        let k = t[0].as_u64().ok_or("word index")? as usize;
        if k >= words {
            return Err("word index out of range".into());
        }
        let mut pair = vec![];
        for j in 0..2 {
            let n = poly::from_strings(&strings(&t[1][j][0])?)?;
            let d = poly::from_strings(&strings(&t[1][j][1])?)?;
            pair.push((n, d));
        }
        parsed.push((k, pair));
    }
    // The exporter writes every nonzero weight over den_w * envelope; bring all to one envelope.
    for (_, pair) in &parsed {
        for (n, d) in pair {
            if n.is_empty() {
                continue;
            }
            let monic: Vec<Q> = d.iter().map(|x| x.clone() / d.last().unwrap()).collect();
            match &dens {
                None => dens = Some(monic),
                Some(e) if *e != monic => return Err("weights do not share the envelope".into()),
                _ => {}
            }
        }
    }
    let env = dens.unwrap_or_else(poly::one);
    for (k, pair) in parsed {
        for (j, (n, d)) in pair.into_iter().enumerate() {
            if n.is_empty() {
                continue;
            }
            let lead = d.last().unwrap().clone();
            let nn: poly::Poly = n.into_iter().map(|x| x / &lead).collect();
            for (o, p) in &scaled[k] {
                let e = num.entry(*o).or_insert_with(|| [vec![], vec![]]);
                poly::add(&mut e[j], &poly::mul(&nn, p));
            }
        }
    }
    let den = poly::mul(&env, common);
    let mut frame = Frame::new();
    for (o, [a, b]) in num {
        let fa = if a.is_empty() {
            Frac::zero()
        } else {
            Frac::new(a, den.clone())
        };
        let fb = if b.is_empty() {
            Frac::zero()
        } else {
            Frac::new(b, den.clone())
        };
        if !fa.is_zero() || !fb.is_zero() {
            frame.insert(o, [fa, fb]);
        }
    }
    Ok(frame)
}

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() < 4 {
        return Err("usage: s215-outer weights.json archived-recurrence.json.gz out-dir columns(e.g. total:16,induced:16) [check-eps]".into());
    }
    let t0 = Instant::now();
    let input = read_json(&a[0])?;
    let archive = read_json(&a[1])?;
    let outdir = &a[2];
    let wanted: Vec<(String, usize)> = a[3]
        .split(',')
        .map(|s| {
            let (c, i) = s.split_once(':').ok_or("class:index")?;
            Ok((
                c.to_string(),
                i.parse::<usize>().map_err(|e| e.to_string())?,
            ))
        })
        .collect::<Result<_, String>>()?;
    let event = strings(&input["event"])?;
    let ev: [Q; 6] = event
        .iter()
        .map(|s| q(s))
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected six event coordinates")?;
    let words: Vec<[i16; 11]> =
        serde_json::from_value(input["words"].clone()).map_err(|e| e.to_string())?;
    let read_s = t0.elapsed().as_secs_f64();

    // 1. Symbolic fibre at the archived Higgs mass ratio.
    let t = Instant::now();
    // Mutation controls: SECTOR215_MUTATE=mass instead uses the decimal-rational mass ratio,
    // SECTOR215_MUTATE=swap exchanges the two massive spectators T1<->T2 before the archive comparison.
    let mutate = std::env::var("SECTOR215_MUTATE").unwrap_or_default();
    let h = if mutate == "mass" {
        Q::from((1_562_500, 3_003_289))
    } else {
        ev[0].clone()
    };
    let mut f = fibre::Fibre::new(h);
    let rows: Vec<outer::Poly> = words
        .iter()
        .map(|n| f.reduce(n))
        .collect::<Result<_, _>>()?;
    let corners: BTreeSet<i8> = rows
        .iter()
        .flat_map(|r| r.keys())
        .filter(|n| n[1..] == [1; 4])
        .map(|n| n[0])
        .collect();
    let lo = *corners.first().ok_or("empty set of full-spectator corners")?;
    let hi = *corners.last().ok_or("empty set of full-spectator corners")?;
    let rules = corners::rules(&mut f, lo, hi)?;
    let symbolic_s = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let (circuit, lookup) = f.arena.portable(
        rows.iter()
            .chain(rules.values())
            .flat_map(|r| r.values().copied()),
    );
    let mut vars = vec![Val::F(Frac::new(
        vec![Q::from(4), Q::from(-2)],
        poly::one(),
    ))];
    vars.extend(ev[1..].iter().map(|x| Val::C(x.clone())));
    let values = evaluate_circuit(&circuit, &vars)?;
    let circuit_s = t.elapsed().as_secs_f64();
    let fr = |e: &usize| values[lookup[e]].frac();
    let m_rows: Vec<BTreeMap<Outer, Frac>> = rows
        .iter()
        .map(|r| {
            r.iter()
                .map(|(k, e)| (*k, fr(e)))
                .filter(|(_, v)| !v.is_zero())
                .collect()
        })
        .collect();
    let swap = |k: &Outer| -> Outer {
        if mutate == "swap" {
            [k[0], k[2], k[1], k[3], k[4]]
        } else {
            *k
        }
    };
    let fibre_rules: BTreeMap<Outer, Real> = rules
        .iter()
        .map(|(c, r)| {
            (
                outer_c(*c),
                r.iter()
                    .map(|(k, e)| (swap(k), fr(e)))
                    .filter(|(_, v)| !v.is_zero())
                    .collect(),
            )
        })
        .collect();

    // 1b. Independent transverse projector and full-space beta moments (tracked control.rs) at the
    // archived mass, for every one of the physical words, at two rational dimensions.
    let t = Instant::now();
    let mut independent_cells = 0usize;
    for (dn, dd, outer_vals) in [
        (37, 10, [13, 17, 29, 31, 43]),
        (29, 7, [19, 23, 37, 41, 53]),
    ] {
        let d = Q::from((dn, dd));
        let eps = (Q::from(4) - d.clone()) / 2;
        let outer_q = outer_vals.map(|v| Q::from((v, 11)));
        let mut checker = control::Checker::new(ev.clone(), d.clone(), outer_q);
        for (n, m) in words.iter().zip(&m_rows) {
            let expected = checker.row(n)?;
            let actual: BTreeMap<Outer, Q> = m
                .iter()
                .map(|(k, v)| (*k, v.at(&eps)))
                .filter(|(_, v)| *v != 0)
                .collect();
            if actual != expected {
                return Err(format!(
                    "independent transverse projector differs for {n:?} at D={d}"
                ));
            }
            if checker.at_outer(&expected) != checker.beta_value(*n) {
                return Err(format!(
                    "independent beta moments differ for {n:?} at D={d}"
                ));
            }
            independent_cells += expected.len();
        }
    }
    let independent_s = t.elapsed().as_secs_f64();
    // 2. Independent recurrence: the archived D0409 sector-95 rows at the identical event.
    let archived = rule_rows(&archive, &event)?;
    let mut rule_cells = 0;
    for (c, r) in &fibre_rules {
        let Some(old) = archived.get(c) else {
            if c[0] == -1 || c[0] == 0 {
                continue; // basis elements map to themselves
            }
            return Err(format!("archived recurrence lacks corner {c:?}"));
        };
        if old.len() != r.len()
            || old
                .iter()
                .any(|(k, v)| r.get(k).is_none_or(|w| !frac_eq(v, w)))
        {
            return Err(format!(
                "nonplanar fibre and archived D0409 recurrences differ at {c:?}"
            ));
        }
        rule_cells += r.len();
    }
    let used_rules: BTreeMap<Outer, Real> = archived.clone();

    // 3. Common denominator of the fibre matrix (product of linear regulator factors).
    let t = Instant::now();
    let mut common = poly::one();
    for r in &m_rows {
        for v in r.values() {
            if v.d.len() > 1 {
                common = poly::lcm(&common, &v.d)?;
            }
        }
    }
    let scaled: Vec<BTreeMap<Outer, poly::Poly>> = m_rows
        .iter()
        .map(|r| {
            r.iter()
                .map(|(k, v)| Ok((*k, poly::mul(&v.n, &poly::exact(&common, &v.d)?))))
                .collect::<Result<_, String>>()
        })
        .collect::<Result<_, String>>()?;
    let lcm_s = t.elapsed().as_secs_f64();

    // 4. mu11 basis change (shared by every column).
    let chart = control::chart95(&ev);
    let mu = mu95(&chart, &used_rules)?;
    let pivot = mu
        .get(&outer_c(-1))
        .ok_or("mu11 does not separate U-1")?
        .clone();

    // 5. Columns.
    let columns = input["columns"].as_array().ok_or("columns")?;
    let mut outputs = vec![];
    let mut union = BTreeSet::new();
    let mut timing = vec![];
    for (cls, idx) in &wanted {
        let t = Instant::now();
        let col = columns
            .iter()
            .find(|c| c["class"] == cls.as_str() && c["index"] == *idx)
            .ok_or_else(|| format!("no column {cls}:{idx}"))?;
        let frame = contract(col, words.len(), &scaled, &common)?;
        let tc = t.elapsed().as_secs_f64();
        // substitute the seven full-spectator corners
        let mut solved = Frame::new();
        for (&n, w) in &frame {
            if unit(n) && ![-1, 0].contains(&n[0]) {
                for (&k, fq) in used_rules.get(&n).ok_or_else(|| format!("no rule {n:?}"))? {
                    addc(&mut solved, k, w, fq);
                }
            } else if unit(n) {
                addc(&mut solved, n, w, &Frac::one());
            } else {
                let row = solved
                    .entry(n)
                    .or_insert_with(|| [Frac::zero(), Frac::zero()]);
                for j in 0..2 {
                    row[j] = if row[j].is_zero() {
                        w[j].clone()
                    } else {
                        row[j].plus(&w[j])
                    };
                }
            }
        }
        solved.retain(|_, w| w.iter().any(|x| !x.is_zero()));
        let old = solved
            .remove(&outer_c(-1))
            .unwrap_or_else(|| [Frac::zero(), Frac::zero()]);
        let wmu = old.each_ref().map(|w| w.quotient(&pivot));
        for (&n, v) in &mu {
            if n != outer_c(-1) {
                addc(&mut solved, n, &wmu, &v.product(&Frac::q(Q::from(-1))));
            }
        }
        let undot = solved
            .remove(&outer_c(0))
            .unwrap_or_else(|| [Frac::zero(), Frac::zero()]);
        solved.retain(|_, w| w.iter().any(|x| !x.is_zero()));
        if solved.keys().any(|k| unit(*k)) {
            return Err("full-spectator corner survived".into());
        }
        // promotion check at two regulators with random outer values (as in d0409_e12_bubble)
        for (i, num, den) in [(0i64, -2, 7), (1, 3, 17)] {
            let eps = Q::from((num, den));
            let value = |n: &Outer| {
                let a = n
                    .iter()
                    .enumerate()
                    .map(|(k, &x)| (k as i64 + 3) * i64::from(x) * (i + 1))
                    .sum::<i64>();
                Q::from((a * a + a + 13, (a + 9) * (a + 9) + 1))
            };
            let full = |n: &Outer| -> Q {
                if unit(*n) && ![-1, 0].contains(&n[0]) {
                    used_rules[n]
                        .iter()
                        .map(|(k, c)| c.at(&eps) * value(k))
                        .sum()
                } else {
                    value(n)
                }
            };
            let master_mu: Q = mu.iter().map(|(n, c)| c.at(&eps) * value(n)).sum();
            for j in 0..2 {
                let before: Q = frame.iter().map(|(n, w)| w[j].at(&eps) * full(n)).sum();
                let tail: Q = solved.iter().map(|(n, w)| w[j].at(&eps) * value(n)).sum();
                let after =
                    tail + undot[j].at(&eps) * value(&outer_c(0)) + wmu[j].at(&eps) * &master_mu;
                if before != after {
                    return Err(format!("canonical promotion lost a coefficient at {eps}"));
                }
            }
        }
        let e3: poly::Poly = vec![Q::new(), Q::new(), Q::new(), Q::from(1)];
        let c78 = Frac::new(poly::mul(&e3, &vec![Q::from(1), Q::from(-2)]), poly::one());
        let c79 = Frac::new(e3, poly::one());
        let f78 = undot.each_ref().map(|w| w.quotient(&c78));
        let f79 = wmu.each_ref().map(|w| w.quotient(&c79));
        union.extend(solved.keys().copied());
        timing.push(json!({"column":format!("{cls}:{idx}"),"contraction_seconds":tc,"total_seconds":t.elapsed().as_secs_f64(),"proper":solved.len()}));
        outputs.push((
            cls.clone(),
            *idx,
            col["name"].clone(),
            frame.len(),
            undot,
            wmu,
            f78,
            f79,
            solved,
        ));
    }
    for (cls, idx, name, raw, undot, wmu, f78, f79, solved) in outputs {
        let zero = [Frac::zero(), Frac::zero()];
        let proper: Vec<Value> = union
            .iter()
            .map(|n| json!({"powers":n,"coefficient":fractions(solved.get(n).unwrap_or(&zero))}))
            .collect();
        let doc = json!({
            "schema":"pp-tth.d0409.e12-paper95.v1",
            "event":event,
            "variable":"epsilon","d":"4-2*epsilon",
            "source":"native mask 215 of the nonplanar gg family (paper T1 sector 95 after top exchange), all-spin weights",
            "flavour":input["flavour"],"class":cls,"column_index":idx,"column_name":name,
            "route":"K=p1-l (nonplanar) = k+p1 (D0409); A=D5, B=D3 (nonplanar) are the massless bubble; spectators (T1..T4)=(D7,D8,D1,D2) nonplanar = (D1..D4) D0409. The undotted B(1,1;K^2) multiplies each outer integral.",
            "raw_outer_integrals_before_corners":raw,
            "raw_undotted_corner_coefficient":fractions(&undot),
            "raw_mu11_dot_corner_coefficient":fractions(&wmu),
            "canonical_terms":[{"T1_row":78,"divide_by":"sqrtC2","coefficient":fractions(&f78)},{"T1_row":79,"divide_by":"sqrtD5","coefficient":fractions(&f79)}],
            "unresolved_proper_outer_integrals":solved.len(),
            "proper_union_size":union.len(),
            "proper_terms":proper
        });
        write(&format!("{outdir}/canonical-{cls}-{idx}.json"), &doc)?;
    }
    let mut structural: BTreeSet<Outer> = m_rows.iter().flat_map(|r| r.keys().copied()).collect();
    for r in used_rules.values() {
        structural.extend(r.keys().copied());
    }
    let structural_proper = structural.iter().filter(|k| !unit(**k)).count();
    let symbolic_union: BTreeSet<Outer> = rows
        .iter()
        .flat_map(|r| r.keys().copied())
        .chain(rules.values().flat_map(|r| r.keys().copied()))
        .filter(|k| !unit(*k))
        .collect();
    let report = json!({
        "structural_proper_labels_nonzero_at_archived_event":structural_proper,
        "structural_proper_labels":structural.iter().filter(|k| !unit(**k)).collect::<Vec<_>>(),
        "symbolic_proper_labels_of_fibre_and_corner_rows":symbolic_union.len(),
        "words":words.len(),"full_spectator_c_range":[lo,hi],
        "fibre_vs_archived_recurrence_exact_cells":rule_cells,
        "independent_projector_and_beta_cells_two_dimensions":independent_cells,
        "circuit_nodes":circuit.len(),"common_regulator_denominator_degree":common.len()-1,
        "common_regulator_denominator":poly::text(&common),
        "proper_union":union.len(),
        "seconds":{"read":read_s,"symbolic_fibre":symbolic_s,"circuit_over_Q_eps":circuit_s,"independent_tensor_checks":independent_s,"common_denominator":lcm_s,"columns":timing,"total":t0.elapsed().as_secs_f64()}
    });
    write(&format!("{outdir}/outer-report.json"), &report)?;
    println!("{}", report);
    Ok(())
}
