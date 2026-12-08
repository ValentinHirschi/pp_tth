//! Native D0409/D0410 words that cancel e10 but keep the light bubble e9,e11 (paper T1 sector-95
//! routing after the top exchange). The massless bubble D5=l^2, D7=(l+K)^2 with K=k+p1 is
//! integrated with its l-tensor numerator. A native D6=(l+p1)^2 numerator power becomes
//! (+2l.p1)^m because every A=D5 term is a scaleless one-line integral. Every native outer power
//! on e5,e6,e7,e8 is retained and e12=K^2 becomes the central power of the bubble scale Y.
//! Full-spectator outer integrals are resolved by the archived exact sector-95 Cayley recurrence
//! and promoted to the published canonical directions T1[78], T1[79], exactly as the edge-12 face.
//! Pure rational arithmetic; no Symbolica session.
#[path = "d0409_bubble/algebra.rs"]
#[allow(dead_code)]
mod algebra;
#[path = "d0409_bubble/feynman.rs"]
#[allow(dead_code)]
mod feynman;
#[path = "d0409_outer_weights/poly.rs"]
#[allow(dead_code)]
mod poly;
#[path = "d0409_bubble/project.rs"]
#[allow(dead_code)]
mod project;
#[path = "d0409_e12/weight.rs"]
#[allow(dead_code)]
mod weight;
use feynman::Test;
use project::{Chart, Directions, Outer, Projector};
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
    path::Path,
    time::Instant,
};
use weight::Frac;

type Powers = [i16; 11];
type Complex = [Frac; 2];
type Frame = BTreeMap<Outer, Complex>;
type Real = BTreeMap<Outer, Frac>;
const CLASS: &str = "open_e10_cancelled_light_bubble_e9_e11";
const D0409: &str = "03d24d5e579365973675dfdb14728450";
const D0410: &str = "09d61eb8e4f5d5d7225f895b9c4d5ddc";

#[derive(Deserialize)]
struct Numerator {
    native_id: String,
    exact_kinematic_chart: [String; 6],
    helicity_index: u64,
    ordered_colour_index: u64,
    physical_edge_order: Vec<u64>,
    rows: Vec<Row>,
}
#[derive(Deserialize)]
struct Row {
    powers: Powers,
    epsilon_coefficients: Vec<[f64; 2]>,
    epsilon_coefficients_low: Vec<[f64; 2]>,
}
#[derive(Deserialize)]
struct Scaleless {
    native_words: usize,
    scaleless_sector_certificates: Vec<Certificate>,
}
#[derive(Deserialize)]
struct Certificate {
    native_edges: Vec<u16>,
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

fn read(path: &str) -> Result<Vec<u8>, String> {
    let raw = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    if path.ends_with(".gz") {
        let mut out = vec![];
        flate2::read::GzDecoder::new(&raw[..])
            .read_to_end(&mut out)
            .map_err(|e| e.to_string())?;
        Ok(out)
    } else {
        Ok(raw)
    }
}
fn write(dir: &Path, name: &str, v: &Value) -> Result<(), String> {
    let mut b = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(dir.join(name), b).map_err(|e| e.to_string())
}
fn edges(p: &Powers) -> Vec<u16> {
    (0..8).filter(|&i| p[i] > 0).map(|i| i as u16 + 5).collect()
}
/// Same disjoint partition of all native words as the precursor census.
fn class(p: &Powers, zero: &BTreeSet<Vec<u16>>) -> &'static str {
    let e = edges(p);
    let faces = [
        vec![5, 6, 7, 8, 9, 10, 11, 12],
        vec![5, 6, 7, 8, 10, 11, 12],
        vec![5, 6, 7, 8, 9, 10, 11],
    ];
    if faces.contains(&e) {
        return "committed_e9_e12_faces";
    }
    if zero.contains(&e) {
        return "scaleless";
    }
    match (p[4] > 0, p[5] > 0, p[6] > 0) {
        (false, true, true) => "selected_e9_cancelled_light_bubble_e10_e11",
        (true, true, true) => "open_full_light_triangle_e9_e10_e11",
        (true, false, true) => CLASS,
        _ => "unexpected",
    }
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
/// Exact complex numerator polynomial in epsilon: the binary64 high words, or the low words.
fn weight(r: &Row, low: bool) -> Result<Complex, String> {
    let mut out = [vec![], vec![]];
    let rows = if low {
        &r.epsilon_coefficients_low
    } else {
        &r.epsilon_coefficients
    };
    if r.epsilon_coefficients.len() != r.epsilon_coefficients_low.len() {
        return Err("high/low numerator lengths differ".into());
    }
    for c in rows {
        for j in 0..2 {
            out[j].push(Q::from_f64(c[j]).ok_or("non-finite numerator")?);
        }
    }
    Ok(out.map(|p| Frac::new(poly::trim(p), poly::one())))
}
/// Bubble momentum K=k+p1, Y=K^2=D8, spectators (D1,D2,D3,D4); 2K.e_i with e=(p2,t,tbar,p1).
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
/// Independent rational check of the chart: 2K.e_i from explicit momenta in the Gram basis.
/// With k = sum x_j e_j + transverse, D-forms must reproduce the longitudinal polynomials.
fn chart_test(chart: &Chart, values: &[Q; 6]) -> Result<usize, String> {
    let [_, s, t13, t14, _, _] = values;
    let g = &chart.gram;
    let mut n = 0;
    for x in [[1, -2, 3, 5], [-7, 4, 0, 2], [3, 3, -1, -6]] {
        let x = x.map(Q::from);
        let kk_perp = Q::from(5);
        // k.e_i
        let ke: [Q; 4] = std::array::from_fn(|i| (0..4).map(|j| x[j].clone() * &g[i][j]).sum());
        let k2: Q = (0..4).map(|i| x[i].clone() * &ke[i]).sum::<Q>() + &kk_perp;
        let (p2, t, tb, p1) = (0, 1, 2, 3);
        let dot = |a: usize, b: usize| g[a][b].clone();
        // native lines with masses: D1=(k+p1+p2-tbar)^2-1, D2=(k+t)^2-1, D3=(k+p1+p2)^2, D4=k^2, D8=(k+p1)^2.
        let d4: Q = k2.clone();
        let d8: Q = k2.clone() + ke[p1].clone() * 2;
        let d3: Q = d8.clone() + ke[p2].clone() * 2 + dot(p1, p2) * 2;
        let d2: Q = k2.clone() + ke[t].clone() * 2;
        let d1: Q = d3.clone() - (ke[tb].clone() + dot(p1, tb) + dot(p2, tb)) * 2;
        let pt = [d8.clone(), d1, d2, d3, d4];
        let ev = |pol: &algebra::Polynomial| -> Q {
            pol.iter()
                .map(|(m, c)| {
                    let mut v = c.clone();
                    for i in 0..5 {
                        for _ in 0..m[i] {
                            v *= &pt[i];
                        }
                    }
                    v
                })
                .sum()
        };
        for i in 0..4 {
            let want: Q = (ke[i].clone() + dot(p1, i)) * 2;
            if ev(&chart.longitudinal[i]) != want {
                return Err(format!("sector-95 longitudinal form {i} differs"));
            }
            n += 1;
        }
        // On-shell and invariant consistency of the Gram matrix itself.
        if dot(p1, p1) != 0 || dot(p2, p2) != 0 || dot(t, t) != 1 || dot(tb, tb) != 1 {
            return Err("external masses in Gram".into());
        }
        if dot(p1, p2) * 2 != *s
            || Q::from(1) - dot(p1, t) * 2 != *t13
            || Q::from(1) - dot(p1, tb) * 2 != *t14
        {
            return Err("Gram invariants differ from the chart".into());
        }
    }
    Ok(n)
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
/// Exact scalar representation of paper mu11 divided by native D7 in the undotted corner.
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
        let coeff = Frac::new(vec![-q.clone(), q * 2], poly::one());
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
fn promotion_test(
    old: &Frame,
    proper: &Frame,
    mu: &Real,
    weights: [&Complex; 2],
) -> Result<usize, String> {
    for (i, num, den) in [(0, -2, 7), (1, 3, 17), (2, 5, 23)] {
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
    Ok(6)
}
struct Lane {
    name: &'static str,
    low: bool,
    subset: bool,
    flipped: bool,
    frame: Frame,
    words: usize,
}
fn main() -> Result<(), String> {
    let mut a = std::env::args().skip(1).collect::<Vec<_>>();
    let mut chart_override = None;
    if let Some(i) = a.iter().position(|s| s == "--chart") {
        chart_override = Some(
            a.get(i + 1)
                .ok_or("--chart needs h,s,t13,t14,t23,t24")?
                .split(',')
                .map(String::from)
                .collect::<Vec<_>>(),
        );
        a.drain(i..i + 2);
    }
    if !(3..=4).contains(&a.len()) {
        return Err("usage: d0409_e10_bubble uncut-scalar-numerator.json.gz scaleless-sectors.json out-dir [sector95-recurrence.json.gz] [--chart h,s,t13,t14,t23,t24]".into());
    }
    let begin = Instant::now();
    let raw = read(&a[0])?;
    let num: Numerator = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let zero_raw = read(&a[1])?;
    let sc: Scaleless = serde_json::from_slice(&zero_raw).map_err(|e| e.to_string())?;
    // D0410 reverses the light triangle; its archived words already use the D0409 chart.
    if !matches!(num.native_id.as_str(), D0409 | D0410)
        || num.physical_edge_order != (5..=12).collect::<Vec<_>>()
        || sc.native_words != num.rows.len()
    {
        return Err("unexpected D0409 numerator or census".into());
    }
    let zero = sc
        .scaleless_sector_certificates
        .iter()
        .map(|c| c.native_edges.clone())
        .collect::<BTreeSet<_>>();
    let dir = Path::new(&a[2]);
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let event: [String; 6] = match &chart_override {
        Some(v) => v
            .clone()
            .try_into()
            .map_err(|_| "six chart coordinates required")?,
        None => num.exact_kinematic_chart.clone(),
    };
    // Census over all native words.
    let mut census = BTreeMap::<&str, (usize, BTreeSet<Vec<u16>>)>::new();
    let mut seen = BTreeSet::new();
    for r in &num.rows {
        if !seen.insert(r.powers) || r.powers[8..].iter().any(|&z| z > 0) {
            return Err("duplicate or non-polynomial native word".into());
        }
        let e = census.entry(class(&r.powers, &zero)).or_default();
        e.0 += 1;
        e.1.insert(edges(&r.powers));
    }
    if census.contains_key("unexpected") {
        return Err("a native word fits no class".into());
    }
    let selected = num
        .rows
        .iter()
        .filter(|r| class(&r.powers, &zero) == CLASS)
        .collect::<Vec<_>>();
    let census_seconds = begin.elapsed().as_secs_f64();
    let ev: [Q; 6] = event
        .iter()
        .map(|s| algebra::q(s))
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "six invariants")?;
    let chart = chart95(&ev);
    let chart_checks = chart_test(&chart, &ev)?;
    let mut projector = Projector::new([1, 1], &chart);
    let specifications = [
        ("37/10", [7, 0, 0, 0, 0]),
        ("29/7", [-2, 3, -5, 11, -7]),
        ("17/5", [13, -1, 7, 4, 5]),
    ];
    let mut tests = specifications
        .iter()
        .map(|(d, pt)| Ok(Test::new(algebra::q(d)?, pt.map(Q::from), &chart)))
        .collect::<Result<Vec<_>, String>>()?;
    let mut lanes = [
        ("all", false, false, false),
        ("low_words", true, false, false),
        ("subset_ordinary", false, true, false),
        ("subset_control_flipped_D6", false, true, true),
    ]
    .map(|(name, low, subset, flipped)| Lane {
        name,
        low,
        subset,
        flipped,
        frame: Frame::new(),
        words: 0,
    });
    let mut direct = BTreeMap::<Powers, Complex>::new();
    let (mut checks, mut outer_terms, mut max_rank) = (0, 0, 0);
    let mut sector_words = BTreeMap::<Vec<u16>, usize>::new();
    let mut d6_words = BTreeMap::<i16, usize>::new();
    let mut e12_words = BTreeMap::<i16, usize>::new();
    let (mut projection_seconds, mut check_seconds) = (0., 0.);
    for r in &selected {
        let p = r.powers;
        if p[4] != 1 || p[6] != 1 || p[5] > 0 || (0..4).chain([7]).any(|i| p[i] > 1) {
            return Err(format!("expected undotted e9,e11, no e10 line and undotted outer: {p:?}"));
        }
        *sector_words.entry(edges(&p)).or_default() += 1;
        *d6_words.entry(-p[5]).or_default() += 1;
        *e12_words.entry(p[7]).or_default() += 1;
        let m = -p[5];
        let ns: Directions = [-p[8], -p[9], -p[10], m].map(|v| v as u8);
        let rank = ns.iter().map(|&v| usize::from(v)).sum::<usize>();
        max_rank = max_rank.max(rank);
        let t = Instant::now();
        let expanded = projector.expand(ns);
        projection_seconds += t.elapsed().as_secs_f64();
        let t = Instant::now();
        for test in tests.iter_mut() {
            if test.actual(&expanded, rank) != test.expected(ns, [1, 1]) {
                return Err(format!("Feynman-parameter check failed for {p:?}"));
            }
            checks += 1;
        }
        check_seconds += t.elapsed().as_secs_f64();
        // Outer key [Y=e12, D1, D2, D3, D4]; native powers below one lower the expansion keys.
        let shift = [p[7], p[0], p[1], p[2], p[3]].map(|n| (n - 1) as i8);
        let proper_direct = p[7] <= 0 && (0..4).any(|i| p[i] <= 0);
        let h = (0..rank / 2).map(|j| 2 * j as i32 - 1).collect::<Vec<_>>();
        let den = poly::factors(&h);
        if proper_direct {
            direct.insert(p, weight(r, false)?);
        }
        for lane in lanes.iter_mut() {
            if lane.subset && !proper_direct {
                continue;
            }
            lane.words += 1;
            let w = weight(r, lane.low)?;
            let s = if lane.flipped && m % 2 == 1 { -1 } else { 1 };
            for (k, d_poly) in &expanded {
                let key: Outer = std::array::from_fn(|i| k[i] + shift[i]);
                let num = poly::affine_d(&d_poly.iter().map(|c| c.clone() * s).collect::<Vec<_>>());
                addc(&mut lane.frame, key, &w, &Frac::new(num, den.clone()));
                if lane.name == "all" {
                    outer_terms += 1;
                }
            }
        }
    }
    let rules = match a.get(3) {
        Some(path) if chart_override.is_none() => {
            let archive = read(path)?;
            Some((
                rule_rows(
                    serde_json::from_slice(&archive).map_err(|e| e.to_string())?,
                    &event,
                )?,
                blake3::hash(&archive).to_hex().to_string(),
            ))
        }
        _ => None,
    };
    let mut lane_report = vec![];
    let numerator_hash = blake3::hash(&raw).to_hex().to_string();
    for lane in lanes.iter_mut() {
        clean(&mut lane.frame);
        let cs = lane
            .frame
            .keys()
            .filter(|&&n| unit(n))
            .map(|n| n[0])
            .collect::<Vec<_>>();
        let mut obj = json!({"schema":"pp-tth.d0409.e12-paper95.v1","adapter_note":"Same schema as the edge-12 sector-95 projection so that d0409_s95_input and d0409_e12_value consume it unchanged; the content is the e10-cancelled e9,e11 light-bubble class.",
            "class":CLASS,"lane":lane.name,"graph":D0409,"numerator_graph":num.native_id,"event":event,"helicity_index":num.helicity_index,"ordered_colour":num.ordered_colour_index,
            "numerator_blake3":numerator_hash,"numerator_words":if lane.low {"binary64 low words of the stored double-double numerator only"} else {"binary64 high words (stored archived numerator)"},
            "control":lane.flipped,"selected_words":lane.words,"variable":"epsilon","d":"4-2*epsilon",
            "route":"K=k+p1, A=l^2=D5, B=(l+K)^2=D7, central Y=K^2=D8, spectators D1,D2,D3,D4. D6=A+2l.p1 so D6^m -> (+2l.p1)^m. The undotted B(1,1;Y) multiplies each outer integral.",
            "full_spectator_c_before_recurrence":cs,"raw_outer_integrals":lane.frame.len()});
        let mut proper = lane.frame.clone();
        let mut canonical = vec![];
        if !cs.is_empty() {
            let Some((rules, hash)) = &rules else {
                // No exact sector-95 recurrence at this chart: the lane is not written, so no
                // incomplete source can be mistaken for a physical one.
                lane_report.push(json!({"lane":lane.name,"words":lane.words,"raw_outer_words":lane.frame.len(),"full_spectator_c":cs,
                    "not_written":"full-spectator outer integrals need the sector-95 recurrence, archived only at the original event"}));
                continue;
            };
            let old_basis = substitute(&lane.frame, rules)?;
            let mut solved = old_basis.clone();
            let mu = mu95(&chart, rules)?;
            let pivot = mu.get(&outer(-1)).ok_or("mu11 does not separate U-1")?;
            let old = solved
                .remove(&outer(-1))
                .unwrap_or_else(|| [Frac::zero(), Frac::zero()]);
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
            let c78 = Frac::new(poly::mul(&e3, &vec![Q::from(1), Q::from(-2)]), poly::one());
            let c79 = Frac::new(e3, poly::one());
            let f78 = undot.each_ref().map(|w| w.quotient(&c78));
            let f79 = wmu.each_ref().map(|w| w.quotient(&c79));
            obj["outer_recurrence_blake3"] = json!(hash);
            obj["weighted_basis_change_rational_checks"] = json!(promotion_checks);
            obj["raw_undotted_corner_coefficient"] = fractions(&undot);
            obj["raw_mu11_dot_corner_coefficient"] = fractions(&wmu);
            obj["basis_matching"] = json!("Paper mu11 equals Y minus one quarter (2K.p)^T G_external^{-1}(2K.p), including every proper outer sector. The dot z5 is D7, hence mu11/D7 reduces with (3-d)/Y in the inner bubble.");
            canonical = vec![
                json!({"T1_row":78,"divide_by":"sqrtC2","coefficient":fractions(&f78)}),
                json!({"T1_row":79,"divide_by":"sqrtD5","coefficient":fractions(&f79)}),
            ];
            proper = solved;
        }
        obj["canonical_terms"] = json!(canonical);
        obj["unresolved_proper_outer_integrals"] = json!(proper.len());
        obj["proper_terms"] = output(&proper);
        lane_report.push(json!({"lane":lane.name,"words":lane.words,"raw_outer_words":lane.frame.len(),"full_spectator_c":cs,"proper_outer_words_after_recurrence":proper.len()}));
        write(dir, &format!("{}-paper95.json", lane.name), &obj)?;
    }
    let as_weight = |f: &Frac| json!({"numerator":poly::text(&f.n),"denominator":poly::text(&f.d)});
    let direct_terms = direct
        .iter()
        .map(|(p, w)| json!({"powers":p,"coefficient":[as_weight(&w[0]),as_weight(&w[1])]}))
        .collect::<Vec<_>>();
    write(
        dir,
        "subset-direct-native.json",
        &json!({"schema":"pp-tth.d0409.e10-direct-native-source.v1","event":event,
        "description":"Selected words with no e12 denominator and at least one absent spectator among e5..e8: unchanged native 11-index powers, D6 and ISP numerators, complex binary64 weights.",
        "terms":direct_terms}),
    )?;
    let report = json!({"schema":"pp-tth.d0409.e10-bubble-census.v1","graph":D0409,"numerator_graph":num.native_id,"native_words":num.rows.len(),
        "event":event,"synthetic_chart":chart_override.is_some(),
        "numerator_blake3":numerator_hash,"scaleless_census_blake3":blake3::hash(&zero_raw).to_hex().to_string(),
        "classes":census.iter().map(|(k,(n,s))|(k.to_string(),json!({"words":n,"sectors":s.len()}))).collect::<BTreeMap<_,_>>(),
        "selected_class":CLASS,"selected_sectors":sector_words.iter().map(|(k,v)|json!({"native_edges":k,"words":v})).collect::<Vec<_>>(),
        "selected_words":selected.len(),"words_by_D6_numerator_power":d6_words,"words_by_e12_power":e12_words,
        "direct_route_words":direct.len(),"maximum_inner_rank":max_rank,
        "outer_terms_before_merging":outer_terms,"lanes":lane_report,
        "exact_feynman_parameter_checks":checks,"exact_chart_momentum_checks":chart_checks,
        "seconds":{"census":census_seconds,"tensor_projection":projection_seconds,"feynman_checks":check_seconds,"total":begin.elapsed().as_secs_f64()}});
    write(dir, "census.json", &report)?;
    println!("{report}");
    Ok(())
}
