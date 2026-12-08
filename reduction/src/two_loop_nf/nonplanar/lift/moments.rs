//! Integrating the quadratic (x,y) cut at fixed z gives exact coefficients of the three
//! eight-line periods. A supplied ordinary IBP table tests these coefficients and preserves
//! its proper daughters, including their physical numerator weights, in each prime.
mod fiber_uncut;
mod native;
use super::{Geometry, Q, lagrange, matvec, scalar};
pub(in crate::two_loop_nf::nonplanar) use fiber_uncut::certificate;
use rug::{Integer, ops::Pow};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

type Coefficients = [Q; 3];
type Complex = [Q; 2];
type Weighted = [Complex; 3];
type Powers = [i16; 11];

#[derive(Deserialize)]
struct ContactRow {
    powers: Powers,
    epsilon_coefficients: Vec<[f64; 2]>,
}
#[derive(Deserialize)]
struct SourceRow {
    isp_monomial: [usize; 3],
    powers: Powers,
    epsilon_coefficients: Vec<[f64; 2]>,
}
struct Source {
    moment: [usize; 3],
    powers: Powers,
    weights: Vec<Complex>,
    geometry: Vec<Vec<Q>>,
}

impl Source {
    fn is_top(&self) -> bool {
        self.powers[..8].iter().all(|&p| p > 0)
    }
    fn pilot(&self) -> bool {
        self.is_top() && first_pilot(self.moment)
    }
}
fn input_weights(raw: Vec<[f64; 2]>) -> Result<Vec<Complex>, String> {
    if raw.is_empty() {
        return Err("missing physical numerator weight".into());
    }
    let mut w = vec![];
    for p in raw {
        w.push([
            Q::from_f64(p[0]).ok_or("nonfinite real weight")?,
            Q::from_f64(p[1]).ok_or("nonfinite imaginary weight")?,
        ]);
    }
    while w.len() > 1 && w.last().is_some_and(|p| p[0] == 0 && p[1] == 0) {
        w.pop();
    }
    Ok(w)
}
pub(in crate::two_loop_nf::nonplanar) fn evaluate(a: &[Q], x: &Q) -> Q {
    a.iter().rev().fold(Q::new(), |v, c| v * x + c)
}
fn zeros() -> Weighted {
    std::array::from_fn(|_| std::array::from_fn(|_| Q::new()))
}
fn binomial(n: usize, r: usize) -> usize {
    (0..r).fold(1, |c, i| c * (n - i) / (i + 1))
}
fn wick(i: usize, j: usize, c: &[Q; 3]) -> Q {
    if (i + j) % 2 != 0 {
        return Q::new();
    }
    if i + j == 0 {
        return Q::from(1);
    }
    if i == 0 {
        return c[2].clone() * (j - 1) * wick(0, j - 2, c);
    }
    let mut w = Q::new();
    if i >= 2 {
        w += c[0].clone() * (i - 1) * wick(i - 2, j, c);
    }
    if j >= 1 {
        w += c[1].clone() * j * wick(i - 1, j - 1, c);
    }
    w
}

struct Fiber {
    z: Q,
    center: [Q; 2],
    covariance: [Q; 3],
}
impl Fiber {
    fn at(g: &Geometry, z: &Q) -> Result<Self, String> {
        let v = g.v(z);
        let ev = matvec(&g.e, &v);
        let t = scalar(&v, &ev);
        let h = |i: usize, j: usize| t.clone() * &g.e[i][j] - ev[i].clone() * &ev[j];
        let (hxx, hxy, hyy) = (h(2, 2), h(2, 3), h(3, 3));
        let det = hxx.clone() * &hyy - hxy.clone() * &hxy;
        if det == 0 {
            return Err("singular quadratic cut fiber".into());
        }
        let center: [Q; 2] = std::array::from_fn(|j| {
            let i = j + 2;
            v[i].clone() / 2
                + z.clone() / &g.s * &g.g[0][i]
                + (z.clone() / &g.s - Q::from((1, 2))) * &g.g[1][i]
        });
        let u = [Q::new(), z.clone(), center[0].clone(), center[1].clone()];
        let eu = matvec(&g.e, &u);
        let uv = scalar(&u, &ev);
        let bstar = t * scalar(&u, &eu) - uv.clone() * uv;
        let q = evaluate(&g.quartic(), z);
        if -bstar.clone() * &g.s != q {
            return Err("stationary Baikov value differs from -Q/s".into());
        }
        let factor = -bstar / det;
        Ok(Self {
            z: z.clone(),
            center,
            covariance: [hyy * &factor, -hxy * &factor, hxx * factor],
        })
    }
    /// Coefficient before the angular denominator (d-3)(d-1)... for each number of pairs.
    fn shapes(&self, [a, b, c]: [usize; 3]) -> Vec<Q> {
        let mut out = vec![Q::new(); 1 + (a + b) / 2];
        for i in 0..=a {
            for j in 0..=b {
                if (i + j) % 2 != 0 {
                    continue;
                }
                let mut term = wick(i, j, &self.covariance) * binomial(a, i) * binomial(b, j);
                term *= self.center[0].clone().pow((a - i) as u32);
                term *= self.center[1].clone().pow((b - j) as u32);
                term *= self.z.clone().pow(c as u32);
                out[(i + j) / 2] += term;
            }
        }
        out
    }
}
fn geometry(stencil: &[Fiber], check: &[Fiber], moment: [usize; 3]) -> Result<Vec<Vec<Q>>, String> {
    let degree: usize = moment.iter().sum();
    let zs: Vec<_> = stencil[..=degree].iter().map(|f| f.z.clone()).collect();
    let shapes: Vec<_> = stencil[..=degree]
        .iter()
        .map(|f| f.shapes(moment))
        .collect();
    let polys: Vec<_> = (0..shapes[0].len())
        .map(|j| {
            let ys: Vec<_> = shapes.iter().map(|a| a[j].clone()).collect();
            lagrange(&zs, &ys)
        })
        .collect();
    for f in check {
        if polys.iter().map(|p| evaluate(p, &f.z)).collect::<Vec<_>>() != f.shapes(moment) {
            return Err(format!(
                "degree-{degree} centered-moment fiber polynomial failed holdout {moment:?}"
            ));
        }
    }
    Ok(polys)
}

fn z_reduction(q: &[Q; 5], eps: &Q) -> Result<Vec<Coefficients>, String> {
    let mut result: Vec<Coefficients> = (0..3)
        .map(|i| std::array::from_fn(|j| Q::from(usize::from(i == j))))
        .collect();
    for power in 3..=6 {
        let n = power - 3;
        // The common factor epsilon cancels from the n=0 equation before specializing.
        let derivative = |j: usize| {
            if n == 0 {
                Q::from(j)
            } else {
                Q::from(n) - eps.clone() * j
            }
        };
        let pivot = q[4].clone() * derivative(4);
        if pivot == 0 {
            return Err(format!("singular z^{power} top pivot"));
        }
        let mut row: Coefficients = std::array::from_fn(|_| Q::new());
        for j in 1..=3 {
            let w = -q[j].clone() * derivative(j) / &pivot;
            for i in 0..3 {
                row[i] += w.clone() * &result[n + j - 1][i];
            }
        }
        result.push(row);
    }
    Ok(result)
}
fn moment_coefficients(s: &Source, z: &[Coefficients], eps: &Q) -> Result<Coefficients, String> {
    let mut result: Coefficients = std::array::from_fn(|_| Q::new());
    let mut denominator = Q::from(1);
    for (r, poly) in s.geometry.iter().enumerate() {
        if r > 0 {
            denominator *= Q::from(2 * r - 1) - eps.clone() * 2;
        }
        if denominator == 0 {
            return Err("exceptional dimension in quadratic angular average".into());
        }
        for (j, c) in poly.iter().enumerate() {
            let weight = c.clone() / &denominator;
            for i in 0..3 {
                result[i] += weight.clone() * &z[j][i];
            }
        }
    }
    Ok(result)
}
fn physical(s: &Source, eps: &Q) -> Complex {
    std::array::from_fn(|i| {
        s.weights
            .iter()
            .rev()
            .fold(Q::new(), |v, c| v * eps + &c[i])
    })
}
fn first_pilot([a, b, c]: [usize; 3]) -> bool {
    a + b + c <= 3 || (a == 0 && b == 0 && (4..=5).contains(&c))
}
fn sums(source: &[Source], q: &[Q; 5], eps: &Q) -> Result<[Weighted; 2], String> {
    let z = z_reduction(q, eps)?;
    let mut sum = [zeros(), zeros()];
    for s in source.iter().filter(|s| s.is_top()) {
        let a = moment_coefficients(s, &z, eps)?;
        let w = physical(s, eps);
        for (cohort, out) in sum.iter_mut().enumerate() {
            if cohort == 0 && !first_pilot(s.moment) {
                continue;
            }
            for i in 0..3 {
                for j in 0..2 {
                    out[i][j] += a[i].clone() * &w[j];
                }
            }
        }
    }
    Ok(sum)
}
/// At D=4 these exact real weights can be applied to independently computed four-dimensional
/// numerator coefficients. The absolute-term sum measures numerical cancellation in a graph.
fn four_dimensional_response(source: &[Source], quartic: &[Q; 5]) -> Result<Value, String> {
    let zero = Q::new();
    let z = z_reduction(quartic, &zero)?;
    let mut absolute_sum = [0f64; 3];
    let mut largest = [0f64; 3];
    let mut uniform_residue = [Q::new(), Q::new()];
    let mut rows = vec![];
    for s in source.iter().filter(|s| s.is_top()) {
        let coefficients = moment_coefficients(s, &z, &zero)?;
        let w = physical(s, &zero);
        let norm = w[0].to_f64().hypot(w[1].to_f64());
        // At epsilon=0 all z ranks above three reduce modulo Q. The cubic is then
        // removed with Q' as the analytic continuation of the generic-dimensional row.
        let mut p = vec![Q::new(); 7];
        let mut denominator = Q::from(1);
        for (j, shape) in s.geometry.iter().enumerate() {
            if j > 0 {
                denominator *= 2 * j - 1;
            }
            for (k, c) in shape.iter().enumerate() {
                p[k] += c.clone() / &denominator;
            }
        }
        for n in (4..p.len()).rev() {
            let multiple = p[n].clone() / &quartic[4];
            for j in 0..=4 {
                p[n - 4 + j] -= multiple.clone() * &quartic[j];
            }
        }
        let common = p[3].clone() / (quartic[4].clone() * 4i32);
        for i in 0..3 {
            p[i] -= common.clone() * &quartic[i + 1] * (i + 1);
            if p[i] != coefficients[i] {
                return Err("D=4 quartic remainder differs from analytic continuation of the uncut master row".into());
            }
        }
        for i in 0..2 {
            uniform_residue[i] += common.clone() * &w[i];
        }
        for i in 0..3 {
            let term = coefficients[i].to_f64().abs() * norm;
            absolute_sum[i] += term;
            largest[i] = largest[i].max(term);
        }
        rows.push(json!([
            s.moment,
            coefficients.each_ref().map(ToString::to_string)
        ]));
    }
    let net = sums(source, quartic, &zero)?[1]
        .each_ref()
        .map(|w| w[0].to_f64().hypot(w[1].to_f64()));
    let relative: [Option<f64>; 3] = std::array::from_fn(|i| {
        if absolute_sum[i] > 0. {
            Some(net[i] / absolute_sum[i])
        } else {
            None
        }
    });
    Ok(
        json!({"monomial_weights_on_one_z_z_squared":rows,"absolute_term_sum":absolute_sum,"largest_term_norm":largest,"net_norm_over_absolute_term_sum":relative,"quartic_derivative_multiple_in_D4_remainder":uniform_residue.each_ref().map(Q::to_f64),"criterion":"P(z) modulo Q(z) is a multiple of its derivative precisely when the three continued D=4 coefficients vanish."}),
    )
}
fn common_denominator() -> Vec<Q> {
    let mut result = vec![Q::from(1)];
    for (c, m) in [(1, -2), (3, -2), (5, -2), (1, -4), (2, -4), (3, -4)] {
        let mut next = vec![Q::new(); result.len() + 1];
        for (n, v) in result.into_iter().enumerate() {
            next[n] += v.clone() * c;
            next[n + 1] += v * m;
        }
        result = next;
    }
    result
}
pub(in crate::two_loop_nf::nonplanar) fn series(n: &[Q], d: &[Q], last: usize) -> Vec<Q> {
    let mut a = Vec::with_capacity(last + 1);
    for i in 0..=last {
        let mut c = n.get(i).cloned().unwrap_or_default();
        for j in 1..=i.min(d.len() - 1) {
            c -= d[j].clone() * &a[i - j];
        }
        a.push(c / &d[0]);
    }
    a
}
fn residue(v: &Q, p: u64) -> Result<u64, String> {
    let denominator = (v.denom().clone() % p)
        .invert(&Integer::from(p))
        .map_err(|_| "singular physical coefficient in held-out prime")?;
    let n = (v.numer().clone() * denominator) % p;
    Ok(if n < 0 {
        (n + p).to_u64_wrapping()
    } else {
        n.to_u64_wrapping()
    })
}
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn ordinary(
    source: &[Source],
    q: &[Q; 5],
    chart: &Value,
    tables: &[Value],
) -> Result<Vec<Value>, String> {
    let rows: BTreeMap<_, _> = source
        .iter()
        .filter(|s| s.is_top())
        .map(|s| (s.powers, s))
        .collect();
    let mut output = vec![];
    for table in tables.iter().filter(|v| v.get("samples").is_some()) {
        let order: Vec<Powers> = serde_json::from_value(table["candidate_master_powers"].clone())
            .map_err(|e| e.to_string())?;
        if order.len() != 3
            || order
                .iter()
                .enumerate()
                .any(|(i, n)| n[..10] != [1, 1, 1, 1, 1, 1, 1, 1, 0, 0] || n[10] != -(i as i16))
        {
            return Err("wrong native top-period ordering".into());
        }
        for sample in table["samples"]
            .as_array()
            .ok_or("missing native samples")?
        {
            if &sample["chart"] != chart {
                continue;
            }
            let p = sample["prime"].as_u64().ok_or("missing native prime")?;
            let d: Q = sample["d"]
                .as_str()
                .ok_or("missing native dimension")?
                .parse()
                .map_err(|_| "invalid native dimension")?;
            let eps = (Q::from(4) - &d) / 2;
            let z = z_reduction(q, &eps)?;
            let mut daughters: BTreeMap<Powers, [u64; 2]> = BTreeMap::new();
            let mut weighted = [[0u64; 2]; 3];
            let mut resolved = BTreeSet::new();
            let mut cells = 0;
            for row in sample["outputs"]
                .as_array()
                .ok_or("missing true uncut outputs")?
            {
                let key: Powers =
                    serde_json::from_value(row["target"].clone()).map_err(|e| e.to_string())?;
                let Some(&s) = rows.get(&key) else { continue };
                if row["closes_on_three_plus_daughters"] != true {
                    continue;
                }
                if !resolved.insert(key) {
                    return Err("duplicate native uncut target".into());
                }
                let expected = moment_coefficients(s, &z, &eps)?;
                let native: BTreeMap<Powers, u64> =
                    serde_json::from_value::<Vec<(Powers, u64)>>(row["top_terms"].clone())
                        .map_err(|e| e.to_string())?
                        .into_iter()
                        .collect();
                let w = physical(s, &eps);
                let w = [residue(&w[0], p)?, residue(&w[1], p)?];
                for (i, key) in order.iter().enumerate() {
                    let value = native.get(key).copied().unwrap_or(0);
                    if value != residue(&expected[i], p)? {
                        return Err(format!(
                            "ordinary uncut mismatch for {:?} top {i} at d={d} p={p}",
                            s.moment
                        ));
                    }
                    for j in 0..2 {
                        weighted[i][j] = (weighted[i][j] + mul(value, w[j], p)) % p;
                    }
                    cells += 1;
                }
                let proper: Vec<(Powers, u64)> =
                    serde_json::from_value(row["proper_daughter_terms"].clone())
                        .map_err(|e| e.to_string())?;
                for (daughter, value) in proper {
                    if daughter[..8].iter().all(|i| *i > 0) {
                        return Err("eight-line integral in proper output".into());
                    }
                    let out = daughters.entry(daughter).or_default();
                    for j in 0..2 {
                        out[j] = (out[j] + mul(value, w[j], p)) % p;
                    }
                }
            }
            let all: BTreeSet<_> = rows.keys().copied().collect();
            let missing:Vec<_>=all.difference(&resolved).map(|k|{
                let s=rows[k];json!({"xyz":s.moment,"largest_input_norm":s.weights.iter().map(|c|c[0].to_f64().hypot(c[1].to_f64())).fold(0f64,f64::max)})
            }).collect();
            daughters.retain(|_, v| *v != [0u64; 2]);
            output.push(json!({"event":sample["event"],"d":sample["d"],"epsilon":eps.to_string(),"prime":p,"source_targets":rows.len(),"closed_supplied_uncut_targets":resolved.len(),"checked_independent_top_values":cells,"missing_uncut_targets":missing,"ordinary_seed_rank":table["undotted_seed_rank"],"ordinary_candidate_rows":sample["candidate_rows"],"ordinary_rank":sample["rank"],"ordinary_table_seconds":table["total_seconds"],"top_complex_residues":weighted,"proper_daughter_count":daughters.len(),"proper_complex_residues":daughters.into_iter().collect::<Vec<_>>()}));
        }
    }
    Ok(output)
}

/// At the physical source event, integrate the quadratic cut fiber and reduce every resulting
/// z moment. Native uncut tables may contain any strict subset of the physical targets.
pub fn project(doc: &Value, classification: &Value, tables: &[Value]) -> Result<Value, String> {
    let clock = Instant::now();
    let chart: &Value = &doc["exact_kinematic_chart"];
    let exact: [String; 6] = serde_json::from_value(chart.clone()).map_err(|e| e.to_string())?;
    let point: Vec<Q> = exact
        .iter()
        .map(|v| v.parse().map_err(|_| "bad rational source chart"))
        .collect::<Result<_, _>>()?;
    let g = Geometry::from_exact(
        point
            .try_into()
            .map_err(|_| "six kinematic coordinates required")?,
    )?;
    if doc["physical_edge_order"] != json!([7, 8, 9, 10, 12, 11, 5, 6]) {
        return Err("source edge order differs from the eight D0937 quadratics".into());
    }
    let raw: Vec<SourceRow> =
        serde_json::from_value(doc["rows"].clone()).map_err(|e| e.to_string())?;
    let mut fibers = vec![];
    for i in 1..=20 {
        if let Ok(f) = Fiber::at(&g, &Q::from(-i)) {
            fibers.push(f);
        }
        if fibers.len() == 9 {
            break;
        }
    }
    if fibers.len() != 9 {
        return Err("could not find regular quadratic cut stencils".into());
    }
    let mut seen = BTreeSet::new();
    let mut source = vec![];
    for row in raw {
        let [a, b, c] = row.isp_monomial;
        if a + b + c > 6
            || row.powers[..8] != [1; 8]
            || row.powers[8..] != [-(a as i16), -(b as i16), -(c as i16)]
            || !seen.insert(row.powers)
        {
            return Err("invalid or repeated physical numerator rank-six top row".into());
        }
        let weights = input_weights(row.epsilon_coefficients)?;
        source.push(Source {
            moment: [a, b, c],
            powers: row.powers,
            weights,
            geometry: geometry(&fibers[..7], &fibers[7..], [a, b, c])?,
        });
    }
    if source.is_empty() {
        return Err("empty physical numerator packet".into());
    }
    let source_rows = source.len();
    let mut contact_files = 0;
    for contact in tables.iter().filter(|v| v.get("faces").is_some()) {
        contact_files += 1;
        if contact_files > 1
            || contact.get("faces").is_none()
            || contact["input_chart"] != doc["input_chart"]
            || [
                "native_id",
                "source_numerator_sha256",
                "native_dot_sha256",
                "helicity_index",
                "ordered_colour_index",
            ]
            .iter()
            .any(|&k| contact[k] != doc[k])
        {
            return Err("contact input differs in graph, physical chart, spin/colour or binary numerator source".into());
        }
        let mut by_face = [0usize; 8];
        let records: Vec<ContactRow> =
            serde_json::from_value(contact["rows"].clone()).map_err(|e| e.to_string())?;
        for c in records {
            let slots: Vec<_> = c.powers[..8]
                .iter()
                .enumerate()
                .filter(|(_, n)| **n <= 0)
                .map(|(i, _)| i)
                .collect();
            if slots.len() != 1
                || c.powers[..8].iter().any(|n| *n > 1)
                || c.powers[8..].iter().any(|n| *n > 0)
                || !seen.insert(c.powers)
            {
                return Err("repeated, non-native or multiple-pinched contact numerator".into());
            }
            by_face[slots[0]] += 1;
            source.push(Source {
                moment: [0; 3],
                powers: c.powers,
                weights: input_weights(c.epsilon_coefficients)?,
                geometry: vec![],
            });
        }
        let mut declared = [None; 8];
        for face in contact["faces"].as_array().ok_or("missing contact faces")? {
            let i = face["physical_slot_1_based"]
                .as_u64()
                .filter(|j| (1..=8).contains(j))
                .ok_or("bad native pinch slot")? as usize
                - 1;
            let count = face["contact_rows"]
                .as_u64()
                .ok_or("missing face row count")? as usize;
            if declared[i].replace(count).is_some()
                || face["native_edge"] != doc["physical_edge_order"][i]
            {
                return Err("mismatched or duplicate labelled contact face".into());
            }
        }
        if (0..8).any(|i| declared[i] != Some(by_face[i])) {
            return Err("native face count differs from signed source rows".into());
        }
    }
    let contact_rows = source.len() - source_rows;
    let nonzero_contacts = source
        .iter()
        .filter(|s| !s.is_top() && s.weights.iter().any(|w| w[0] != 0 || w[1] != 0))
        .count();
    let mut complete = None;
    for input in tables
        .iter()
        .filter(|v| v.get("faces").is_none() && v.get("samples").is_none())
    {
        if complete.is_some() || input.get("rows_by_surviving_physical_lines").is_none() {
            return Err("unrecognized or duplicate full off-shell numerator".into());
        }
        complete = Some(native::merge(doc, input, &mut source)?);
    }
    let max = source.iter().map(|s| s.weights.len() - 1).max().unwrap();
    let q = g.quartic();
    let den = common_denominator();
    let xs: Vec<Q> = (1..=den.len() + max)
        .map(|i| Q::from((-(i as i32), 17)))
        .collect();
    let ys: Vec<_> = xs
        .iter()
        .map(|e| sums(&source, &q, e))
        .collect::<Result<_, _>>()?;
    let samples = [
        Q::new(),
        Q::from((3, 20)),
        Q::from((-3, 10)),
        Q::from((1, 11)),
    ];
    let holds: Vec<_> = samples
        .iter()
        .map(|e| sums(&source, &q, e))
        .collect::<Result<_, _>>()?;
    let mut cohorts = vec![];
    for ci in 0..2 {
        let mut coeffs = vec![];
        for i in 0..3 {
            let mut complex = vec![];
            for j in 0..2 {
                let values: Vec<_> = ys
                    .iter()
                    .zip(&xs)
                    .map(|(s, e)| s[ci][i][j].clone() * evaluate(&den, e))
                    .collect();
                let mut num = lagrange(&xs, &values);
                while num.last() == Some(&Q::new()) && num.len() > 1 {
                    num.pop();
                }
                if samples
                    .iter()
                    .zip(&holds)
                    .any(|(e, h)| evaluate(&num, e) / evaluate(&den, e) != h[ci][i][j])
                {
                    return Err(
                        "rational-in-epsilon weighted moment failed independent exact holdout"
                            .into(),
                    );
                }
                complex.push(json!({"numerator_low_to_high":num.iter().map(ToString::to_string).collect::<Vec<_>>(),"taylor_0_to_4":series(&num,&den,4).iter().map(Q::to_f64).collect::<Vec<_>>()}));
            }
            coeffs.push(complex);
        }
        cohorts.push(json!({"name":if ci==0{"first_uncut_control_overlap"}else{"full_source"},"count":source.iter().filter(|s|s.is_top()&&(ci==1||s.pilot())).count(),"coefficients":coeffs,"values":samples.iter().zip(&holds).map(|(e,h)|json!({"epsilon":e.to_string(),"weights_on_1_z_z2":h[ci].each_ref().map(|v|v.each_ref().map(Q::to_f64))})).collect::<Vec<_>>()}));
    }
    let ordinary = ordinary(&source, &q, chart, tables)?;
    let (_, chords, _) = crate::two_loop_nf::nonplanar::physical_family(classification)?;
    let exact_uncut = fiber_uncut::document(&source, &g, &chords)?;
    let response = four_dimensional_response(&source, &q)?;
    Ok(
        json!({"schema":"pp-tth-D0937-family-physical-homogeneous-moment-projection-v1","source_graph":doc["native_id"],"source_sector":doc["graph_sectors"],"helicity":doc["helicity_index"],"colour":doc["ordered_colour_index"],"chart":chart,"native_edge_order":doc["physical_edge_order"],"source_rows":source_rows,"native_contact_rows":contact_rows,"full_off_shell_native_source":complete,"nonzero_native_contact_rows":nonzero_contacts,"maximum_source_epsilon_degree":max,"source_weight_representation":"exact rational images of the supplied native complex binary64 coefficients","moment_masters":["I[1]","I[z]","I[z^2]"],"common_denominator_epsilon_low_to_high":den.iter().map(ToString::to_string).collect::<Vec<_>>(),"independent_exact_epsilon_holdouts":samples.iter().map(ToString::to_string).collect::<Vec<_>>(),"cohorts":cohorts,"uncut":ordinary,"exact_uncut":exact_uncut,"four_dimensional_response":response,"scope":"The homogeneous coefficients multiply eight-line periods. The native uncut checks also export weighted proper integral residues in the sampled dimension and prime. The full-source uncut table includes supplied single-pinched native contacts. The optional full off-shell source supplies every deeper native contact. Physical amplitudes still require the values and remaining IBP reductions of the scalar integrals.","seconds":clock.elapsed().as_secs_f64()}),
    )
}
