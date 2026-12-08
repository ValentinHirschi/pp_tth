//! The full shifted-numerator reduction with all five Mandelstam variables free.
//! RustRed ordinary rows are the sampled input. The triangle supplies a degree bound
//! and an independent exact verification after interpolation.
mod certificate;
pub mod daughters;
mod interpolation;
use super::*;
pub use certificate::{certify, exact};
use interpolation::{Image, Polynomial, Shape, fit, validate_integer_lifts};
use rug::ops::Pow;
use rustred::algebra::reconstruct::reconstruction_primes;
use std::hint::black_box;

type Key = (usize, usize);
type SparseValues = BTreeMap<Key, u64>;

fn residue(f: &Zp64, x: &Q) -> Result<u64, String> {
    Ok(f.from_element(&image(f, &Rational::from(x.clone()))?))
}
struct Plan {
    native: GeneratedRows<11>,
    columns: Vec<Integral>,
    indices: BTreeMap<Integral, u32>,
    seeds: Vec<Integral>,
    targets: Vec<Integral>,
    terminal: Vec<Integral>,
    lower_index: BTreeMap<Integral, usize>,
    pivots: BTreeMap<i16, usize>,
}
struct Probe {
    table: SparseValues,
    raw: f64,
    solve: f64,
    terms: usize,
}
impl Plan {
    fn new(chords: &[Chord], chart: &[Q; 6], targets: Vec<Integral>) -> Result<Self, String> {
        let sys = System::new(&Triangle::new(chords, chart)?, &targets)?;
        let native = GeneratedRows::compile(&family(chords)?, &ROUTED_VARS, 12)?;
        let seeds: Vec<_> = sys.equations.iter().map(|(n, _)| *n).collect();
        let terminal: Vec<_> = sys.terminal.into_iter().collect();
        let columns: Vec<_> = seeds.iter().chain(&terminal).copied().collect();
        let indices = columns
            .iter()
            .enumerate()
            .map(|(i, &n)| (n, i as u32))
            .collect();
        let lower_index = terminal.iter().enumerate().map(|(i, &n)| (n, i)).collect();
        Ok(Self {
            native,
            columns,
            indices,
            seeds,
            targets,
            terminal,
            lower_index,
            pivots: sys.pivot_multiplicities,
        })
    }
    fn probe(&self, f: &Zp64, d: &Q, chart: &[Q; 6], reverse: bool) -> Result<Probe, String> {
        let clock = Instant::now();
        let coords: Vec<Zp> = std::iter::once(d)
            .chain(chart)
            .map(|v| image(f, &Rational::from(v.clone())))
            .collect::<Result<_, _>>()?;
        let mut cells = Vec::with_capacity(self.seeds.len());
        let mut terms = 0;
        for &n in &self.seeds {
            let row = self.native.row(f, &coords, n, &[(0, 1), (2, -1), (6, 1)])?;
            let mut r: Vec<_> =
                row.into_iter()
                    .map(|(k, v)| {
                        self.indices.get(&k).map(|&i| (i, v)).ok_or_else(|| {
                            format!("new scalar column {k:?} in a native modular probe")
                        })
                    })
                    .collect::<Result<_, _>>()?;
            terms += r.len();
            r.sort_unstable_by_key(|t| t.0);
            cells.push(r);
        }
        let raw = clock.elapsed().as_secs_f64();
        let solved = solve(f, &cells, &self.columns, &self.targets, reverse)?;
        if solved.rank != self.seeds.len() {
            return Err(format!(
                "native rank {} of {}",
                solved.rank,
                self.seeds.len()
            ));
        }
        let mut table = SparseValues::new();
        for (i, row) in solved.rows.into_iter().enumerate() {
            for (k, v) in row {
                let j = *self
                    .lower_index
                    .get(&k)
                    .ok_or("unexpected unresolved seven-line input")?;
                if v != 0 {
                    table.insert((i, j), v);
                }
            }
        }
        Ok(Probe {
            table,
            raw,
            solve: solved.elapsed,
            terms,
        })
    }
}
/// Real physical four-dimensional Gram support in the mt=1 chart, away from its boundary.
pub fn physical(c: &[Q; 6]) -> bool {
    let [h, s, t13, t14, t23, t24] = c;
    if s <= &0 || h <= &0 {
        return false;
    }
    let (a, b, g, e) = (
        Q::from(1) - t13,
        Q::from(1) - t14,
        Q::from(1) - t23,
        Q::from(1) - t24,
    );
    if a <= 0 || b <= 0 || g <= 0 || e <= 0 {
        return false;
    }
    let transverse_t = a.clone() * &g / s - 1;
    let transverse_tb = b.clone() * &e / s - 1;
    let tt = (h.clone() + 2 - s - t13 - t14 - t23 - t24) / 2;
    let transverse: Q = (a.clone() * &e + b.clone() * &g) / (s.clone() * 2) - tt;
    let higgs_energy: Q = s.clone() - (a + b + g + e) / 2;
    transverse_t > 0
        && transverse_tb > 0
        && transverse_t * transverse_tb > transverse.clone() * transverse
        && higgs_energy > 0
}
fn training_chart(base: &[Q; 6], x: usize, y: usize, seq: usize, round: usize) -> [Q; 6] {
    let mut c = base.clone();
    c[0] = Q::from((1_562_500, 3_003_289));
    let sign = if round % 2 == 0 { 1i32 } else { -1 };
    c[3] += Q::from((sign * (x as i32 + round as i32), 4096));
    c[4] += Q::from((sign * (y as i32 + 2 * round as i32), 4096));
    for (j, (mul, period)) in [(7, 23), (11, 19), (17, 29)].into_iter().enumerate() {
        let ix = [1, 2, 5][j];
        c[ix] += Q::from(((seq * mul + round * 3) % period, 131072)) - Q::from((period, 262144));
    }
    c
}
fn cleared_value(pivots: &BTreeMap<i16, usize>, d: &Q) -> Q {
    pivots.iter().fold(Q::from(16), |out, (&shift, &n)| {
        out * (d.clone() + shift).pow(n as i32)
    })
}
fn same(actual: &SparseValues, expected: &SparseValues, what: &str) -> Result<(), String> {
    if actual == expected {
        return Ok(());
    }
    let k = actual
        .keys()
        .chain(expected.keys())
        .find(|k| actual.get(k) != expected.get(k))
        .ok_or("different maps have no witness")?;
    Err(format!(
        "{what}: first coefficient {k:?}, got {:?}, expected {:?}",
        actual.get(k),
        expected.get(k)
    ))
}
pub fn reconstruct(
    classification: &Value,
    upper: &Value,
    full: &Value,
    paper: [Q; 6],
) -> Result<Value, String> {
    let total = Instant::now();
    let (_, chords, _) = physical_family(classification)?;
    let src = physical::Source::new(upper, full)?;
    let targets = src.targets()?;
    let base = src.chart;
    let load_s = total.elapsed().as_secs_f64();
    let clock = Instant::now();
    let plan = Plan::new(&chords, &base, targets)?;
    let compile_s = clock.elapsed().as_secs_f64();
    let d_degree = plan.pivots.values().sum();
    let k_degree = plan
        .targets
        .iter()
        .map(|n| (-n[8] - n[9]) as usize)
        .max()
        .ok_or("no physical requests")?;
    let shape = Shape::new(d_degree, k_degree)?;
    let mut training = Vec::new();
    let mut images = Vec::<Image>::new();
    let mut rounds = Vec::new();
    let mut result = None;
    let mut lifting = 0.;
    for (round, p) in reconstruction_primes(5).into_iter().enumerate() {
        let f = Zp64::new(p);
        let start = Instant::now();
        let mut values = BTreeMap::new();
        let mut phases = BTreeSet::new();
        let mut raw = 0.;
        let mut elimination = 0.;
        let mut min_terms = usize::MAX;
        let mut max_terms = 0usize;
        let mut ds = Vec::new();
        let mut xy = Vec::new();
        for a in 0..shape.nd() {
            let d = Q::from((47 + 2 * a as i32 + round as i32 * 19, 7));
            ds.push(residue(&f, &d)?);
            let denominator = residue(&f, &cleared_value(&plan.pivots, &d))?;
            if denominator == 0 {
                return Err("unlucky denominator in predetermined physical training grid".into());
            }
            for (k, &(i, j)) in shape.kinematics.iter().enumerate() {
                let seq = a * shape.nk() + k;
                let chart = training_chart(&base, i, j, seq, round);
                if !physical(&chart) {
                    return Err(format!(
                        "training sample outside physical phase space {chart:?}"
                    ));
                }
                phases.insert(chart.clone());
                if a == 0 {
                    xy.push((residue(&f, &chart[3])?, residue(&f, &chart[4])?));
                }
                let z = plan.probe(&f, &d, &chart, false)?;
                raw += z.raw;
                elimination += z.solve;
                min_terms = min_terms.min(z.terms);
                max_terms = max_terms.max(z.terms);
                for (cell, y) in z.table {
                    let v = values
                        .entry(cell)
                        .or_insert_with(|| vec![0; shape.points()]);
                    v[seq] = interpolation::mul(y, denominator, p);
                }
            }
        }
        let probe_s = start.elapsed().as_secs_f64();
        let at = Instant::now();
        let img = fit(&shape, p, &ds, &xy, values)?;
        let fitting = at.elapsed().as_secs_f64();
        training.push(json!({
            "prime": p,
            "probes": shape.points(),
            "distinct_physical_charts": phases.len(),
            "raw_equation_terms_range": [min_terms,max_terms],
            "raw_generation_seconds": raw,
            "forward_elimination_seconds": elimination,
            "native_probe_wall_seconds": probe_s,
            "finite_field_interpolation_seconds": fitting,
            "fitted_nonzero_matrix_entries": img.len()
        }));
        images.push(img);
        rounds.push(p);
        if rounds.len() >= 2 {
            let at = Instant::now();
            result = validate_integer_lifts(&rounds, &images)?;
            lifting += at.elapsed().as_secs_f64();
            if result.is_some() {
                break;
            }
        }
    }
    let (poly, distinct_coefficients) =
        result.ok_or("RustRed CRT lifts did not stabilize over five primes")?;
    let mut fresh = vec![];
    let mut exact_ref_seconds = 0.;
    let mut warm_eval_seconds = 0.;
    for (event, base) in [("archived", base), ("Agarwal-paper1", paper)] {
        for (probe_id, (d, p)) in [
            (Q::from((37, 10)), 998_244_353u64),
            (Q::from((23, 5)), 1_004_535_809u64),
        ]
        .into_iter()
        .enumerate()
        {
            let mut chart = base.clone();
            if probe_id == 1 {
                chart[1] += Q::from((3, 65536));
                chart[2] -= Q::from((5, 65536));
                chart[5] += Q::from((7, 65536));
            }
            if !physical(&chart) {
                return Err(format!("invalid real held-out phase space {chart:?}"));
            }
            let f = Zp64::new(p);
            let at = Instant::now();
            let reverse = plan.probe(&f, &d, &chart, true)?;
            let forward = plan.probe(&f, &d, &chart, false)?;
            same(
                &reverse.table,
                &forward.table,
                "independent forward/reverse elimination",
            )?;
            let heldout_s = at.elapsed().as_secs_f64();
            let at = Instant::now();
            let predicted = evaluate_mod(&poly, &shape, &plan.pivots, &d, &chart, &f)?;
            let sample_eval = at.elapsed().as_secs_f64();
            warm_eval_seconds += sample_eval;
            same(&predicted, &reverse.table, "new prime and physical event")?;
            let at = Instant::now();
            let reference =
                System::new(&Triangle::new(&chords, &chart)?, &plan.targets)?.reduce(&d)?;
            let exact_count = check_q(&poly, &shape, &plan, &d, &chart, &reference)?;
            let check_s = at.elapsed().as_secs_f64();
            exact_ref_seconds += check_s;
            fresh.push(json!({
                "event": event,
                "off_grid_spectator_shift": probe_id==1,
                "chart": chart.each_ref().map(ToString::to_string),
                "D": d.to_string(),
                "prime": p,
                "all_target_and_terminal_cells": plan.targets.len()*plan.terminal.len(),
                "nonzero_full_coefficients": predicted.len(),
                "exact_rational_matrix_nonzeros": exact_count,
                "native_raw_terms": reverse.terms,
                "independent_raw_and_two_schedules_seconds": heldout_s,
                "native_forward_seconds": forward.solve,
                "native_reverse_seconds": reverse.solve,
                "warm_loaded_polynomial_at_point_seconds": sample_eval,
                "exact_rational_check_seconds": check_s
            }));
        }
    }
    let max_coeff = poly
        .values()
        .flat_map(|v| v.iter().map(|(_, c)| c.unsigned_abs()))
        .max()
        .unwrap_or(0);
    let observed = poly
        .values()
        .flat_map(|v| v.iter().map(|(i, _)| shape.powers(*i)))
        .fold([0usize; 3], |a, b| std::array::from_fn(|i| a[i].max(b[i])));
    let mut rows = vec![];
    for (&(i, j), v) in &poly {
        let terms: Vec<_> = v
            .iter()
            .map(|&(k, c)| {
                let m = shape.powers(k);
                (m[0], m[1], m[2], c)
            })
            .collect();
        rows.push(json!([i, j, terms]));
    }
    let monomials = poly.values().map(|v| v.len()).sum::<usize>();
    Ok(
        json!({
            "schema": "pp-tth-two-loop-mask223-all-five-invariants-signed-rustred-v1",
            "physical_target_source_graph": upper["source_graph"],
            "reusable_graph_classes": ["D0937 single closed light nf^1","D0496 zero closed-quark nf^0"],
            "external_chart": ["h","s","t13","t14","t23","t24"],
            "training_h": "1562500/3003289",
            "free_external_coordinates": ["s","t13","t14","t23","t24"],
            "observed_nonconstant_variables": ["D","t14","t23"],
            "global_denominator": {
                "factor": 16,
                "D_plus_shift_multiplicities": plan.pivots
            },
            "encoding": "[target_index, six_line_index, [[D_power,t14_power,t23_power,signed_integer],...]]; divide the numerator by the global denominator",
            "ordered_targets": plan.targets,
            "ordered_six_line_labels": plan.terminal,
            "rows": rows,
            "metrics": {
                "input_preparation_seconds": load_s,
                "native_compile_and_sparsity_setup_seconds": compile_s,
                "training": training,
                "native_RustRed_CRT_and_rational_reconstruction_seconds": lifting,
                "distinct_reconstructed_integer_coefficients": distinct_coefficients,
                "maximum_absolute_integer_coefficient": max_coeff,
                "observed_degrees_D_t14_t23": observed,
                "kinematic_total_degree_bound": k_degree,
                "dimension_degree_bound": d_degree,
                "cleared_nonzero_monomial_occurrences": monomials,
                "nonzero_matrix_cells": poly.len(),
                "tests": fresh,
                "all_exact_rational_check_seconds": exact_ref_seconds,
                "warm_loaded_polynomial_seconds_total_four_points": warm_eval_seconds,
                "elapsed_before_JSON_serialization_seconds": total.elapsed().as_secs_f64()
            }
        }),
    )
}
fn evaluate_mod(
    poly: &Polynomial,
    shape: &Shape,
    pivots: &BTreeMap<i16, usize>,
    d: &Q,
    chart: &[Q; 6],
    f: &Zp64,
) -> Result<SparseValues, String> {
    let p = f.get_prime();
    let coords = [
        residue(f, d)?,
        residue(f, &chart[3])?,
        residue(f, &chart[4])?,
    ];
    let den = residue(f, &cleared_value(pivots, d))?;
    if den == 0 {
        return Err("pole in fitted representation".into());
    }
    let norm = interpolation::pow(den, p - 2, p);
    let initial: Vec<_> = (0..shape.points())
        .map(|i| {
            let powers = shape.powers(i);
            (0..3).fold(norm, |v, j| {
                interpolation::mul(v, interpolation::pow(coords[j], powers[j] as u64, p), p)
            })
        })
        .collect();
    let mut out = SparseValues::new();
    for (&key, v) in poly {
        let value = v.iter().fold(0u64, |acc, &(i, c)| {
            let w = interpolation::mul(
                initial[i],
                i128::from(c).rem_euclid(i128::from(p)) as u64,
                p,
            );
            (acc + w) % p
        });
        if value != 0 {
            out.insert(key, value);
        }
    }
    Ok(black_box(out))
}
fn check_q(
    poly: &Polynomial,
    shape: &Shape,
    plan: &Plan,
    d: &Q,
    c: &[Q; 6],
    exact: &BTreeMap<Integral, RationalRow>,
) -> Result<usize, String> {
    let den = cleared_value(&plan.pivots, d);
    if den == 0 {
        return Err("singular analytic validation dimension".into());
    }
    let monomials: Vec<Q> = (0..shape.points())
        .map(|i| {
            let [a, b, e] = shape.powers(i);
            d.clone().pow(a as i32) * c[3].clone().pow(b as i32) * c[4].clone().pow(e as i32) / &den
        })
        .collect();
    let mut count = 0;
    for (i, n) in plan.targets.iter().enumerate() {
        let mut reconstructed = RationalRow::new();
        for (&(_, j), terms) in poly.range((i, 0)..=(i, usize::MAX)) {
            let value = terms
                .iter()
                .map(|&(ii, c)| monomials[ii].clone() * c)
                .sum::<Q>();
            if value != 0 {
                reconstructed.insert(plan.terminal[j], value);
            }
        }
        if reconstructed != exact[n] {
            return Err(format!("exact Q evaluation differs in native target {n:?}"));
        }
        count += reconstructed.len();
    }
    Ok(count)
}
