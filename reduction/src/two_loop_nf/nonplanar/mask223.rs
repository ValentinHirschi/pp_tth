//! Fixed native seven-line sector 223. The inner massless triangle is attached to a
//! massless external beam and the virtuality of an existing spectator denominator.
use super::{Chord, GeneratedRows, Integral, Zp, family, image, physical_family, solve};
use crate::routed::ROUTED_VARS;
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::Ring;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::prelude::Rational;

mod offcut;
pub mod parametric;
mod physical;
mod regulator;
type Affine = [Q; 2];
type Equation = BTreeMap<Integral, Affine>;
type RationalRow = BTreeMap<Integral, Q>;
type Complex = [Q; 2];
const SECTOR: u16 = 223;
const UNIT: Integral = [1, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0];
fn mask(n: &Integral) -> u16 {
    n[..8]
        .iter()
        .enumerate()
        .fold(0, |m, (i, &a)| m | (u16::from(a > 0) << i))
}
fn order(n: &Integral) -> (i16, i16) {
    (n[0] + n[3], -n[5] - n[8] - n[9])
}
fn zero() -> Affine {
    [Q::new(), Q::new()]
}
fn add(row: &mut Equation, k: Integral, a: Q) {
    if a != 0 {
        row.entry(k).or_insert_with(zero)[0] += a;
    }
}
fn move_power(mut n: Integral, raised: usize, removed: usize) -> Integral {
    n[raised] += 1;
    n[removed] -= 1;
    n
}
struct Triangle {
    p2_t: Q,
    p1_tb: Q,
}
impl Triangle {
    fn new(chords: &[Chord], chart: &[Q; 6]) -> Result<Self, String> {
        let expected: [[i16; 6]; 8] = [
            [0, 1, -1, -1, 0, 0],
            [0, 1, 0, 0, 0, 0],
            [1, -1, 0, 0, 0, 0],
            [1, -1, 0, 1, 0, 0],
            [1, 0, -1, 0, 0, 0],
            [1, 0, 0, 0, 0, 0],
            [0, 1, -1, -1, 0, 1],
            [0, 1, 0, 0, -1, 0],
        ];
        if chords.len() != 8
            || chords
                .iter()
                .enumerate()
                .any(|(i, (m, r))| *r != expected[i] || m != if i >= 6 { "top" } else { "zero" })
        {
            return Err("native eight-line parent differs from the signed mask223 routing".into());
        }
        Ok(Self {
            p2_t: (Q::from(1) - &chart[4]) / 2,
            p1_tb: (Q::from(1) - &chart[3]) / 2,
        })
    }
    /// ∂k·[(k−l+p2) F], in the actual eleven scalar coordinates.
    fn equation(&self, n: Integral) -> Result<Equation, String> {
        let sector = mask(&n);
        if sector & 0b0001_1101 != 0b0001_1101 || n[5] > 0 || n[8..].iter().any(|&a| a > 0) {
            return Err(
                "triangle source requires A, B, C and D1 with signed numerator coordinates".into(),
            );
        }
        let (a, b, c) = (n[2], n[3], n[4]);
        let (r, x, y) = (-n[5], -n[8], -n[9]);
        let mut row = Equation::from([(n, [Q::from(r + x + y - a - 2 * b - c), Q::from(1)])]);
        add(&mut row, move_power(n, 2, 3), Q::from(-a));
        add(&mut row, move_power(n, 4, 3), Q::from(-c));
        add(&mut row, move_power(n, 4, 0), Q::from(c));
        // q∂D6=D6+D4−D2+2Z.
        if r > 0 {
            add(&mut row, move_power(n, 5, 3), Q::from(r));
            add(&mut row, move_power(n, 5, 1), Q::from(-r));
            add(&mut row, move_power(n, 5, 10), Q::from(2 * r));
        }
        // q∂X=X+p2·pt+(D8−D2)/2.
        if x > 0 {
            let mut next = n;
            next[8] += 1;
            add(&mut row, next, self.p2_t.clone() * x);
            add(&mut row, move_power(n, 8, 7), Q::from((x, 2)));
            add(&mut row, move_power(n, 8, 1), Q::from((-x, 2)));
        }
        // q∂Y=Y−p1·ptbar+(D1−D7)/2.
        if y > 0 {
            let mut next = n;
            next[9] += 1;
            add(&mut row, next, -self.p1_tb.clone() * y);
            add(&mut row, move_power(n, 9, 0), Q::from((y, 2)));
            add(&mut row, move_power(n, 9, 6), Q::from((-y, 2)));
        }
        row.retain(|_, v| v[0] != 0 || v[1] != 0);
        if row
            .keys()
            .any(|k| *k != n && mask(k) == sector && order(k) >= order(&n))
        {
            return Err("triangle lowering produced a nondecreasing inner seed".into());
        }
        Ok(row)
    }
}
struct System {
    sector: u16,
    equations: Vec<(Integral, Equation)>,
    terminal: BTreeSet<Integral>,
    pivot_multiplicities: BTreeMap<i16, usize>,
}
impl System {
    fn new(t: &Triangle, requested: &[Integral]) -> Result<Self, String> {
        let sector = mask(requested.first().ok_or("empty signed triangle demand")?);
        if requested.iter().any(|n| mask(n) != sector) {
            return Err("mixed source sectors in one triangular elimination".into());
        }
        let mut todo: Vec<_> = requested.to_vec();
        let mut raw = BTreeMap::new();
        let mut terminal = BTreeSet::new();
        while let Some(n) = todo.pop() {
            if raw.contains_key(&n) {
                continue;
            }
            let row = t.equation(n)?;
            for &k in row.keys() {
                if k == n {
                    continue;
                }
                if mask(&k) == sector {
                    todo.push(k);
                } else {
                    if mask(&k).count_ones() + 1 != sector.count_ones() {
                        return Err(
                            "single triangle step did not remove exactly one positive line".into(),
                        );
                    }
                    terminal.insert(k);
                }
            }
            raw.insert(n, row);
        }
        let mut equations: Vec<_> = raw.into_iter().collect();
        equations.sort_by_key(|(n, _)| (order(n), *n));
        let mut counts: BTreeMap<Integral, BTreeMap<i16, usize>> = BTreeMap::new();
        let mut maximum: BTreeMap<i16, usize> = BTreeMap::new();
        for (n, row) in &equations {
            let mut bound = BTreeMap::<i16, usize>::new();
            for k in row.keys().filter(|k| *k != n && mask(k) == sector) {
                for (&p, &m) in &counts[k] {
                    let a = bound.entry(p).or_default();
                    *a = (*a).max(m);
                }
            }
            let offset = row[n][0]
                .to_string()
                .parse::<i16>()
                .map_err(|_| "noninteger shift of dimension pivot")?;
            *bound.entry(offset).or_default() += 1;
            for (&p, &m) in &bound {
                let a = maximum.entry(p).or_default();
                *a = (*a).max(m);
            }
            counts.insert(*n, bound);
        }
        equations.reverse();
        Ok(Self {
            sector,
            equations,
            terminal,
            pivot_multiplicities: maximum,
        })
    }
    fn reduce(&self, dim: &Q) -> Result<BTreeMap<Integral, RationalRow>, String> {
        let mut solved: BTreeMap<Integral, RationalRow> = BTreeMap::new();
        for (n, row) in self.equations.iter().rev() {
            let coeff = |c: &Affine| c[0].clone() + dim.clone() * &c[1];
            let p = coeff(&row[n]);
            if p == 0 {
                return Err(format!(
                    "exceptional triangular pivot at D={dim}, target {n:?}"
                ));
            }
            let mut out = RationalRow::new();
            for (k, c) in row {
                if k == n {
                    continue;
                }
                let factor = -coeff(c) / &p;
                if let Some(child) = solved.get(k) {
                    for (tail, v) in child {
                        *out.entry(*tail).or_default() += factor.clone() * v;
                    }
                } else {
                    if mask(k) == self.sector {
                        return Err("topological triangle solve missed interior row".into());
                    }
                    *out.entry(*k).or_default() += factor;
                }
            }
            out.retain(|_, v| v != &0);
            solved.insert(*n, out);
        }
        Ok(solved)
    }
}
fn exact_row(r: &RationalRow) -> Value {
    json!(
        r.iter()
            .map(|(n, c)| json!([n, c.to_string()]))
            .collect::<Vec<_>>()
    )
}
pub fn transfer(classification: &Value, upper: &Value, full: &Value) -> Result<Value, String> {
    let clock = Instant::now();
    let (_, chords, maps) = physical_family(classification)?;
    let data = physical::Source::new(upper, full)?;
    let triangle = Triangle::new(&chords, &data.chart)?;
    let targets = data.targets()?;
    let system = System::new(&triangle, &targets)?;
    let raw:Vec<_>=system.equations.iter().map(|(n,r)|json!({
        "target": n,
        "sum_a_plus_Db_times_I_is_zero": r.iter().map(|(k,c)|json!([k,c.each_ref().map(ToString::to_string)])).collect::<Vec<_>>()
    })).collect();
    let mut samples = vec![];
    for e in [Q::from((3, 20)), Q::from((-3, 10)), Q::from((1, 11))] {
        let d: Q = Q::from(4) - e.clone() * 2;
        let solved = system.reduce(&d)?;
        let physical = data.apply(&e, &system, &solved)?;
        samples.push(json!({"D":d.to_string(),"epsilon":e.to_string(),"all_unit_to_six_lines":exact_row(&solved[&UNIT]),"physical":physical}));
    }
    let mut direct_loop_checks = 0;
    for d in [Q::from((37, 10)), Q::from((23, 5))] {
        direct_loop_checks += offcut::check(&system, &chords, &data.chart, &d)?;
    }
    let regulator = regulator::laurent(&data, &system)?;
    let tails: Vec<_> = system.terminal.iter().copied().collect();
    let masks = system
        .terminal
        .iter()
        .fold(BTreeMap::<u16, usize>::new(), |mut counts, k| {
            *counts.entry(mask(k)).or_default() += 1;
            counts
        });
    Ok(
        json!({
            "schema": "pp-tth-nonplanar-seven-line-native-mask223-v1",
            "graph": upper["source_graph"],
            "sector": upper["source_sector"],
            "helicity": upper["helicity"],
            "colour": upper["colour"],
            "chart": upper["chart"],
            "parent_native_routings": maps,
            "paper_parent": {
                "native_mask": 223,
                "paper_T1_mask": 127,
                "beam_exchange": false,
                "top_exchange": true
            },
            "triangular_ledger": {
                "denominator_power_order": "ordinary_8_then_X_Y_Z",
                "raw_exact_equations": raw,
                "ordered_physical_requests": targets,
                "signed_physical_targets": targets.len(),
                "all_unit": UNIT,
                "unweighted_terminal_labels": tails,
                "unweighted_terminals_by_native_mask": masks,
                "common_dimensional_pivots_max_multiplicity": system.pivot_multiplicities,
                "maximum_numerator_degrees_D6_X_Y_Z": (0..4).map(|i|targets.iter().map(|n|-n[[5,8,9,10][i]]).max()).collect::<Vec<_>>()
            },
            "off_shell_exact_integrand_checks": direct_loop_checks,
            "physical_regulator_weights": regulator,
            "samples": samples,
            "seconds": clock.elapsed().as_secs_f64()
        }),
    )
}
pub fn verify(
    classification: &Value,
    upper: &Value,
    full: &Value,
    paper: [Q; 6],
) -> Result<Value, String> {
    let (_, chords, _) = physical_family(classification)?;
    let data = physical::Source::new(upper, full)?;
    let targets = data.targets()?;
    let start = Instant::now();
    let native = GeneratedRows::<11>::compile(&family(&chords)?, &ROUTED_VARS, 12)?;
    let setup = start.elapsed().as_secs_f64();
    let mut samples = vec![];
    for (event, chart) in [("archived", data.chart), ("Agarwal-paper1", paper)] {
        let system = System::new(&Triangle::new(&chords, &chart)?, &targets)?;
        for (d, p) in [
            (Q::from((37, 10)), 1_000_000_007u64),
            (Q::from((23, 5)), 1_000_000_009u64),
        ] {
            let off_shell = offcut::check(&system, &chords, &chart, &d)?;
            let f = Zp64::new(p);
            let im = |x: &Q| image(&f, &Rational::from(x.clone()));
            let point: Vec<_> = std::iter::once(&d)
                .chain(&chart)
                .map(im)
                .collect::<Result<_, _>>()?;
            let mut cols: Vec<_> = system.equations.iter().map(|(n, _)| *n).collect();
            cols.extend(&system.terminal);
            let indices: BTreeMap<_, _> = cols
                .iter()
                .enumerate()
                .map(|(i, &n)| (n, i as u32))
                .collect();
            let clock = Instant::now();
            let mut cells = vec![];
            let mut terms = 0;
            for (n, equation) in &system.equations {
                let mut rhs = native.row(&f, &point, *n, &[(0, 1), (2, -1), (6, 1)])?;
                rhs.retain(|_, w| !f.is_zero(w));
                let mut analytic = BTreeMap::<Integral, Zp>::new();
                for (k, c) in equation {
                    let v = im(&(c[0].clone() + d.clone() * &c[1]))?;
                    if !f.is_zero(&v) {
                        analytic.insert(*k, v);
                    }
                }
                if rhs != analytic {
                    return Err(format!(
                        "raw native triangle IBP mismatch in {n:?} at {event}, D={d}, p={p}"
                    ));
                }
                terms += rhs.len();
                let mut row: Vec<_> = rhs.iter().map(|(k, &w)| (indices[k], w)).collect();
                row.sort_by_key(|r| r.0);
                cells.push(row);
            }
            let raw_time = clock.elapsed().as_secs_f64();
            let a = solve(&f, &cells, &cols, &targets, false)?;
            let b = solve(&f, &cells, &cols, &targets, true)?;
            if a.rows != b.rows || a.rank != system.equations.len() || a.rank != b.rank {
                return Err("ordinary full native forward/reverse row bases differ".into());
            }
            let clock = Instant::now();
            let solved = system.reduce(&d)?;
            let mut checked = 0;
            let mut nonzero_target_tails = 0;
            for (n, actual) in targets.iter().zip(&a.rows) {
                let expected: Result<BTreeMap<_, _>, String> = solved[n]
                    .iter()
                    .map(|(&k, w)| Ok((k, f.from_element(&im(w)?))))
                    .collect();
                let expected = expected?
                    .into_iter()
                    .filter(|(_, w)| *w != 0)
                    .collect::<BTreeMap<_, _>>();
                if *actual != expected {
                    return Err(format!(
                        "full signed native/Euler recurrence lower tails differ in {n:?}"
                    ));
                }
                checked += system.terminal.len();
                nonzero_target_tails += expected.len();
            }
            samples.push(json!({
                "event": event,
                "D": d.to_string(),
                "prime": p,
                "rank": a.rank,
                "rows": cells.len(),
                "cols": cols.len(),
                "raw_terms_compared": terms,
                "direct_exact_off_shell_integrands": off_shell,
                "physical_targets": targets.len(),
                "proper_labels": system.terminal.len(),
                "target_terminal_cells_compared_including_zeros": checked,
                "nonzero_reduced_signed_terms": nonzero_target_tails,
                "raw_generation_and_check_seconds": raw_time,
                "forward_seconds": a.elapsed,
                "reverse_seconds": b.elapsed,
                "exact_triangular_and_comparison_seconds": clock.elapsed().as_secs_f64()
            }));
        }
    }
    Ok(
        json!({
            "schema": "pp-tth-native-mask223-seven-line-ibp-controls-v1",
            "setup_seconds": setup,
            "samples": samples,
            "seconds": start.elapsed().as_secs_f64()
        }),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn scalar_and_signed_dots_lose_a_line_through_the_triangle_identity() -> Result<(), String> {
        let t = Triangle {
            p2_t: Q::from((5, 3)),
            p1_tb: Q::from((7, 5)),
        };
        let mut signed = UNIT;
        signed[3] = 2;
        signed[5] = -1;
        signed[8] = -1;
        signed[9] = -1;
        let system = System::new(&t, &[UNIT, signed])?;
        let d = Q::from((37, 10));
        let native = system.reduce(&d)?;
        let corner = &native[&UNIT];
        assert_eq!(corner.len(), 3);
        assert_eq!(corner[&move_power(UNIT, 2, 3)], Q::from((-10, 3)));
        assert_eq!(corner[&move_power(UNIT, 4, 3)], Q::from((-10, 3)));
        assert_eq!(corner[&move_power(UNIT, 4, 0)], Q::from((10, 3)));
        let masks: BTreeSet<_> = native[&signed].keys().map(mask).collect();
        assert_eq!(masks, BTreeSet::from([95, 159, 215, 221, 222]));
        assert!(system.reduce(&Q::from(4)).is_err());
        Ok(())
    }
}
