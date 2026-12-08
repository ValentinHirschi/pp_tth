//! Exact Q[D,t14,t23] remainder of every uncut ordinary equation after substituting
//! the persisted reduction. Integer scaling clears both the raw and fitted rows.
use super::*;
use std::collections::btree_map::Entry;
type Power = [usize; 3];
type Mono = (usize, Power);
type RawLin = BTreeMap<Integral, [i64; 4]>;
struct Fits {
    by_target: BTreeMap<Integral, Vec<(usize, Vec<(Power, i64)>)>>,
    lower: BTreeMap<Integral, usize>,
    denominator: Vec<i128>,
}
fn integer(x: Q) -> Result<i64, String> {
    x.to_string()
        .parse()
        .map_err(|_| format!("expected an exact small integer, got {x}"))
}
impl Fits {
    fn parse(fit: &Value) -> Result<Self, String> {
        let labels = match fit["schema"].as_str() {
            Some("pp-tth-two-loop-mask223-all-five-invariants-signed-rustred-v1") => {
                "ordered_six_line_labels"
            }
            Some("pp-tth-mask223-six-line-descendant-all-five-v1") => "ordered_five_line_labels",
            Some("pp-tth-mask223-five-line-descendant-all-five-v1") => "ordered_four_line_labels",
            _ => return Err("unsupported reduction schema".into()),
        };
        let targets: Vec<Integral> =
            serde_json::from_value(fit["ordered_targets"].clone()).map_err(|e| e.to_string())?;
        let sector = mask(targets.first().ok_or("empty persisted transfer")?);
        let terminal: Vec<Integral> =
            serde_json::from_value(fit[labels].clone()).map_err(|e| e.to_string())?;
        let lower: BTreeMap<_, _> = terminal
            .iter()
            .copied()
            .enumerate()
            .map(|(i, n)| (n, i))
            .collect();
        let mut by_target: BTreeMap<_, Vec<(usize, Vec<(Power, i64)>)>> =
            targets.iter().map(|&n| (n, vec![])).collect();
        if lower.len() != terminal.len()
            || by_target.len() != targets.len()
            || targets.iter().any(|n| mask(n) != sector)
            || terminal
                .iter()
                .any(|n| mask(n).count_ones() + 1 != sector.count_ones())
        {
            return Err("duplicate or invalid scalar labels in stored matrix".into());
        }
        let mut cells = BTreeSet::new();
        for row in fit["rows"].as_array().ok_or("missing stored entries")? {
            let (i, j, monomials): (usize, usize, Vec<(usize, usize, usize, i64)>) =
                serde_json::from_value(row.clone()).map_err(|e| e.to_string())?;
            if i >= targets.len()
                || j >= terminal.len()
                || monomials.is_empty()
                || !cells.insert((i, j))
            {
                return Err("empty, repeated or invalid stored matrix cell".into());
            }
            let mut seen = BTreeSet::new();
            let mut out = vec![];
            for (a, b, c, n) in monomials {
                let power = [a, b, c];
                if n == 0 || !seen.insert(power) {
                    return Err("zero or duplicate stored monomial".into());
                }
                out.push((power, n));
            }
            by_target.get_mut(&targets[i]).unwrap().push((j, out));
        }
        let pivots: BTreeMap<i16, usize> = serde_json::from_value(
            fit["global_denominator"]["D_plus_shift_multiplicities"].clone(),
        )
        .map_err(|e| e.to_string())?;
        let mut denominator = vec![i128::from(
            fit["global_denominator"]["factor"]
                .as_i64()
                .ok_or("invalid common denominator")?,
        )];
        for (offset, n) in pivots {
            for _ in 0..n {
                let mut next = vec![0; denominator.len() + 1];
                for (i, &a) in denominator.iter().enumerate() {
                    next[i] += a * i128::from(offset);
                    next[i + 1] += a;
                }
                denominator = next;
            }
        }
        if denominator.last() == Some(&0) {
            return Err("singular identically zero common denominator".into());
        }
        Ok(Self {
            by_target,
            lower,
            denominator,
        })
    }
}
fn analytic_row(chords: &[Chord], n: Integral) -> Result<RawLin, String> {
    let eval = |d: i32, t14: i32, t23: i32| -> Result<BTreeMap<Integral, i64>, String> {
        let mut c = std::array::from_fn(|_| Q::new());
        c[3] = Q::from(t14);
        c[4] = Q::from(t23);
        Triangle::new(chords, &c)?
            .equation(n)?
            .into_iter()
            .map(|(k, [a, b])| Ok((k, integer((a + b * d) * 2)?)))
            .collect()
    };
    // Each raw scalar coefficient is affine in D, t14, t23 independently. This
    // follows directly from the three shifted dot products; the other Mandelstams
    // and h do not enter the ordinary divergence in these coordinates.
    let values = [
        eval(0, 0, 0)?,
        eval(1, 0, 0)?,
        eval(0, 1, 0)?,
        eval(0, 0, 1)?,
    ];
    let all: BTreeSet<_> = values.iter().flat_map(|v| v.keys().copied()).collect();
    Ok(all
        .into_iter()
        .map(|k| {
            let vals = values.each_ref().map(|m| m.get(&k).copied().unwrap_or(0));
            (
                k,
                [
                    vals[0],
                    vals[1] - vals[0],
                    vals[2] - vals[0],
                    vals[3] - vals[0],
                ],
            )
        })
        .collect())
}
fn add(map: &mut BTreeMap<Mono, i128>, key: Mono, v: i128) -> Result<(), String> {
    if v == 0 {
        return Ok(());
    }
    match map.entry(key) {
        Entry::Vacant(z) => {
            z.insert(v);
        }
        Entry::Occupied(mut z) => {
            let next = z
                .get()
                .checked_add(v)
                .ok_or("integer overflow in exact graph identity")?;
            if next == 0 {
                z.remove();
            } else {
                z.insert(next);
            }
        }
    }
    Ok(())
}
fn residual(data: &Fits, raw: &RawLin) -> Result<(BTreeMap<Mono, i128>, usize), String> {
    let mut out = BTreeMap::new();
    let mut products = 0;
    for (k, c) in raw {
        for (i, &coef) in c.iter().enumerate().filter(|(_, v)| **v != 0) {
            let v = i128::from(coef);
            if let Some(row) = data.by_target.get(k) {
                for (j, terms) in row {
                    for &(mut power, m) in terms {
                        if i > 0 {
                            power[i - 1] += 1;
                        }
                        add(&mut out, (*j, power), v * i128::from(m))?;
                        products += 1;
                    }
                }
            } else {
                let j = *data.lower.get(k).ok_or_else(|| {
                    format!("proper term absent from fitted scalar labels: {k:?}")
                })?;
                for (p, &m) in data
                    .denominator
                    .iter()
                    .enumerate()
                    .filter(|(_, m)| **m != 0)
                {
                    let mut exp = [p, 0, 0];
                    if i > 0 {
                        exp[i - 1] += 1;
                    }
                    add(
                        &mut out,
                        (j, exp),
                        v.checked_mul(m).ok_or("denominator product overflow")?,
                    )?;
                    products += 1;
                }
            }
        }
    }
    Ok((out, products))
}
pub fn certify(classification: &Value, fit: &Value) -> Result<Value, String> {
    let at = Instant::now();
    let (_, chords, _) = physical_family(classification)?;
    let mut data = Fits::parse(fit)?;
    let parse_s = at.elapsed().as_secs_f64();
    let clock = Instant::now();
    let mut products = 0usize;
    let mut raw_terms = 0;
    let sector = mask(data.by_target.keys().next().ok_or("empty reduced sector")?);
    let unit_key: Integral = std::array::from_fn(|j| i16::from(j < 8 && sector & (1 << j) != 0));
    let mut unit = None;
    for &n in data.by_target.keys() {
        let row = analytic_row(&chords, n)?;
        raw_terms += row.len();
        let (difference, count) = residual(&data, &row)?;
        if let Some((key, v)) = difference.first_key_value() {
            return Err(format!(
                "nonzero integer polynomial residual for seed {n:?}, daughter and power {key:?}: {v}"
            ));
        }
        products += count;
        if n == unit_key {
            unit = Some(row);
        }
    }
    let certify_s = clock.elapsed().as_secs_f64();
    let corner = unit.ok_or("no scalar corner to perturb")?;
    data.by_target
        .get_mut(&unit_key)
        .and_then(|r| r.first_mut())
        .and_then(|(_, t)| t.first_mut())
        .ok_or("empty scalar corner")?
        .1 += 1;
    let (injected, _) = residual(&data, &corner)?;
    if injected.is_empty() {
        return Err("deliberately damaged independent scalar coefficient went undetected".into());
    }
    Ok(
        json!({
            "schema": "pp-tth-mask223-all-five-exact-polynomial-certificate-v1",
            "ring": "Z[D,t14,t23], independent of s,t13,t24,h by the uncut divergence in the eleven scalar coordinates",
            "rows_with_identically_zero_residual": data.by_target.len(),
            "proper_line_count": sector.count_ones()-1,
            "proper_labels": data.lower.len(),
            "raw_terms": raw_terms,
            "integer_monomial_products_accumulated": products,
            "nonzero_checksums_after_unit_coefficient_corruption": injected.len(),
            "parse_seconds": parse_s,
            "exact_polynomial_substitution_seconds": certify_s,
            "seconds": at.elapsed().as_secs_f64()
        }),
    )
}

/// Independently eliminate the complete shifted triangle over the polynomial ring.
/// The common denominator bounds all signed rows before any elimination. Dividing
/// the current polynomial numerator by the known linear pivot must leave zero remainder.
pub fn exact(classification: &Value, upper: &Value, full: &Value) -> Result<Value, String> {
    let start = Instant::now();
    let source = physical::Source::new(upper, full)?;
    let targets = source.targets()?;
    exact_targets(classification, &source.chart, targets, start)
}
pub(super) fn exact_targets(
    classification: &Value,
    chart: &[Q; 6],
    requested: Vec<Integral>,
    start: Instant,
) -> Result<Value, String> {
    let source_s = start.elapsed().as_secs_f64();
    let at = Instant::now();
    let (_, chords, _) = physical_family(classification)?;
    let structure = System::new(&Triangle::new(&chords, chart)?, &requested)?;
    let targets: Vec<_> = structure
        .equations
        .iter()
        .map(|(k, _)| *k)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let terminal: Vec<_> = structure.terminal.iter().copied().collect();
    let mut den = vec![16i128];
    for (&offset, &count) in &structure.pivot_multiplicities {
        for _ in 0..count {
            let mut next = vec![0; den.len() + 1];
            for (i, &m) in den.iter().enumerate() {
                next[i] += m * i128::from(offset);
                next[i + 1] += m;
            }
            den = next;
        }
    }
    let mut data = Fits {
        by_target: BTreeMap::new(),
        lower: terminal.iter().enumerate().map(|(i, &n)| (n, i)).collect(),
        denominator: den,
    };
    let build_s = at.elapsed().as_secs_f64();
    let at = Instant::now();
    let mut divisions = 0;
    let mut products = 0;
    let mut generated = 0;
    for &(n, _) in structure.equations.iter().rev() {
        let mut terms = analytic_row(&chords, n)?;
        generated += terms.len();
        let pivot = terms.remove(&n).ok_or("native scalar pivot is absent")?;
        if pivot[1..] != [2, 0, 0] || pivot[0] % 2 != 0 {
            return Err("unexpected factor on D in raw triangle".into());
        }
        let shift = i128::from(pivot[0] / 2);
        let (rhs, count) = residual(&data, &terms)?;
        products += count;
        let mut channels: BTreeMap<(usize, usize, usize), Vec<i128>> = BTreeMap::new();
        for ((j, [q, x, y]), v) in rhs {
            if v % 2 != 0 {
                return Err("nonintegral numerator after clearing the raw factor of two".into());
            }
            let h = channels.entry((j, x, y)).or_default();
            if h.len() <= q {
                h.resize(q + 1, 0);
            }
            h[q] = -v / 2;
        }
        let mut row = BTreeMap::<usize, Vec<(Power, i64)>>::new();
        for ((j, x, y), coeffs) in channels {
            let mut carry = 0i128;
            for a in (1..coeffs.len()).rev() {
                carry = coeffs[a] - shift * carry;
                if carry != 0 {
                    let c = i64::try_from(carry)
                        .map_err(|_| "coefficient exceeds exact output width")?;
                    row.entry(j).or_default().push(([a - 1, x, y], c));
                }
            }
            if coeffs[0] != shift * carry {
                return Err(format!(
                    "nonzero exact synthetic-division remainder in {n:?}, lower {j}"
                ));
            }
            divisions += 1;
        }
        data.by_target.insert(n, row.into_iter().collect());
    }
    let solve_s = at.elapsed().as_secs_f64();
    let mut nonzeros = 0;
    let mut occurrences = 0;
    let mut highest = 0;
    let mut exps = [0usize; 3];
    let mut rows = vec![];
    for (i, n) in targets.iter().enumerate() {
        for (j, terms) in &data.by_target[n] {
            nonzeros += 1;
            occurrences += terms.len();
            let mut ordered = terms.clone();
            // Same kinematic graded order as the finite-field interpolation.
            ordered.sort_by_key(|([d, x, y], _)| (*d, x + y, *x));
            for (p, c) in &ordered {
                for j in 0..3 {
                    exps[j] = exps[j].max(p[j]);
                }
                highest = highest.max(c.unsigned_abs());
            }
            rows.push(json!([
                i,
                j,
                ordered
                    .iter()
                    .map(|([d, x, y], c)| (d, x, y, c))
                    .collect::<Vec<_>>()
            ]));
        }
    }
    let mut export = json!({
        "schema": "pp-tth-two-loop-mask223-all-five-invariants-signed-rustred-v1",
        "producer": "independent exact shifted-coordinate recurrence and integer polynomial division",
        "native_mask": structure.sector,
        "ordered_targets": targets,
        "global_denominator": {
            "factor": 16,
            "D_plus_shift_multiplicities": structure.pivot_multiplicities
        },
        "rows": rows
    });
    match structure.sector.count_ones() {
        7 => export["ordered_six_line_labels"] = json!(terminal),
        6 => {
            export["ordered_five_line_labels"] = json!(terminal);
            export["schema"] = json!("pp-tth-mask223-six-line-descendant-all-five-v1");
        }
        5 => {
            export["ordered_four_line_labels"] = json!(terminal);
            export["schema"] = json!("pp-tth-mask223-five-line-descendant-all-five-v1");
        }
        _ => return Err("unsupported number of triangle propagators".into()),
    }

    let proof = certify(classification, &export)?;
    Ok(
        json!({
            "schema": "pp-tth-mask223-independent-exact-polynomial-elimination-v1",
            "transfer": export,
            "substitution_check": proof,
            "metrics": {
                "source_checks_and_preparation_seconds": source_s,
                "structural_setup_seconds": build_s,
                "exact_symbolic_elimination_seconds": solve_s,
                "demanded_targets": requested.len(),
                "raw_rows": data.by_target.len(),
                "raw_terms": generated,
                "nonzero_matrix_cells": nonzeros,
                "integer_monomial_products_before_exact_division": products,
                "exact_univariate_divisions": divisions,
                "fitted_monomial_occurrences": occurrences,
                "maximum_absolute_integer": highest,
                "maximum_degrees_D_t14_t23": exps,
                "seconds": start.elapsed().as_secs_f64()
            }
        }),
    )
}
