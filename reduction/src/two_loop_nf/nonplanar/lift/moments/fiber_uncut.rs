//! Full ordinary row for every mixed (x,y,z) moment of rank at most six.
//! On the quadratic fiber, u=w-w* and delta_i w_j=C_ij-u_i u_j is logarithmic in B.
use super::super::{
    direct::{self, Derivatives, RawRow},
    monomial, top,
};
use super::{
    Complex, Fiber, Geometry, Powers, Q, Source, evaluate, lagrange, matvec, physical, scalar,
};
use crate::two_loop_nf::nonplanar::Chord;
use serde_json::{Value, json};
use std::collections::BTreeMap;

fn velocity(g: &Geometry, i: usize, x: &Q, y: &Q, z: &Q) -> Result<[Q; 12], String> {
    let f = Fiber::at(g, z)?;
    let w = [x.clone() - &f.center[0], y.clone() - &f.center[1]];
    let u = [Q::new(), z.clone(), x.clone(), y.clone()];
    let du = [
        Q::new(),
        Q::new(),
        f.covariance[i].clone() - w[i].clone() * &w[0],
        f.covariance[i + 1].clone() - w[i].clone() * &w[1],
    ];
    let v = g.v(z);
    let ev = matvec(&g.e, &v);
    let t = scalar(&v, &ev);
    if t == 0 {
        return Err("quartic branch divisor in transverse lift".into());
    }
    // l is fixed. Reproducing delta W fixes b while delta ln B=-2u_i fixes a.
    let a = -w[i].clone();
    let diff = std::array::from_fn(|j| du[j].clone() - a.clone() * &u[j]);
    let b = scalar(&diff, &ev) / t;
    let external = matvec(
        &g.e,
        &std::array::from_fn(|j| diff[j].clone() - b.clone() * &v[j]),
    );
    Ok([
        a,
        Q::new(),
        b,
        Q::new(),
        external[0].clone(),
        Q::new(),
        external[1].clone(),
        Q::new(),
        external[2].clone(),
        Q::new(),
        external[3].clone(),
        Q::new(),
    ])
}
fn multiply(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut out = vec![Q::new(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x.clone() * y;
        }
    }
    out
}
struct Shapes {
    center: [Vec<Q>; 2],
    cov: [Vec<Q>; 3],
}
impl Shapes {
    fn new(g: &Geometry) -> Result<Self, String> {
        let fs: Vec<_> = (-5..=-1)
            .map(|i| Fiber::at(g, &Q::from(i)))
            .collect::<Result<_, _>>()?;
        let zs: Vec<_> = fs[..3].iter().map(|f| f.z.clone()).collect();
        let poly = |f: fn(&Fiber, usize) -> &Q, i: usize| {
            lagrange(
                &zs,
                &fs[..3].iter().map(|v| f(v, i).clone()).collect::<Vec<_>>(),
            )
        };
        let center = std::array::from_fn(|j| poly(|v, i| &v.center[i], j));
        let cov = std::array::from_fn(|j| poly(|v, i| &v.covariance[i], j));
        if center.iter().any(|p| p[2] != 0)
            || fs[3..].iter().any(|v| {
                center
                    .iter()
                    .enumerate()
                    .any(|(j, p)| evaluate(p, &v.z) != v.center[j])
                    || cov
                        .iter()
                        .enumerate()
                        .any(|(j, p)| evaluate(p, &v.z) != v.covariance[j])
            })
        {
            return Err("stationary center/covariance polynomials failed".into());
        }
        Ok(Self { center, cov })
    }
    /// Exact independent polynomial (C_ij-u_i u_j) ∂_j f -(D-4)u_i f in the three ISPs.
    fn top_row(&self, f: [i16; 3], i: usize) -> RawRow {
        let mut out = RawRow::new();
        let mut add = |n: [i16; 3], poly: &[Q], coef: [i16; 2]| {
            for (j, v) in poly.iter().enumerate() {
                let cell = out
                    .entry(monomial(n[0], n[1], n[2] + j as i16))
                    .or_insert_with(|| [Q::new(), Q::new()]);
                for d in 0..2 {
                    cell[d] += v.clone() * coef[d];
                }
            }
        };
        let one = [Q::from(1)];
        let mut target = f;
        target[i] += 1;
        add(target, &one, [4, -1]);
        add(f, &self.center[i], [-4, 1]);
        for j in 0..2 {
            if f[j] == 0 {
                continue;
            }
            let n = f[j];
            let mut deriv = f;
            deriv[j] -= 1;
            add(deriv, &self.cov[i + j], [n, 0]);
            let mut both = deriv;
            both[i] += 1;
            both[j] += 1;
            add(both, &one, [-n, 0]);
            let mut wi = deriv;
            wi[i] += 1;
            add(wi, &self.center[j], [n, 0]);
            let mut wj = deriv;
            wj[j] += 1;
            add(wj, &self.center[i], [n, 0]);
            add(deriv, &multiply(&self.center[i], &self.center[j]), [-n, 0]);
        }
        out.retain(|_, c| c[0] != 0 || c[1] != 0);
        out
    }
}
struct Relation {
    target: Powers,
    generator: usize,
    shift: [i16; 3],
    row: RawRow,
}
fn relations(
    g: &Geometry,
    chords: &[Chord],
) -> Result<(Vec<Relation>, [super::super::Poly; 3], Value), String> {
    let gram = Shapes::new(g)?;
    let operators = [
        g.polynomial_velocity(2, |x, y, z| velocity(g, 0, x, y, z))?,
        g.polynomial_velocity(2, |x, y, z| velocity(g, 1, x, y, z))?,
    ];
    let jacobian = Derivatives::new(g, chords)?;
    let mut rules = vec![];
    let mut maxraw = 0;
    let mut minraw = usize::MAX;
    for degree_xy in (1..=6i16).rev() {
        for a in 0..=degree_xy {
            let b = degree_xy - a;
            for c in 0..=6 - degree_xy {
                let index = usize::from(a == 0);
                let mut shift = [a, b, c];
                shift[index] -= 1;
                let target = monomial(a, b, c);
                let row = jacobian.shifted(&operators[index], shift);
                let expected = gram.top_row(shift, index);
                if row
                    .iter()
                    .filter(|(k, _)| top(k))
                    .map(|(k, v)| (*k, v.clone()))
                    .collect::<RawRow>()
                    != expected
                {
                    return Err(format!(
                        "uncut loop derivative disagrees with independent transverse angular IBP at {a},{b},{c}"
                    ));
                }
                if expected.get(&target) != Some(&[Q::from(5 - degree_xy), Q::from(-1)])
                    || expected
                        .keys()
                        .any(|k| *k != target && -k[8] - k[9] >= degree_xy)
                {
                    return Err(format!(
                        "transverse IBP did not lower total x,y rank in {a},{b},{c}"
                    ));
                }
                let proper = row.len() - expected.len();
                minraw = minraw.min(proper);
                maxraw = maxraw.max(proper);
                rules.push(Relation {
                    target,
                    row,
                    generator: index,
                    shift,
                });
            }
        }
    }
    let transverse_count = rules.len();
    let velocity = g.polynomials()?;
    let quartic = direct::rows(g, chords, &velocity)?;
    for (n, row) in quartic.into_iter().enumerate().rev() {
        rules.push(Relation {
            target: monomial(0, 0, n as i16 + 3),
            generator: 2,
            shift: [0, 0, n as i16],
            row,
        });
    }
    let packet = |p: &super::super::Poly| {
        p.iter()
            .map(|(&(x, y, z, op), c)| json!([op, [x, y, z], c.to_string()]))
            .collect::<Vec<_>>()
    };
    let report = json!({"transverse_equations":transverse_count,"pure_quartic_equations":4,"transverse_ordinary_vectors":operators.iter().map(packet).collect::<Vec<_>>(),"transverse_raw_proper_terms_range":[minraw,maxraw],"quartic_ordinary_vector_terms":velocity.len()});
    let [first, second] = operators;
    Ok((rules, [first, second, velocity], report))
}
fn fold(
    source: &[Source],
    rules: &[Relation],
    eps: &Q,
    cohort: usize,
) -> Result<BTreeMap<Powers, Complex>, String> {
    let d: Q = Q::from(4) - eps.clone() * 2;
    let mut totals: BTreeMap<Powers, Complex> = source
        .iter()
        .filter(|s| cohort == 1 || s.pilot())
        .map(|s| (s.powers, physical(s, eps)))
        .collect();
    for rule in rules {
        let Some(w) = totals.remove(&rule.target) else {
            continue;
        };
        if w.iter().all(|v| v == &0) {
            continue;
        }
        let affine = |c: &[Q; 2]| c[0].clone() + d.clone() * &c[1];
        let pivot = affine(rule.row.get(&rule.target).ok_or("absent exact pivot")?);
        if pivot == 0 {
            return Err("exceptional dimension of the uncut recurrence".into());
        }
        let divide = [-w[0].clone() / &pivot, -w[1].clone() / pivot];
        for (key, v) in &rule.row {
            if *key == rule.target {
                continue;
            }
            let c = affine(v);
            if c == 0 {
                continue;
            }
            let out = totals.entry(*key).or_insert_with(|| [Q::new(), Q::new()]);
            for i in 0..2 {
                out[i] += c.clone() * &divide[i];
            }
        }
    }
    totals.retain(|_, v| v[0] != 0 || v[1] != 0);
    Ok(totals)
}
/// In any triangular path the mixed ranks 1..6 and pure z ranks 3..6 occur at most once
/// each. Their ten affine pivots bound the denominator; two can vanish at epsilon=0.
fn laurent(source: &[Source], rules: &[Relation]) -> Result<Value, String> {
    let mut denominator = vec![Q::from(1)];
    for (k, slope) in (0..6).map(|k| (k, -2)).chain((0..4).map(|k| (k, -4))) {
        denominator = multiply(&denominator, &[Q::from(k), Q::from(slope)]);
    }
    let source_degree = source
        .iter()
        .map(|s| s.weights.len() - 1)
        .max()
        .ok_or("empty physical tensor")?;
    let count = denominator.len() + source_degree;
    let xs: Vec<Q> = (1..=count).map(|i| Q::from((-(i as i32), 17))).collect();
    let mut values = BTreeMap::<Powers, Vec<Complex>>::new();
    for (i, e) in xs.iter().enumerate() {
        let divisor = evaluate(&denominator, e);
        if divisor == 0 {
            return Err("singular geometric interpolation stencil".into());
        }
        for (key, v) in fold(source, rules, e, 1)? {
            let v_all = values
                .entry(key)
                .or_insert_with(|| vec![[Q::new(), Q::new()]; count]);
            v_all[i] = v.map(|x| x * &divisor);
        }
    }
    let unit_basis: Vec<Vec<Q>> = (0..count)
        .map(|j| {
            lagrange(
                &xs,
                &(0..count)
                    .map(|i| Q::from(usize::from(i == j)))
                    .collect::<Vec<_>>(),
            )
        })
        .collect();
    let points = [Q::from((3, 20)), Q::from((-3, 10)), Q::from((1, 11))];
    let holds: Vec<_> = points
        .iter()
        .map(|e| fold(source, rules, e, 1))
        .collect::<Result<_, _>>()?;
    if holds
        .iter()
        .any(|h| h.keys().any(|k| !values.contains_key(k)))
    {
        return Err("uncut coefficient was zero at every training point only".into());
    }
    let min = denominator
        .iter()
        .position(|d| d != &0)
        .ok_or("vanishing common denominator")?;
    let mut output = vec![];
    let mut orders = BTreeMap::<isize, usize>::new();
    let mut checked = 0;
    for (key, vals) in values {
        let mut series: Vec<[f64; 2]> = vec![[0., 0.]; min + 5];
        let mut leading = isize::MAX;
        for j in 0..2 {
            let mut numerator = vec![Q::new(); count];
            for (i, coefficients) in unit_basis.iter().enumerate() {
                for (k, v) in coefficients.iter().enumerate() {
                    numerator[k] += v.clone() * &vals[i][j];
                }
            }
            for (e, h) in points.iter().zip(&holds) {
                let expected = h.get(&key).map(|v| v[j].clone()).unwrap_or_default();
                if evaluate(&numerator, e) != expected * evaluate(&denominator, e) {
                    return Err(format!(
                        "fixed-dimension uncut weight failed a holdout in {key:?}"
                    ));
                }
                checked += 1;
            }
            if let Some(n) = numerator.iter().position(|c| c != &0) {
                leading = leading.min(n as isize - min as isize);
            }
            for (term, result) in super::series(&numerator, &denominator[min..], min + 4)
                .into_iter()
                .zip(&mut series)
            {
                result[j] = term.to_f64();
            }
        }
        if !top(&key) && leading != isize::MAX {
            *orders.entry(leading).or_default() += 1;
        }
        output.push(json!([key, series]));
    }
    Ok(
        json!({"variable":"epsilon=(4-d)/2","common_denominator_epsilon_low_to_high":denominator.iter().map(ToString::to_string).collect::<Vec<_>>(),"bounded_numerator_degree":count-1,"exact_training_dimensions":count,"fresh_exact_regulator_values":points.map(|e|e.to_string()),"fresh_exact_real_imaginary_cells":checked,"min_laurent_order":-(min as i32),"max_laurent_order":4,"proper_leading_order_histogram":orders,"top_and_proper_laurent_weights_binary64":output,"exact_replay":"Apply the preceding triangular ordinary equations to the binary-rational physical numerator at any regular regulator."}),
    )
}
pub(super) fn document(s: &[Source], g: &Geometry, chords: &[Chord]) -> Result<Value, String> {
    let (rules, _, vectors) = relations(g, chords)?;
    let raw:Vec<_>=rules.iter().map(|r|json!({"target":r.target,"terms":r.row.iter().map(|(k,c)|json!([k,[c[0].to_string(),c[1].to_string()]])).collect::<Vec<_>>() })).collect();
    let mut samples = vec![];
    for eps in [Q::from((3, 20)), Q::from((-3, 10))] {
        let expected = super::sums(s, &g.quartic(), &eps)?;
        for cohort in 0..2 {
            let totals = fold(s, &rules, &eps, cohort)?;
            let actual: Vec<_> = totals.keys().filter(|k| top(k)).copied().collect();
            let masters = [monomial(0, 0, 0), monomial(0, 0, 1), monomial(0, 0, 2)];
            if actual.iter().any(|k| !masters.contains(k)) {
                return Err("noncanonical top term after exact uncut recurrence".into());
            }
            let zero = [Q::new(), Q::new()];
            for (i, k) in masters.iter().enumerate() {
                if totals.get(k).unwrap_or(&zero) != &expected[cohort][i] {
                    return Err(
                        "uncut weighted recurrence disagrees with independent fiber integration"
                            .into(),
                    );
                }
            }
            let weights: Vec<_> = totals
                .iter()
                .filter(|(k, _)| !top(k))
                .map(|(k, w)| json!([k, w.each_ref().map(Q::to_f64)]))
                .collect();
            let mut sectors = BTreeMap::<u16, usize>::new();
            for (k, _) in totals.iter().filter(|(k, _)| !top(k)) {
                let mask = k[..8]
                    .iter()
                    .enumerate()
                    .fold(0u16, |a, (i, p)| a | (u16::from(*p > 0) << i));
                *sectors.entry(mask).or_default() += 1;
            }
            let contact: BTreeMap<_, _> = s
                .iter()
                .filter(|v| cohort == 1 && !v.is_top())
                .map(|v| (v.powers, physical(v, &eps)))
                .filter(|(_, w)| w[0] != 0 || w[1] != 0)
                .collect();
            let mut overlap = 0;
            let mut exact_cancellations = 0;
            for (k, c) in &contact {
                match totals.get(k) {
                    None => {
                        overlap += 1;
                        exact_cancellations += 1;
                    }
                    Some(w) if w != c => overlap += 1,
                    _ => (),
                }
            }
            let provenance = json!({"native_nonzero":contact.len(),"induced_and_native":overlap,"native_only":contact.len()-overlap,"induced_only":weights.len()+exact_cancellations-contact.len(),"exact_cancellations":exact_cancellations});
            samples.push(json!({"epsilon":eps.to_string(),"cohort":if cohort==0{"first_uncut_control_overlap"}else{"full_source"},"source_count":s.iter().filter(|v|cohort==1||v.pilot()).count(),"top_coefficients":expected[cohort].each_ref().map(|v|v.each_ref().map(Q::to_f64)),"proper_labels":weights.len(),"proper_provenance":provenance,"proper_counts_by_sector_mask":sectors,"proper_weights_binary64":weights}));
        }
    }
    let jets = laurent(s, &rules)?;
    Ok(
        json!({"uncut_physical_laurent":jets,"vectors":vectors,"raw_uncut_ordinary_equations":raw,"equation_convention":"sum_j(a_j+d*b_j) I_j = 0, terms as [powers,[a_j,b_j]], ordered for recursive substitution","weighted_uncut_samples":samples}),
    )
}

/// Match every uncut coefficient to the independently prepared RustRed sparse row at this prime
/// and differentiate the original momentum-space integrand directly at three fresh loop points.
pub(in crate::two_loop_nf::nonplanar) fn certificate(
    templates: &crate::two_loop_nf::GeneratedRows<11>,
    field: &symbolica::domains::finite_field::Zp64,
    coordinates: &[crate::two_loop_nf::Zp],
    chart: &[symbolica::prelude::Rational; 6],
    chords: &[Chord],
) -> Result<Value, String> {
    use super::super::{Row, add, check_divergence, compact};
    use crate::two_loop_nf::nonplanar::image;
    use symbolica::{domains::RingOps, prelude::Rational};
    let start = std::time::Instant::now();
    let g = Geometry::new(chart)?;
    let (relations, operators, _) = relations(&g, chords)?;
    let residues = operators
        .iter()
        .map(|op| {
            op.iter()
                .map(|(&k, c)| Ok((k, image(field, &Rational::from(c.clone()))?)))
                .collect::<Result<Vec<_>, String>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut output = vec![];
    let mut terms = 0;
    let mut trials = 0;
    for r in relations {
        let mut native = Row::new();
        let weights: Vec<_> = residues[r.generator]
            .iter()
            .map(|&((x, y, z, op), w)| ((x + r.shift[0], y + r.shift[1], z + r.shift[2], op), w))
            .collect();
        for &((x, y, z, op), w) in &weights {
            for (k, c) in templates.row(field, coordinates, monomial(x, y, z), &[(op, 1)])? {
                add(field, &mut native, k, field.mul(&c, &w));
            }
        }
        compact(field, &mut native);
        let mut exact = Row::new();
        for (&k, c) in &r.row {
            let a = image(field, &Rational::from(c[0].clone()))?;
            let b = image(field, &Rational::from(c[1].clone()))?;
            add(
                field,
                &mut exact,
                k,
                field.add(&a, &field.mul(&coordinates[0], &b)),
            );
        }
        compact(field, &mut exact);
        if exact != native {
            return Err(format!("RustRed/full exact mismatch for {:?}", r.target));
        }
        let fresh = check_divergence(field, coordinates, chords, &weights, 0, &native)?;
        let proper = exact.keys().filter(|k| !top(k)).count();
        terms += exact.len();
        trials += fresh;
        output.push(json!({"target":r.target,"native_operator_seeds":weights.len(),"independent_exact_terms":exact.len(),"proper_terms":proper,"off_cut_checks":fresh}));
    }
    Ok(
        json!({"equations":output,"checked_integral_terms":terms,"direct_off_cut_integrands":trials,"seconds":start.elapsed().as_secs_f64()}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_rank_six_lifts_keep_the_lower_sector_and_have_regular_cut_weights() -> Result<(), String>
    {
        let doc: Value = serde_json::from_str(include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../benchmarks/two-loop-eight-line-classification.json"
        )))
        .map_err(|e| e.to_string())?;
        let (_, chords, _) = crate::two_loop_nf::nonplanar::physical_family(&doc)?;
        let g = Geometry::from_exact(
            [
                "12/23",
                "778/21",
                "-376063/14448",
                "-159/25",
                "-103/16",
                "-134237/8925",
            ]
            .map(|v| v.parse().unwrap()),
        )?;
        let (rules, operators, _) = relations(&g, &chords)?;
        assert_eq!(rules.len(), 81);
        assert_eq!(
            operators.iter().map(|p| p.len()).collect::<Vec<_>>(),
            [10, 11, 48]
        );
        assert!(rules.iter().all(|row| row.row.keys().any(|p| !top(p))));
        let f = (-9..=-1)
            .map(|i| Fiber::at(&g, &Q::from(i)))
            .collect::<Result<Vec<_>, _>>()?;
        let source = [Source {
            moment: [2, 3, 1],
            powers: monomial(2, 3, 1),
            weights: vec![[Q::from(4), Q::from(-3)]],
            geometry: super::super::geometry(&f[..7], &f[7..], [2, 3, 1])?,
        }];
        let e = Q::from((-1, 8));
        let w = fold(&source, &rules, &e, 1)?;
        let cut = super::super::sums(&source, &g.quartic(), &e)?;
        for (i, expected) in cut[1].iter().enumerate() {
            assert_eq!(w.get(&monomial(0, 0, i as i16)), Some(expected));
        }
        assert!(fold(&source, &rules, &Q::new(), 1).is_err());
        assert!(super::super::sums(&source, &g.quartic(), &Q::new()).is_ok());
        Ok(())
    }
}
