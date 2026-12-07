//! Reconstruct the two unpinched gluon powers in epsilon at complete exact physical events.
use super::*;
use rustred::algebra::reconstruct::{
    Interpolator, Lift, RationalFunction, probe_points, reconstruction_primes,
};

fn labels() -> Vec<Powers> {
    let mut list = BTreeSet::from([corner(-1), corner(0)]);
    for c in -1..=2 {
        for j in 1..5 {
            let mut u = corner(c + 1);
            u[j] = 0;
            list.insert(u);
            for i in 1..5 {
                if i != j {
                    let mut u = dot(c, i);
                    u[j] = 0;
                    list.insert(u);
                }
            }
        }
    }
    list.into_iter().collect()
}
fn sample(
    ops: &GeneratedRows<5>,
    route: PentagonRoute,
    chart: &[Rational; 6],
    p: u64,
    e: u64,
    columns: &[Powers],
    audit: bool,
) -> Result<Vec<u64>, String> {
    let f = Zp64::new(p);
    let mut point = [f.zero(); 7];
    let eps = f.to_element(e);
    point[0] = f.sub(&f.to_element(4), &f.mul(&f.to_element(2), &eps));
    for (var, v) in point[1..].iter_mut().zip(chart) {
        *var = image(&f, v)?;
    }
    let (table, _) = native(&f, point, ops, eps, audit, -1)?;
    if audit && table != Chords::new(&f, point, route)?.solve(-1)? {
        return Err("fresh signed chord check failed".into());
    }
    let mut result = vec![];
    for row in &table[..2] {
        if row.keys().any(|k| columns.binary_search(k).is_err()) {
            return Err("modular outer basis has an unexpected column".into());
        }
        result.extend(
            columns
                .iter()
                .map(|k| row.get(k).map_or(0, |v| f.from_element(v))),
        );
    }
    Ok(result)
}
fn fit_event(
    ops: &GeneratedRows<5>,
    route: PentagonRoute,
    name: &str,
    chart: &[Rational; 6],
    columns: &[Powers],
) -> Result<Value, String> {
    let start = Instant::now();
    let primes = reconstruction_primes(132);
    let check_prime = primes[128];
    let check = Zp64::new(check_prime);
    let checks: Vec<_> = probe_points(0x2da351, check_prime, 2)
        .into_iter()
        .map(|e| sample(ops, route, chart, check_prime, e, columns, true).map(|r| (e, r)))
        .collect::<Result<_, _>>()?;
    let width = 2 * columns.len();
    let mut lifts = vec![Lift::carrying(); width];
    let mut done = vec![false; width];
    let mut training = vec![];
    let mut rejected = 0;
    for (j, &p) in primes[..128].iter().enumerate() {
        let active: Vec<_> = (0..width).filter(|i| !done[*i]).collect();
        if active.is_empty() {
            break;
        }
        let mut fits = vec![Interpolator::new(3); active.len()];
        let f = Zp64::new(p);
        let mut used = 0;
        for e in probe_points(0xca8e + j as u64, p, 28) {
            let vals = match sample(ops, route, chart, p, e, columns, false) {
                Ok(v) => v,
                Err(cause) => {
                    rejected += 1;
                    if used == 0 && rejected > 16 {
                        return Err(cause);
                    }
                    continue;
                }
            };
            for (&i, fit) in active.iter().zip(&mut fits) {
                fit.feed(&f, &f.to_element(e), &f.to_element(vals[i]));
            }
            used += 1;
            if fits.iter().all(Interpolator::done) {
                break;
            }
        }
        for (&i, interp) in active.iter().zip(fits) {
            let (a, b) = interp
                .rational(&f)
                .ok_or("degree survey exceeded 28 outer samples")?;
            lifts[i].add(&f, &a, &b);
            if let Some(r) = lifts[i].result() {
                done[i] = checks.iter().all(|(e, v)| {
                    r.evaluate(&check, &check.to_element(*e))
                        .is_some_and(|x| check.from_element(&x) == v[i])
                });
            }
        }
        training.push(json!({"prime":p,"sample_epsilons":used,"remaining_coefficients":done.iter().filter(|v|!**v).count()}));
    }
    if let Some(i) = done.iter().position(|&v| !v) {
        return Err(format!(
            "rational height budget 128 x 62 bits exhausted at outer cell {i}"
        ));
    }
    let fitted: Vec<RationalFunction> = lifts
        .into_iter()
        .map(|l| l.result().unwrap().clone())
        .collect();
    let mut held = vec![];
    for &p in &primes[130..] {
        let f = Zp64::new(p);
        for e in probe_points(0xd0911, p, 3) {
            let fresh = sample(ops, route, chart, p, e, columns, true)?;
            for (i, (r, v)) in fitted.iter().zip(fresh).enumerate() {
                if !r
                    .evaluate(&f, &f.to_element(e))
                    .is_some_and(|x| f.from_element(&x) == v)
                {
                    return Err(format!(
                        "fresh epsilon reconstruction mismatch on cell {i} at {name}"
                    ));
                }
            }
            held.push(json!({"prime":p,"epsilon_residue":e,"cells":width,"fresh_rows_and_chord_solve":true}));
        }
    }
    let mut rows = vec![];
    for (c, functions) in fitted.chunks_exact(columns.len()).enumerate() {
        let mut terms = vec![];
        for (n, r) in columns.iter().zip(functions) {
            if r.numerator.iter().all(|x| x == &Rational::from(0)) {
                continue;
            }
            terms.push(json!({"powers":n,"numerator":r.numerator.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator":r.denominator.iter().map(ToString::to_string).collect::<Vec<_>>()}));
        }
        rows.push(json!({"target":corner(c as i16+1),"terms":terms}));
    }
    Ok(
        json!({"event":name,"chart":chart.iter().map(ToString::to_string).collect::<Vec<_>>(),"rows":rows,"training":training,"singular_training_samples":rejected,"tentative_lift_audit_prime":check_prime,"final_heldout_checks":held,"total_seconds":start.elapsed().as_secs_f64()}),
    )
}
pub fn fit(route: PentagonRoute, events: &[(String, [Rational; 6])]) -> Result<Value, String> {
    let s = source(route);
    let ops = GeneratedRows::compile(&s, &ROUTED_VARS, 5)?;
    let columns = labels();
    let mut results = vec![];
    for (name, chart) in events {
        results.push(fit_event(&ops, route, name, chart, &columns)?);
    }
    Ok(
        json!({"schema":"pp-tth-fractional-outer-reconstruction-v1","sector":route.name(),"variable":"epsilon","d":"4-2*epsilon","coefficient_order":"low to high powers of epsilon","first_power":"original integer c in X^c, with A=B=1; outer fractional exponent c+epsilon","source":s,"basis_columns":columns,"top_basis":[corner(-1),corner(0)],"entries":results}),
    )
}
