//! Recover the complete regulator dependence of each physical six-line tail using
//! an a priori denominator from the strictly decreasing triangular graph.
use super::super::lift::{
    lagrange,
    moments::{evaluate, series},
};
use super::{Complex, Integral, Q, System, physical::Source};
use serde_json::{Value, json};
use std::collections::BTreeMap;

fn times_linear(p: &[Q], a: i16, b: i16) -> Vec<Q> {
    let mut out = vec![Q::new(); p.len() + 1];
    for (i, v) in p.iter().enumerate() {
        out[i] += v.clone() * a;
        out[i + 1] += v.clone() * b;
    }
    out
}
type Sampled = [Vec<Complex>; 2];
pub(super) fn laurent(data: &Source, system: &System) -> Result<Value, String> {
    let mut denominator = data.upper_common_denominator.clone();
    for (&offset, &multiplicity) in &system.pivot_multiplicities {
        for _ in 0..multiplicity {
            denominator = times_linear(&denominator, 4 + offset, -2);
        }
    }
    let count = denominator.len() + data.numerator_degree();
    let mut xs = vec![];
    for i in 1..=3 * count {
        let x = Q::from((-(i as i32), 211));
        if evaluate(&denominator, &x) != 0 {
            xs.push(x);
        }
        if xs.len() == count {
            break;
        }
    }
    if xs.len() != count {
        return Err("insufficient regular data for dimension interpolation".into());
    }
    let mut sheets = BTreeMap::<Integral, Sampled>::new();
    for (i, e) in xs.iter().enumerate() {
        let factor = evaluate(&denominator, e);
        let (induced, full) = data.transferred_at(e, system)?;
        for (cohort, weights) in [induced, full].into_iter().enumerate() {
            for (n, a) in weights {
                let cells = sheets
                    .entry(n)
                    .or_insert_with(|| std::array::from_fn(|_| vec![[Q::new(), Q::new()]; count]));
                cells[cohort][i] = a.map(|v| v * &factor);
            }
        }
    }
    let points = [
        Q::from((3, 20)),
        Q::from((-3, 10)),
        Q::from((1, 11)),
        Q::from((-2, 19)),
    ];
    let hold = points
        .iter()
        .map(|e| data.transferred_at(e, system))
        .collect::<Result<Vec<_>, _>>()?;
    if hold
        .iter()
        .any(|(a, b)| a.keys().chain(b.keys()).any(|n| !sheets.contains_key(n)))
    {
        return Err("new physical tail on withheld regulator sample".into());
    }
    let basis = (0..count)
        .map(|j| {
            lagrange(
                &xs,
                &(0..count)
                    .map(|i| Q::from(usize::from(i == j)))
                    .collect::<Vec<_>>(),
            )
        })
        .collect::<Vec<_>>();
    let pole = denominator
        .iter()
        .position(|v| v != &0)
        .ok_or("vanishing common denominator")?;
    let mut ledger = vec![];
    let mut hist: [BTreeMap<isize, usize>; 2] = std::array::from_fn(|_| BTreeMap::new());
    let mut checks = 0;
    for (n, values) in sheets {
        let mut record = vec![];
        for cohort in 0..2 {
            let mut jet = vec![[0f64; 2]; pole + 5];
            let mut first = None;
            for j in 0..2 {
                let mut num = vec![Q::new(); count];
                for (i, b) in basis.iter().enumerate() {
                    let s = &values[cohort][i][j];
                    if s != &0 {
                        for (k, v) in b.iter().enumerate() {
                            num[k] += v.clone() * s;
                        }
                    }
                }
                for (i, (a, b)) in hold.iter().enumerate() {
                    let table = if cohort == 0 { a } else { b };
                    let want = table.get(&n).map(|w| w[j].clone()).unwrap_or_default();
                    if evaluate(&num, &points[i]) != want * evaluate(&denominator, &points[i]) {
                        return Err(format!(
                            "physical mask223 regulator interpolation failed for {n:?}, cohort {cohort}"
                        ));
                    }
                    checks += 1;
                }
                if let Some(v) = num.iter().position(|q| q != &0) {
                    first = Some(first.map_or(v, |k: usize| k.min(v)));
                }
                for (i, v) in series(&num, &denominator[pole..], pole + 4)
                    .into_iter()
                    .enumerate()
                {
                    jet[i][j] = v.to_f64();
                }
            }
            if let Some(i) = first {
                *hist[cohort].entry(i as isize - pole as isize).or_default() += 1;
            }
            record.push(jet);
        }
        ledger.push(json!([n, record[0], record[1]]));
    }
    Ok(
        json!({
            "verified_complex_components": checks,
            "fresh_epsilon": points.each_ref().map(ToString::to_string),
            "training_dimensions": count,
            "maximum_numerator_degree": count-1,
            "common_denominator_epsilon_ascending": denominator.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "first_stored_laurent_order": -(pole as isize),
            "last_stored_laurent_order": 4,
            "leading_order_histograms_induced_then_recombined": hist,
            "columns": ["signed_six_line_powers","mask223_contribution","after_adding_preexisting_full_source_weight"],
            "weights": ledger
        }),
    )
}
