//! Flavour-independent, dimensionally homogeneous signed massless two-loop propagator reductions.
use super::{
    Laporta, MASSLESS_PRODUCT, MASSLESS_SUNRISE, MasslessKite, Powers, Sector, VARS, Zp,
    labelled_kite_master,
};
use rustred::algebra::reconstruct::{
    Interpolator, Lift, RationalFunction, probe_points, reconstruction_primes,
};
use serde::Serialize;
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;

#[derive(Default, Serialize)]
struct ProbeTimings {
    cached_laporta_samples: usize,
    cached_laporta_seconds: f64,
    fresh_laporta_samples: usize,
    fresh_row_selection_seconds: f64,
    fresh_laporta_seconds: f64,
    independent_index_samples: usize,
    independent_index_seconds: f64,
}

struct Table {
    targets: Vec<Powers>,
    requested: usize,
    ordinary: Laporta<5>,
    index: MasslessKite,
    timings: ProbeTimings,
}
impl Table {
    fn new(input: &[Powers]) -> Result<Self, String> {
        if input.is_empty() || input.iter().collect::<BTreeSet<_>>().len() != input.len() {
            return Err("distinct nonempty propagator targets are required".into());
        }
        let mut targets = input.to_vec();
        for t in [MASSLESS_PRODUCT, MASSLESS_SUNRISE, [0, 1, 1, 0, 1]] {
            if !targets.contains(&t) {
                targets.push(t);
            }
        }
        let ordinary = Laporta::new(
            &Sector::Kite { massive: false }.source(None),
            &VARS,
            &targets,
        )?;
        Ok(Self {
            targets,
            requested: input.len(),
            ordinary,
            index: MasslessKite::new()?,
            timings: ProbeTimings::default(),
        })
    }
    /// Normalized coefficient pair in I(a)=s^(4-sum(a)) [CP(D) P + CS(D) S/s].
    fn sample(&mut self, prime: u64, d: u64, s: u64, fresh: bool) -> Result<Vec<u64>, String> {
        if s == 0 {
            return Err("vanishing external invariant".into());
        }
        let f = Zp64::new(prime);
        let x = f.to_element(s);
        let table = if fresh {
            let fam = Sector::Kite { massive: false }
                .source(Some((&Rational::from(d), &Rational::from(s))));
            let start = Instant::now();
            let fixed = Laporta::fixed_point(&fam, &self.targets, prime)?;
            self.timings.fresh_row_selection_seconds += start.elapsed().as_secs_f64();
            let start = Instant::now();
            let rows = fixed.residue_table(prime, &[], true)?;
            self.timings.fresh_laporta_seconds += start.elapsed().as_secs_f64();
            self.timings.fresh_laporta_samples += 1;
            rows
        } else {
            let start = Instant::now();
            let rows = self.ordinary.residue_table(prime, &[d, s], false)?;
            self.timings.cached_laporta_seconds += start.elapsed().as_secs_f64();
            self.timings.cached_laporta_samples += 1;
            rows
        };
        let map = table
            .masters
            .iter()
            .map(|&n| labelled_kite_master(n))
            .collect::<Result<Vec<_>, _>>()?;
        let mut values = vec![];
        let control = if fresh {
            let start = Instant::now();
            let rows = self
                .index
                .sample(prime, d, s, &self.targets[..self.requested])?;
            self.timings.independent_index_seconds += start.elapsed().as_secs_f64();
            self.timings.independent_index_samples += 1;
            Some(rows)
        } else {
            None
        };
        for (i, (n, r)) in self
            .targets
            .iter()
            .zip(&table.values)
            .take(self.requested)
            .enumerate()
        {
            let mut a = [f.zero(); 2];
            for (&v, m) in r.iter().zip(&map) {
                for j in 0..2 {
                    if m[j] != 0 {
                        f.add_assign(&mut a[j], &f.to_element(v));
                    }
                }
            }
            if let Some(reference) = &control
                && reference[i] != a.map(|v| f.from_element(&v))
            {
                return Err(format!(
                    "signed index and ordinary Laporta disagree for {n:?} at d={d},s={s}"
                ));
            }
            let exponent = n.iter().map(|a| i32::from(*a)).sum::<i32>() - 4;
            let factor = f.pow(&x, exponent.unsigned_abs().into());
            let factor = if exponent < 0 { f.inv(&factor) } else { factor };
            values.extend(
                [f.mul(&a[0], &factor), f.mul(&f.mul(&a[1], &x), &factor)]
                    .map(|v| f.from_element(&v)),
            );
        }
        Ok(values)
    }
}
fn poly(r: &RationalFunction) -> Value {
    json!({
        "numerator": r.numerator.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "denominator": r.denominator.iter().map(ToString::to_string).collect::<Vec<_>>()
    })
}
fn coordinate(f: &Zp64, v: Zp) -> u64 {
    f.from_element(&v)
}
pub fn reconstruct(
    targets: &[Powers],
    virtualities: &[(String, Rational)],
) -> Result<Value, String> {
    if virtualities.len() < 2 {
        return Err("at least two exact virtualities are required".into());
    }
    let start = Instant::now();
    let mut t = Table::new(targets)?;
    let primes = reconstruction_primes(42);
    let audit = Zp64::new(primes[38]);
    let setup = start.elapsed().as_secs_f64();
    let width = targets.len() * 2;
    let mut lifted = vec![Lift::carrying(); width];
    let mut accepted = vec![false; width];
    let mut used = vec![];
    let mut singular = 0;
    let mut checks = vec![];
    for (d, s) in probe_points(0xf013, primes[38], 2)
        .into_iter()
        .zip(probe_points(0x87d, primes[38], 2))
    {
        checks.push((d, t.sample(primes[38], d, s, true)?));
    }
    for (round, &p) in primes[..36].iter().enumerate() {
        let active: Vec<_> = accepted
            .iter()
            .enumerate()
            .filter_map(|(i, a)| (!*a).then_some(i))
            .collect();
        if active.is_empty() {
            break;
        }
        let f = Zp64::new(p);
        let mut fits = vec![Interpolator::new(3); active.len()];
        let mut regular = 0;
        for (d, s) in probe_points(0x1782 + round as u64, p, 64)
            .into_iter()
            .zip(probe_points(0x2b487 + round as u64, p, 64))
        {
            let vals = match t.sample(p, d, s, false) {
                Ok(v) => v,
                Err(e) => {
                    singular += 1;
                    if regular == 0 && singular > 8 {
                        return Err(e);
                    }
                    continue;
                }
            };
            for (&i, v) in active.iter().zip(&mut fits) {
                v.feed(&f, &f.to_element(d), &f.to_element(vals[i]));
            }
            regular += 1;
            if fits.iter().all(Interpolator::done) {
                break;
            }
        }
        for (&i, fit) in active.iter().zip(fits) {
            let (a, b) = fit
                .rational(&f)
                .ok_or("degree survey exhausted 64 dimension probes")?;
            lifted[i].add(&f, &a, &b);
            if let Some(r) = lifted[i].result() {
                accepted[i] = checks.iter().all(|(d, v)| {
                    r.evaluate(&audit, &audit.to_element(*d))
                        .is_some_and(|x| coordinate(&audit, x) == v[i])
                });
            }
        }
        used.push(json!({
            "prime": p,
            "accepted_dimension_and_virtuality_samples": regular,
            "remaining_cells": accepted.iter().filter(|v| !**v).count()
        }));
    }
    if !accepted.iter().all(|v| *v) {
        return Err("CRT height budget exhausted".into());
    }
    let funcs: Vec<_> = lifted
        .into_iter()
        .map(|l| l.result().unwrap().clone())
        .collect();
    let mut verification = vec![];
    for &p in &primes[40..] {
        let f = Zp64::new(p);
        for (event, s) in virtualities {
            let sr = coordinate(&f, super::image(&f, s)?);
            for dim in ["7/2", "23/5", "11/3"] {
                let dd = Rational::from(dim.parse::<rug::Rational>().map_err(|e| e.to_string())?);
                let d = coordinate(&f, super::image(&f, &dd)?);
                let row = t.sample(p, d, sr, true)?;
                for (i, r) in funcs.iter().enumerate() {
                    if !r
                        .evaluate(&f, &f.to_element(d))
                        .is_some_and(|v| coordinate(&f, v) == row[i])
                    {
                        return Err(format!(
                            "signed propagator reconstruction mismatch at cell {i}"
                        ));
                    }
                }
                verification.push(json!({
                    "event": event, "s": s.to_string(), "d": dim, "prime": p,
                    "cells": width,
                    "complete_native_row_reselection": true,
                    "independent_index_tensor": true
                }));
            }
        }
    }
    let rows: Vec<_> = targets
        .iter()
        .zip(funcs.chunks_exact(2))
        .map(|(powers, coefficients)| {
            let total_power: i32 = powers.iter().map(|&i| i32::from(i)).sum();
            json!({
                "powers": powers, "overall_s_power": 4 - total_power,
                "P": poly(&coefficients[0]), "S_over_s": poly(&coefficients[1])
            })
        })
        .collect();
    Ok(json!({
        "schema": "pp-tth-massless-two-loop-propagator-reconstruction-v1",
        "variable": "d",
        "routing": ["k²", "(k+q)²", "l²", "(l+q)²", "(k-l)²"],
        "normalization": "I(a)=s^(4-sum(a)) [C_P(d) P + C_S(d) S/s]",
        "basis": [MASSLESS_PRODUCT, MASSLESS_SUNRISE],
        "coefficient_order": "increasing powers of d",
        "native_selection": t.ordinary.stats,
        "raw_native_master_powers": t.ordinary.masters,
        "targets": rows, "training": used, "singular_training_samples": singular,
        "verification": verification, "setup_seconds": setup,
        "probe_timings": t.timings,
        "total_seconds": start.elapsed().as_secs_f64()
    }))
}
