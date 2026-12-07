//! Ben-Or/Tiwari sparse numerator support discovery on a geometric progression.
//! Factors of the denominator are independently tested on ordinary affine lines.
use super::polynomial::{Factor, Powers, monomial, monomials};
use super::sampling::{Count, Degrees, Oracle, random_points, to_elements};
use rustred::algebra::reconstruct::{Zp, rational_image};
use serde_json::{Value, json};
use std::collections::{BTreeSet, HashMap};
use symbolica::domains::RingOps;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::prelude::Ring;

struct Recurrence {
    c: Vec<Zp>,
    previous: Vec<Zp>,
    len: usize,
    gap: usize,
    last: Zp,
    zero_run: usize,
    values: Vec<Zp>,
}

impl Recurrence {
    fn new(f: &Zp64) -> Self {
        Self {
            c: vec![f.one()],
            previous: vec![f.one()],
            len: 0,
            gap: 1,
            last: f.one(),
            zero_run: 0,
            values: Vec::new(),
        }
    }
    /// Berlekamp–Massey for S[n]+C1 S[n-1]+...+CL S[n-L]=0.
    fn feed(&mut self, f: &Zp64, value: Zp) {
        let n = self.values.len();
        self.values.push(value);
        let mut delta = value;
        for j in 1..=self.len {
            f.add_mul_assign(&mut delta, &self.c[j], &self.values[n - j]);
        }
        if f.is_zero(&delta) {
            self.gap += 1;
            self.zero_run += 1;
            return;
        }
        let update_len = 2 * self.len <= n;
        let old = if update_len {
            Some(self.c.clone())
        } else {
            None
        };
        let scale = f.mul(&delta, &f.try_inv(&self.last).unwrap());
        self.c
            .resize(self.c.len().max(self.previous.len() + self.gap), f.zero());
        for (j, p) in self.previous.iter().enumerate() {
            f.sub_mul_assign(&mut self.c[j + self.gap], &scale, p);
        }
        self.zero_run = 0;
        if let Some(old) = old {
            self.len = n + 1 - self.len;
            self.previous = old;
            self.last = delta;
            self.gap = 1;
        } else {
            self.gap += 1;
        }
    }
    fn ready(&self) -> bool {
        self.zero_run >= 4 && self.values.len() >= 2 * self.len + 4
    }
    fn is_root(&self, f: &Zp64, x: &Zp) -> bool {
        let mut result = f.one();
        for c in self.c.iter().take(self.len + 1).skip(1) {
            result = f.add(&f.mul(&result, x), c);
        }
        f.is_zero(&result)
    }
}

/// All outputs in this fallback have a completely matched denominator. Unknown
/// residual poles must remain in a rational fit and are never silently cleared.
pub(super) fn discover_support(
    oracle: &Oracle<'_>,
    dims: usize,
    shapes: &[Degrees],
    factors: &[Factor],
    bounds: &[Vec<usize>],
    primes: &[u64],
    candidate_limit: usize,
    sample_limit: usize,
) -> Result<(Vec<Vec<Powers>>, Vec<Value>), String> {
    let candidates: Vec<_> = shapes
        .iter()
        .zip(bounds)
        .map(|(s, b)| monomials(dims, s.numerator, candidate_limit, Some(b)))
        .collect::<Result<_, _>>()?;
    let union: BTreeSet<_> = candidates.iter().flat_map(|m| m.iter().cloned()).collect();
    let mut diagnostics = Vec::new();
    let mut old = Vec::new();
    for (run, &p) in primes.iter().enumerate() {
        let f = Zp64::new(p);
        let seed = 0xb93455283202u64.wrapping_add(run as u64);
        let raw = random_points(dims, 2, p, seed);
        let mut point = to_elements(&f, &raw[0]);
        let bases = to_elements(&f, &raw[1]);
        let mut values = HashMap::new();
        let mut roots = BTreeSet::new();
        let mut count = Count::new(p, seed);
        for m in &union {
            let v = monomial(&f, m, &bases);
            if !roots.insert(f.from_element(&v)) {
                break;
            }
            values.insert(m.clone(), v);
        }
        if values.len() != union.len() {
            diagnostics.push(json!({"samples":count,"retry":"nonseparating multiplicative bases"}));
            continue;
        }
        let mut rec: Vec<_> = (0..shapes.len()).map(|_| Recurrence::new(&f)).collect();
        let active: BTreeSet<_> = shapes
            .iter()
            .flat_map(|s| {
                s.multiplicities
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| **v != 0)
                    .map(|(i, _)| i)
            })
            .collect();
        let modular: Option<Vec<_>> = factors
            .iter()
            .enumerate()
            .map(|(i, fac)| {
                if !active.contains(&i) {
                    return Some(Vec::new());
                }
                fac.polynomial
                    .iter()
                    .map(|(m, v)| Some((m, rational_image(v, &f)?)))
                    .collect::<Option<Vec<_>>>()
            })
            .collect();
        let Some(modular) = modular else {
            diagnostics.push(json!({"samples":count,"retry":"bad coefficient prime"}));
            continue;
        };
        let mut profile = None;
        for _ in 0..sample_limit {
            let raw: Vec<_> = point.iter().map(|v| f.from_element(v)).collect();
            let Some(ys) = count.sample(oracle, &raw, shapes.len())? else {
                break;
            };
            let factor_values: Vec<_> = modular
                .iter()
                .map(|poly| {
                    let mut sum = f.zero();
                    for (m, c) in poly {
                        f.add_mul_assign(&mut sum, c, &monomial(&f, m, &point));
                    }
                    sum
                })
                .collect();
            if active.iter().any(|i| f.is_zero(&factor_values[*i])) {
                break;
            }
            for ((r, y), s) in rec.iter_mut().zip(&ys).zip(shapes) {
                if s.remaining_denominator != 0 {
                    r.feed(&f, f.zero());
                    continue;
                }
                let mut cleared = f.to_element(*y);
                for (j, &m) in s.multiplicities.iter().enumerate() {
                    if m > 0 {
                        f.mul_assign(&mut cleared, &f.pow(&factor_values[j], m as u64));
                    }
                }
                r.feed(&f, cleared);
            }
            if rec.iter().all(Recurrence::ready) {
                // The characteristic polynomial roots identify monomials, not their coefficients.
                let mut found = Vec::new();
                for (r, support) in rec.iter().zip(&candidates) {
                    let mut want: Vec<_> = if r.len == 0 {
                        Vec::new()
                    } else {
                        support
                            .iter()
                            .filter(|m| r.is_root(&f, &values[*m]))
                            .cloned()
                            .collect()
                    };
                    if want.len() != r.len {
                        break;
                    }
                    if want.is_empty() {
                        want.push(vec![0; dims]);
                    }
                    found.push(want);
                }
                if found.len() == shapes.len() {
                    profile = Some(found);
                    break;
                }
            }
            for (x, base) in point.iter_mut().zip(&bases) {
                f.mul_assign(x, base);
            }
        }
        let orders = rec.iter().map(|r| r.len).collect::<Vec<_>>();
        let maximum = orders.iter().copied().max().unwrap_or(0);
        let too_short =
            profile.is_none() && count.accepted == sample_limit && 2 * maximum + 4 > sample_limit;
        diagnostics.push(json!({"samples":count,"candidate_union":union.len(),"max_recurrence_order":maximum,"observed_prefix_linear_complexities":orders,"complete":profile.is_some()}));
        if too_short {
            return Err(json!({"reason":"geometric sequence budget exhausted","configured_sequence_length":sample_limit,
                "observed_lower_bound_on_largest_numerator_support":maximum,"prime_runs":diagnostics}).to_string());
        }
        if let Some(shape) = profile {
            if old.contains(&shape) {
                return Ok((shape, diagnostics));
            }
            old.push(shape);
        }
    }
    Err(format!(
        "sparse support could not be reproduced on two disjoint primes: {}",
        json!(diagnostics)
    ))
}
