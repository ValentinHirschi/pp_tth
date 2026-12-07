//! Index-parametric one-loop IBP, obtained from RustRed's ordinary generator before fixing the indices.
//! Contractions with k+r_i give an active-line system for all I(n+e_j) at a common n.
//! A lower dot count or a pinched line on the right makes the recursion triangular.

use rustred::algebra::Coefficient;
use rustred::family::IntegralFamily;
use rustred::identity::ParametricIbpGenerator;
use rustred::solver::sector_box::IdentityRouter;
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, FiniteFieldElement, ToFiniteField, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Integer;
use symbolica::tensors::matrix::Matrix;

type Zp = FiniteFieldElement<u64>;
type IndexRule<const N: usize> = Vec<([i16; N], Coefficient)>;

fn coefficient_image(coefficient: &Coefficient, point: &[Zp], f: &Zp64) -> Result<Zp, String> {
    let evaluate = |p: &rustred::algebra::CoefficientPolynomial| {
        p.evaluate_with_coeff_map(|c| c.to_finite_field(f), &point[..p.nvars()], f)
    };
    let denominator = evaluate(&coefficient.denominator);
    if f.is_zero(&denominator) {
        return Err("singular input IBP coefficient".into());
    }
    Ok(f.div(&evaluate(&coefficient.numerator), &denominator))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Projection {
    Full,
    Top,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct RuleStats {
    pub generic_ibp_identities: usize,
    pub index_systems: usize,
    pub instantiated_rows: usize,
    pub pivots: usize,
    pub rows_terms: usize,
    pub null_transfer_identities: usize,
    pub on_shell_ibp_rows: usize,
}

pub struct ParametricProbe<const N: usize> {
    rules: Vec<IndexRule<N>>,
    parameter_map: Vec<usize>,
    chords: [[i16; N]; N],
    zero_sectors: BTreeSet<u32>,
    equal_mass_null_pairs: Vec<(usize, usize)>,
    massless_on_shell_star: Option<(usize, u32)>,
    dimension_slot: usize,
    pub build_seconds: f64,
}

impl<const N: usize> ParametricProbe<N> {
    pub(crate) fn new(
        family: &IntegralFamily,
        coords: &[&str],
        chords: [[i16; N]; N],
    ) -> Result<Self, String> {
        let start = Instant::now();
        let generator = ParametricIbpGenerator::try_new(family).map_err(|e| e.to_string())?;
        let batch = generator
            .prepare_ordinary_ibp()
            .map_err(|e| e.to_string())?;
        let rows = (0..batch.len()).map(|ord| batch.generate(ord)).collect();
        let relations = batch
            .complete(rows)
            .map_err(|e| e.to_string())?
            .into_relations();
        if relations.len() != N {
            return Err("one loop and a complete chord basis are required".into());
        }
        let mut rules = Vec::with_capacity(N);
        for relation in relations {
            let mut terms = Vec::new();
            for (shift, coef) in relation.terms() {
                let shift: [i64; N] = shift
                    .values()
                    .try_into()
                    .map_err(|_| "wrong identity arity")?;
                terms.push((
                    shift.map(|v| i16::try_from(v).expect("ordinary IBP shifts are unit shifts")),
                    coef.raw().clone(),
                ));
            }
            rules.push(terms);
        }
        let parameter_map = family
            .coefficient_context()
            .parameter_names()
            .iter()
            .map(|name| {
                coords
                    .iter()
                    .position(|v| v == name)
                    .ok_or_else(|| format!("no coordinate for {name}"))
            })
            .collect::<Result<_, _>>()?;
        let router = IdentityRouter::new(family).map_err(|e| e.to_string())?;
        let mut zero_sectors = BTreeSet::new();
        for mask in 0..1u32 << N {
            if router
                .is_zero_bits(u64::from(mask))
                .map_err(|e| e.to_string())?
            {
                zero_sectors.insert(mask);
            }
        }
        Ok(Self {
            rules,
            parameter_map,
            chords,
            zero_sectors,
            equal_mass_null_pairs: vec![],
            massless_on_shell_star: None,
            dimension_slot: family
                .coefficient_context()
                .parameter_names()
                .iter()
                .position(|x| x == "d")
                .ok_or("missing dimension")?,
            build_seconds: start.elapsed().as_secs_f64(),
        })
    }

    /// Family identities on exact on-shell boundaries. Pair orientation fixes the representative tadpole.
    pub(crate) fn boundary_sectors(
        mut self,
        pairs: &[(usize, usize)],
        star: Option<(usize, u32)>,
    ) -> Self {
        self.equal_mass_null_pairs = pairs.to_vec();
        self.massless_on_shell_star = star;
        self
    }

    pub fn table(
        &self,
        prime: u64,
        point: &[u64],
        targets: &[[i16; N]],
        masters: &[[i16; N]],
        projection: Projection,
    ) -> Result<(Vec<Vec<u64>>, RuleStats), String> {
        if !(3..1u64 << 63).contains(&prime) || !Integer::from(prime).is_prime(0) {
            return Err("expected an odd prime below 2^63".into());
        }
        if point.len() != self.parameter_map.len() || point.iter().any(|&p| p >= prime) {
            return Err("bad finite-field coordinates".into());
        }
        if projection == Projection::Top && masters != [[1; N]] {
            return Err("top projection requires scalar top-sector basis".into());
        }
        let f = Zp64::new(prime);
        let point = self
            .parameter_map
            .iter()
            .map(|&k| f.to_element(point[k]))
            .collect();
        let mut reducer = AtPoint {
            generator: self,
            field: f,
            point,
            masters,
            projection,
            cache: BTreeMap::new(),
            stats: RuleStats {
                generic_ibp_identities: self.rules.len(),
                ..RuleStats::default()
            },
        };
        let mut values = Vec::new();
        for n in targets {
            values.push(
                reducer
                    .reduce(*n)?
                    .iter()
                    .map(|v| reducer.field.from_element(v))
                    .collect(),
            );
        }
        Ok((values, reducer.stats))
    }
}

struct AtPoint<'a, const N: usize> {
    generator: &'a ParametricProbe<N>,
    field: Zp64,
    point: Vec<Zp>,
    masters: &'a [[i16; N]],
    projection: Projection,
    cache: BTreeMap<[i16; N], Vec<Zp>>,
    stats: RuleStats,
}

impl<const N: usize> AtPoint<'_, N> {
    fn reduce(&mut self, n: [i16; N]) -> Result<Vec<Zp>, String> {
        let mask = n
            .iter()
            .enumerate()
            .fold(0u32, |m, (i, &x)| m | (u32::from(x > 0) << i));
        let mut base = vec![self.field.zero(); self.masters.len()];
        if self.generator.zero_sectors.contains(&mask)
            || (self.projection == Projection::Top && mask != (1u32 << N) - 1)
        {
            return Ok(base);
        }
        if let Some(j) = self.masters.iter().position(|m| *m == n) {
            base[j] = self.field.one();
            return Ok(base);
        }
        if let Some(cached) = self.cache.get(&n) {
            return Ok(cached.clone());
        }
        if n.iter().any(|&x| x < 0) {
            return Err(format!("irreducible numerator {n:?} in an active sector"));
        }
        // At equal masses and (r_i-r_j)^2=0 the Feynman denominator after a shift
        // is independent of the combining parameter: I(a,b)=I_tad(a+b).
        for &(from, to) in &self.generator.equal_mass_null_pairs {
            if n[from] > 0 && mask & !((1 << from) | (1 << to)) == 0 {
                let mut translated = n;
                translated[to] = translated[to]
                    .checked_add(n[from])
                    .ok_or("power overflow")?;
                translated[from] = 0;
                self.stats.null_transfer_identities += 1;
                let result = self.reduce(translated)?;
                self.cache.insert(n, result.clone());
                return Ok(result);
            }
        }
        // For v=k+r_l on a massless line with exclusively on-shell neighbours,
        // its entire Cayley row is zero. The same generic chord IBP then lowers n_l,
        // (d-sum(n)-n_l) I(n) = sum_{j!=l} n_j I(n-e_l+e_j).
        if let Some((l, allowed)) = self.generator.massless_on_shell_star
            && n[l] > 0
            && mask & !allowed == 0
        {
            let sum: i64 = n.iter().map(|v| i64::from(*v)).sum();
            let f = self.field.clone();
            let denominator = f.sub(
                &self.point[self.generator.dimension_slot],
                &Integer::from(sum + i64::from(n[l])).to_finite_field(&f),
            );
            if f.is_zero(&denominator) {
                return Err("singular dimension on the massless on-shell IBP row".into());
            }
            for j in 0..N {
                if j == l || n[j] == 0 {
                    continue;
                }
                let mut lower = n;
                lower[l] -= 1;
                lower[j] = lower[j].checked_add(1).ok_or("power overflow")?;
                let weight = f.div(&f.to_element(n[j] as u64), &denominator);
                for (slot, value) in base.iter_mut().zip(self.reduce(lower)?) {
                    *slot = f.add(&*slot, &f.mul(&weight, &value));
                }
            }
            self.stats.on_shell_ibp_rows += 1;
            self.stats.instantiated_rows += 1;
            self.stats.pivots += 1;
            self.cache.insert(n, base.clone());
            return Ok(base);
        }
        let j = n
            .iter()
            .position(|&x| x > 1)
            .ok_or_else(|| format!("missing scalar sector master {n:?}"))?;
        let mut seed = n;
        seed[j] -= 1;
        self.solve_seed(seed)?;
        self.cache
            .get(&n)
            .cloned()
            .ok_or_else(|| format!("index rule did not lower {n:?}"))
    }

    fn solve_seed(&mut self, seed: [i16; N]) -> Result<(), String> {
        let f = self.field.clone();
        let active: Vec<_> = (0..N).filter(|&j| seed[j] > 0).collect();
        let raised: Vec<_> = active
            .iter()
            .map(|&j| {
                let mut out = seed;
                out[j] += 1;
                out
            })
            .collect();
        let mut variables = self.point.clone();
        variables.extend(
            seed.iter()
                .map(|&v| Integer::from(v as i64).to_finite_field(&f)),
        );
        let mut raw_rows = Vec::new();
        for rule in &self.generator.rules {
            let mut row = Vec::new();
            for (shift, coefficient) in rule {
                let value = coefficient_image(coefficient, &variables, &f)?;
                if f.is_zero(&value) {
                    continue;
                }
                row.push((
                    std::array::from_fn::<_, N, _>(|i| seed[i] + shift[i]),
                    value,
                ));
            }
            raw_rows.push(row);
        }
        let size = active.len() as u32;
        let mut matrix = Matrix::new(size, size, f.clone());
        let mut rhs = Matrix::new(size, self.masters.len() as u32, f.clone());
        for (row, &i) in active.iter().enumerate() {
            let mut terms: BTreeMap<[i16; N], Zp> = BTreeMap::new();
            for (&w, source) in self.generator.chords[i].iter().zip(&raw_rows) {
                if w == 0 {
                    continue;
                }
                let weight = Integer::from(w as i64).to_finite_field(&f);
                for &(integral, value) in source {
                    let entry = terms.entry(integral).or_insert_with(|| f.zero());
                    *entry = f.add(&*entry, &f.mul(&weight, &value));
                }
            }
            for (integral, weight) in terms.into_iter().filter(|(_, v)| !f.is_zero(v)) {
                self.stats.rows_terms += 1;
                if let Some(col) = raised.iter().position(|n| *n == integral) {
                    matrix[(row as u32, col as u32)] = weight;
                } else {
                    // These descend in total index sum; cancellation of spurious spectator numerators
                    // was performed in the chord contraction above.
                    let values = self.reduce(integral)?;
                    for (col, c) in values.iter().enumerate() {
                        let entry = &mut rhs[(row as u32, col as u32)];
                        *entry = f.sub(&*entry, &f.mul(&weight, c));
                    }
                }
            }
        }
        let mut result = matrix
            .augment(&rhs)
            .map_err(|e| format!("shape of index system: {e:?}"))?;
        if result.row_reduce(size) != size as usize {
            return Err(format!("singular parametric index system at seed {seed:?}"));
        }
        self.stats.index_systems += 1;
        self.stats.instantiated_rows += size as usize;
        self.stats.pivots += size as usize;
        for (i, key) in raised.into_iter().enumerate() {
            self.cache.insert(
                key,
                (0..self.masters.len())
                    .map(|j| result[(i as u32, size + j as u32)])
                    .collect(),
            );
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rustred::algebra::{CoefficientContext, ExactAlgebraLimits};
    #[test]
    fn simultaneous_zero_numerator_and_denominator_is_unlucky() {
        let c = CoefficientContext::try_new(["n", "a"]).unwrap();
        let coef = c
            .try_div(
                &c.parameter("n").unwrap(),
                &c.parameter("a").unwrap(),
                ExactAlgebraLimits::default(),
            )
            .unwrap();
        let f = Zp64::new(101);
        assert_eq!(
            coefficient_image(&coef, &[f.zero(), f.one()], &f).unwrap(),
            f.zero()
        );
        assert!(coefficient_image(&coef, &[f.zero(), f.zero()], &f).is_err());
        assert!(coefficient_image(&coef, &[f.one(), f.zero()], &f).is_err());
    }
}
