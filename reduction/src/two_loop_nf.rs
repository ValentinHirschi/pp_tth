//! Two-loop scalar controls for a quark bubble on an off-shell heavy-quark line
//! and an exchanged gluon inside a quark vacuum polarization.
pub mod abelian;
pub mod fractional;
pub mod graph;
mod massless;
pub mod nonplanar;
pub mod pentagon;
pub mod propagator_table;
use crate::ibp::Laporta;
pub use massless::MasslessKite;
use rustred::algebra::Coefficient;
use rustred::identity::ParametricIbpGenerator;
use rustred::input::{Compiler, Limits, LoweringLimits};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, FiniteFieldElement, ToFiniteField, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::{Integer, Rational};
use symbolica::tensors::matrix::Matrix;

pub type Powers = [i16; 5];
type Zp = FiniteFieldElement<u64>;
type Row = BTreeMap<Powers, Zp>;
const VARS: [&str; 2] = ["d", "s"];
const MASSLESS_PRODUCT: Powers = [1, 1, 1, 1, 0];
const MASSLESS_SUNRISE: Powers = [1, 0, 0, 1, 1];
const SUNRISE: [Powers; 2] = [[1, 1, 0, 1, 0], [1, 1, 0, 2, 0]];

#[derive(Clone, Copy, Debug)]
pub enum Sector {
    /// k is the closed massless-quark momentum, l carries the dressed gluon.
    BubbleInsertion,
    /// Four equal-mass quark edges and an exchanged massless gluon k-l.
    Kite { massive: bool },
}
impl Sector {
    fn mass(self) -> i64 {
        match self {
            Self::BubbleInsertion => 1,
            Self::Kite { massive } => i64::from(massive),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::BubbleInsertion => "bubble-insertion",
            Self::Kite { massive: false } => "light-kite",
            Self::Kite { massive: true } => "top-kite",
        }
    }
    /// k² and l² enter the Minkowski propagators with positive sign.
    fn source(self, fixed: Option<(&Rational, &Rational)>) -> String {
        let (params, d, s) = match fixed {
            Some((d, s)) => (String::new(), format!("({d})"), format!("({s})")),
            None => ("parameters(d,s),".into(), "d".into(), "s".into()),
        };
        let props=match self{
            Self::BubbleInsertion=>"prop(D0,k^2,1),prop(D1,(k-l)^2,1),prop(D2,l^2,1),prop(D3,(l-q)^2-1,1),prop(D4,2*sp(k,q),0)".into(),
            Self::Kite{massive}=>{
                let m=if massive{"-1"}else{""};
                format!("prop(D0,k^2{m},1),prop(D1,(k+q)^2{m},1),prop(D2,l^2{m},1),prop(D3,(l+q)^2{m},1),prop(D4,(k-l)^2,1)")
            }
        };
        format!(
            "I(name(two_loop_nf),loops(k,l),externals(q),{params}dimension({d}),{props},gram(q,q,{s}))"
        )
    }
    pub fn targets(self) -> Vec<Powers> {
        match self {
            Self::BubbleInsertion => vec![
                [1, 1, 2, 1, 0],
                [1, 1, 1, 1, 0],
                [2, 1, 1, 1, 0],
                [1, 2, 1, 1, 0],
                [2, 1, 2, 1, 0],
                [1, 1, 2, 2, 0],
                [1, 1, 0, 1, 0],
                [1, 1, 0, 2, 0],
                [0, 1, 2, 1, 0],
            ],
            Self::Kite { .. } => vec![
                [1, 1, 1, 1, 1],
                [2, 1, 1, 1, 1],
                [1, 2, 1, 1, 1],
                [1, 1, 2, 1, 1],
                [1, 1, 1, 2, 1],
                [1, 1, 1, 1, 2],
            ],
        }
    }
}

/// Ordinary RustRed identities keep every index symbolic until it is used.
type IndexRules = GeneratedRows<5>;
pub(crate) struct GeneratedRows<const N: usize> {
    terms: Vec<Vec<([i16; N], Coefficient)>>,
    parameter_order: Vec<usize>,
}
impl GeneratedRows<5> {
    fn new(source: &str) -> Result<Self, String> {
        Self::compile(source, &VARS, 6)
    }
}
impl<const N: usize> GeneratedRows<N> {
    pub(crate) fn compile(
        source: &str,
        names: &[&str],
        ordinary_count: usize,
    ) -> Result<Self, String> {
        let compiler = Compiler::new(Limits::default()).map_err(|e| e.to_string())?;
        let family = compiler
            .compile_compact(source, None)
            .map_err(|e| e.to_string())?
            .into_lowered(LoweringLimits::default())
            .map_err(|e| e.to_string())?
            .into_family();
        let generator = ParametricIbpGenerator::try_new(&family).map_err(|e| e.to_string())?;
        let batch = generator
            .prepare_ordinary_ibp()
            .map_err(|e| e.to_string())?;
        if batch.len() != ordinary_count {
            return Err(format!(
                "expected {ordinary_count} ordinary differential operators, got {}",
                batch.len()
            ));
        }
        let rows = (0..batch.len()).map(|i| batch.generate(i)).collect();
        let mut terms = vec![];
        for rel in batch
            .complete(rows)
            .map_err(|e| e.to_string())?
            .into_relations()
        {
            let mut row = vec![];
            for (shift, coef) in rel.terms() {
                let ds: [i64; N] = shift
                    .values()
                    .try_into()
                    .map_err(|_| "wrong number of scalar-product shifts")?;
                row.push((
                    ds.map(|n| i16::try_from(n).expect("ordinary unit shift")),
                    coef.raw().clone(),
                ));
            }
            terms.push(row);
        }
        let parameter_order = family
            .coefficient_context()
            .parameter_names()
            .iter()
            .map(|n| {
                names
                    .iter()
                    .position(|v| v == n)
                    .ok_or_else(|| format!("unknown parameter {n}"))
            })
            .collect::<Result<_, _>>()?;
        Ok(Self {
            terms,
            parameter_order,
        })
    }
    /// RustRed ordinals order the contraction momentum first, differentiated loop second.
    pub(crate) fn row(
        &self,
        f: &Zp64,
        point: &[Zp],
        seed: [i16; N],
        combination: &[(usize, i64)],
    ) -> Result<BTreeMap<[i16; N], Zp>, String> {
        let indices = seed.map(|n| Integer::from(i64::from(n)).to_finite_field(f));
        self.row_at(f, point, seed, indices, combination)
    }
    pub(crate) fn row_at(
        &self,
        f: &Zp64,
        point: &[Zp],
        seed: [i16; N],
        indices: [Zp; N],
        combination: &[(usize, i64)],
    ) -> Result<BTreeMap<[i16; N], Zp>, String> {
        let variables: Vec<_> = self
            .parameter_order
            .iter()
            .map(|&i| point[i])
            .chain(indices)
            .collect();
        let mut out = BTreeMap::new();
        for &(ordinal, n) in combination {
            let scale = Integer::from(n).to_finite_field(f);
            for (shift, c) in &self.terms[ordinal] {
                let eval = |p: &rustred::algebra::CoefficientPolynomial| {
                    p.evaluate_with_coeff_map(|n| n.to_finite_field(f), &variables[..p.nvars()], f)
                };
                let den = eval(&c.denominator);
                if f.is_zero(&den) {
                    return Err("singular generated index coefficient".into());
                }
                let v = f.div(&eval(&c.numerator), &den);
                let key = std::array::from_fn(|i| seed[i] + shift[i]);
                f.add_mul_assign(out.entry(key).or_insert_with(|| f.zero()), &scale, &v);
            }
        }
        out.retain(|_, c| !f.is_zero(c));
        Ok(out)
    }
}

struct IndexAt<'a> {
    sector: Sector,
    rules: &'a IndexRules,
    field: Zp64,
    point: [Zp; 2],
    cache: BTreeMap<Powers, Row>,
    instantiated: usize,
    pivots: usize,
    operator_terms: usize,
    zero_integrals: usize,
    one_loop_index_steps: usize,
    dressed_outer_rows: usize,
}
impl<'a> IndexAt<'a> {
    fn new(sector: Sector, rules: &'a IndexRules, field: Zp64, point: [Zp; 2]) -> Self {
        Self {
            sector,
            rules,
            field,
            point,
            cache: BTreeMap::new(),
            instantiated: 0,
            pivots: 0,
            operator_terms: 0,
            zero_integrals: 0,
            one_loop_index_steps: 0,
            dressed_outer_rows: 0,
        }
    }

    fn add_reduced(&mut self, out: &mut Row, k: Powers, scale: Zp) -> Result<(), String> {
        let v = self.reduce(k)?;
        for (key, c) in v {
            self.field.add_mul_assign(
                out.entry(key).or_insert_with(|| self.field.zero()),
                &scale,
                &c,
            );
        }
        Ok(())
    }
    fn orient(
        &mut self,
        target: Powers,
        seed: Powers,
        combination: &[(usize, i64)],
        decreases: impl Fn(&Powers) -> bool,
    ) -> Result<Row, String> {
        let mut terms = self
            .rules
            .row(&self.field, &self.point, seed, combination)?;
        self.instantiated += combination.len();
        self.operator_terms += terms.len();
        let pivot = terms
            .remove(&target)
            .ok_or_else(|| format!("unlucky index pivot for {target:?}"))?;
        if terms.keys().any(|k| !decreases(k)) {
            return Err(format!(
                "index recurrence does not descend for {target:?}: {:?}",
                terms.keys()
            ));
        }
        let inv = self.field.neg(&self.field.inv(&pivot));
        let mut out = Row::new();
        for (key, v) in terms {
            self.add_reduced(&mut out, key, self.field.mul(&v, &inv))?;
        }
        self.pivots += 1;
        Ok(out)
    }
    fn reduce(&mut self, n: Powers) -> Result<Row, String> {
        if let Some(r) = self.cache.get(&n) {
            return Ok(r.clone());
        }
        let mut out = match self.sector {
            Sector::Kite { massive: false } if n.iter().any(|&a| a <= 0) => {
                self.massless_pinch(n)?
            }
            Sector::Kite { .. } if n.iter().any(|&a| a <= 0) => {
                BTreeMap::from([(n, self.field.one())])
            }
            // ∂k·(k-l) gives the all-index triangle rule even for equal massive quark lines.
            Sector::Kite { .. } => self.orient(n, n, &[(0, 1), (2, -1)], |m| {
                m[2] + m[3] + m[4] < n[2] + n[3] + n[4]
            })?,
            Sector::BubbleInsertion if n[4] != 0 => {
                return Err("the transverse tensor ISP needs its own moment recurrence".into());
            }
            Sector::BubbleInsertion if n[0] <= 0 || n[1] <= 0 || n[3] <= 0 => {
                self.zero_integrals += 1;
                Row::new()
            }
            Sector::BubbleInsertion if n[0] > 1 || n[1] > 1 => {
                let mut seed = n;
                seed[2] += 1;
                let comb: &[(usize, i64)] = if n[0] > 1 {
                    seed[0] -= 1;
                    &[(0, 1), (2, -1)]
                } else {
                    seed[1] -= 1;
                    &[(0, 1)]
                };
                self.orient(n, seed, comb, |m| m[0] + m[1] < n[0] + n[1])?
            }
            Sector::BubbleInsertion if SUNRISE.contains(&n) => {
                BTreeMap::from([(n, self.field.one())])
            }
            Sector::BubbleInsertion => self.outer(n)?,
        };
        out.retain(|_, c| !self.field.is_zero(c));
        self.cache.insert(n, out.clone());
        Ok(out)
    }
    /// For any (also noninteger) powers the one-loop bubble obeys
    /// B(a+1,b)/B(a,b)=(a+b-D/2)(D-a-b-1)/(a(D/2-a-1)s).
    /// The exchanged identity gives the other direction. Only integer changes
    /// of powers enter, so these operations never evaluate gamma functions.
    fn bubble_steps(
        &mut self,
        mut a: Zp,
        mut b: Zp,
        na: i16,
        nb: i16,
        s: Zp,
    ) -> Result<Zp, String> {
        let f = self.field.clone();

        let d = self.point[0];
        let half = f.div(&d, &f.to_element(2));
        let mut value = f.one();
        for (which, count) in [(0, na), (1, nb)] {
            for _ in 0..count.unsigned_abs() {
                if count < 0 {
                    if which == 0 {
                        a = f.sub(&a, &f.one())
                    } else {
                        b = f.sub(&b, &f.one())
                    }
                }
                let total = f.add(&a, &b);
                let raised = if which == 0 { a } else { b };
                let num = f.mul(&f.sub(&total, &half), &f.sub(&f.sub(&d, &total), &f.one()));
                let den = f.mul(
                    &s,
                    &f.mul(&raised, &f.sub(&f.sub(&half, &raised), &f.one())),
                );
                let (top, bottom) = if count < 0 { (den, num) } else { (num, den) };
                if f.is_zero(&bottom) {
                    return Err("unlucky massless bubble index pivot".into());
                }
                value = f.mul(&value, &f.div(&top, &bottom));
                if count > 0 {
                    if which == 0 {
                        a = f.add(&a, &f.one())
                    } else {
                        b = f.add(&b, &f.one())
                    }
                }
                self.one_loop_index_steps += 1;
            }
        }
        Ok(value)
    }

    /// Every pinch reachable from the all-index triangle contains an ordinary
    /// massless bubble, or two disconnected ones. The surviving connected
    /// three-line master is the off-shell massless sunrise.
    fn massless_pinch(&mut self, n: Powers) -> Result<Row, String> {
        let f = self.field.clone();
        let s = self.point[1];
        let [a, b, c, d, e] = n;
        if n == MASSLESS_SUNRISE || n == MASSLESS_PRODUCT {
            return Ok(Row::from([(n, f.one())]));
        }
        if n.iter().any(|&n| n < 0) || a == 0 || b == 0 {
            return self.signed_massless_pinch(n);
        }
        if e == 0 {
            if [a, b, c, d].iter().any(|&n| n <= 0) {
                self.zero_integrals += 1;
                return Ok(Row::new());
            }
            let first = self.bubble_steps(f.one(), f.one(), a - 1, b - 1, s)?;
            let second = self.bubble_steps(f.one(), f.one(), c - 1, d - 1, s)?;
            return Ok(Row::from([(MASSLESS_PRODUCT, f.mul(&first, &second))]));
        }
        if c == 0 && d == 0 {
            self.zero_integrals += 1;
            return Ok(Row::new());
        }
        let (outer1, outer2, inner) = if c == 0 {
            (a, b, d)
        } else if d == 0 {
            (b, a, c)
        } else {
            return Err(format!("unsupported massless pinch {n:?}"));
        };
        if outer1 < 1 || inner < 1 || e < 1 {
            return Err(format!("outside massless pinch powers {n:?}"));
        }
        let inner_factor = self.bubble_steps(f.one(), f.one(), inner - 1, e - 1, f.one())?;
        let shifted = f.sub(&f.to_element(2), &f.div(&self.point[0], &f.to_element(2)));
        let outer_factor =
            self.bubble_steps(f.one(), shifted, outer1 - 1, outer2 + inner + e - 2, s)?;
        Ok(Row::from([(
            MASSLESS_SUNRISE,
            f.mul(&inner_factor, &outer_factor),
        )]))
    }

    /// The remaining massless subloop is homogeneous in l². Its exponent shifts
    /// the outer l² power to alpha=c+2-D/2; no scalar master value is needed.
    fn outer(&mut self, n: Powers) -> Result<Row, String> {
        let [_, _, c, b, _] = n;
        if c < 1 || !(1..=2).contains(&b) {
            return Err(format!("outside closed outer-index rectangle {n:?}"));
        }
        let f = self.field.clone();
        let d = self.point[0];
        let mass = f.to_element(self.sector.mass() as u64);
        let delta = f.sub(&mass, &self.point[1]);
        let norm = |i: i64| Integer::from(i).to_finite_field(&f);
        let halfd = f.div(&d, &norm(2));
        let mut row = Row::new();
        let mut lower = n;
        lower[2] -= 1;
        if b == 1 {
            // IBP with (l-q) acting on the outer dressed loop.
            let alpha = f.sub(&norm(i64::from(c - 1) + 2), &halfd);
            let denom = f.mul(&alpha, &delta);
            if f.is_zero(&denom) {
                return Err("singular dressed-loop index rule".into());
            }
            let a = f.div(&f.sub(&f.sub(&d, &alpha), &norm(2)), &denom);
            self.add_reduced(&mut row, lower, a)?;
            lower[3] = 2;
            self.add_reduced(
                &mut row,
                lower,
                f.neg(&f.div(&f.mul(&norm(2), &mass), &denom)),
            )?;
            self.dressed_outer_rows += 1;
            self.pivots += 1;
            self.operator_terms += 3;
        } else {
            // This simultaneous scaling combination is generated on the original two-loop integrand.
            let mut seed = n;
            seed[3] -= 1;
            row = self.orient(n, seed, &[(0, 1), (3, 1)], |m| {
                m[0] == 1 && m[1] == 1 && (m[2] < c || m[3] < b)
            })?;
        }
        Ok(row)
    }
}

fn image(f: &Zp64, raw: &Rational) -> Result<Zp, String> {
    let d = raw.denominator().to_finite_field(f);
    if f.is_zero(&d) {
        return Err("sample rational has a bad prime".into());
    }
    Ok(f.div(&raw.numerator().to_finite_field(f), &d))
}
fn multiply(
    f: &Zp64,
    row: &Row,
    lookup: &BTreeMap<Powers, usize>,
    values: &[Vec<u64>],
    width: usize,
) -> Result<Vec<u64>, String> {
    let mut out = vec![f.zero(); width];
    for (n, c) in row {
        let i = *lookup.get(n).ok_or("missing intermediate basis mapping")?;
        for (col, &value) in out.iter_mut().zip(&values[i]) {
            f.add_mul_assign(col, c, &f.to_element(value));
        }
    }
    Ok(out.iter().map(|v| f.from_element(v)).collect())
}

/// Reflection k→−q−k, l→−q−l identifies the two routings of the
/// massless sunset. No IBP result is used in this change of labels.
fn labelled_kite_master(n: Powers) -> Result<[u64; 2], String> {
    match n {
        MASSLESS_PRODUCT => Ok([1, 0]),
        MASSLESS_SUNRISE | [0, 1, 1, 0, 1] => Ok([0, 1]),
        _ => Err(format!("unmapped native massless master {n:?}")),
    }
}
fn comparison_basis(
    f: &Zp64,
    sector: Sector,
    masters: &[Powers],
    v: &[u64],
) -> Result<Vec<u64>, String> {
    if !matches!(sector, Sector::Kite { massive: false }) {
        return Ok(v.to_vec());
    }
    let mut out = [f.zero(); 2];
    for (&n, &c) in masters.iter().zip(v) {
        for (j, unit) in labelled_kite_master(n)?.iter().enumerate() {
            if *unit != 0 {
                f.add_assign(&mut out[j], &f.to_element(c));
            }
        }
    }
    Ok(out.iter().map(|x| f.from_element(x)).collect())
}

pub struct Point {
    pub label: String,
    pub dimension: Rational,
    pub invariant: Rational,
}

pub fn measure(sector: Sector, points: &[Point], primes: &[u64]) -> Result<Value, String> {
    measure_targets(sector, &sector.targets(), points, primes)
}

pub fn measure_targets(
    sector: Sector,
    targets: &[Powers],
    points: &[Point],
    primes: &[u64],
) -> Result<Value, String> {
    if targets.is_empty() || targets.iter().collect::<BTreeSet<_>>().len() != targets.len() {
        return Err("unique nonempty signed targets required".into());
    }
    if points.len() < 2 || primes.len() < 2 {
        return Err("two physical points and primes are required".into());
    }

    let source = sector.source(None);
    let start = Instant::now();
    let rules = IndexRules::new(&source)?;
    let ibp_build = start.elapsed().as_secs_f64();
    let oracle = Laporta::new(&source, &VARS, targets)?;
    let mut training = vec![];
    let mut norm_oracle: Option<(Laporta<5>, BTreeMap<Powers, usize>)> = None;
    let mut lower = BTreeSet::new();
    for point in points {
        for &prime in primes {
            let f = Zp64::new(prime);
            let values = [image(&f, &point.dimension)?, image(&f, &point.invariant)?];
            let start = Instant::now();
            let mut index = IndexAt::new(sector, &rules, f.clone(), values);
            let rows: Vec<_> = targets
                .iter()
                .map(|&t| index.reduce(t))
                .collect::<Result<_, _>>()?;
            let index_seconds = start.elapsed().as_secs_f64();
            let terminals: BTreeSet<_> = rows.iter().flat_map(|r| r.keys().copied()).collect();
            if norm_oracle.is_none() {
                lower = terminals.clone();
                let all: BTreeSet<_> = targets
                    .iter()
                    .chain(lower.iter())
                    .chain(&oracle.masters)
                    .copied()
                    .collect();
                let keys: Vec<_> = all.into_iter().collect();
                let bykey = keys.iter().enumerate().map(|(i, &n)| (n, i)).collect();
                norm_oracle = Some((Laporta::new(&source, &VARS, &keys)?, bykey));
            }
            if !terminals.is_subset(&lower) {
                return Err("terminal basis changed; use a generic discovery point".into());
            }
            let start = Instant::now();
            let coords = [point.dimension.clone(), point.invariant.clone()];
            let raw = oracle.rational_table(prime, &coords, false)?;
            let laporta_seconds = start.elapsed().as_secs_f64();
            let (mapping, bykey) = norm_oracle.as_ref().unwrap();
            let start = Instant::now();
            let normalized = mapping.rational_table(prime, &coords, true)?;
            let mut checked = vec![];
            for ((n, r), la) in targets.iter().zip(&rows).zip(&raw.values) {
                let x = multiply(&f, r, bykey, &normalized.values, normalized.masters.len())?;
                let native: Row = raw
                    .masters
                    .iter()
                    .zip(la)
                    .map(|(&k, &v)| (k, f.to_element(v)))
                    .collect();
                let primary = multiply(
                    &f,
                    &native,
                    bykey,
                    &normalized.values,
                    normalized.masters.len(),
                )?;
                if primary != normalized.values[bykey[n]] {
                    return Err(
                        "primary and reference Laporta disagree before graph symmetry".into(),
                    );
                }
                let index = comparison_basis(&f, sector, &normalized.masters, &x)?;
                let laporta = comparison_basis(&f, sector, &normalized.masters, &primary)?;
                if index != laporta {
                    return Err(format!(
                        "different index and Laporta coefficients for {n:?} at {prime},d={},s={},index={index:?}, Laporta={laporta:?}, labelled masters={:?}",
                        point.dimension, point.invariant, normalized.masters
                    ));
                }
                checked.push(laporta);
            }
            let normalization_seconds = start.elapsed().as_secs_f64();
            let index_residues: Vec<Vec<u64>> = rows
                .iter()
                .map(|r| {
                    lower
                        .iter()
                        .map(|k| r.get(k).map_or(0, |v| f.from_element(v)))
                        .collect()
                })
                .collect();
            let basis_matrix = Matrix::from_linear(
                lower
                    .iter()
                    .flat_map(|k| normalized.values[bykey[k]].iter().map(|&v| f.to_element(v)))
                    .collect(),
                lower.len() as u32,
                normalized.masters.len() as u32,
                f.clone(),
            )?;
            let terminal_rank = basis_matrix.rank();
            let start = Instant::now();
            let fixed = Laporta::fixed_point(
                &sector.source(Some((&point.dimension, &point.invariant))),
                &mapping.targets,
                prime,
            )?;
            let audit = fixed.residue_table(prime, &[], true)?;
            if audit.masters != normalized.masters || audit.values != normalized.values {
                return Err("independent fixed-point IBP reselection disagrees".into());
            }
            training.push(json!({"event":point.label,"prime":prime,"d":point.dimension.to_string(),"s":point.invariant.to_string(),
                "laporta_primary_seconds":laporta_seconds,"index_seconds":index_seconds,"terminal_mapping_and_comparison_seconds":normalization_seconds,
                "independent_reselection_and_probe_seconds":start.elapsed().as_secs_f64(),"fresh_selection":fixed.stats,
                "generated_index_row_instantiations":index.instantiated,"analytic_one_loop_index_steps":index.one_loop_index_steps,"dressed_outer_rows":index.dressed_outer_rows,"index_pivots":index.pivots,"index_terms":index.operator_terms,"index_zero_integrals":index.zero_integrals,
                "index_visited_integrals":index.cache.len(),"index_terminal_count":terminals.len(),"terminal_basis_rank_in_full_laporta_space":terminal_rank,"index_residues_on_terminal_basis":index_residues,"canonical_residues_on_normalized_basis":checked}));
        }
    }
    let (mapping, _) = norm_oracle.unwrap();
    Ok(
        json!({"sector":sector.name(),"source":source,"flavour_scope":match sector{Sector::BubbleInsertion|Sector::Kite{massive:false}=>"one closed massless flavour; multiply by the appropriate five-light-flavour numerator/colour weight at amplitude level",Sector::Kite{massive:true}=>"one massive top loop; control for the separately labelled n_h contribution, not by itself the coefficient of n_l"},"targets":targets,"ordinary_index_templates":rules.terms.len(),"index_rule_setup_seconds":ibp_build,
        "primary_laporta_selection":oracle.stats,"primary_laporta_masters":oracle.masters,"normalization_laporta_selection":mapping.stats,
        "normalization_masters":mapping.masters,"compared_masters":if matches!(sector,Sector::Kite{massive:false}){vec![MASSLESS_PRODUCT,MASSLESS_SUNRISE]}else{mapping.masters.clone()},"index_terminal_basis":lower,
        "index_scope":match sector{Sector::BubbleInsertion=>"complete scalar target reduction to two sunrise integrals; independent lower-master basis conversion",Sector::Kite{massive:false}=>"complete independent triangle and arbitrary-index massless bubble recurrences to a disconnected bubble-square and a connected massless sunrise",Sector::Kite{massive:true}=>"triangular reduction of the connected five-line top to its pinches; lower-sector normalization uses a shared Laporta basis map"},
        "samples":training}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_unit_massless_kite_reduces_to_two_lower_integrals_with_the_analytic_coefficients()
    -> Result<(), String> {
        let sector = Sector::Kite { massive: false };
        let rules = IndexRules::new(&sector.source(None))?;
        let f = Zp64::new(1009);
        let e = |n: i64| Integer::from(n).to_finite_field(&f);
        let (d, s) = (11, 19);
        let mut index = IndexAt::new(sector, &rules, f.clone(), [e(d), e(s)]);
        let row = index.reduce([1; 5])?;
        assert_eq!(row.len(), 2);
        assert_eq!(
            row[&MASSLESS_PRODUCT],
            f.div(&e(-2 * (d - 3)), &e((d - 4) * s))
        );
        assert_eq!(
            row[&MASSLESS_SUNRISE],
            f.div(
                &e(2 * (3 * d - 8) * (3 * d - 10)),
                &e((d - 4) * (d - 4) * s * s)
            )
        );
        let mut four = IndexAt::new(sector, &rules, f.clone(), [e(4), e(s)]);
        assert!(four.reduce([1; 5]).is_err());
        Ok(())
    }
}
