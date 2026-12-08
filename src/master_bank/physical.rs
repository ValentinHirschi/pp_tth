//! Reusable physical connection for a chosen affine chart through an AMF
//! anchor. A chart direction is a displacement in (s12,t13,t14,t23,t24).
//! The unit coordinate directions give the full five-dimensional connection;
//! a single fixed direction gives an exact one-dimensional path.

use super::{BoundaryMeasurement, BoundaryPlan, CommonBank, ScalarBank, SectorCatalog};
use crate::families::ScalarSector;
use crate::transport::{MasterSolution, Preparation, SharedMasters};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};
use symbolica::domains::integer::IntegerRing;
use symbolica::prelude::*;
use symbolica_amflow::Prescription;
use symbolica_amflow::algebraic::AlgebraicKinematicSystem;
use symbolica_amflow::transport_cache::BoundaryIdentity;
use symbolica_amflow::{Error, FlowOptions, LaurentExpansion, Precision, Result, RunContext};
mod system_cache;

pub(super) type Poly = RationalPolynomial<IntegerRing, u16>;
pub(super) type RatField = RationalPolynomialField<IntegerRing, u16>;

/// Exact rational coefficient functions of ε at a fixed physical point.
pub type DimensionalBank<'a> = CommonBank<'a, RationalPolynomialField<IntegerRing, u16>>;

impl<'a> CommonBank<'a, RationalPolynomialField<IntegerRing, u16>> {
    /// Bind D=4−2ε and verify precisely the column order of a prepared master
    /// vector. The check also rejects accidental degeneracies in a sample.
    pub fn at_point(
        catalog: &'a SectorCatalog,
        point: &BankPoint,
        expected: &[ScalarSector],
    ) -> Result<Self> {
        let x = std::array::from_fn(|i| {
            poly(Atom::num(match i {
                0 => Rational::from(1),
                1 => point.higgs_mass_squared.clone(),
                _ => point.coordinates[i - 2].clone(),
            }))
        });
        let d = poly(Atom::num(4) - Atom::var(Self::epsilon()) * 2);
        let bank = Self::new(catalog, RatField::new(Z), x, d).map_err(Error::InvalidInput)?;
        if !bank.masters().eq(expected.iter()) {
            return Err(Error::IncompleteReduction(
                "physical reduction basis differs from the supplied master vector".into(),
            ));
        }
        Ok(bank)
    }

    pub fn epsilon() -> Symbol {
        symbol!("pp_tth::bank_epsilon")
    }
}

/// Exact physical data in units of mt², including the specified mass ratio.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BankPoint {
    pub higgs_mass_squared: Rational,
    pub coordinates: [Rational; 5],
}

impl BankPoint {
    /// Convert the validated binary64 chart exactly, without decimal rounding.
    pub fn from_point(point: &crate::kinematics::PhaseSpacePoint) -> Result<Self> {
        let x = point.invariants();
        let exact = |v: f64| {
            rug::Rational::from_f64(v)
                .map(Rational::from)
                .ok_or_else(|| Error::InvalidInput("non-finite physical coordinate".into()))
        };
        let [s, a, b, c, d] = x.coordinates();
        Ok(Self {
            higgs_mass_squared: exact(x.higgs_mass_squared)?,
            coordinates: [exact(s)?, exact(a)?, exact(b)?, exact(c)?, exact(d)?],
        })
    }

    pub fn displaced(&self, directions: &[[Rational; 5]], z: &[Rational]) -> Result<Self> {
        if directions.len() != z.len() {
            return Err(Error::InvalidInput(
                "wrong affine displacement dimension".into(),
            ));
        }
        let coordinates = std::array::from_fn(|i| {
            directions
                .iter()
                .zip(z)
                .fold(self.coordinates[i].clone(), |v, (d, t)| v + &d[i] * t)
        });
        Ok(Self {
            higgs_mass_squared: self.higgs_mass_squared.clone(),
            coordinates,
        })
    }
}

fn parameters() -> [Symbol; 5] {
    [
        symbol!("pp_tth::bank_z1"),
        symbol!("pp_tth::bank_z2"),
        symbol!("pp_tth::bank_z3"),
        symbol!("pp_tth::bank_z4"),
        symbol!("pp_tth::bank_z5"),
    ]
}

fn poly(a: Atom) -> Poly {
    a.to_rational_polynomial(&Q, &Z, None)
}
fn epsilon_order(p: &Poly, eps: Symbol) -> i32 {
    let min = |q: &MultivariatePolynomial<IntegerRing, u16>| -> i32 {
        q.get_vars_ref()
            .iter()
            .position(|v| *v == PolyVariable::Symbol(eps))
            .map(|index| {
                q.exponents_iter()
                    .map(|term| i32::from(term[index]))
                    .min()
                    .unwrap_or(0)
            })
            .unwrap_or(0)
    };
    min(&p.numerator) - min(&p.denominator)
}

pub struct PhysicalConnection {
    pub masters: Vec<ScalarSector>,
    pub anchor: BankPoint,
    pub directions: Vec<[Rational; 5]>,
    /// Change of mH²/mt² per affine parameter, in the same order as directions.
    pub higgs_mass_directions: Vec<Rational>,
    /// Kernel transports J_i = ε^shear_i I_i. The public result undoes this.
    pub epsilon_shear: Vec<i32>,
    pub construction: Duration,
    pub scalar_geometry: Duration,
    pub scalar_derivatives: Duration,
    pub restored_derivative_rows: usize,
    pub restored_projected_system: bool,
    pub cumulative_raw_derivatives: Duration,
    pub source_plan: BoundaryPlan,
    cache_directory: Option<PathBuf>,
    cached_equation_digest: Option<blake3::Hash>,
    system: AlgebraicKinematicSystem,
    parameters: Vec<Symbol>,
    parameter_origins: Vec<Rational>,
}

impl PhysicalConnection {
    pub fn standard(catalog: &SectorCatalog, anchor: BankPoint) -> Result<Self> {
        let directions = (0..5)
            .map(|i| std::array::from_fn(|j| Rational::from(i64::from(i == j))))
            .collect();
        Self::new(catalog, anchor, directions)
    }

    /// Resume exact five-coordinate DE construction across repeated processes.
    pub fn standard_cached(
        directory: &Path,
        catalog: &SectorCatalog,
        anchor: BankPoint,
    ) -> Result<Self> {
        let dirs = (0..5)
            .map(|i| std::array::from_fn(|j| Rational::from(i64::from(i == j))))
            .collect();
        Self::new_cached(directory, catalog, anchor, dirs)
    }

    /// Persist each completed exact derivative row, including its ordered
    /// source basis and affine chart. The native scalar boundary is separate.
    pub fn new_cached(
        directory: &Path,
        catalog: &SectorCatalog,
        anchor: BankPoint,
        directions: Vec<[Rational; 5]>,
    ) -> Result<Self> {
        Self::new_inner(Some(directory), catalog, anchor, directions, None)
    }

    pub fn new(
        catalog: &SectorCatalog,
        anchor: BankPoint,
        directions: Vec<[Rational; 5]>,
    ) -> Result<Self> {
        Self::new_inner(None, catalog, anchor, directions, None)
    }

    /// Exact single-parameter physical DE from source at t=0 to target at t=1,
    /// allowing the five Mandelstam invariants and mH²/mt² to vary together.
    /// Every Cayley and Gram determinant is certified on the real segment.
    pub fn certified_mass_ray(
        catalog: &SectorCatalog,
        anchor: BankPoint,
        target: &BankPoint,
        directory: Option<&Path>,
    ) -> Result<(Self, crate::transport::CertifiedCausalRoute)> {
        let certificate = crate::transport::CausalDomain::new(catalog)?
            .certify_varying_mass_real(&anchor, target)?;
        let dh = &target.higgs_mass_squared - &anchor.higgs_mass_squared;
        let dx = std::array::from_fn(|i| &target.coordinates[i] - &anchor.coordinates[i]);
        Ok((
            Self::new_inner(directory, catalog, anchor, vec![dx], Some(vec![dh]))?,
            certificate,
        ))
    }

    fn new_inner(
        directory: Option<&Path>,
        catalog: &SectorCatalog,
        anchor: BankPoint,
        directions: Vec<[Rational; 5]>,
        mass_slopes: Option<Vec<Rational>>,
    ) -> Result<Self> {
        let start = Instant::now();
        let directional = mass_slopes.is_some();
        let higgs_mass_directions =
            mass_slopes.unwrap_or_else(|| vec![Rational::from(0); directions.len()]);
        if directions.is_empty()
            || directions.len() > 5
            || directions
                .iter()
                .zip(&higgs_mass_directions)
                .any(|(d, h)| h == &Rational::from(0) && d.iter().all(|v| *v == Rational::from(0)))
        {
            return Err(Error::InvalidInput(
                "a physical chart requires one to five nonzero directions".into(),
            ));
        }
        let mut rank_check = directions
            .iter()
            .zip(&higgs_mass_directions)
            .map(|(r, h)| {
                let mut all = r.to_vec();
                all.push(h.clone());
                all
            })
            .collect::<Vec<_>>();
        if super::algebra::eliminate(&Q, &mut rank_check, 6).len() != directions.len() {
            return Err(Error::InvalidInput("dependent affine directions".into()));
        }
        if anchor.higgs_mass_squared <= Rational::from(0) {
            return Err(Error::InvalidInput(
                "the Higgs mass squared must be positive".into(),
            ));
        }
        let parameters = parameters()[..directions.len()].to_vec();
        // An absolute Mandelstam coordinate avoids expanding every polynomial
        // around a large rational anchor. General path parameters start at zero.
        let parameter_origins = directions
            .iter()
            .zip(&higgs_mass_directions)
            .map(|(r, h)| {
                if h != &Rational::from(0) {
                    return Rational::from(0);
                }
                let nonzero: Vec<_> = r
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| **v != Rational::from(0))
                    .collect();
                match nonzero.as_slice() {
                    [(i, v)] if **v == Rational::from(1) => anchor.coordinates[*i].clone(),
                    _ => Rational::from(0),
                }
            })
            .collect::<Vec<_>>();
        let coords: [Poly; 5] = std::array::from_fn(|i| {
            poly(
                directions
                    .iter()
                    .zip(parameters.iter().zip(&parameter_origins))
                    .fold(
                        Atom::num(anchor.coordinates[i].clone()),
                        |v, (row, (&z, z0))| {
                            v + (Atom::var(z) - Atom::num(z0.clone())) * Atom::num(row[i].clone())
                        },
                    ),
            )
        });
        let x = [
            poly(Atom::one()),
            poly(
                higgs_mass_directions
                    .iter()
                    .zip(parameters.iter().zip(&parameter_origins))
                    .fold(
                        Atom::num(anchor.higgs_mass_squared.clone()),
                        |val, (slope, (&z, z0))| {
                            val + Atom::num(slope.clone()) * (Atom::var(z) - Atom::num(z0.clone()))
                        },
                    ),
            ),
            coords[0].clone(),
            coords[1].clone(),
            coords[2].clone(),
            coords[3].clone(),
            coords[4].clone(),
        ];
        let eps = symbol!("pp_tth::bank_epsilon");
        let saved = directory
            .map(|path| system_cache::ChartCache::new(path, catalog, &x, &directions))
            .transpose()?;
        if let Some(chart) = saved
            .as_ref()
            .map(|file| file.read(eps, &parameters))
            .transpose()?
            .flatten()
        {
            let source_plan =
                BoundaryPlan::new(catalog, &chart.masters).map_err(Error::InvalidInput)?;
            return Ok(Self {
                masters: chart.masters,
                anchor,
                directions,
                higgs_mass_directions,
                epsilon_shear: chart.shear,
                construction: start.elapsed(),
                scalar_geometry: Duration::ZERO,
                scalar_derivatives: Duration::ZERO,
                restored_derivative_rows: chart.local_rows,
                restored_projected_system: true,
                cumulative_raw_derivatives: chart.cumulative,
                source_plan,
                cache_directory: directory.map(Path::to_path_buf),
                cached_equation_digest: Some(chart.equation_digest),
                system: chart.system,
                parameters,
                parameter_origins,
            });
        }
        let field = RatField::new(Z);
        let local = ScalarBank::new(
            catalog,
            field.clone(),
            x,
            poly(Atom::num(4) - Atom::var(eps) * 2),
        )
        .map_err(Error::InvalidInput)?;
        let local_rows = local.masters().count();
        let mut common = CommonBank::from_local(local).map_err(Error::InvalidInput)?;
        let scalar_geometry = start.elapsed();
        let masters = common.masters().cloned().collect::<Vec<_>>();
        let n = masters.len();
        let mut sparse = Vec::new();
        let (restored_derivative_rows, cumulative_raw_derivatives) = if directional {
            let mut cumulative = Duration::ZERO;
            let mut hits = 0;
            for (d, h) in directions.iter().zip(&higgs_mass_directions) {
                let slope = std::array::from_fn(|i| {
                    poly(Atom::num(match i {
                        0 => Rational::from(0),
                        1 => h.clone(),
                        _ => d[i - 2].clone(),
                    }))
                });
                let (matrix, restored, time) = if let Some(path) = directory {
                    super::row_cache::directional(path, &mut common, &slope)?
                } else {
                    let timer = Instant::now();
                    let matrix = common
                        .connection_in_direction(&slope)
                        .map_err(Error::IncompleteReduction)?;
                    (matrix, 0, timer.elapsed())
                };
                sparse.push(matrix);
                hits += restored;
                cumulative += time;
            }
            (hits, cumulative)
        } else {
            let (connection, restored, cumulative) = match directory {
                Some(path) => super::row_cache::assemble(path, &mut common)?,
                None => (super::row_cache::in_memory(&mut common)?, 0, Duration::ZERO),
            };
            for dir in &directions {
                let mut matrix = vec![BTreeMap::new(); n];
                for (i, dx) in dir
                    .iter()
                    .enumerate()
                    .filter(|(_, dx)| **dx != Rational::from(0))
                {
                    let weight = poly(Atom::num(dx.clone()));
                    for (row, coeff) in matrix.iter_mut().zip(&connection[i]) {
                        super::algebra::add_scaled(&field, row, coeff, &weight);
                    }
                }
                sparse.push(matrix);
            }
            (restored, cumulative)
        };
        let scalar_derivatives = start.elapsed() - scalar_geometry;
        let mut constraints = Vec::new();
        for matrix in &mut sparse {
            for (i, row) in matrix.iter_mut().enumerate() {
                row.retain(|_, v| !field.is_zero(v));
                for (&j, v) in row.iter() {
                    constraints.push((i, j, epsilon_order(v, eps)));
                }
            }
        }
        // Since each master differentiates to itself and lower sectors,
        // this normally converges after one increasing-sector pass.
        let mut shear = vec![0; n];
        for k in 0..=n {
            let mut changed = false;
            for &(i, j, valuation) in &constraints {
                let needed = shear[j] - valuation;
                if shear[i] < needed {
                    shear[i] = needed;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
            if k == n {
                return Err(Error::Unsupported(
                    "no diagonal ε shear regularizes the physical connection".into(),
                ));
            }
        }
        let derivatives = parameters
            .iter()
            .zip(sparse)
            .map(|(&z, m)| {
                let mut out = vec![vec![Atom::new(); n]; n];
                for (i, row) in m.into_iter().enumerate() {
                    for (j, value) in row {
                        let exp = shear[i] - shear[j];
                        let value = if exp == 0 {
                            value
                        } else {
                            field.mul(&value, &poly(Atom::var(eps).pow(i64::from(exp))))
                        };
                        if epsilon_order(&value, eps) < 0 {
                            return Err(Error::InvalidInput("irregular sheared connection".into()));
                        }
                        out[i][j] = value.to_expression();
                    }
                }
                Ok((z, out))
            })
            .collect::<Result<_>>()?;
        let source_plan = BoundaryPlan::new(catalog, &masters).map_err(Error::InvalidInput)?;
        let system = AlgebraicKinematicSystem {
            epsilon: eps,
            derivatives,
            roots: vec![],
        };
        let mut result = Self {
            masters,
            anchor,
            directions,
            higgs_mass_directions,
            epsilon_shear: shear,
            construction: start.elapsed(),
            scalar_geometry,
            scalar_derivatives,
            restored_derivative_rows,
            restored_projected_system: false,
            cumulative_raw_derivatives,
            source_plan,
            cache_directory: directory.map(Path::to_path_buf),
            cached_equation_digest: None,
            system,
            parameters,
            parameter_origins,
        };
        if let Some(file) = saved {
            result.cached_equation_digest = Some(file.write(&result, local_rows)?);
            result.construction = start.elapsed();
        }
        Ok(result)
    }

    /// Evaluate the native AMF source and compile the chart once. Internal
    /// positive orders include the padding required by the ε-sheared system.
    pub fn prepare(
        self,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<PreparedBank> {
        self.prepare_inner(None, last, options, ctx)
            .map(|(bank, _)| bank)
    }

    /// Load a verified source or checkpoint each native AMF sample and persist
    /// the final ordered vector in RustFlow's source-fingerprinted bank format.
    pub fn prepare_cached(
        self,
        directory: &Path,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<(PreparedBank, bool)> {
        self.prepare_inner(Some(directory), last, options, ctx)
    }

    /// Highest scalar Laurent power needed at the source before the epsilon shear.
    pub fn source_last_power(&self, last: i32) -> Result<i32> {
        if last < -2 {
            return Err(Error::InvalidInput(
                "one-loop window ends below ε^-2".into(),
            ));
        }
        let shear_max = self.epsilon_shear.iter().copied().max().unwrap_or(0);
        last.checked_add(shear_max)
            .ok_or_else(|| Error::Limit("Laurent depth overflow".into()))
    }

    fn source(&self) -> BTreeMap<Symbol, Atom> {
        self.parameters
            .iter()
            .zip(&self.parameter_origins)
            .map(|(&z, z0)| (z, Atom::num(z0.clone())))
            .collect()
    }

    fn physical_domain(&self) -> String {
        // General affine parameters can share an origin between distinct
        // physical points. Include the complete labelled physical identity.
        let mut domain = serde_json::json!({"schema":"ttH-physical-bank-v1","anchor":self.anchor.coordinates.clone().map(|x|x.to_string()),
            "h":self.anchor.higgs_mass_squared.to_string(),"directions":self.directions.iter().map(|r|r.clone().map(|x|x.to_string())).collect::<Vec<_>>(),
            "ordered_scalar_keys":self.masters});
        if self
            .higgs_mass_directions
            .iter()
            .any(|h| h != &Rational::from(0))
        {
            domain["higgs_mass_directions"] = serde_json::json!(
                self.higgs_mass_directions
                    .iter()
                    .map(|h| h.to_string())
                    .collect::<Vec<_>>()
            );
        }
        domain.to_string()
    }

    /// A portable kernel contains only the projected connection and its
    /// epsilon window. A measured numerical boundary has its own identity.
    fn projected_kernel_key(&self) -> Option<String> {
        let equations = self.cached_equation_digest?;
        let mut h = blake3::Hasher::new();
        h.update(b"ttH projected scalar kernel v1\0raw d^Dk/(i pi^(D/2)), +i0, D=4-2epsilon\0");
        h.update(equations.as_bytes());
        h.update(self.physical_domain().as_bytes());
        for &w in &self.epsilon_shear {
            h.update(&w.to_le_bytes());
        }
        for a in std::iter::once(self.system.epsilon).chain(self.parameters.iter().copied()) {
            let label = Atom::var(a).to_canonical_string();
            h.update(&(label.len() as u64).to_le_bytes());
            h.update(label.as_bytes());
        }
        Some(h.finalize().to_hex().to_string())
    }

    fn boundary_identity(&self) -> Result<BoundaryIdentity> {
        let labels = self
            .epsilon_shear
            .iter()
            .enumerate()
            .map(|(i, &w)| {
                symbol!("pp_tth::ordered_scalar_corner").call(i)
                    * Atom::var(self.system.epsilon).pow(i64::from(w))
            })
            .collect::<Vec<_>>();
        BoundaryIdentity::with_algebraic_conditions(
            &self.system,
            &labels,
            &Atom::var(symbol!("pp_tth::dDk_over_i_pi_D_over_2")),
            Prescription::PlusI0,
            &self.physical_domain(),
            &[],
        )
    }

    fn shear_series(
        &self,
        mut series: Vec<LaurentExpansion>,
        padded: i32,
    ) -> Result<Vec<LaurentExpansion>> {
        for (src, &power) in series.iter_mut().zip(&self.epsilon_shear) {
            if src.working_bits < 2 {
                return Err(Error::InvalidInput(
                    "a supplied scalar value requires at least two bits of working precision"
                        .into(),
                ));
            }
            if power == 0 {
                continue;
            }
            let precision = Precision {
                bits: src.working_bits,
            };
            let mut coeffs = BTreeMap::new();
            let mut errors = BTreeMap::new();
            for k in -2..=padded {
                let base = k - power;
                if base < -2 {
                    coeffs.insert(k, precision.zero());
                    errors.insert(k, precision.real(0));
                } else {
                    coeffs.insert(
                        k,
                        src.coefficients
                            .get(&base)
                            .ok_or_else(|| {
                                Error::IncompleteReduction(format!(
                                    "missing AMF coefficient ε^{base}"
                                ))
                            })?
                            .clone(),
                    );
                    errors.insert(
                        k,
                        src.comparison_errors
                            .get(&base)
                            .ok_or_else(|| {
                                Error::IncompleteReduction(format!(
                                    "missing AMF uncertainty ε^{base}"
                                ))
                            })?
                            .clone(),
                    );
                }
            }
            src.coefficients = coeffs;
            src.comparison_errors = errors;
        }
        Ok(series)
    }

    fn bind_series(
        &self,
        series: Vec<LaurentExpansion>,
        padded: i32,
        source_seconds: Duration,
        options: &FlowOptions,
        ctx: &RunContext,
        kernel_cache: Option<(&Path, &str)>,
    ) -> Result<SharedMasters> {
        let source = self.source();
        let series = self.shear_series(series, padded)?;
        SharedMasters::from_boundary_window_cached(
            source,
            &self.system,
            &series,
            source_seconds,
            options,
            ctx,
            -2,
            padded,
            kernel_cache,
        )
    }

    /// Bind an explicitly supplied physical source in this exact order and
    /// chart, preserving its fitted errors. It does not enter the native AMF cache.
    pub fn prepare_supplied(
        self,
        point: &BankPoint,
        order: &[ScalarSector],
        series: Vec<LaurentExpansion>,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<PreparedBank> {
        if point != &self.anchor || order != self.masters.as_slice() || series.len() != order.len()
        {
            return Err(Error::InvalidInput(
                "supplied scalar source does not match this physical point or ordered basis".into(),
            ));
        }
        let padded = self.source_last_power(last)?;
        let id = self.projected_kernel_key();
        let kernel_cache = self.cache_directory.as_deref().zip(id.as_deref());
        let runtime =
            self.bind_series(series, padded, Duration::ZERO, options, ctx, kernel_cache)?;
        Ok(PreparedBank {
            connection: self,
            runtime,
            groups: vec![],
            last,
            source: BankSource::SuppliedMeasurements,
        })
    }

    fn prepare_inner(
        self,
        directory: Option<&Path>,
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<(PreparedBank, bool)> {
        let padded = self.source_last_power(last)?;
        let source = self.source();
        let de_dir = directory.or(self.cache_directory.as_deref());
        let id = de_dir.map(|_| self.boundary_identity()).transpose()?;
        let projected_key = self.projected_kernel_key();
        let kernel_key = projected_key
            .as_deref()
            .or_else(|| id.as_ref().map(BoundaryIdentity::key));
        let kernel_cache = de_dir.zip(kernel_key);
        let mut groups = Vec::new();
        let mut solve = || {
            let mut opts = options.clone();
            if let Some(dir) = directory {
                opts.cache_directory
                    .get_or_insert_with(|| dir.join("amf-systems"));
                opts.sample_cache_directory
                    .get_or_insert_with(|| dir.join("amf-samples"));
            }
            let boundary = self.source_plan.solve(
                &self.anchor.higgs_mass_squared,
                &self.anchor.coordinates,
                padded,
                &opts,
                ctx,
            )?;
            groups = boundary.groups;
            self.bind_series(
                boundary.ordered,
                padded,
                boundary.wall,
                options,
                ctx,
                kernel_cache,
            )
        };
        let (runtime, hit) = if let Some(dir) = directory {
            let identity = id
                .as_ref()
                .expect("selected directory has a source identity")
                .clone();
            SharedMasters::cached_or_prepare_window_keyed(
                dir,
                identity,
                kernel_key.expect("a selected directory has a verified connection key"),
                &source,
                &self.system,
                options,
                ctx,
                -2,
                padded,
                solve,
            )?
        } else {
            (solve()?, false)
        };
        let restored = hit
            || (!groups.is_empty() && groups.iter().all(|g| g.reused_columns == g.master_count));
        Ok((
            PreparedBank {
                connection: self,
                runtime,
                groups,
                last,
                source: BankSource::NativeAmf { restored },
            },
            hit,
        ))
    }
}

/// Provenance of the ordered values at the physical anchor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum BankSource {
    NativeAmf { restored: bool },
    SuppliedMeasurements,
}

pub struct PreparedBank {
    pub connection: PhysicalConnection,
    pub groups: Vec<BoundaryMeasurement>,
    runtime: SharedMasters,
    last: i32,
    source: BankSource,
}

impl PreparedBank {
    /// Bind another measured source at the identical physical anchor and in
    /// the identical ordered basis, reusing the prepared connection and kernel.
    /// All source rows are validated before the current measurement is replaced.
    pub fn rebind_supplied(
        &mut self,
        at: &BankPoint,
        order: &[ScalarSector],
        series: Vec<LaurentExpansion>,
    ) -> Result<()> {
        if at != &self.connection.anchor
            || order != self.connection.masters
            || series.len() != order.len()
        {
            return Err(Error::InvalidInput(
                "replacement source point or ordered scalar basis differs".into(),
            ));
        }
        let padded = self.connection.source_last_power(self.last)?;
        let sheared = self.connection.shear_series(series, padded)?;
        self.runtime.replace_boundary(&sheared)?;
        self.groups.clear();
        self.source = BankSource::SuppliedMeasurements;
        Ok(())
    }

    pub fn source_provenance(&self) -> BankSource {
        self.source
    }

    pub fn preparation(&self) -> &Preparation {
        self.runtime.preparation()
    }

    /// Evaluate a physical point on this affine chart by solving for its
    /// exact displacements. A point outside the chart is rejected.
    pub fn evaluate_at(
        &self,
        target: &BankPoint,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<MasterSolution> {
        self.evaluate(&self.displacements_to(target)?, &[], options, ctx)
    }

    /// Use each supplied coefficient's absolute error as its complete
    /// inherited uncertainty. The caller must have supplied measurement and
    /// fit errors for every coefficient. Numerical transport errors are added
    /// independently by the kernel.
    pub fn evaluate_at_with_measured_errors(
        &self,
        target: &BankPoint,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<MasterSolution> {
        if self.source != BankSource::SuppliedMeasurements {
            return Err(Error::InvalidInput(
                "a complete per-coefficient measurement budget requires a supplied scalar boundary"
                    .into(),
            ));
        }
        self.evaluate_with_error_budget(&self.displacements_to(target)?, &[], options, ctx, true)
    }

    fn displacements_to(&self, target: &BankPoint) -> Result<Vec<Rational>> {
        if self
            .connection
            .higgs_mass_directions
            .iter()
            .all(|h| h == &Rational::from(0))
            && target.higgs_mass_squared != self.connection.anchor.higgs_mass_squared
        {
            return Err(Error::InvalidInput(
                "target Higgs mass differs from its anchor".into(),
            ));
        }
        let n = self.connection.directions.len();
        let mut block = (0..5)
            .map(|i| {
                let mut row = self
                    .connection
                    .directions
                    .iter()
                    .map(|r| r[i].clone())
                    .collect::<Vec<_>>();
                row.push(&target.coordinates[i] - &self.connection.anchor.coordinates[i]);
                row
            })
            .collect::<Vec<_>>();
        let mut mass_row = self.connection.higgs_mass_directions.clone();
        mass_row.push(&target.higgs_mass_squared - &self.connection.anchor.higgs_mass_squared);
        block.push(mass_row);
        if super::algebra::eliminate(&Q, &mut block, n).len() != n
            || block[n..].iter().any(|r| r[n] != Rational::from(0))
        {
            return Err(Error::InvalidInput(
                "destination lies outside the prepared affine chart".into(),
            ));
        }
        Ok((0..n).map(|i| block[i][n].clone()).collect())
    }

    /// For a real chart segment the caller supplies its affine displacements.
    /// The kernel rejects singular steps. Explicit complex waypoints allow
    /// application-specific continuations with a known causal path.
    pub fn evaluate(
        &self,
        end: &[Rational],
        waypoints: &[Vec<Complex<Rational>>],
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<MasterSolution> {
        self.evaluate_with_error_budget(end, waypoints, options, ctx, false)
    }

    fn evaluate_with_error_budget(
        &self,
        end: &[Rational],
        waypoints: &[Vec<Complex<Rational>>],
        options: &FlowOptions,
        ctx: &RunContext,
        complete_measured_errors: bool,
    ) -> Result<MasterSolution> {
        let z = &self.connection.parameters;
        if end.len() != z.len() || waypoints.iter().any(|p| p.len() != z.len()) {
            return Err(Error::InvalidInput(
                "wrong number of chart coordinates".into(),
            ));
        }
        let target = z
            .iter()
            .zip(end.iter().zip(&self.connection.parameter_origins))
            .map(|(&s, (v, z0))| (s, Atom::num(v + z0)))
            .collect();
        let waypoints = waypoints
            .iter()
            .map(|p| {
                z.iter()
                    .zip(p.iter().zip(&self.connection.parameter_origins))
                    .map(|(&s, (v, z0))| (s, Atom::num(Complex::new(&v.re + z0, v.im.clone()))))
                    .collect()
            })
            .collect::<Vec<_>>();
        let mut result = self.runtime.evaluate_with_error_budget(
            &target,
            &waypoints,
            options,
            ctx,
            complete_measured_errors,
        )?;
        fn undo<T: Clone>(series: &[Vec<T>], last: i32, shear: &[i32]) -> Vec<Vec<T>> {
            (-2..=last)
                .map(|order| {
                    shear
                        .iter()
                        .enumerate()
                        .map(|(c, s)| series[(order + 2 + s) as usize][c].clone())
                        .collect()
                })
                .collect()
        }
        result.coefficients = undo(
            &result.coefficients,
            self.last,
            &self.connection.epsilon_shear,
        );
        result.errors = undo(&result.errors, self.last, &self.connection.epsilon_shear);
        result.transport_errors = undo(
            &result.transport_errors,
            self.last,
            &self.connection.epsilon_shear,
        );
        Ok(result)
    }
}
