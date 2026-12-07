//! The connected five-line massless self-energy with denominator momenta
//! k, k−p, l, l−p and k−l. Its raw Minkowski measure is
//! [d^Dk/(iπ^(D/2))] [d^Dl/(iπ^(D/2))], with D=4−2ε and s=p².

use std::{collections::BTreeMap, path::Path, time::Instant};
use symbolica::prelude::*;
use symbolica_amflow::algebraic::AlgebraicKinematicSystem;
use symbolica_amflow::{
    ComplexFloat, Error, FlowOptions, Integral, IntegralFamily, KinematicPoint, LaurentExpansion,
    Precision, Prescription, Propagator, RecursionMode, Result, RunContext, RustRedBackend,
    solve_integrals,
};

use crate::transport::{MasterSolution, Preparation, SharedMasters, TransportRoute};

/// The gamma-function source and direct native AMF are independent boundary evaluations.
#[derive(Clone, Copy)]
pub enum KiteSource<'a> {
    GammaFunctions,
    NativeAmf { checkpoints: Option<&'a Path> },
}

fn family(s: Symbol, epsilon: Symbol) -> Result<IntegralFamily> {
    let gram = vec![vec![Atom::var(s)]];
    let lines = [
        ([1, 0], 0),
        ([1, 0], -1),
        ([0, 1], 0),
        ([0, 1], -1),
        ([1, -1], 0),
    ];
    let propagators = lines
        .iter()
        .map(|(loops, external)| Propagator::quadratic(loops, &[*external], Atom::zero(), &gram))
        .collect::<Result<Vec<_>>>()?;
    Ok(IntegralFamily {
        name: "ttH_closed_light_massless_two_loop_propagator".into(),
        loops: vec!["k".into(), "l".into()],
        external: vec!["p".into()],
        propagators,
        external_gram: gram,
        physical_propagators: 5,
        epsilon,
        dimension: 4,
    })
}

/// Triangle IBP followed by two one-loop integrations gives
/// J_E(1) = A(A−B)/[ε³(1−2ε)] with
/// A=Γ(1+ε)Γ(1−ε)²/Γ(1−2ε) and
/// B=Γ(1+2ε)Γ(1−ε)Γ(1−2ε)/[Γ(1+ε)Γ(1−3ε)].
/// A Wick rotation of the five propagators gives −(−s−i0)^(−1−2ε) J_E(1).
/// The returned array is indexed by ε⁰, ε¹, ε². All negative powers vanish.
pub fn gamma_coefficients(s: &Rational, p: Precision) -> Result<[ComplexFloat; 3]> {
    if s == &Rational::from(0) {
        return Err(Error::InvalidInput(
            "zero momentum is a singular massless propagator".into(),
        ));
    }
    let zeta = |n: i32| {
        let raw = rug::Float::with_val(p.bits, n).zeta();
        ComplexFloat::new(Float::with_val(p.bits, &raw), p.real(0))
    };
    let a = p.scale(&zeta(3), 6, 1);
    let b = p.scale(&zeta(4), 9, 1);
    let c = p.scale(&zeta(5), 42, 1);
    let momentum = p.rational(s);
    let positive_s = if s < &Rational::from(0) {
        p.neg(&momentum)
    } else {
        momentum.clone()
    };
    let mut log = p.log(&positive_s).re;
    log += Float::with_val(p.bits, rug::float::Constant::Euler);
    let phase = if s > &Rational::from(0) {
        -Float::with_val(p.bits, rug::float::Constant::Pi)
    } else {
        p.real(0)
    };
    let x = p.scale(&ComplexFloat::new(log, phase), -2, 1);
    let u = p.add(&p.i(2), &x);
    let v = p.sub(
        &p.add(&p.scale(&u, 2, 1), &p.scale(&p.powi(&x, 2), 1, 2)),
        &zeta(2),
    );
    Ok([
        a.clone(),
        p.add(&b, &p.mul(&a, &u)),
        p.add(&p.add(&c, &p.mul(&b, &u)), &p.mul(&a, &v)),
    ]
    .map(|v| p.div(&v, &momentum)))
}

fn gamma_boundary(s: &Rational, last: i32, digits: u32) -> Result<LaurentExpansion> {
    let low = Precision::decimal(
        digits
            .checked_add(8)
            .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?,
    )?;
    let high = Precision::decimal(
        digits
            .checked_add(24)
            .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?,
    )?;
    let coarse = gamma_coefficients(s, low)?;
    let precise = gamma_coefficients(s, high)?;
    let mut coefficients = BTreeMap::new();
    let mut comparison_errors = BTreeMap::new();
    for k in -4..=last {
        let (value, error) = if k < 0 {
            (high.zero(), high.real(0))
        } else {
            let i = k as usize;
            let value = precise[i].clone();
            let mag = high.norm(&value);
            let scale = if mag > high.real(1) {
                mag
            } else {
                high.real(1)
            };
            let round = high.powi(&high.i(2), 4 - i64::from(low.bits)).re;
            let uncertainty = high.norm(&high.sub(&coarse[i], &value)) + scale * round;
            (value, uncertainty)
        };
        coefficients.insert(k, value);
        comparison_errors.insert(k, error);
    }
    Ok(LaurentExpansion {
        coefficients,
        comparison_errors,
        verified_digits: Some(digits),
        working_bits: high.bits,
        samples: 0,
        validation_samples: 0,
        refinements: 1,
    })
}

/// Single-scale RustFlow transport of the connected two-loop target, including
/// analytic continuation from the spacelike sheet into the timelike region.
pub struct MasslessKite {
    s: Symbol,
    anchor: Rational,
    runtime: SharedMasters,
}

impl MasslessKite {
    pub fn prepare(
        anchor: Rational,
        last: i32,
        source: KiteSource<'_>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Self> {
        options.validate()?;
        if anchor == Rational::from(0)
            || !(0..=2).contains(&last)
            || options.dimension != 4
            || options.prescription != Prescription::PlusI0
            || options.recursion != RecursionMode::Amf
        {
            return Err(Error::InvalidInput(
                "massless propagator requires nonzero s, output order 0–2, D=4−2ε and +i0".into(),
            ));
        }
        let s = symbol!("pp_tth::massless_two_loop_s");
        let eps = symbol!("pp_tth::massless_two_loop_epsilon");
        let start = Instant::now();
        let (solution, amf) = match source {
            KiteSource::GammaFunctions => (
                gamma_boundary(&anchor, last, options.digits)?,
                std::time::Duration::ZERO,
            ),
            KiteSource::NativeAmf { checkpoints } => {
                let mut flow = options.clone();
                if let Some(directory) = checkpoints {
                    flow.cache_directory = Some(directory.join("amf-systems"));
                    flow.sample_cache_directory = Some(directory.join("amf-samples"));
                }
                let point =
                    KinematicPoint(BTreeMap::from([(Atom::var(s), Atom::num(anchor.clone()))]));
                let mut result = solve_integrals(
                    &family(s, eps)?,
                    &[Integral(vec![1; 5])],
                    &point,
                    last,
                    &flow,
                    &RustRedBackend::default(),
                    context,
                )?;
                let solution = result.pop().ok_or_else(|| {
                    Error::IncompleteReduction("missing massless five-line target".into())
                })?;
                (solution, start.elapsed())
            }
        };
        let system = AlgebraicKinematicSystem {
            epsilon: eps,
            roots: vec![],
            derivatives: BTreeMap::from([(
                s,
                vec![vec![-(Atom::one() + Atom::var(eps) * 2) / Atom::var(s)]],
            )]),
        };
        let runtime = SharedMasters::from_boundary_window(
            BTreeMap::from([(s, Atom::num(anchor.clone()))]),
            &system,
            &[solution],
            amf,
            options,
            context,
            -4,
            last,
        )?;
        Ok(Self { s, anchor, runtime })
    }

    pub fn preparation(&self) -> &Preparation {
        self.runtime.preparation()
    }

    pub fn evaluate(
        &self,
        target: &Rational,
        route: TransportRoute,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<MasterSolution> {
        if target == &Rational::from(0) {
            return Err(Error::InvalidInput("s=0 is a Landau singularity".into()));
        }
        let ends_on_same_side = (target > &Rational::from(0)) == (self.anchor > Rational::from(0));
        let waypoints = match route {
            TransportRoute::Real if ends_on_same_side => vec![],
            TransportRoute::Real => {
                return Err(Error::InvalidInput(
                    "crossing s=0 needs a causal complex waypoint".into(),
                ));
            }
            TransportRoute::UpperHalfPlane { height } => {
                if height <= Rational::from(0) {
                    return Err(Error::InvalidInput(
                        "the +i0 waypoint requires positive height".into(),
                    ));
                }
                let mid = (&self.anchor + target) / Rational::from(2);
                vec![BTreeMap::from([(
                    self.s,
                    Atom::num(Complex::new(mid, height)),
                )])]
            }
        };
        self.runtime.evaluate(
            &BTreeMap::from([(self.s, Atom::num(target.clone()))]),
            &waypoints,
            options,
            context,
        )
    }
}
