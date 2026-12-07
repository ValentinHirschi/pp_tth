//! The [0,2,3] pinch of the gluon-channel pentagon. The parent chords are
//! (0,pt,pt−p1,p2−ptbar,−ptbar); the first line is massless and the others
//! have the top mass. Both independent virtualities vary at fixed mH/mt.
use super::{
    Coordinates, MasterSolution, Preparation, ReconstructedMap, SharedMasters, TransportRoute,
};
use std::collections::BTreeMap;
use std::path::Path;
use std::time::{Duration, Instant};
use symbolica::domains::float::Complex;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::AlgebraicKinematicSystem;
use symbolica_amflow::transport_cache::BoundaryIdentity;
use symbolica_amflow::{
    Error, FlowOptions, Integral, IntegralFamily, KinematicPoint, LaurentExpansion, Propagator,
    Result, RunContext, RustRedBackend, solve_integrals,
};

/// Coordinates a=(pt−p1)²/mt², b=(p2−ptbar)²/mt². This bulk chart uses
/// a,b<0 and 0<h=mH²/mt²<4. There is no pair-production threshold there.
#[derive(Clone, Debug)]
pub struct TrianglePoint {
    pub a: Rational,
    pub b: Rational,
}

impl TrianglePoint {
    fn check(&self) -> Result<()> {
        if self.a >= Rational::from(0) || self.b >= Rational::from(0) {
            return Err(Error::InvalidInput(
                "the gg triangle bulk chart requires a,b<0".into(),
            ));
        }
        Ok(())
    }
    fn coordinates(&self, a: Symbol, b: Symbol) -> Coordinates {
        BTreeMap::from([
            (a, Atom::num(self.a.clone())),
            (b, Atom::num(self.b.clone())),
        ])
    }
}

pub struct GluonTriangle {
    family: IntegralFamily,
    a: Symbol,
    b: Symbol,
    anchor: TrianglePoint,
    basis: Vec<Integral>,
    masters: SharedMasters,
    /// Time to bind the lifted finite-field matrices to RustFlow symbols.
    pub bind_reconstruction: Duration,
}

pub(super) fn five_master_system(
    json: &str,
    epsilon: Symbol,
    a: Symbol,
    b: Symbol,
) -> Result<(Vec<Integral>, AlgebraicKinematicSystem)> {
    // The two massive tadpoles agree by a loop shift. Keep the 010 representative.
    let powers = [[1, 1, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1], [0, 1, 0]];
    let basis: Vec<_> = powers.iter().map(|row| Integral(row.to_vec())).collect();
    let names = powers.map(|row| format!("{}{}{}", row[0], row[1], row[2]));
    let map = ReconstructedMap::parse(json, &["d", "a", "b"])?;
    let d = Atom::num(4) - Atom::var(epsilon) * 2;
    let av = Atom::var(a);
    let bv = Atom::var(b);
    let mut derivatives = BTreeMap::new();
    for (symbol, axis) in [(a, "a"), (b, "b")] {
        let mut matrix = Vec::with_capacity(basis.len());
        for row in &names {
            let coefficients = names
                .iter()
                .map(|col| map.bind(&format!("d{row}_d{axis}_from_{col}"), &[&d, &av, &bv]))
                .collect::<Result<Vec<_>>>()?;
            matrix.push(coefficients);
        }
        derivatives.insert(symbol, matrix);
    }
    let system = AlgebraicKinematicSystem {
        epsilon,
        derivatives,
        roots: Vec::new(),
    };
    Ok((basis, system))
}

impl GluonTriangle {
    /// Build the physical derivative closure and obtain its common AMF boundary.
    pub fn prepare(
        h: Rational,
        anchor: TrianglePoint,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Self> {
        Self::prepare_with(h, anchor, None, options, context).map(|(prepared, _)| prepared)
    }

    /// Reuse a verified, sheet- and normalization-matched native AMF boundary.
    pub fn prepare_cached(
        h: Rational,
        anchor: TrianglePoint,
        directory: &Path,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Self, bool)> {
        Self::prepare_with(h, anchor, Some(directory), options, context)
    }

    fn prepare_with(
        h: Rational,
        anchor: TrianglePoint,
        directory: Option<&Path>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Self, bool)> {
        anchor.check()?;
        if options.prescription != symbolica_amflow::Prescription::PlusI0
            || options.dimension != 4
            || options.recursion != symbolica_amflow::RecursionMode::Amf
        {
            return Err(Error::InvalidInput(
                "the gg triangle requires AMF in D=4−2 epsilon on the +i0 sheet".into(),
            ));
        }
        if h != Rational::from((1_562_500, 3_003_289)) {
            return Err(Error::InvalidInput(
                "the reconstructed gg triangle requires mH/mt=1250/1733".into(),
            ));
        }
        let a = symbol!("pp_tth::triangle_a");
        let b = symbol!("pp_tth::triangle_b");
        let epsilon = symbol!("pp_tth::triangle_eps");
        let (av, bv) = (Atom::var(a), Atom::var(b));
        let uv = (&av + &bv - Atom::num(h)) / 2;
        let gram = vec![vec![av, uv.clone()], vec![uv, bv]];
        let family = IntegralFamily {
            name: "ttH_gg_pentagon_pinch_023".into(),
            loops: vec!["l".into()],
            external: vec!["u".into(), "v".into()],
            propagators: vec![
                Propagator::quadratic(&[1], &[0, 0], Atom::new(), &gram)?,
                Propagator::quadratic(&[1], &[1, 0], Atom::num(1), &gram)?,
                Propagator::quadratic(&[1], &[0, 1], Atom::num(1), &gram)?,
            ],
            external_gram: gram,
            physical_propagators: 3,
            epsilon,
            dimension: 4,
        };
        let start = Instant::now();
        let (basis, system) = five_master_system(
            include_str!("../../data/reductions/triangle-de-reconstruction.json"),
            epsilon,
            a,
            b,
        )?;
        let bind_reconstruction = start.elapsed();
        let source = anchor.coordinates(a, b);
        let solve = |cache| {
            SharedMasters::prepare_with_cache(
                &family,
                &basis,
                source.clone(),
                system.clone(),
                options,
                context,
                cache,
            )
        };
        let (masters, hit) = if let Some(directory) = directory {
            let label = symbol!("pp_tth::gg_pentagon_pinch_023");
            let labels = basis
                .iter()
                .map(|m| label.call_args(m.0.iter().map(|&power| Atom::num(i64::from(power)))))
                .collect::<Vec<_>>();
            let identity = BoundaryIdentity::with_algebraic_conditions(
                &system,
                &labels,
                &Atom::var(symbol!("pp_tth::dDk_over_i_pi_D_over_2")),
                symbolica_amflow::Prescription::PlusI0,
                "gg pentagon pinch 023, a,b negative, mH/mt=1250/1733",
                &[Atom::var(a), Atom::var(b)],
            )?;
            let kernel_key = identity.key().to_owned();
            SharedMasters::cached_or_prepare(
                directory,
                identity,
                &source,
                &system,
                options,
                context,
                || solve(Some((directory, &kernel_key))),
            )?
        } else {
            (solve(None)?, false)
        };
        Ok((
            Self {
                family,
                a,
                b,
                anchor,
                basis,
                masters,
                bind_reconstruction,
            },
            hit,
        ))
    }

    pub fn preparation(&self) -> &Preparation {
        self.masters.preparation()
    }
    pub fn basis(&self) -> &[Integral] {
        &self.basis
    }
    pub fn triangle_column(&self) -> usize {
        0
    }

    /// Transport all masters on the same path. For a complex route both
    /// invariants acquire the same positive imaginary part at the midpoint.
    /// The Feynman polynomial is F=x1+x2−a*x0*x1−b*x0*x2−h*x1*x2
    /// on x0+x1+x2=1; that lift gives Im(F)≤0 and Re(F)>0 in the interior.
    pub fn evaluate(
        &self,
        target: &TrianglePoint,
        route: &TransportRoute,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<MasterSolution> {
        target.check()?;
        let waypoints = match route {
            TransportRoute::Real => Vec::new(),
            TransportRoute::UpperHalfPlane { height } => {
                if height <= &Rational::from(0) {
                    return Err(Error::InvalidInput(
                        "complex detour height must be positive".into(),
                    ));
                }
                let midpoint = |x: &Rational, y: &Rational| {
                    Atom::num(Complex::new((x + y) / Rational::from(2), height.clone()))
                };
                vec![BTreeMap::from([
                    (self.a, midpoint(&self.anchor.a, &target.a)),
                    (self.b, midpoint(&self.anchor.b, &target.b)),
                ])]
            }
        };
        self.masters.evaluate(
            &target.coordinates(self.a, self.b),
            &waypoints,
            options,
            context,
        )
    }

    /// Independent cold AMF solve of the same ordered masters at a fresh point.
    pub fn direct_amf(
        &self,
        target: &TrianglePoint,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Vec<LaurentExpansion>> {
        target.check()?;
        if options.dimension != 4
            || options.prescription != symbolica_amflow::Prescription::PlusI0
            || options.recursion != symbolica_amflow::RecursionMode::Amf
        {
            return Err(Error::InvalidInput(
                "ttH requires AMF, D=4−2 epsilon and the Feynman +i0 sheet".into(),
            ));
        }
        let coords = target
            .coordinates(self.a, self.b)
            .into_iter()
            .map(|(symbol, v)| (Atom::var(symbol), v))
            .collect();
        solve_integrals(
            &self.family,
            &self.basis,
            &KinematicPoint(coords),
            super::LAST,
            options,
            &RustRedBackend::default(),
            context,
        )
    }
}
