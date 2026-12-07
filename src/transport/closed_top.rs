//! All-heavy triangle in the closed-top q qbar channel. Its two large external
//! virtualities are timelike and its one-loop threshold cuts are physical.
use super::triangle::five_master_system;
use super::{Coordinates, MasterSolution, Preparation, SharedMasters, TransportRoute};
use std::collections::BTreeMap;
use std::path::Path;
use std::time::{Duration, Instant};
use symbolica::domains::float::Complex;
use symbolica::prelude::*;
use symbolica_amflow::transport_cache::BoundaryIdentity;
use symbolica_amflow::{
    Error, FlowOptions, Integral, IntegralFamily, KinematicPoint, LaurentExpansion, Prescription,
    Propagator, RecursionMode, Result, RunContext, RustRedBackend, solve_integrals,
};

/// s=(p1+p2)²/mt², u=(pt+ptbar)²/mt², h=pH²/mt², with positive energies.
#[derive(Clone, Debug)]
pub struct ClosedTopPoint {
    pub s: Rational,
    pub u: Rational,
    pub h: Rational,
}

/// Five bare dimensionless integrals, obtained in one native AMF solve.
/// Each spectrum retains its independent fit comparison errors and precision.
pub struct ClosedTopMasters {
    pub point: ClosedTopPoint,
    pub amf: Duration,
    pub tadpole: LaurentExpansion,
    pub bubble_s: LaurentExpansion,
    pub bubble_u: LaurentExpansion,
    pub bubble_h: LaurentExpansion,
    pub triangle: LaurentExpansion,
}

fn family(h: &Rational) -> Result<(Symbol, Symbol, IntegralFamily)> {
    let s = symbol!("pp_tth::closed_top_s");
    let u = symbol!("pp_tth::closed_top_u");
    let eps = symbol!("pp_tth::closed_top_eps");
    let (sv, uv) = (Atom::var(s), Atom::var(u));
    let gram12 = (&sv + &uv - Atom::num(h.clone())) / 2;
    let gram = vec![vec![sv, gram12.clone()], vec![gram12, uv]];
    let shifts = [[0, 0], [1, 0], [0, 1]];
    let family = IntegralFamily {
        name: "ttH_qqbar_closed_top_triangle".into(),
        loops: vec!["l".into()],
        external: vec!["q".into(), "r".into()],
        propagators: shifts
            .iter()
            .map(|shift| Propagator::quadratic(&[1], shift, Atom::num(1), &gram))
            .collect::<Result<_>>()?,
        external_gram: gram,
        physical_propagators: 3,
        epsilon: eps,
        dimension: 4,
    };
    Ok((s, u, family))
}

impl ClosedTopPoint {
    fn validate(&self) -> Result<()> {
        let four = Rational::from(4);
        let gap = &self.s - &self.u - &self.h;
        // sqrt(s) >= sqrt(u)+sqrt(h), and the top pair requires u>=4.
        if self.h <= Rational::from(0)
            || self.h >= four
            || self.u < four
            || gap < Rational::from(0)
            || &gap * &gap < four * &self.u * &self.h
        {
            return Err(Error::InvalidInput(
                "closed-top triangle requires 0<h<4, u>=4 and sqrt(s)>=sqrt(u)+sqrt(h)".into(),
            ));
        }
        Ok(())
    }

    pub fn direct_amf(
        &self,
        last: i32,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<ClosedTopMasters> {
        self.validate()?;
        if options.prescription != Prescription::PlusI0
            || options.dimension != 4
            || options.recursion != RecursionMode::Amf
        {
            return Err(Error::InvalidInput(
                "closed-top triangle requires AMF in D=4−2 epsilon on the +i0 sheet".into(),
            ));
        }
        let (s, u, family) = family(&self.h)?;
        let (sv, uv) = (Atom::var(s), Atom::var(u));
        let point = KinematicPoint(BTreeMap::from([
            (sv, Atom::num(self.s.clone())),
            (uv, Atom::num(self.u.clone())),
        ]));
        let basis = [[0, 1, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 1]]
            .map(|powers| Integral(powers.to_vec()));
        let start = Instant::now();
        let values = solve_integrals(
            &family,
            &basis,
            &point,
            last,
            options,
            &RustRedBackend::default(),
            context,
        )?;
        let amf = start.elapsed();
        let [tadpole, bubble_s, bubble_u, bubble_h, triangle]: [LaurentExpansion; 5] =
            values.try_into().map_err(|_| {
                Error::IncompleteReduction("closed-top AMF returned an incomplete basis".into())
            })?;
        Ok(ClosedTopMasters {
            point: self.clone(),
            amf,
            tadpole,
            bubble_s,
            bubble_u,
            bubble_h,
            triangle,
        })
    }
}

/// Global column order in the physical differential matrices.
#[repr(usize)]
#[derive(Clone, Copy, Debug)]
pub enum ClosedTopMaster {
    Triangle,
    BubbleS,
    BubbleU,
    BubbleH,
    Tadpole,
}

pub struct ClosedTopFlow {
    anchor: ClosedTopPoint,
    s: Symbol,
    u: Symbol,
    masters: SharedMasters,
}

pub struct ClosedTopTransport {
    pub point: ClosedTopPoint,
    pub solution: MasterSolution,
}

impl ClosedTopTransport {
    pub fn coefficient(
        &self,
        master: ClosedTopMaster,
        power: i32,
    ) -> Option<&symbolica_amflow::ComplexFloat> {
        let i = usize::try_from(power.checked_sub(super::FIRST)?).ok()?;
        self.solution.coefficients.get(i)?.get(master as usize)
    }
    pub fn error(&self, master: ClosedTopMaster, power: i32) -> Option<&Float> {
        let i = usize::try_from(power.checked_sub(super::FIRST)?).ok()?;
        self.solution.errors.get(i)?.get(master as usize)
    }
}

impl ClosedTopPoint {
    fn coordinates(&self, s: Symbol, u: Symbol) -> Coordinates {
        BTreeMap::from([
            (s, Atom::num(self.s.clone())),
            (u, Atom::num(self.u.clone())),
        ])
    }
    fn admit_real(&self, target: &Self) -> Result<()> {
        // λ(t)=(s(t)−u(t)−h)^2−4hu(t) is quadratic. Positive endpoints
        // admit the straight line only when its interior minimum is positive.
        let h = &target.h;
        let gap = &self.s - &self.u - h;
        let du = &target.u - &self.u;
        let ds = &target.s - &self.s;
        let dg = ds - &du;
        let aa = &dg * &dg;
        let bb = &gap * &dg * Rational::from(2) - h * &du * Rational::from(4);
        if aa > Rational::from(0)
            && bb < Rational::from(0)
            && -bb.clone() < aa.clone() * Rational::from(2)
        {
            let cc = &gap * &gap - h * &self.u * Rational::from(4);
            if aa * cc * Rational::from(4) <= &bb * &bb {
                return Err(Error::InvalidInput("the real closed-top path meets a Gram threshold. Use the upper-half-plane route".into()));
            }
        }
        Ok(())
    }
    fn bulk(&self) -> Result<()> {
        self.validate()?;
        let four = Rational::from(4);
        let gap = &self.s - &self.u - &self.h;
        if self.u == four || &gap * &gap == four * &self.u * &self.h {
            return Err(Error::InvalidInput(
                "closed-top warm transport requires a bulk point off pair and Gram thresholds"
                    .into(),
            ));
        }
        Ok(())
    }
}

impl ClosedTopFlow {
    /// Prepare both timelike physical variables on the +i0 sheet, at fixed h.
    pub fn prepare(
        anchor: ClosedTopPoint,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Self> {
        Self::prepare_with(anchor, None, options, context).map(|(flow, _)| flow)
    }
    pub fn prepare_cached(
        anchor: ClosedTopPoint,
        directory: &Path,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Self, bool)> {
        Self::prepare_with(anchor, Some(directory), options, context)
    }
    fn prepare_with(
        anchor: ClosedTopPoint,
        directory: Option<&Path>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Self, bool)> {
        anchor.bulk()?;
        let (map, domain) = if anchor.h == Rational::from((1_562_500, 3_003_289)) {
            (
                include_str!("../../data/reductions/closed-top-triangle-de-reconstruction.json"),
                "closed-top triangle, u>4, sqrt(s)>sqrt(u)+sqrt(h), mH/mt=1250/1733",
            )
        } else if anchor.h == Rational::from((12, 23)) {
            (
                include_str!(
                    "../../data/reductions/closed-top-paper-triangle-de-reconstruction.json"
                ),
                "closed-top triangle, u>4, sqrt(s)>sqrt(u)+sqrt(h), h=12/23",
            )
        } else {
            return Err(Error::Unsupported(format!(
                "no closed-top physical DE at h={}. Direct AMF supports this mass ratio.",
                anchor.h
            )));
        };
        let (s, u, family) = family(&anchor.h)?;
        let (basis, system) = five_master_system(map, family.epsilon, s, u)?;
        let source = anchor.coordinates(s, u);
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
            let label = symbol!("pp_tth::closed_top_triangle_basis");
            let basis_labels = basis
                .iter()
                .map(|m| label.call_args(m.0.iter().map(|&p| Atom::num(i64::from(p)))))
                .collect::<Vec<_>>();
            let sv = Atom::var(s);
            let uv = Atom::var(u);
            let h = Atom::num(anchor.h.clone());
            let kallen = (&sv - &uv - &h).pow(2) - &uv * &h * 4;
            let identity = BoundaryIdentity::with_algebraic_conditions(
                &system,
                &basis_labels,
                &Atom::var(symbol!("pp_tth::dDk_over_i_pi_D_over_2")),
                Prescription::PlusI0,
                domain,
                &[sv - 4, uv - 4, kallen],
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
                anchor,
                s,
                u,
                masters,
            },
            hit,
        ))
    }
    pub fn preparation(&self) -> &Preparation {
        self.masters.preparation()
    }

    /// Real segments stay on the same side of every top-pair and Gram threshold.
    /// For the complex route, positive Im(s), Im(u) gives negative Im(F) in
    /// F=1−s*x0*x1−u*x0*x2−h*x1*x2, approaching both physical cuts from +i0.
    pub fn evaluate(
        &self,
        target: &ClosedTopPoint,
        route: &TransportRoute,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<ClosedTopTransport> {
        target.bulk()?;
        if target.h != self.anchor.h {
            return Err(Error::InvalidInput(
                "closed-top source and destination must share h".into(),
            ));
        }
        let waypoints = match route {
            TransportRoute::Real => {
                self.anchor.admit_real(target)?;
                Vec::new()
            }
            TransportRoute::UpperHalfPlane { height } => {
                if height <= &Rational::from(0) {
                    return Err(Error::InvalidInput(
                        "complex detour height must be positive".into(),
                    ));
                }
                let mid = |x: &Rational, y: &Rational| {
                    Atom::num(Complex::new((x + y) / Rational::from(2), height.clone()))
                };
                vec![BTreeMap::from([
                    (self.s, mid(&self.anchor.s, &target.s)),
                    (self.u, mid(&self.anchor.u, &target.u)),
                ])]
            }
        };
        let solution = self.masters.evaluate(
            &target.coordinates(self.s, self.u),
            &waypoints,
            options,
            context,
        )?;
        Ok(ClosedTopTransport {
            point: target.clone(),
            solution,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn real_line_can_leave_the_physical_chamber_between_two_bulk_points() {
        let point = |s: Rational, u: Rational| ClosedTopPoint {
            s,
            u,
            h: Rational::from((1_562_500, 3_003_289)),
        };
        let low = point(Rational::from(8), Rational::from((21, 5)));
        let high = point(Rational::from((91, 2)), Rational::from(36));
        assert!(low.bulk().is_ok() && high.bulk().is_ok());
        assert!(low.admit_real(&high).is_err());
        assert!(high.admit_real(&low).is_err());
        let anchor = point(Rational::from(16), Rational::from(8));
        let target = point(Rational::from(19), Rational::from(9));
        assert!(anchor.admit_real(&target).is_ok());
    }
}
