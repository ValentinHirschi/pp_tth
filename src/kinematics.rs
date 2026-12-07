//! Physical positive-energy momenta in GeV, ordered beam 1, beam 2, top, antitop, Higgs.

use feynkit_kinematics::FourMomentum;
use serde::Serialize;
use std::{error::Error, fmt};

#[derive(Clone, Debug)]
pub struct PhaseSpacePoint {
    momenta: [[f64; 4]; 5],
    mt: f64,
    mh: f64,
    invariants: Invariants,
}

/// Sign of det(p1,p2,pt,ptbar) in the (E,px,py,pz) convention.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Orientation {
    Positive,
    Negative,
}

/// Five independent invariants and the fixed Higgs mass, all in units of mt².
/// The signed four-volume distinguishes the two orientations of the same Gram matrix.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Invariants {
    pub s12: f64,
    pub t13: f64,
    pub t14: f64,
    pub t23: f64,
    pub t24: f64,
    pub higgs_mass_squared: f64,
    /// det(p1,p2,pt,ptbar)/mt⁴ with rows in (E,px,py,pz) order.
    pub signed_volume: f64,
}

impl Invariants {
    pub fn coordinates(self) -> [f64; 5] {
        [self.s12, self.t13, self.t14, self.t23, self.t24]
    }

    /// Dimensionless Minkowski dot products of (beam 1, beam 2, top, antitop).
    pub fn gram(self) -> [[f64; 4]; 4] {
        let [s, t13, t14, t23, t24] = self.coordinates();
        let top_pair_dot = (self.higgs_mass_squared + 2.0 - s - t13 - t14 - t23 - t24) / 2.0;
        let a = (1.0 - t13) / 2.0;
        let b = (1.0 - t14) / 2.0;
        let c = (1.0 - t23) / 2.0;
        let d = (1.0 - t24) / 2.0;
        [
            [0.0, s / 2.0, a, b],
            [s / 2.0, 0.0, c, d],
            [a, c, 1.0, top_pair_dot],
            [b, d, top_pair_dot, 1.0],
        ]
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum KinematicsError {
    OutsidePhysicalRegion(&'static str),
    Masses,
    Momentum {
        leg: usize,
    },
    MassShell {
        leg: usize,
        energy: f64,
        on_shell_energy: f64,
    },
    Conservation {
        component: usize,
        residual_gev: f64,
    },
    Range,
}

impl fmt::Display for KinematicsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutsidePhysicalRegion(reason) => {
                write!(f, "invariants outside the physical region: {reason}")
            }
            Self::Masses => write!(f, "the top and Higgs masses must be finite and positive"),
            Self::Momentum { leg } => write!(
                f,
                "leg {leg} requires finite components and positive energy"
            ),
            Self::MassShell {
                leg,
                energy,
                on_shell_energy,
            } => write!(
                f,
                "leg {leg} has energy {energy} GeV, expected {on_shell_energy} GeV on shell"
            ),
            Self::Conservation {
                component,
                residual_gev,
            } => write!(
                f,
                "momentum component {component} has a conservation residual of {residual_gev} GeV"
            ),
            Self::Range => write!(
                f,
                "kinematics exceed the range of the binary64 invariant chart"
            ),
        }
    }
}

impl Error for KinematicsError {}

impl PhaseSpacePoint {
    /// Construct a partonic centre-of-mass frame for five dimensionless invariants.
    /// The beam quark or first gluon moves along +z. One transverse azimuth is arbitrary.
    pub fn from_invariants(
        coordinates: [f64; 5],
        mt: f64,
        mh: f64,
        orientation: Orientation,
    ) -> Result<Self, KinematicsError> {
        use KinematicsError::OutsidePhysicalRegion;
        if !(mt.is_finite() && mt > 0.0 && mh.is_finite() && mh > 0.0) {
            return Err(KinematicsError::Masses);
        }
        let [s, t13, t14, t23, t24] = coordinates;
        if !coordinates.iter().all(|x| x.is_finite()) || s <= 0.0 {
            return Err(OutsidePhysicalRegion(
                "finite invariants and positive beam energy required",
            ));
        }
        let root_s = s.sqrt();
        let threshold = 2.0 + mh / mt;
        if root_s < threshold - 64.0 * f64::EPSILON * threshold {
            return Err(OutsidePhysicalRegion(
                "centre-of-mass energy below ttH threshold",
            ));
        }
        let longitudinal = |t1: f64, t2: f64| {
            let minus = (1.0 - t1) / root_s;
            let plus = (1.0 - t2) / root_s;
            (
                (plus + minus) / 2.0,
                (plus - minus) / 2.0,
                plus.mul_add(minus, -1.0),
            )
        };
        let (et, zt, rt2) = longitudinal(t13, t23);
        let (eu, zu, ru2) = longitudinal(t14, t24);
        let dot_tu = ((mh / mt).powi(2) + 2.0 - s - t13 - t14 - t23 - t24) / 2.0;
        let transverse_dot = et.mul_add(eu, -zt * zu) - dot_tu;
        // Integrands may be evaluated right on a coplanar or collinear boundary.
        // Allow roundoff in the transverse Gram matrix at the input energy scale.
        let tol = 64.0 * f64::EPSILON * s.max(1.0);
        let radius = |squared: f64| {
            if squared.is_finite() && squared >= -tol {
                Ok(squared.max(0.0).sqrt())
            } else {
                Err(OutsidePhysicalRegion(
                    "transverse Gram matrix is not positive semidefinite",
                ))
            }
        };
        let rt = radius(rt2)?;
        let ru = radius(ru2)?;
        let sign = match orientation {
            Orientation::Positive => 1.0,
            Orientation::Negative => -1.0,
        };
        let (xt, yt, xu, yu) = if rt == 0.0 && ru == 0.0 {
            if !transverse_dot.is_finite() || transverse_dot.abs() > tol {
                return Err(OutsidePhysicalRegion("inconsistent collinear top pair"));
            }
            (0., 0., 0., 0.)
        } else if rt >= ru {
            let xu = transverse_dot / rt;
            (rt, 0.0, xu, -sign * radius((-xu).mul_add(xu, ru2))?)
        } else {
            let xt = transverse_dot / ru;
            (xt, sign * radius((-xt).mul_add(xt, rt2))?, ru, 0.0)
        };
        let beam = root_s / 2.0;
        let momenta = [
            [beam, 0., 0., beam],
            [beam, 0., 0., -beam],
            [et, xt, yt, zt],
            [eu, xu, yu, zu],
            [root_s - et - eu, -xt - xu, -yt - yu, -zt - zu],
        ]
        .map(|p| p.map(|x| x * mt));
        Self::new(momenta, mt, mh)
    }

    /// Validate external mass shells and momentum conservation to 10⁻¹⁰ of the energy scale.
    pub fn new(momenta: [[f64; 4]; 5], mt: f64, mh: f64) -> Result<Self, KinematicsError> {
        const TOL: f64 = 1e-10;
        if !(mt.is_finite() && mt > 0.0 && mh.is_finite() && mh > 0.0) {
            return Err(KinematicsError::Masses);
        }
        for (i, ([e, x, y, z], mass)) in momenta.into_iter().zip([0.0, 0.0, mt, mt, mh]).enumerate()
        {
            if e <= 0.0 || ![e, x, y, z].iter().all(|x| x.is_finite()) {
                return Err(KinematicsError::Momentum { leg: i + 1 });
            }
            let expected = x.hypot(y).hypot(z.hypot(mass));
            if !expected.is_finite() || (e - expected).abs() > TOL * e.max(expected) {
                return Err(KinematicsError::MassShell {
                    leg: i + 1,
                    energy: e,
                    on_shell_energy: expected,
                });
            }
        }
        let scale = momenta[0][0] + momenta[1][0];
        if !scale.is_finite() {
            return Err(KinematicsError::Range);
        }
        for mu in 0..4 {
            let incoming = momenta[0][mu] + momenta[1][mu];
            let outgoing = momenta[2][mu] + momenta[3][mu] + momenta[4][mu];
            let residual = incoming - outgoing;
            if !residual.is_finite() || residual.abs() > TOL * scale {
                return Err(KinematicsError::Conservation {
                    component: mu,
                    residual_gev: residual,
                });
            }
        }
        let [a, b, t, u, _] =
            momenta.map(|[e, x, y, z]| FourMomentum::from_args(e / mt, x / mt, y / mt, z / mt));
        let tu = t.spatial.cross(&u.spatial);
        let ab = a.spatial.cross(&b.spatial);
        let signed_volume = a.temporal.value * b.spatial.dot(&tu)
            - b.temporal.value * a.spatial.dot(&tu)
            + t.temporal.value * u.spatial.dot(&ab)
            - u.temporal.value * t.spatial.dot(&ab);
        let invariants = Invariants {
            s12: 2.0 * a.dot(&b),
            t13: 1.0 - 2.0 * a.dot(&t),
            t14: 1.0 - 2.0 * a.dot(&u),
            t23: 1.0 - 2.0 * b.dot(&t),
            t24: 1.0 - 2.0 * b.dot(&u),
            higgs_mass_squared: (mh / mt).powi(2),
            signed_volume,
        };
        if !invariants.coordinates().iter().all(|x| x.is_finite())
            || !signed_volume.is_finite()
            || !invariants.higgs_mass_squared.is_finite()
        {
            return Err(KinematicsError::Range);
        }
        Ok(Self {
            momenta,
            mt,
            mh,
            invariants,
        })
    }

    pub fn momenta(&self) -> &[[f64; 4]; 5] {
        &self.momenta
    }
    pub fn top_mass(&self) -> f64 {
        self.mt
    }
    pub fn higgs_mass(&self) -> f64 {
        self.mh
    }
    pub fn invariants(&self) -> Invariants {
        self.invariants
    }
}
