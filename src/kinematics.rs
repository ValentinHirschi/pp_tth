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
