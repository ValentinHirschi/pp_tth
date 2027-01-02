//! Points of `1 2 -> t tbar H` as exact invariants in units of the top mass squared.
use crate::error::{Error, Result};
use rug::{Integer, Rational};

/// `(125/173.3)^2` as the recorded eliminations contain it. Another ratio of the masses
/// needs other records.
pub fn higgs_mass_squared() -> Rational {
    Rational::from((2343056035488559i64, 4503599627370496i64))
}

/// Largest `sqrt(s)/m_t`: 693 GeV at `m_t = 173.3 GeV`. Nothing was tested above.
const HIGHEST_ENERGY: f64 = 693.0 / 173.3;

/// How far momenta given as doubles may miss momentum conservation and the mass shells,
/// relative to the energy.
const MOMENTUM_TOLERANCE: f64 = 1e-9;

/// A physical point.
#[derive(Debug, Clone, PartialEq)]
pub struct Event {
    /// `(p1+p2)^2, (p1-t)^2, (p1-tbar)^2, (p2-t)^2, (p2-tbar)^2` over `m_t^2`.
    pub invariants: [Rational; 5],
    /// `m_t` in the unit of the result, GeV if the momenta are in GeV.
    pub top_mass: Rational,
}

/// Exchange of external momenta that turns a chart into the one that was transported.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Placement {
    Identity,
    Beams,
    Tops,
    BeamsAndTops,
}

impl Placement {
    fn order(self) -> [usize; 5] {
        match self {
            Self::Identity => [0, 1, 2, 3, 4],
            Self::Beams => [0, 3, 4, 1, 2],
            Self::Tops => [0, 2, 1, 4, 3],
            Self::BeamsAndTops => [0, 4, 3, 2, 1],
        }
    }
}

impl Event {
    /// A point from its exact invariants; refuses one that no real momenta can have.
    pub fn new(invariants: [Rational; 5], top_mass: Rational) -> Result<Self> {
        if top_mass <= 0 {
            return Err(Error::Kinematics("the top mass is not positive".into()));
        }
        let event = Self { invariants, top_mass };
        event.check()?;
        Ok(event)
    }

    /// A point from momenta `[E, px, py, pz]` in the order beam 1, beam 2, top, antitop,
    /// Higgs. The invariants are formed exactly from the doubles and rounded to 60 bits.
    pub fn from_momenta(momenta: &[[f64; 4]; 5], top_mass: f64, higgs_mass: f64) -> Result<Self> {
        let bad = |why: &str| Err(Error::Kinematics(why.into()));
        let numbers = momenta.iter().flatten().chain([&top_mass, &higgs_mass]);
        if numbers.into_iter().any(|x| !x.is_finite()) {
            return bad("a momentum or mass is not a finite number");
        }
        if top_mass <= 0.0 || higgs_mass <= 0.0 {
            return bad("a mass is not positive");
        }
        let energy = momenta[0][0] + momenta[1][0];
        if momenta.iter().any(|p| p[0] <= 0.0) {
            return bad("an energy is not positive");
        }
        for k in 0..4 {
            let sum = momenta[0][k] + momenta[1][k] - momenta[2][k] - momenta[3][k] - momenta[4][k];
            if sum.abs() > MOMENTUM_TOLERANCE * energy {
                return bad("momentum is not conserved");
            }
        }
        let exact = momenta.map(|p| p.map(|x| Rational::from_f64(x).expect("finite")));
        let square = |p: &[Rational; 4]| -> Rational {
            let part = |k: usize| Rational::from(&p[k] * &p[k]);
            part(0) - part(1) - part(2) - part(3)
        };
        let masses = [0.0, 0.0, top_mass, top_mass, higgs_mass];
        for (p, m) in exact.iter().zip(masses) {
            if (square(p).to_f64() - m * m).abs() > MOMENTUM_TOLERANCE * energy * energy {
                return bad("a momentum is off its mass shell");
            }
        }
        let ratio = (higgs_mass / top_mass).powi(2) / higgs_mass_squared().to_f64();
        if (ratio - 1.0).abs() > 1e-12 {
            return Err(Error::Unsupported(format!(
                "m_H/m_t = {:.10}; the recorded eliminations belong to 125/173.3",
                higgs_mass / top_mass
            )));
        }
        let top = Rational::from_f64(top_mass).expect("finite");
        let unit = Rational::from(&top * &top);
        let pair = |a: usize, b: usize, sign: i32| {
            let q = std::array::from_fn(|k| {
                exact[a][k].clone() + Rational::from(&exact[b][k] * sign)
            });
            short(square(&q) / &unit)
        };
        let invariants = [
            pair(0, 1, 1),
            pair(0, 2, -1),
            pair(0, 3, -1),
            pair(1, 2, -1),
            pair(1, 3, -1),
        ];
        Self::new(invariants, top)
    }

    /// `2 p1.p2, 2 p1.t, 2 p1.tbar, 2 p2.t, 2 p2.tbar, 2 t.tbar` over `m_t^2`.
    pub(crate) fn products(&self) -> [Rational; 6] {
        let v = &self.invariants;
        let with_top = |i: usize| Rational::from(1 - &v[i]);
        let sum = v.iter().fold(Rational::new(), |s, x| s + x);
        let tops = higgs_mass_squared() + 2u32 - sum;
        [v[0].clone(), with_top(1), with_top(2), with_top(3), with_top(4), tops]
    }

    /// The point seen by a chart that was transported with exchanged momenta.
    pub(crate) fn placed(&self, placement: Placement) -> [Rational; 5] {
        placement.order().map(|i| self.invariants[i].clone())
    }

    fn check(&self) -> Result<()> {
        let bad = |why: &str| Err(Error::Kinematics(why.into()));
        let [s, a, b, c, d, tt] = self.products();
        let energy = s.to_f64().max(0.0).sqrt();
        let threshold = 2.0 + higgs_mass_squared().to_f64().sqrt();
        if energy <= threshold {
            return bad("below the threshold 2 m_t + m_H");
        }
        let higgs = [Rational::from(&s - &a) - &b, Rational::from(&s - &c) - &d];
        if [&a, &b, &c, &d, &higgs[0], &higgs[1]].into_iter().any(|x| *x <= 0) {
            return bad("an outgoing particle has negative energy");
        }
        // Twice the products of the transverse momenta: squares positive, angle real.
        let top = Rational::from(&a * &c) / &s - 1u32;
        let antitop = Rational::from(&b * &d) / &s - 1u32;
        let mixed = (Rational::from(&a * &d) + Rational::from(&b * &c)) / (s.clone() * 2u32) - tt / 2u32;
        let angle = Rational::from(&top * &antitop) - Rational::from(&mixed * &mixed);
        if top <= 0 || antitop <= 0 || angle <= 0 {
            return bad("no real momenta have these invariants, or the event lies in a plane");
        }
        if energy >= HIGHEST_ENERGY {
            return Err(Error::Unsupported(format!(
                "sqrt(s) = {:.2} m_t; the transport was tested only below {HIGHEST_ENERGY:.3} m_t (693 GeV at m_t = 173.3 GeV)",
                energy
            )));
        }
        Ok(())
    }
}

/// The nearest fraction with a denominator `2^56`.
fn short(x: Rational) -> Rational {
    let scale = Integer::from(1) << 56u32;
    let (number, _) = (x * &scale).round().into_numer_denom();
    Rational::from((number, scale))
}
