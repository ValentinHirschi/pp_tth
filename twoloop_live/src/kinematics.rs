//! Points of `1 2 -> t tbar H` as exact invariants in units of the top mass squared.
use crate::error::{Error, Result};
use rug::{Integer, Rational};

/// `(125/173.3)^2` as the recorded eliminations contain it. Another ratio of the masses
/// needs other records.
pub fn higgs_mass_squared() -> Rational {
    Rational::from((2343056035488559i64, 4503599627370496i64))
}

/// Refuses another ratio of the masses than that of the data.
pub fn known_masses(top_mass: f64, higgs_mass: f64) -> Result<()> {
    let ratio = (higgs_mass / top_mass).powi(2) / higgs_mass_squared().to_f64();
    // Also for a ratio that is no number.
    if (ratio - 1.0).abs() <= 1e-12 {
        return Ok(());
    }
    let ratio = higgs_mass / top_mass;
    Err(Error::Unsupported(format!("m_H/m_t = {ratio:.10}; the recorded eliminations belong to 125/173.3")))
}

/// Threshold of three top quarks in the squared mass of a top quark and the Higgs boson. A
/// transport from the stored points, which are below, would have to go around it.
const THREE_TOPS: u32 = 9;

/// How far momenta given as doubles may miss momentum conservation and the mass shells,
/// relative to the energy.
const MOMENTUM_TOLERANCE: f64 = 1e-9;

/// How far rounding may put an event beyond the edge of phase space, where all momenta lie in one plane (Higgs
/// at rest or along the beam, for example) or a top quark goes along the beam: in the squares of the transverse
/// momenta, or the determinant of their products, over the energy squared, or its square. As
/// loose as the momenta may be. The amplitude goes smoothly over the edge.
const EDGE_TOLERANCE: f64 = 1e-9;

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
        known_masses(top_mass, higgs_mass)?;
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
        let least = -EDGE_TOLERANCE * s.to_f64();
        if top.to_f64() < least || antitop.to_f64() < least || angle.to_f64() < least * s.to_f64() {
            return bad("no real momenta have these invariants");
        }
        // (t + H)^2 and (tbar + H)^2; the recoiling quark has 2 (p1 + p2).p = b + d or a + c.
        for (name, recoil) in [("top quark", Rational::from(&b + &d)), ("antitop quark", Rational::from(&a + &c))] {
            let pair = Rational::from(&s + 1u32) - recoil;
            if pair >= THREE_TOPS {
                return Err(Error::Unsupported(format!(
                    "the {name} and the Higgs boson have a squared mass of {:.2} m_t^2; from {THREE_TOPS} m_t^2 on, the \
                     threshold of three top quarks, there is no tested way to the event",
                    pair.to_f64()
                )));
            }
        }
        Ok(())
    }
}

/// Twice the scalar products of `p1, p2, t, tbar`, in units of `m_t^2`.
fn twice_the_products(v: &[Rational; 5]) -> [[Rational; 4]; 4] {
    let [s, t13, t14, t23, t24] = v;
    let [a, b, c, d] = [t13, t14, t23, t24].map(|t| Rational::from(1 - t));
    // (p1 + p2 - t - tbar)^2 = m_H^2.
    let tops = higgs_mass_squared() - 2u32 - s + &a + &b + &c + &d;
    let (zero, two) = (Rational::new(), Rational::from(2));
    [
        [zero.clone(), s.clone(), a.clone(), b.clone()],
        [s.clone(), zero, c.clone(), d.clone()],
        [a, c, two.clone(), tops.clone()],
        [b, d, tops, two],
    ]
}

fn determinant(mut m: [[Rational; 4]; 4]) -> Rational {
    let mut product = Rational::from(1);
    for k in 0..4 {
        let Some(pivot) = (k..4).find(|i| m[*i][k] != 0) else { return Rational::new() };
        if pivot != k {
            m.swap(pivot, k);
            product = -product;
        }
        product *= &m[k][k];
        let row = m[k].clone();
        for other in &mut m[k + 1..] {
            let factor = Rational::from(&other[k] / &row[k]);
            for (x, y) in other.iter_mut().zip(&row) {
                *x -= Rational::from(&factor * y);
            }
        }
    }
    product
}

/// Whether the straight way between two physical points stays in the physical region, which is
/// not convex in the five invariants. Its border is where the Gram determinant of the momenta is
/// zero; inside it is negative. On the way it is a polynomial of degree four, and its sign is
/// decided exactly.
pub(crate) fn stays_physical(from: &[Rational; 5], to: &[Rational; 5]) -> bool {
    let at = |x: Rational| {
        let place: [Rational; 5] = std::array::from_fn(|i| Rational::from(&to[i] - &from[i]) * &x + &from[i]);
        determinant(twice_the_products(&place))
    };
    let values: [Rational; 5] = std::array::from_fn(|k| at(Rational::from((k as u32, 4u32))));
    negative(&in_bernstein_form(&values), 60)
}

/// Coefficients of the polynomial of degree four with these values at 0, 1/4, ... 1 in the Bernstein
/// polynomials on [0, 1].
fn in_bernstein_form(v: &[Rational; 5]) -> [Rational; 5] {
    // The inverse of the matrix of the Bernstein polynomials at the five places, times 36.
    const INVERSE: [[i32; 5]; 5] =
        [[36, 0, 0, 0, 0], [-39, 144, -108, 48, -9], [26, -128, 240, -128, 26], [-9, 48, -108, 144, -39], [0, 0, 0, 0, 36]];
    INVERSE.map(|row| {
        let sum = row.iter().zip(v).fold(Rational::new(), |sum, (c, x)| sum + Rational::from(x * *c));
        sum / 36u32
    })
}

/// Whether a polynomial is negative on its whole interval: it lies between its smallest and its
/// largest coefficient. Halves of the interval where this does not decide; a zero that only
/// touches is never decided and counts as not negative.
fn negative(b: &[Rational; 5], halvings: u32) -> bool {
    if b.iter().all(|x| *x < 0) {
        return true;
    }
    if halvings == 0 || b[0] >= 0 || b[4] >= 0 {
        return false;
    }
    let (mut left, mut right, mut row) = (b.clone(), b.clone(), b.to_vec());
    for k in 1..5 {
        row = row.windows(2).map(|w| Rational::from(&w[0] + &w[1]) / 2u32).collect();
        left[k] = row[0].clone();
        right[4 - k] = row[4 - k].clone();
    }
    negative(&left, halvings - 1) && negative(&right, halvings - 1)
}

/// The nearest fraction with a denominator `2^56`.
fn short(x: Rational) -> Rational {
    let scale = Integer::from(1) << 56u32;
    let (number, _) = (x * &scale).round().into_numer_denom();
    Rational::from((number, scale))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 640 GeV, `m_t = 173.3`, `m_H = 125`.
    const MOMENTA: [[f64; 4]; 5] = [
        [320.0, 0.0, 0.0, 320.0],
        [320.0, 0.0, 0.0, -320.0],
        [253.83812712294042, -95.48061935423833, -41.10143774452227, 153.60673137706655],
        [176.70205016313068, 34.27739579490229, -2.328469480267188, -3.219145733361799],
        [209.45982271392887, 61.20322355933603, 43.42990722478946, -150.38758564370474],
    ];

    fn event(momenta: &[[f64; 4]; 5]) -> Result<Event> {
        Event::from_momenta(momenta, 173.3, 125.0)
    }

    #[test]
    fn momenta_give_invariants_in_units_of_the_top_mass() {
        let found = event(&MOMENTA).unwrap();
        let energy = (640.0f64 / 173.3).powi(2);
        assert!((found.invariants[0].to_f64() - energy).abs() < 1e-12);
        // (p1 - t)^2 = m_t^2 - 2 p1.t
        let [p, t] = [MOMENTA[0], MOMENTA[2]];
        let product = p[0] * t[0] - p[1] * t[1] - p[2] * t[2] - p[3] * t[3];
        assert!((found.invariants[1].to_f64() - (1.0 - 2.0 * product / 173.3f64.powi(2))).abs() < 1e-12);
    }

    #[test]
    fn a_straight_way_between_physical_points_can_leave_the_physical_region() {
        let point = |x: [&str; 5]| x.map(|x| x.parse::<Rational>().unwrap());
        let stored = point(["12", "-147/50", "-19/5", "-399/100", "-73/25"]);
        let other = point(["509/20", "-15031/1740", "-271/29", "-172/15", "-97683/13340"]);
        assert!(stays_physical(&stored, &other) && stays_physical(&other, &stored));
        let (a, b) = (point(["1721/50", "-1319/50", "-419/100", "-209/100", "-77/4"]), point(["618/25", "-333/50", "-1433/100", "-667/100", "-251/50"]));
        assert!(!stays_physical(&a, &b) && !stays_physical(&b, &a));
        // Each of them is inside, and the largest value between them is above zero.
        let size = |x: &[Rational; 5]| determinant(twice_the_products(x)).to_f64();
        let middle: [Rational; 5] = std::array::from_fn(|i| Rational::from(&a[i] + &b[i]) / 2u32);
        assert!(size(&a) < 0.0 && size(&b) < 0.0 && size(&middle) > 0.0);
    }

    #[test]
    fn exchanged_momenta_are_exchanged_invariants() {
        let plain = event(&MOMENTA).unwrap();
        let [a, b, t, u, h] = MOMENTA;
        let same = |x: &[Rational; 5], y: &[Rational; 5]| {
            x.iter().zip(y).all(|(x, y)| Rational::from(x - y).to_f64().abs() < 1e-12)
        };
        for (placement, momenta) in [
            (Placement::Beams, [b, a, t, u, h]),
            (Placement::Tops, [a, b, u, t, h]),
            (Placement::BeamsAndTops, [b, a, u, t, h]),
        ] {
            assert!(same(&plain.placed(placement), &event(&momenta).unwrap().invariants), "{placement:?}");
        }
    }

    #[test]
    fn events_in_a_plane_are_accepted_on_both_sides_of_rounding() {
        // Higgs at rest and top pairs in several directions, with what a file of ten digits leaves of the momenta.
        let (root, top, higgs) = (640.0f64, 173.3f64, 125.0f64);
        let e = (root - higgs) / 2.0;
        let p = (e * e - top * top).sqrt();
        let ten = |x: f64| (x * 1e7).round() / 1e7;
        for cos in [0.0, 0.1, 0.3, 0.5, -0.7, 0.95, 1.0f64] {
            let (x, z) = (p * (1.0 - cos * cos).sqrt(), p * cos);
            for round in [|x: f64| x, ten] {
                let (x, z) = (round(x), round(z));
                let momenta = [[320.0, 0.0, 0.0, 320.0], [320.0, 0.0, 0.0, -320.0], [e, x, 0.0, z], [e, -x, 0.0, -z], [higgs, 0.0, 0.0, 0.0]];
                assert!(event(&momenta).is_ok(), "{cos}: {:?}", event(&momenta));
            }
        }
        // Clearly beyond the edge.
        let beyond = ["12", "-147/50", "-19/5", "-399/100", "-1/100"].map(|x| x.parse().unwrap());
        assert!(matches!(Event::new(beyond, 1.into()), Err(Error::Kinematics(_))));
    }

    #[test]
    fn events_outside_of_the_tested_range_are_refused() {
        let mut wrong = MOMENTA;
        wrong[4][1] += 1.0;
        assert!(matches!(event(&wrong), Err(Error::Kinematics(_))));
        let numbers = |x: [&str; 5]| Event::new(x.map(|x| x.parse().unwrap()), Rational::from(1));
        assert!(numbers(["12", "-147/50", "-19/5", "-399/100", "-73/25"]).is_ok());
        assert!(matches!(numbers(["7", "-1", "-1", "-1", "-1"]), Err(Error::Kinematics(_))));
        assert!(matches!(numbers(["12", "-147/50", "19/5", "-399/100", "-73/25"]), Err(Error::Kinematics(_))));
        // 1000 GeV: squared masses 5.29 and 8.36 m_t^2, then 12.2 and 18.5.
        let below = [
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [389.4401057484057, 202.50313249309744, 176.1025011627251, -222.73548522865588],
            [435.5189491747861, -130.3569539991891, -261.99653980896005, 272.0454792171617],
            [175.0409450768084, -72.14617849390832, 85.89403864623495, -49.309993988505795],
        ];
        assert!(event(&below).is_ok());
        let above = [
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [237.11918955258085, 131.09195298316874, 93.08799058157415, -18.497186991978197],
            [332.37978767593273, 170.35570965063536, 135.05722387844096, 182.15902866225218],
            [430.5010227714865, -301.4476626338041, -228.14521446001513, -163.66184167027401],
        ];
        assert!(matches!(event(&above), Err(Error::Unsupported(_))));
        assert!(Event::from_momenta(&MOMENTA, 173.3, 120.0).is_err());
    }
}
