//! Exactly on-shell rational phase-space points.
//!
//! Five-point massive kinematics with fixed masses has five independent
//! invariants. Any rational (s12, t13, t14, t23, t24) together with rational
//! m_H²/m_t² therefore defines an exactly on-shell point, and every Lorentz
//! scalar (in particular every spin- and colour-summed interference
//! coefficient) is a rational function of them. The momentum components of
//! the frame need square roots; over F_p(i) they always exist, and the frame
//! below is the image of the binary64 frame of `PhaseSpacePoint::from_invariants`
//! (top units, beams along ±z, partonic centre of mass).
//!
//! Units: m_t = 1. Invariants are t1j = (p_j − p_t)² style as in
//! `crate::kinematics::Invariants`.

use super::field::{Ring, parse_rational};
use crate::kinematics::{Orientation, PhaseSpacePoint};
use rug::Rational;

#[derive(Clone, Debug, serde::Serialize)]
pub struct ExactPoint {
    pub name: String,
    /// s12, t13, t14, t23, t24 in units of m_t².
    #[serde(serialize_with = "ser_rationals")]
    pub invariants: [Rational; 5],
    #[serde(serialize_with = "ser_rational")]
    pub higgs_mass_squared: Rational,
    pub provenance: String,
}

fn ser_rational<S: serde::Serializer>(q: &Rational, s: S) -> Result<S::Ok, S::Error> {
    s.serialize_str(&q.to_string())
}
fn ser_rationals<S: serde::Serializer>(q: &[Rational; 5], s: S) -> Result<S::Ok, S::Error> {
    use serde::ser::SerializeSeq;
    let mut seq = s.serialize_seq(Some(5))?;
    for x in q {
        seq.serialize_element(&x.to_string())?;
    }
    seq.end()
}

fn q(s: &str) -> Rational {
    parse_rational(s).expect("static rational")
}

impl ExactPoint {
    pub fn new(
        name: &str,
        invariants: [&str; 5],
        higgs_mass_squared: &str,
        provenance: &str,
    ) -> Result<Self, String> {
        Ok(Self {
            name: name.into(),
            invariants: [
                parse_rational(invariants[0])?,
                parse_rational(invariants[1])?,
                parse_rational(invariants[2])?,
                parse_rational(invariants[3])?,
                parse_rational(invariants[4])?,
            ],
            higgs_mass_squared: parse_rational(higgs_mass_squared)?,
            provenance: provenance.into(),
        })
    }

    /// The three points of Agarwal et al. (arXiv:2402.03301, Tables 1-2),
    /// m_H²/m_t² = 12/23, as recorded in benchmarks/oracle/two_loop/amplitude_points.json.
    pub fn agarwal() -> Vec<Self> {
        let src = "Agarwal et al. arXiv:2402.03301v3 (benchmarks/oracle/two_loop/amplitude_points.json)";
        vec![
            Self::new(
                "paper1",
                ["778/21", "-376063/14448", "-159/25", "-103/16", "-134237/8925"],
                "12/23",
                src,
            )
            .unwrap(),
            Self::new(
                "paper2",
                ["509/20", "-15031/1740", "-271/29", "-172/15", "-97683/13340"],
                "12/23",
                src,
            )
            .unwrap(),
            Self::new(
                "paper3",
                ["1045/49", "-347092/68355", "-237/22", "-287/45", "-5063/1078"],
                "12/23",
                src,
            )
            .unwrap(),
        ]
    }

    /// Rational point near the archived 500 GeV event, m_H/m_t = 1250/1733
    /// exactly (benchmarks/oracle/native_planar/events.json "fresh").
    pub fn fresh() -> Self {
        Self::new(
            "fresh",
            ["167/20", "-7/4", "-4/3", "-21/10", "-11/4"],
            "1562500/3003289",
            "benchmarks/oracle/native_planar/events.json fresh (sqrt s = 500.774 GeV)",
        )
        .unwrap()
    }

    /// The archived binary64 500 GeV event read as exact binary rationals
    /// (benchmarks/oracle/native_planar/events.json "archived").
    pub fn archived() -> Self {
        Self::new(
            "archived",
            [
                "2343056035488559/281474976710656",
                "-3963452720962105/2251799813685248",
                "-2978458279212177/2251799813685248",
                "-4671626480743829/2251799813685248",
                "-6149756259985921/2251799813685248",
            ],
            "2343056035488559/4503599627370496",
            "benchmarks/oracle/native_planar/events.json archived (binary64 rationals)",
        )
        .unwrap()
    }

    /// The published 1 TeV anchor of Buccioni et al. (m_t = 175 GeV): the
    /// authors' rational ancillary coordinates of `master_bank::PublishedBoundary`,
    /// (s12, t13, t14, t23, t24, mH²) divided by their m_t².
    pub fn tev() -> Self {
        let row = [
            Rational::from(1_000_000),
            Rational::from((-15_393_705_013i64, 47_152)),
            Rational::from((-39_849_685_741i64, 932_940)),
            Rational::from((-21_485_226_445i64, 77_264)),
            Rational::from((-48_342_263_815i64, 112_029)),
            Rational::from((83_218_910_153i64, 383_674)),
            Rational::from((526_133_493_760_001i64, 17_179_869_184i64)),
        ];
        let invariants = std::array::from_fn(|i| Rational::from(&row[i] / &row[6]));
        let mh2 = row[..6].iter().fold(Rational::new(), |a, v| a + v) / &row[6] - 4u32;
        Self {
            name: "tev".into(),
            invariants,
            higgs_mass_squared: mh2,
            provenance: "Buccioni et al. 1 TeV ancillary anchor (src/master_bank/published.rs dimensionful())".into(),
        }
    }

    pub fn by_name(name: &str) -> Result<Self, String> {
        match name {
            "fresh" => Ok(Self::fresh()),
            "archived" => Ok(Self::archived()),
            "tev" => Ok(Self::tev()),
            _ => Self::agarwal()
                .into_iter()
                .find(|p| p.name == name)
                .ok_or_else(|| format!("unknown exact point {name}")),
        }
    }

    pub fn f64_invariants(&self) -> [f64; 5] {
        self.invariants.clone().map(|x| x.to_f64())
    }

    /// The binary64 frame used by every existing numerical path.
    pub fn f64_point(&self) -> Result<PhaseSpacePoint, String> {
        PhaseSpacePoint::from_invariants(
            self.f64_invariants(),
            1.,
            self.higgs_mass_squared.to_f64().sqrt(),
            Orientation::Positive,
        )
        .map_err(|e| e.to_string())
    }

    /// Dot products of (p1, p2, pt, ptbar), exactly.
    pub fn gram(&self) -> [[Rational; 4]; 4] {
        let [s, t13, t14, t23, t24] = self.invariants.clone();
        let half = |x: Rational| x / 2u32;
        let one = Rational::from(1);
        let tt = half(
            self.higgs_mass_squared.clone() + 2u32 - &s - &t13 - &t14 - &t23 - &t24,
        );
        let a = half(one.clone() - t13);
        let b = half(one.clone() - t14);
        let c = half(one.clone() - t23);
        let d = half(one.clone() - t24);
        let z = Rational::new();
        let hs = half(s);
        [
            [z.clone(), hs.clone(), a.clone(), b.clone()],
            [hs, z, c.clone(), d.clone()],
            [a, c, one.clone(), tt.clone()],
            [b, d, tt, one],
        ]
    }

    /// Image of the binary64 centre-of-mass frame in a ring. Returns
    /// (E, px, py, pz) for p1, p2, pt, ptbar, pH.
    pub fn momenta<R: Ring>(&self, r: &R) -> Result<[[R::E; 4]; 5], String> {
        let [s, t13, t14, t23, t24] = &self.invariants;
        let fq = |x: &Rational| r.rational(x);
        let one = r.one();
        let root_s = r.sqrt_real(&fq(s)?)?;
        let inv_root_s = r.inv(&root_s)?;
        let half = r.rational(&q("1/2"))?;
        let longitudinal = |t1: &Rational, t2: &Rational| -> Result<_, String> {
            let minus = r.mul(&r.sub(&one, &fq(t1)?), &inv_root_s);
            let plus = r.mul(&r.sub(&one, &fq(t2)?), &inv_root_s);
            Ok((
                r.mul(&r.add(&plus, &minus), &half),
                r.mul(&r.sub(&plus, &minus), &half),
                r.sub(&r.mul(&plus, &minus), &one),
            ))
        };
        let (et, zt, rt2) = longitudinal(t13, t23)?;
        let (eu, zu, ru2) = longitudinal(t14, t24)?;
        let dot_tu = (self.higgs_mass_squared.clone() + 2u32 - s - t13 - t14 - t23 - t24) / 2u32;
        let transverse_dot = r.sub(
            &r.sub(&r.mul(&et, &eu), &r.mul(&zt, &zu)),
            &fq(&dot_tu)?,
        );
        // Same branch as the binary64 construction.
        let f = self.f64_invariants();
        let root = f[0].sqrt();
        let lf = |t1: f64, t2: f64| ((1. - t2) / root) * ((1. - t1) / root) - 1.;
        let (rt2f, ru2f) = (lf(f[1], f[3]), lf(f[2], f[4]));
        let rt = r.sqrt_real(&rt2)?;
        let ru = r.sqrt_real(&ru2)?;
        let zero = r.zero();
        let (xt, yt, xu, yu) = if rt2f >= ru2f {
            let xu = r.mul(&transverse_dot, &r.inv(&rt)?);
            let yu2 = r.sub(&ru2, &r.mul(&xu, &xu));
            (rt, zero.clone(), xu, r.neg(&r.sqrt_real(&yu2)?))
        } else {
            let xt = r.mul(&transverse_dot, &r.inv(&ru)?);
            let yt2 = r.sub(&rt2, &r.mul(&xt, &xt));
            (xt, r.sqrt_real(&yt2)?, ru, zero.clone())
        };
        let beam = r.mul(&root_s, &half);
        let neg = |a: &R::E, b: &R::E| r.neg(&r.add(a, b));
        Ok([
            [beam.clone(), zero.clone(), zero.clone(), beam.clone()],
            [beam.clone(), zero.clone(), zero.clone(), r.neg(&beam)],
            [et.clone(), xt.clone(), yt.clone(), zt.clone()],
            [eu.clone(), xu.clone(), yu.clone(), zu.clone()],
            [
                r.sub(&r.sub(&root_s, &et), &eu),
                neg(&xt, &xu),
                neg(&yt, &yu),
                neg(&zt, &zu),
            ],
        ])
    }

    /// Rational constants (mt², mH², s12, t13, t14, t23, t24) used by
    /// propagator constants.
    pub fn named_invariants(&self) -> [Rational; 7] {
        let [s, t13, t14, t23, t24] = self.invariants.clone();
        [Rational::from(1), self.higgs_mass_squared.clone(), s, t13, t14, t23, t24]
    }
}

pub fn minkowski<R: Ring>(r: &R, a: &[R::E], b: &[R::E]) -> R::E {
    let mut out = r.mul(&a[0], &b[0]);
    for i in 1..a.len().min(b.len()) {
        out = r.sub(&out, &r.mul(&a[i], &b[i]));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::field::{Fp2Ring, HighPrecision, primes};

    #[test]
    fn tev_point_is_the_published_anchor() {
        let published = crate::master_bank::PublishedBoundary::point();
        let tev = ExactPoint::tev();
        for (a, b) in tev.invariants.iter().zip(&published.coordinates) {
            assert_eq!(a.to_string(), b.to_string());
        }
        assert_eq!(
            tev.higgs_mass_squared.to_string(),
            published.higgs_mass_squared.to_string()
        );
    }

    #[test]
    fn frame_images_reproduce_the_rational_gram_matrix_and_mass_shells() {
        for point in ExactPoint::agarwal()
            .into_iter()
            .chain([ExactPoint::fresh(), ExactPoint::tev()])
        {
            for p in primes(2, 0) {
                let r = Fp2Ring::new(p).unwrap();
                let m = point.momenta(&r).unwrap();
                let g = point.gram();
                for i in 0..4 {
                    for j in 0..4 {
                        assert_eq!(minkowski(&r, &m[i], &m[j]), r.rational(&g[i][j]).unwrap());
                    }
                }
                let h = minkowski(&r, &m[4], &m[4]);
                assert_eq!(h, r.rational(&point.higgs_mass_squared).unwrap());
            }
            // The high-precision image is the binary64 frame.
            let hp = HighPrecision::default();
            let m = point.momenta(&hp).unwrap();
            let f = point.f64_point().unwrap();
            for (a, b) in m.iter().zip(f.momenta()) {
                for (x, y) in a.iter().zip(b) {
                    let (re, im) = HighPrecision::to_f64(x);
                    assert!((re - y).abs() < 1e-12 * (1. + y.abs()) && im.abs() < 1e-12);
                }
            }
        }
    }
}
