//! Select the exact labelled one-loop masters from the common ttH bank.
use super::{C64, ClosedTopScalars, MassiveGluonSpectrum, MasslessBubbleSpectrum};
use crate::{
    families::{Family, Mass, Propagator, ScalarSector, Shift},
    master_bank::{BankPoint, SectorCatalog},
    transport::MasterSolution,
};
use std::array;
use symbolica::prelude::{Float, Rational, RealLike};
use symbolica_amflow::ComplexFloat;

const O: Shift = [0, 0, 0, 0];
const P1: Shift = [1, 0, 0, 0];
const P2: Shift = [0, 1, 0, 0];
const Q: Shift = [1, 1, 0, 0];
const TT: Shift = [0, 0, 1, 1];
const H: Shift = [1, 1, -1, -1];

fn sector(mass: Mass, shifts: &[Shift]) -> ScalarSector {
    ScalarSector::from_family(&Family {
        propagators: shifts
            .iter()
            .map(|&shift| Propagator { mass, shift })
            .collect(),
    })
}

/// B(s;0,0), A0, B(s), B(u), B(h), C(s,u,h), with massive internal lines
/// in all but the first integral. B(u;0,0) follows by exact scale evolution.
pub fn qqbar_master_keys() -> [ScalarSector; 6] {
    [
        sector(Mass::Zero, &[O, Q]),
        sector(Mass::Top, &[O]),
        sector(Mass::Top, &[O, Q]),
        sector(Mass::Top, &[O, TT]),
        sector(Mass::Top, &[Q, TT]),
        sector(Mass::Top, &[O, Q, TT]),
    ]
}

/// B(s;0,0), A0, B(s), C(0,0,s) with three equal internal top masses.
pub fn gg_open_line_master_keys() -> [ScalarSector; 4] {
    [
        sector(Mass::Zero, &[O, Q]),
        sector(Mass::Top, &[O]),
        sector(Mass::Top, &[O, Q]),
        sector(Mass::Top, &[O, P1, Q]),
    ]
}

/// Massless B(s) followed by the six massive columns of
/// ClosedHiggsComptonMasters. The two spacelike massless bubbles follow
/// by exact continuation from B(s).
pub fn gg_closed_higgs_compton_master_keys() -> [ScalarSector; 7] {
    [
        sector(Mass::Zero, &[O, Q]),
        sector(Mass::Top, &[O]),
        sector(Mass::Top, &[O, H]),
        sector(Mass::Top, &[P1, H]),
        sector(Mass::Top, &[O, P1, H]),
        sector(Mass::Top, &[P2, H]),
        sector(Mass::Top, &[O, P2, H]),
    ]
}

/// A labelled common one-loop bank evaluated at the supplied endpoint.
/// Laurent rows begin at ε^-2, with at least five rows. This view accepts
/// both a native transported solution and an independently measured source.
pub struct OrderedFermionMasters<'a> {
    pub point: &'a BankPoint,
    pub order: &'a [ScalarSector],
    pub coefficients: &'a [Vec<ComplexFloat>],
    pub absolute_errors: &'a [Vec<Float>],
}
impl<'a> OrderedFermionMasters<'a> {
    pub fn from_transport(
        point: &'a BankPoint,
        order: &'a [ScalarSector],
        values: &'a MasterSolution,
    ) -> Self {
        Self {
            point,
            order,
            coefficients: &values.coefficients,
            absolute_errors: &values.errors,
        }
    }
    fn columns<const N: usize>(&self, keys: [ScalarSector; N]) -> Result<[usize; N], String> {
        if self.coefficients.len() < 5
            || self.absolute_errors.len() < 5
            || self.coefficients[..5]
                .iter()
                .any(|row| row.len() != self.order.len())
            || self.absolute_errors[..5]
                .iter()
                .any(|row| row.len() != self.order.len())
        {
            return Err("ordered bank must supply complete rows ε^-2 through ε²".into());
        }
        let mut result = [0; N];
        for (i, key) in keys.iter().enumerate() {
            let mut matches = self.order.iter().enumerate().filter(|(_, k)| *k == key);
            let Some((index, _)) = matches.next() else {
                return Err(format!("missing fermion master {key:?}"));
            };
            if matches.next().is_some() {
                return Err(format!("repeated fermion master {key:?}"));
            }
            result[i] = index;
        }
        Ok(result)
    }
    fn value(&self, n: usize, i: usize) -> C64 {
        let v = &self.coefficients[n][i];
        C64::new(v.re.to_f64(), v.im.to_f64())
    }
    fn light(&self, i: usize, s: f64) -> Result<MasslessBubbleSpectrum, String> {
        self.verify_zero(i)?;
        MasslessBubbleSpectrum::from_coefficients(
            s,
            array::from_fn(|n| self.value(n + 1, i)),
            array::from_fn(|n| self.absolute_errors[n + 1][i].to_f64()),
        )
    }
    /// B(s;0,0) from either physical channel's labelled master bank.
    pub fn massless_s_channel(&self) -> Result<MasslessBubbleSpectrum, String> {
        let [i] = self.columns([sector(Mass::Zero, &[O, Q])])?;
        self.light(i, self.point.coordinates[0].to_f64())
    }
    fn verify_zero(&self, i: usize) -> Result<(), String> {
        let e = self.absolute_errors[0][i].to_f64();
        let z = self.value(0, i);
        if !e.is_finite()
            || e < 0.
            || !super::finite(&z)
            || z.norm_squared().sqrt() > e * (1. + 8. * f64::EPSILON)
        {
            return Err(format!(
                "off-shell fermion master {i} has an unresolved ε^-2 coefficient"
            ));
        }
        Ok(())
    }
    pub fn qqbar_masters(
        &self,
    ) -> Result<
        (
            MasslessBubbleSpectrum,
            MasslessBubbleSpectrum,
            ClosedTopScalars,
        ),
        String,
    > {
        let [light, a, bs, bu, bh, c] = self.columns(qqbar_master_keys())?;
        let s = self.point.coordinates[0].to_f64();
        let h = self.point.higgs_mass_squared.to_f64();
        let u = self
            .point
            .coordinates
            .iter()
            .fold(
                &self.point.higgs_mass_squared + &Rational::from(4),
                |x, t| x - t,
            )
            .to_f64();
        let cols = [a, bs, bu, bh, c];
        let ps = self.light(light, s)?;
        let pu = ps.at_virtuality(u)?;
        let coefficients = (0..5).map(|n| cols.map(|i| self.value(n, i))).collect();
        let absolute_errors = (0..5)
            .map(|n| cols.map(|i| self.absolute_errors[n][i].to_f64()))
            .collect();
        Ok((
            ps,
            pu,
            ClosedTopScalars {
                invariants: [s, u, h],
                coefficients,
                absolute_errors,
            },
        ))
    }
    pub fn gg_open_line_masters(
        &self,
    ) -> Result<(MasslessBubbleSpectrum, MassiveGluonSpectrum), String> {
        let [light, a, bs, c] = self.columns(gg_open_line_master_keys())?;
        let s = self.point.coordinates[0].to_f64();
        for i in [a, bs, c] {
            self.verify_zero(i)?;
        }
        let coefficients = array::from_fn(|n| [a, bs, c].map(|i| self.value(n + 1, i)));
        let absolute_errors =
            array::from_fn(|n| [a, bs, c].map(|i| self.absolute_errors[n + 1][i].to_f64()));
        Ok((
            self.light(light, s)?,
            MassiveGluonSpectrum {
                s_over_mt_squared: s,
                coefficients,
                absolute_errors,
            },
        ))
    }
    pub fn gg_closed_higgs_compton_masters(
        &self,
    ) -> Result<
        (
            MasslessBubbleSpectrum,
            super::closed_higgs::ClosedHiggsComptonMasters,
        ),
        String,
    > {
        let [light, a, bh, bt1, c1, bt2, c2] = gg_closed_higgs_compton_master_keys();
        let [l] = self.columns([light])?;
        let mut columns = std::collections::BTreeMap::<usize, [f64; 6]>::new();
        let [s, t13, t14, t23, t24] = &self.point.coordinates;
        let one = Rational::from(1);
        let x = [&one, &self.point.higgs_mass_squared, s, t13, t14, t23, t24];
        // Any one omitted triangle follows from the same exact four-corner
        // identity used by the full common master bank (Buccioni et al. 5.5).
        let cycle = SectorCatalog::equal_mass_triangle_identity();
        let cycle = cycle
            .into_iter()
            .map(|(key, w)| {
                let v = w.into_iter().zip(x).fold(Rational::from(0), |a, (c, t)| {
                    a + t * &Rational::from(c as i64)
                });
                (key, v)
            })
            .collect::<Vec<_>>();
        for (j, key) in [a, bh, bt1, c1, bt2, c2].into_iter().enumerate() {
            let mut add = |source: &ScalarSector, weight: f64| -> Result<(), String> {
                let [i] = self.columns([source.clone()])?;
                self.verify_zero(i)?;
                columns.entry(i).or_insert([0.; 6])[j] += weight;
                Ok(())
            };
            if self.order.contains(&key) {
                add(&key, 1.)?;
            } else {
                let (_, pivot) = cycle
                    .iter()
                    .find(|(other, _)| other == &key)
                    .ok_or_else(|| format!("missing independent Compton scalar {key:?}"))?;
                if pivot == &Rational::from(0) {
                    return Err("singular equal-mass triangle cycle".into());
                }
                for (other, v) in &cycle {
                    if other != &key && v != &Rational::from(0) {
                        add(other, -(v / pivot).to_f64())?;
                    }
                }
            }
        }
        let mut values = [[C64::default(); 6]; 4];
        let mut errors = [[0.; 6]; 4];
        let mut sources = Vec::new();
        for (i, map) in columns {
            let err = array::from_fn(|n| self.absolute_errors[n + 1][i].to_f64());
            for n in 0..4 {
                let raw = self.value(n + 1, i);
                if !super::finite(&raw) || !err[n].is_finite() || err[n] < 0. {
                    return Err("invalid independent Compton scalar measurement".into());
                }
                for (j, &v) in map.iter().enumerate() {
                    values[n][j] += raw * v;
                    errors[n][j] += err[n] * v.abs();
                }
            }
            sources.push((map, err));
        }
        let offset = &self.point.higgs_mass_squared + &Rational::from(2) - s;
        let t = [
            (&offset - t13 - t14).to_f64(),
            (&offset - t23 - t24).to_f64(),
        ];
        Ok((
            self.light(l, s.to_f64())?,
            super::closed_higgs::ClosedHiggsComptonMasters {
                t,
                h: self.point.higgs_mass_squared.to_f64(),
                coefficients: values,
                absolute_errors: errors,
                source_columns: Some(sources),
            },
        ))
    }
}
