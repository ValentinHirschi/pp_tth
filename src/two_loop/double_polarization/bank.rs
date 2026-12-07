//! Select the exact labelled one-loop masters from the common ttH bank.
use super::{C64, ClosedTopScalars, MassiveGluonSpectrum, MasslessBubbleSpectrum};
use crate::{
    families::{Family, Mass, Propagator, ScalarSector, Shift},
    master_bank::BankPoint,
    transport::MasterSolution,
};
use std::array;
use symbolica::prelude::{Float, Rational, RealLike};
use symbolica_amflow::ComplexFloat;

const O: Shift = [0, 0, 0, 0];
const P1: Shift = [1, 0, 0, 0];
const Q: Shift = [1, 1, 0, 0];
const TT: Shift = [0, 0, 1, 1];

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
    fn light(&self, i: usize, s: f64) -> MasslessBubbleSpectrum {
        MasslessBubbleSpectrum {
            s_over_mt_squared: s,
            coefficients: array::from_fn(|n| self.value(n + 1, i)),
        }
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
        let ps = self.light(light, s);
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
        let coefficients = array::from_fn(|n| [a, bs, c].map(|i| self.value(n + 1, i)));
        Ok((
            self.light(light, s),
            MassiveGluonSpectrum {
                s_over_mt_squared: s,
                coefficients,
            },
        ))
    }
}
