//! Parts of the second order that other crates of this repository calculate in closed form or
//! with one-loop integrals: no charts, no stored nodes. This module only asks them for the
//! same event. What the sums mean is written in `oneloop_live/README.md` and in
//! `quark_nl1::api::DEFINITION`; they are renormalised, unlike the lines of the charts.
use crate::chart::Channel;
use crate::error::{Error, Result};
use crate::kinematics::Event;
use oneloop_live::digits::{Contribution, Given, Request, evaluate};
use oneloop_live::point::Number;
use rug::Rational;

/// A sum over helicities and colours, by powers of eps.
#[derive(Debug, Clone)]
pub struct KnownSum {
    pub name: String,
    /// Power of eps of the first value.
    pub first: i32,
    pub values: Vec<[f64; 2]>,
    /// Estimates, no bounds.
    pub errors: Vec<f64>,
}

/// The parts that exist.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Known {
    /// `<M1|M1>`, both channels.
    OneLoopSquared,
    /// Coefficient of `n_l^2`, both channels.
    LightSquared,
    /// Finite part linear in `n_l` with `n_l n_h`, quarks only.
    QuarkLight,
}

/// Higgs mass over top mass of all stored data of this crate, squared there.
const HIGGS_MASS: (i32, i32) = (125, 1);
const TOP_MASS: (i32, i32) = (1733, 10);

/// The part at an event, at the scale `mu = m_t`, with at least `digits` digits or an error.
/// `light` is the number of light flavours; the coefficient of `n_l^2` does not depend on it.
pub fn known(part: Known, channel: Channel, event: &Event, light: u32, digits: u32) -> Result<Vec<KnownSum>> {
    // 173.3 as a double is not 1733/10.
    let off = Rational::from(&event.top_mass / Rational::from(TOP_MASS)) - 1u32;
    if off.to_f64().abs() > 1e-15 {
        return Err(Error::Unsupported("the parts of the other crates are made for a top mass of 173.3".into()));
    }
    let invariants = event.invariants.iter().map(|x| format!("{}/{}", x.numer(), x.denom())).collect::<Vec<_>>();
    let line = format!("NL1v1 {} 1", invariants.join(" "));
    let refused = |why: String| Error::Accuracy(format!("{part:?}: {why}"));
    let contribution = match part {
        Known::OneLoopSquared => Contribution::OneLoopSquared,
        Known::LightSquared => Contribution::LightSquared,
        Known::QuarkLight => {
            if channel != Channel::Quarks {
                return Err(Error::Unsupported("the light loop of the gluons is a matter of the charts".into()));
            }
            let answer = quark_nl1::api::evaluate(&line, Some(digits)).map_err(|e| refused(e.to_string()))?;
            let number = |x: &str| x.parse::<f64>().map_err(|_| Error::Internal(format!("{x:?} is no number")));
            let sums = answer.results.iter().map(|q| {
                Ok(KnownSum { name: q.name.into(), first: 0, values: vec![[number(&q.value)?, 0.0]], errors: vec![number(&q.error)?] })
            });
            return sums.collect();
        }
    };
    let number = |x: &Rational| Number::parse(&x.to_string()).map_err(Error::Internal);
    let top = number(&Rational::from(TOP_MASS))?;
    let scale = number(&Rational::from(TOP_MASS).square())?;
    let channel = match channel {
        Channel::Gluons => oneloop_live::kinematics::Channel::Gg,
        Channel::Quarks => oneloop_live::kinematics::Channel::Qqbar,
    };
    let higgs = number(&Rational::from(HIGGS_MASS))?;
    let mut request =
        Request::new(channel, contribution, Given::Line(line), top, higgs, scale, light.into(), 0, digits);
    request.summed = true;
    let answer = evaluate(&request).map_err(|e| refused(e.to_string()))?;
    if !answer.is_reached() {
        return Err(refused(format!("{} digits of {digits} reached, limited by {}", answer.reached, answer.limited_by)));
    }
    let sums = answer.sums.iter().map(|s| KnownSum {
        name: s.name.clone(),
        first: s.first,
        values: s.value.iter().map(|z| [z.re.to_f64(), z.im.to_f64()]).collect(),
        errors: s.error.clone(),
    });
    Ok(sums.collect())
}
