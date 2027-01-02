//! Why a call gives no number.

/// Every refusal of this crate. No variant comes with a value: a number is returned only
/// if nothing of this happened.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// The momenta or invariants are no point of the physical region.
    Kinematics(String),
    /// The point is physical, but this crate does not cover it: energy, masses, term.
    Unsupported(String),
    /// The requested accuracy was not reached.
    Accuracy(String),
    /// A file of the data is missing, damaged or belongs to other equations.
    Data(String),
    /// The caller stopped the calculation.
    Interrupted,
    /// A library or an internal test refused.
    Internal(String),
}

pub type Result<T> = std::result::Result<T, Error>;

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Kinematics(why) => write!(f, "kinematics: {why}"),
            Self::Unsupported(why) => write!(f, "not supported: {why}"),
            Self::Accuracy(why) => write!(f, "accuracy: {why}"),
            Self::Data(why) => write!(f, "data: {why}"),
            Self::Interrupted => write!(f, "interrupted"),
            Self::Internal(why) => write!(f, "internal: {why}"),
        }
    }
}

impl std::error::Error for Error {}

/// What a refusal says if the event lies on a zero, or so close to one that no digit is left.
const ZERO: &str = "the event lies on a zero of a denominator of the equations";
/// How RustFlow says it: of the matrix, and of the relations that give the functions that are not carried.
const ENDS: [&str; 2] = ["a zero of a denominator, at the end of the way", "divides by a number that vanishes at the point"];
pub(crate) const DIGITS: &str = "the coefficients lose too many digits at this event";

impl Error {
    /// The event lies where a denominator of the equations vanishes. `why` is what was seen.
    pub(crate) fn at_a_zero(why: &str) -> Self {
        Self::Unsupported(format!(
            "{ZERO}, most likely a removable one, where the amplitude itself is smooth: move it a little, for example one \
             invariant by 1e-6 of its value ({why})"
        ))
    }

    /// Whether a chart was refused only because of a zero of a denominator at the event or very
    /// close to it. Then [`crate::zeros::evaluate`] can give it from neighbours.
    pub fn is_at_a_zero(&self) -> bool {
        match self {
            Self::Unsupported(why) => why.starts_with(ZERO),
            Self::Accuracy(why) => why.starts_with(DIGITS),
            _ => false,
        }
    }

    /// What was seen at the zero, without the advice.
    pub(crate) fn reason_at_a_zero(&self) -> String {
        match self {
            Self::Unsupported(why) if self.is_at_a_zero() => {
                let inner = why.split_once(" (").and_then(|(_, rest)| rest.rsplit_once(')')).map(|x| x.0);
                inner.unwrap_or(why).into()
            }
            Self::Accuracy(why) => why.clone(),
            other => other.to_string(),
        }
    }
}

impl From<rustflow::Error> for Error {
    fn from(error: rustflow::Error) -> Self {
        match error {
            rustflow::Error::Cancelled => Self::Interrupted,
            other if ENDS.iter().any(|end| other.to_string().contains(end)) => Self::at_a_zero(&other.to_string()),
            other => Self::Internal(other.to_string()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_zero_is_known_by_its_refusal() {
        for end in ENDS {
            let why = format!("the matrix, {end}, (x = 1)");
            let transport = Error::from(rustflow::Error::Numerical(why.clone()));
            assert!(transport.is_at_a_zero());
            assert!(transport.reason_at_a_zero().ends_with(&why));
        }
        let digits = Error::from(crate::replay::Fault::Accuracy(format!("{DIGITS}: relative error 2.2e-22 with five doubles")));
        assert!(digits.is_at_a_zero());
        for other in [Error::Unsupported("another term".into()), Error::Accuracy("chart".into()), Error::Interrupted] {
            assert!(!other.is_at_a_zero());
        }
    }
}
