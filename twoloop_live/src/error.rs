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

impl Error {
    /// The event lies where a denominator of the equations vanishes. `why` is what was seen.
    pub(crate) fn at_a_zero(why: &str) -> Self {
        Self::Unsupported(format!(
            "the event lies on a zero of a denominator of the equations, most likely a removable one, where the amplitude \
             itself is smooth: move it a little, for example one invariant by 1e-6 of its value ({why})"
        ))
    }
}

impl From<rustflow::Error> for Error {
    fn from(error: rustflow::Error) -> Self {
        match error {
            rustflow::Error::Cancelled => Self::Interrupted,
            other if other.to_string().contains("a zero of a denominator, at the end of the way") => Self::at_a_zero(&other.to_string()),
            other => Self::Internal(other.to_string()),
        }
    }
}
