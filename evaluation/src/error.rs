//! Why a call gives no number. The Python module raises one exception type per variant.

/// Failures of an evaluation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// An argument that makes no sense: an unknown term, a wrong shape, a mass that is not positive.
    InvalidInput(String),
    /// The point is outside the physical region, off its mass shells or numerically degenerate.
    Kinematics(String),
    /// No reliable number, or an error estimate above 100 %.
    Accuracy(String),
    /// The term, channel, scheme, scale or mass is not there (yet); the message says what is.
    Unsupported(String),
    /// Symbolica's licence does not allow the work on this thread.
    Licence(String),
    /// A budget of time or work is used up before the point was reached.
    Budget(String),
    /// A data file that the term needs is not installed or is damaged.
    MissingData(String),
    /// The caller stopped the evaluation. Nothing partial is returned.
    Cancelled,
    /// A fault of the program.
    Internal(String),
}

pub type Result<T> = std::result::Result<T, Error>;

impl Error {
    /// The message without the kind in front.
    pub fn message(&self) -> &str {
        match self {
            Self::InvalidInput(m)
            | Self::Kinematics(m)
            | Self::Accuracy(m)
            | Self::Unsupported(m)
            | Self::Licence(m)
            | Self::Budget(m)
            | Self::MissingData(m)
            | Self::Internal(m) => m,
            Self::Cancelled => "the evaluation was stopped",
        }
    }

    /// The same error with text in front of its message, for example the point it belongs to.
    pub fn at(self, place: &str) -> Self {
        let m = format!("{place}: {}", self.message());
        match self {
            Self::InvalidInput(_) => Self::InvalidInput(m),
            Self::Kinematics(_) => Self::Kinematics(m),
            Self::Accuracy(_) => Self::Accuracy(m),
            Self::Unsupported(_) => Self::Unsupported(m),
            Self::Licence(_) => Self::Licence(m),
            Self::Budget(_) => Self::Budget(m),
            Self::MissingData(_) => Self::MissingData(m),
            Self::Internal(_) => Self::Internal(m),
            Self::Cancelled => Self::Cancelled,
        }
    }
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let kind = match self {
            Self::InvalidInput(_) => "invalid input",
            Self::Kinematics(_) => "kinematics",
            Self::Accuracy(_) => "accuracy",
            Self::Unsupported(_) => "unsupported",
            Self::Licence(_) => "licence",
            Self::Budget(_) => "budget",
            Self::MissingData(_) => "missing data",
            Self::Cancelled => "cancelled",
            Self::Internal(_) => "internal error",
        };
        write!(f, "{kind}: {}", self.message())
    }
}

impl std::error::Error for Error {}
