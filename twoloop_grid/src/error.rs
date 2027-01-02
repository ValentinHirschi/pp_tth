/// Why a call gives no answer.
#[derive(Debug)]
pub enum Error {
    /// A file is missing, damaged, or not what it says.
    Data(String),
    /// The system refused to read or write.
    Io(String, std::io::Error),
}

pub type Result<T> = std::result::Result<T, Error>;

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Data(why) => write!(f, "grid: {why}"),
            Self::Io(what, why) => write!(f, "grid: {what}: {why}"),
        }
    }
}

impl std::error::Error for Error {}

pub(crate) fn io(what: impl std::fmt::Display) -> impl FnOnce(std::io::Error) -> Error {
    move |why| Error::Io(what.to_string(), why)
}

impl From<twoloop_data::Error> for Error {
    fn from(why: twoloop_data::Error) -> Self {
        Self::Data(why.to_string())
    }
}
