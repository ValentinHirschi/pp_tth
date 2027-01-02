use std::path::Path;

pub type Result<T> = std::result::Result<T, Error>;

#[derive(Debug)]
pub enum Error {
    /// Reading, writing or downloading failed.
    Io(String),
    /// A file is not what it should be.
    Data(String),
    /// The request makes no sense.
    Input(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (Error::Io(text) | Error::Data(text) | Error::Input(text)) = self;
        f.write_str(text)
    }
}

impl std::error::Error for Error {}

/// For `map_err`: says which file failed.
pub(crate) fn at(path: &Path) -> impl Fn(std::io::Error) -> Error + '_ {
    move |e| Error::Io(format!("{}: {e}", path.display()))
}

pub(crate) fn data(text: impl Into<String>) -> Error {
    Error::Data(text.into())
}
