//! Which program this is, for its answers. The data speak for themselves:
//! [`Library::version`](crate::stored::Library::version).
use serde::Serialize;

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Program {
    pub name: &'static str,
    pub version: &'static str,
    /// `None` if it was built without git.
    pub commit: Option<&'static str>,
    /// Built from sources that differ from the commit.
    pub changed: bool,
}

pub fn program() -> Program {
    let commit = env!("TWOLOOP_COMMIT");
    Program {
        name: env!("CARGO_PKG_NAME"),
        version: env!("CARGO_PKG_VERSION"),
        commit: (!commit.is_empty()).then_some(commit),
        changed: !env!("TWOLOOP_CHANGED").is_empty(),
    }
}
