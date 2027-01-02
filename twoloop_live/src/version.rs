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

/// A stored point from which a calculation started.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct StoredPoint {
    pub name: String,
    /// Digest of the node; `None` if it is not one of the data folder.
    pub blake3: Option<String>,
}

/// The stored points in the reports of the transports ([`TransportReport::start`], the name of the
/// point, for a library followed by system, exchange and set of eps), each once. `nodes` are
/// the names and digests of [`Library::node_digests`](crate::stored::Library::node_digests).
///
/// [`TransportReport::start`]: crate::integrals::TransportReport::start
pub fn stored_points<'a>(starts: impl Iterator<Item = &'a str>, nodes: &[(String, String)]) -> Vec<StoredPoint> {
    let point = |start: &str| {
        let of = |name: &str| start.strip_prefix(name).is_some_and(|rest| rest.is_empty() || rest.starts_with(' '));
        match nodes.iter().filter(|n| of(&n.0)).max_by_key(|n| n.0.len()) {
            Some((name, digest)) => StoredPoint { name: name.clone(), blake3: Some(digest.clone()) },
            None => StoredPoint { name: start.to_owned(), blake3: None },
        }
    };
    starts.map(point).collect::<std::collections::BTreeSet<_>>().into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_stored_point_once() {
        let nodes = [("T2".to_owned(), "a".to_owned()), ("T21".to_owned(), "b".to_owned()), ("N600".to_owned(), "c".to_owned())];
        let starts = ["T2 top-T02 Identity e9001", "T21 top-T02 Tops e9001", "T2 M1-FamId Beams e3001", "own point"];
        let found: Vec<(String, Option<String>)> = stored_points(starts.into_iter(), &nodes).into_iter().map(|p| (p.name, p.blake3)).collect();
        assert_eq!(found, [("T2".into(), Some("a".into())), ("T21".into(), Some("b".into())), ("own point".into(), None)]);
    }
}
