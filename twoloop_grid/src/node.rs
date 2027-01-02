//! What the choice of a start needs of a node, `NAME.node`. Format and reader are those of
//! [`twoloop_data::node`].
use crate::error::{Error, Result};
use std::path::Path;
use twoloop_data::node::{Head, Node};

/// A name that is safe as the name of a file.
pub(crate) fn is_name(name: &str) -> bool {
    (1..=100).contains(&name.len()) && name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
}

/// A fraction or whole number as a double.
pub(crate) fn fraction(text: &str) -> Option<f64> {
    let digits = |t: &str| !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit());
    let (a, b) = text.split_once('/').unwrap_or((text, "1"));
    if !digits(a.strip_prefix('-').unwrap_or(a)) || !digits(b) {
        return None;
    }
    let x = a.parse::<f64>().ok()? / b.parse::<f64>().ok()?;
    x.is_finite().then_some(x)
}

/// The invariants of a node as doubles.
pub fn point(head: &Head) -> Result<[f64; 5]> {
    let mut x = [0.0; 5];
    for (x, text) in x.iter_mut().zip(&head.invariants) {
        *x = fraction(text).ok_or_else(|| Error::Data(format!("node {}: {text:?} is no fraction", head.name)))?;
    }
    Ok(x)
}

fn open(path: &Path) -> Result<Node> {
    let bad = |why: String| Error::Data(format!("{}: {why}", path.display()));
    let node = Node::open(path)?;
    let head = &node.head;
    if !is_name(&head.name) || path.file_stem().is_none_or(|stem| stem != head.name.as_str()) {
        return Err(bad(format!("the file holds the node {:?}", head.name)));
    }
    point(head)?;
    if let Some(way) = head.ways.iter().find(|w| !w.digits.is_finite()) {
        return Err(bad(format!("the digits of {} are no number", way.system)));
    }
    Ok(node)
}

/// The head of a node, tested against its digest. The blocks are not read.
pub fn read_head(path: &Path) -> Result<Head> {
    open(path).map(|node| node.head)
}

/// Every block against its digest and its form.
pub fn verify(path: &Path) -> Result<Head> {
    let node = open(path)?;
    node.check()?;
    Ok(node.head)
}
