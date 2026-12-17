//! The eleven elementary (one- and two-propagator) columns of the ordered q qbar scalar bank.
//!
//! Coordinates are x = [mt^2, h, s12, t13, t14, t23, t24] in units mt^2 = 1. Each key is stored in
//! its canonical JSON form `json.dumps(key, sort_keys=True, separators=(",", ":"))`; the key hash is
//! the SHA-256 of that string, exactly as in the public bank key file.
use crate::util::sha_hex;
use numerica::domains::rational::Rational;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// one propagator of mass mt
    Tadpole,
    /// two massless propagators
    Massless,
    /// one massless and one mass-mt propagator
    Mixed,
    /// two mass-mt propagators
    Equal,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Tadpole => "tadpole(mt)",
            Kind::Massless => "bubble(0,0)",
            Kind::Mixed => "bubble(0,mt)",
            Kind::Equal => "bubble(mt,mt)",
        }
    }
}

pub struct KeyDef {
    pub index: usize,
    pub kind: Kind,
    /// coefficients of the squared momentum interval on x (absent for the tadpole)
    pub interval: Option<[i64; 7]>,
    pub canonical: &'static str,
}

pub const NKEYS: usize = 11;

pub const KEYS: [KeyDef; NKEYS] = [
    KeyDef { index: 0, kind: Kind::Tadpole, interval: None, canonical: r#"{"intervals":[],"masses":["top"]}"# },
    KeyDef { index: 1, kind: Kind::Massless, interval: Some([0, 0, 1, 0, 0, 0, 0]), canonical: r#"{"intervals":[[0,0,1,0,0,0,0]],"masses":["zero","zero"]}"# },
    KeyDef { index: 2, kind: Kind::Mixed, interval: Some([-1, 0, 1, 0, 1, 0, 1]), canonical: r#"{"intervals":[[-1,0,1,0,1,0,1]],"masses":["zero","top"]}"# },
    KeyDef { index: 3, kind: Kind::Mixed, interval: Some([-1, 0, 1, 1, 0, 1, 0]), canonical: r#"{"intervals":[[-1,0,1,1,0,1,0]],"masses":["zero","top"]}"# },
    KeyDef { index: 4, kind: Kind::Mixed, interval: Some([0, 0, 0, 0, 0, 0, 1]), canonical: r#"{"intervals":[[0,0,0,0,0,0,1]],"masses":["zero","top"]}"# },
    KeyDef { index: 5, kind: Kind::Mixed, interval: Some([0, 0, 0, 0, 0, 1, 0]), canonical: r#"{"intervals":[[0,0,0,0,0,1,0]],"masses":["zero","top"]}"# },
    KeyDef { index: 6, kind: Kind::Mixed, interval: Some([0, 0, 0, 0, 1, 0, 0]), canonical: r#"{"intervals":[[0,0,0,0,1,0,0]],"masses":["zero","top"]}"# },
    KeyDef { index: 7, kind: Kind::Mixed, interval: Some([0, 0, 0, 1, 0, 0, 0]), canonical: r#"{"intervals":[[0,0,0,1,0,0,0]],"masses":["zero","top"]}"# },
    KeyDef { index: 8, kind: Kind::Equal, interval: Some([0, 0, 1, 0, 0, 0, 0]), canonical: r#"{"intervals":[[0,0,1,0,0,0,0]],"masses":["top","top"]}"# },
    KeyDef { index: 9, kind: Kind::Equal, interval: Some([0, 1, 0, 0, 0, 0, 0]), canonical: r#"{"intervals":[[0,1,0,0,0,0,0]],"masses":["top","top"]}"# },
    KeyDef { index: 10, kind: Kind::Equal, interval: Some([4, 1, -1, -1, -1, -1, -1]), canonical: r#"{"intervals":[[4,1,-1,-1,-1,-1,-1]],"masses":["top","top"]}"# },
];

pub const ALL_KEYS: [usize; NKEYS] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10];

pub fn key_sha256(index: usize) -> String {
    sha_hex(KEYS[index].canonical.as_bytes())
}

/// SHA-256 of the canonical compact JSON object {"<index>": "<key sha256>", ...} (keys sorted as strings)
pub fn ordered_key_map_sha256(keys: &[usize]) -> String {
    let mut v: Vec<(String, String)> = keys.iter().map(|&k| (k.to_string(), key_sha256(k))).collect();
    v.sort();
    let body: Vec<String> = v.iter().map(|(a, b)| format!("\"{a}\":\"{b}\"")).collect();
    sha_hex(format!("{{{}}}", body.join(",")).as_bytes())
}

/// The squared momentum of the key's interval at x (None for the tadpole).
pub fn interval_value(index: usize, x: &[Rational; 7]) -> Option<Rational> {
    KEYS[index].interval.map(|c| {
        let mut q = Rational::new(0, 1);
        for (ci, xi) in c.iter().zip(x.iter()) {
            if *ci != 0 {
                q = &q + &(&Rational::new(*ci, 1) * xi);
            }
        }
        q
    })
}

/// Parse and validate a requested key list; only the eleven elementary columns are accepted.
pub fn check_keys(keys: &[usize]) -> Result<Vec<usize>, String> {
    if keys.is_empty() {
        return Err("keys: empty request".into());
    }
    let mut out: Vec<usize> = Vec::new();
    for &k in keys {
        if k >= NKEYS {
            return Err(format!("keys: column {k} is not an elementary tadpole/two-point column (only 0..=10)"));
        }
        if out.contains(&k) {
            return Err(format!("keys: column {k} requested twice"));
        }
        out.push(k);
    }
    out.sort();
    Ok(out)
}
