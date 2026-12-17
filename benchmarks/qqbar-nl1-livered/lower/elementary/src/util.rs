//! Exact rational and hashing helpers.
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use sha2::{Digest, Sha256};
use std::str::FromStr;

pub fn sha_hex(b: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(b);
    h.finalize().iter().map(|x| format!("{x:02x}")).collect()
}

/// canonical "NUM/DEN" (always with the slash, DEN > 0, reduced)
pub fn rstr(q: &Rational) -> String {
    format!("{}/{}", q.numerator(), q.denominator())
}

fn plain_int(x: &str) -> bool {
    !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit()) && (x == "0" || !x.starts_with('0'))
}

/// Strict reduced rational token: -?NUM/DEN, decimal digits, no leading zeros, no '+', DEN > 0,
/// gcd(NUM, DEN) = 1, zero only as "0/1". At most 200 digits per part.
pub fn parse_reduced_rat(s: &str) -> Result<Rational, String> {
    let (n, d) = s.split_once('/').ok_or_else(|| format!("rational token {s:?} lacks '/DEN'"))?;
    let (neg, nb) = match n.strip_prefix('-') {
        Some(b) => (true, b),
        None => (false, n),
    };
    if !plain_int(nb) || !plain_int(d) || nb.len() > 200 || d.len() > 200 {
        return Err(format!("bad rational token {s:?}"));
    }
    let ni = Integer::from_str(nb).map_err(|e| format!("{e:?}"))?;
    let di = Integer::from_str(d).map_err(|e| format!("{e:?}"))?;
    if di.is_zero() {
        return Err(format!("zero denominator {s:?}"));
    }
    if ni.is_zero() && (neg || d != "1") {
        return Err(format!("zero must be written 0/1: {s:?}"));
    }
    if !ni.is_zero() && ni.gcd(&di) != Integer::new(1) {
        return Err(format!("rational token not reduced: {s:?}"));
    }
    let q = Rational::from(ni) / &Rational::from(di);
    let q = if neg { -q } else { q };
    if rstr(&q) != s {
        return Err(format!("rational token not canonical: {s:?}"));
    }
    Ok(q)
}
