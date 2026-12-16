//! Exact rational helpers.
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use sha2::{Digest, Sha256};
use std::str::FromStr;

pub fn sha_hex(b: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(b);
    h.finalize().iter().map(|x| format!("{x:02x}")).collect()
}
pub fn rq(n: i64, d: i64) -> Rational {
    Rational::new(n, d)
}
pub fn ri(n: i64) -> Rational {
    Rational::new(n, 1)
}
pub fn rz() -> Rational {
    Rational::new(0, 1)
}
/// canonical "NUM/DEN" (always with the slash, DEN > 0, reduced)
pub fn rstr(q: &Rational) -> String {
    format!("{}/{}", q.numerator(), q.denominator())
}
pub fn sign(q: &Rational) -> i32 {
    if q.is_zero() { 0 } else if q.is_negative() { -1 } else { 1 }
}

fn plain_int(x: &str) -> bool {
    !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit()) && (x == "0" || !x.starts_with('0'))
}

/// strict NL1v1 rational token: -?NUM/DEN, decimal digits, no leading zeros, no "+", DEN > 0,
/// gcd(NUM,DEN) = 1, zero only as "0/1" (no "-0/1"). Bounded to 200 digits per part.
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
    debug_assert_eq!(rstr(&q), s);
    Ok(q)
}

/// strict JSON-number-shaped decimal string -> exact rational. Grammar
/// -?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]{1,3})?, <= 80 mantissa digits, |exp| <= 400.
/// NaN/Inf/hex/whitespace/leading '+' are refused. Returns (value, half unit of the last printed digit).
pub fn parse_decimal_strict(s: &str) -> Result<(Rational, Rational), String> {
    let b = s.as_bytes();
    let mut i = 0;
    let neg = b.first() == Some(&b'-');
    if neg {
        i += 1;
    }
    let ip0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let ip = &s[ip0..i];
    if ip.is_empty() || (ip.len() > 1 && ip.starts_with('0')) {
        return Err(format!("bad decimal string {s:?}"));
    }
    let mut fp = "";
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        fp = &s[f0..i];
        if fp.is_empty() {
            return Err(format!("bad decimal fraction {s:?}"));
        }
    }
    let mut exp: i64 = 0;
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        let es = i;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            i += 1;
        }
        let e0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == e0 || i - e0 > 3 {
            return Err(format!("bad decimal exponent {s:?}"));
        }
        exp = s[es..i].parse::<i64>().map_err(|_| format!("bad exponent {s:?}"))?;
    }
    if i != b.len() {
        return Err(format!("trailing bytes in decimal string {s:?}"));
    }
    if ip.len() + fp.len() > 80 || exp.abs() > 400 {
        return Err(format!("decimal string out of bounds {s:?}"));
    }
    let digits = format!("{ip}{fp}");
    let n = Integer::from_str(&digits).map_err(|e| format!("{e:?}"))?;
    let e10 = exp - fp.len() as i64;
    let unit = pow10(e10);
    let q = &Rational::from(n) * &unit;
    let q = if neg { -q } else { q };
    Ok((q, &unit * &rq(1, 2)))
}

pub fn pow10(e: i64) -> Rational {
    let ten = Integer::new(10);
    if e >= 0 { Rational::from(ten.pow(e as u64)) } else { ri(1) / &Rational::from(ten.pow((-e) as u64)) }
}

/// Decimal rendering of an exact rational with `sig` significant digits, rounded in the given direction.
/// dir: 0 = nearest (ties away from zero), +1 = toward +infinity. Returns (string, exact value of string).
pub fn render_decimal(q: &Rational, sig: usize, dir: i32) -> (String, Rational) {
    if q.is_zero() {
        return ("0".into(), rz());
    }
    let a = q.abs();
    // find k with 10^(sig-1) <= a*10^k < 10^sig
    let lo = Rational::from(Integer::new(10).pow((sig - 1) as u64));
    let hi = &lo * &ri(10);
    // initial guess from f64 log10 (clamped), corrected exactly
    let lg = {
        let n = a.numerator().to_string().len() as i64;
        let d = a.denominator().to_string().len() as i64;
        n - d
    };
    let mut k: i64 = sig as i64 - 1 - lg;
    loop {
        let x = &a * &pow10(k);
        if x < lo {
            k += 1;
        } else if !(x < hi) {
            k -= 1;
        } else {
            break;
        }
    }
    let x = &a * &pow10(k);
    let fl = x.floor();
    let frac = &x - &Rational::from(fl.clone());
    let up = if dir > 0 {
        // toward +inf: for positive q round magnitude up if inexact; for negative q truncate magnitude
        !frac.is_zero() && !q.is_negative()
    } else {
        !(frac < rq(1, 2))
    };
    let m = if up { &fl + &Integer::new(1) } else { fl };
    let val = &Rational::from(m.clone()) / &pow10(k);
    let val = if q.is_negative() { -val } else { val };
    // format m * 10^-k in scientific notation d.ddd e E
    let ms = m.to_string();
    let e = ms.len() as i64 - 1 - k;
    let body = if ms.len() > 1 { format!("{}.{}", &ms[..1], &ms[1..]) } else { ms.clone() };
    let s = format!("{}{}e{}", if q.is_negative() { "-" } else { "" }, body, e);
    (s, val)
}
