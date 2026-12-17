//! Utilities: hand-written SHA-256 (FIPS 180-4, test vectors in `selftest`), a minimal JSON reader,
//! JSON writing helpers and controlled decimal serialization of numerica Floats.
use crate::num::*;
#[allow(unused_imports)]
use numerica::domains::float::{Float, Real, RealLike, SingleFloat};

// ---------------- SHA-256 ----------------
const K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];
pub fn sha256_hex(data: &[u8]) -> String {
    let mut h: [u32; 8] = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];
    let mut m = data.to_vec();
    let bitlen = (data.len() as u64).wrapping_mul(8);
    m.push(0x80);
    while m.len() % 64 != 56 {
        m.push(0);
    }
    m.extend_from_slice(&bitlen.to_be_bytes());
    for ch in m.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([ch[4 * i], ch[4 * i + 1], ch[4 * i + 2], ch[4 * i + 3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch_ = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(ch_).wrapping_add(K[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(maj);
            v = [t1.wrapping_add(t2), v[0], v[1], v[2], v[3].wrapping_add(t1), v[4], v[5], v[6]];
        }
        for i in 0..8 {
            h[i] = h[i].wrapping_add(v[i]);
        }
    }
    h.iter().map(|x| format!("{:08x}", x)).collect()
}
pub fn sha_selftest() -> Result<(), String> {
    let t = [
        ("", "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),
        ("abc", "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),
        ("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq", "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"),
    ];
    for (a, b) in t {
        if sha256_hex(a.as_bytes()) != b {
            return Err(format!("sha256 self-test failed on {:?}", a));
        }
    }
    let big = vec![b'a'; 1_000_000];
    if sha256_hex(&big) != "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0" {
        return Err("sha256 self-test failed on 1e6 a".into());
    }
    Ok(())
}
pub fn sha_file(path: &str) -> Result<String, String> {
    std::fs::read(path).map(|b| sha256_hex(&b)).map_err(|e| format!("read {}: {}", path, e))
}

// ---------------- JSON reader ----------------
#[derive(Clone, Debug, PartialEq)]
pub enum J {
    Null,
    Bool(bool),
    Num(String),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}
impl J {
    pub fn get(&self, k: &str) -> Option<&J> {
        match self {
            J::Obj(v) => v.iter().find(|(a, _)| a == k).map(|(_, b)| b),
            _ => None,
        }
    }
    pub fn count_key(&self, k: &str) -> usize {
        match self {
            J::Obj(v) => v.iter().filter(|(a, _)| a == k).count(),
            _ => 0,
        }
    }
    pub fn s(&self) -> Option<&str> {
        match self {
            J::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn arr(&self) -> Option<&Vec<J>> {
        match self {
            J::Arr(v) => Some(v),
            _ => None,
        }
    }
    pub fn path(&self, p: &[&str]) -> Option<&J> {
        let mut c = self;
        for k in p {
            c = c.get(k)?;
        }
        Some(c)
    }
}
pub fn parse_json(t: &str) -> Result<J, String> {
    let b = t.as_bytes();
    let mut i = 0usize;
    let v = pv(b, &mut i)?;
    ws(b, &mut i);
    if i != b.len() {
        return Err(format!("trailing data at {}", i));
    }
    Ok(v)
}
fn ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && (b[*i] as char).is_ascii_whitespace() {
        *i += 1;
    }
}
fn pv(b: &[u8], i: &mut usize) -> Result<J, String> {
    ws(b, i);
    if *i >= b.len() {
        return Err("eof".into());
    }
    match b[*i] {
        b'{' => {
            *i += 1;
            let mut v = vec![];
            ws(b, i);
            if b[*i] == b'}' {
                *i += 1;
                return Ok(J::Obj(v));
            }
            loop {
                ws(b, i);
                let k = match pv(b, i)? {
                    J::Str(s) => s,
                    _ => return Err("non-string key".into()),
                };
                ws(b, i);
                if b[*i] != b':' {
                    return Err(format!("expected : at {}", i));
                }
                *i += 1;
                let x = pv(b, i)?;
                v.push((k, x));
                ws(b, i);
                match b[*i] {
                    b',' => *i += 1,
                    b'}' => {
                        *i += 1;
                        return Ok(J::Obj(v));
                    }
                    _ => return Err(format!("bad object at {}", i)),
                }
            }
        }
        b'[' => {
            *i += 1;
            let mut v = vec![];
            ws(b, i);
            if b[*i] == b']' {
                *i += 1;
                return Ok(J::Arr(v));
            }
            loop {
                v.push(pv(b, i)?);
                ws(b, i);
                match b[*i] {
                    b',' => *i += 1,
                    b']' => {
                        *i += 1;
                        return Ok(J::Arr(v));
                    }
                    _ => return Err(format!("bad array at {}", i)),
                }
            }
        }
        b'"' => {
            *i += 1;
            let mut s = String::new();
            loop {
                if *i >= b.len() {
                    return Err("eof in string".into());
                }
                let c = b[*i];
                *i += 1;
                match c {
                    b'"' => return Ok(J::Str(s)),
                    b'\\' => {
                        let e = b[*i];
                        *i += 1;
                        match e {
                            b'"' => s.push('"'),
                            b'\\' => s.push('\\'),
                            b'/' => s.push('/'),
                            b'n' => s.push('\n'),
                            b't' => s.push('\t'),
                            b'r' => s.push('\r'),
                            b'b' => s.push('\u{8}'),
                            b'f' => s.push('\u{c}'),
                            b'u' => {
                                let h = std::str::from_utf8(&b[*i..*i + 4]).map_err(|e| e.to_string())?;
                                *i += 4;
                                let cp = u32::from_str_radix(h, 16).map_err(|e| e.to_string())?;
                                s.push(char::from_u32(cp).unwrap_or('?'));
                            }
                            _ => return Err("bad escape".into()),
                        }
                    }
                    _ => {
                        // re-decode utf-8 multi-byte sequences
                        if c < 0x80 {
                            s.push(c as char)
                        } else {
                            let start = *i - 1;
                            let mut end = *i;
                            while end < b.len() && (b[end] & 0xC0) == 0x80 {
                                end += 1;
                            }
                            s.push_str(std::str::from_utf8(&b[start..end]).map_err(|e| e.to_string())?);
                            *i = end;
                        }
                    }
                }
            }
        }
        b't' if b[*i..].starts_with(b"true") => {
            *i += 4;
            Ok(J::Bool(true))
        }
        b'f' if b[*i..].starts_with(b"false") => {
            *i += 5;
            Ok(J::Bool(false))
        }
        b'n' if b[*i..].starts_with(b"null") => {
            *i += 4;
            Ok(J::Null)
        }
        _ => {
            let st = *i;
            while *i < b.len() && matches!(b[*i], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E') {
                *i += 1;
            }
            if st == *i {
                return Err(format!("unexpected byte at {}", st));
            }
            Ok(J::Num(String::from_utf8(b[st..*i].to_vec()).unwrap()))
        }
    }
}

// ---------------- JSON writing ----------------
pub fn q(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            c if (c as u32) < 0x20 || (c as u32) > 0x7e => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}
pub fn obj(kv: Vec<(&str, String)>) -> String {
    format!("{{{}}}", kv.into_iter().map(|(k, v)| format!("{}:{}", q(k), v)).collect::<Vec<_>>().join(","))
}
pub fn objs(kv: Vec<(String, String)>) -> String {
    format!("{{{}}}", kv.into_iter().map(|(k, v)| format!("{}:{}", q(&k), v)).collect::<Vec<_>>().join(","))
}
pub fn arr(v: Vec<String>) -> String {
    format!("[{}]", v.join(","))
}
pub fn b(x: bool) -> String {
    format!("{}", x)
}

// ---------------- numbers ----------------
/// full-precision text (round-trip digits of the working precision)
pub fn full(x: &F) -> String {
    if x.is_zero() {
        "0".into()
    } else {
        format!("{:e}", x)
    }
}
pub fn short(x: &F) -> String {
    if x.is_zero() {
        "0".into()
    } else {
        format!("{:.3e}", x)
    }
}
/// SIG significant digits, correctly rounded (MPFR); exact zero printed as "0"
pub const SIG: usize = 140;
pub fn ser(x: &F) -> String {
    if x.is_zero() {
        "0".into()
    } else {
        format!("{:.*e}", SIG - 1, x)
    }
}
pub fn pf(s: &str, p: u32) -> F {
    let s = s.trim();
    let mut x = if let Some((a, bb)) = s.split_once('/') {
        div(&Float::parse(a, Some(p + 64)).unwrap(), &Float::parse(bb, Some(p + 64)).unwrap())
    } else {
        Float::parse(s, Some(p + 64)).unwrap_or_else(|e| panic!("parse {:?}: {}", s, e))
    };
    x.set_prec(p);
    x
}
/// half of one unit in the last printed place of a `ser` string with SIG digits (0 for "0")
pub fn hlp(s: &str, p: u32) -> F {
    let s = s.trim();
    if s == "0" {
        return f(p, 0.0);
    }
    let e: i64 = s.rsplit_once('e').map(|(_, e)| e.parse().unwrap()).expect("exponent");
    let mant = s.split_once('e').unwrap().0.trim_start_matches('-');
    let digits = mant.chars().filter(|c| c.is_ascii_digit()).count() as i64;
    pf(&format!("5e{}", e - digits), p)
}
pub fn pow2neg(n: u32, p: u32) -> F {
    let mut x = f(p, 1.0);
    let h = f(p, 0.5);
    for _ in 0..n {
        x = mul(&x, &h);
    }
    x
}
pub fn maxf(a: &F, b: &F) -> F {
    if a > b {
        a.clone()
    } else {
        b.clone()
    }
}
