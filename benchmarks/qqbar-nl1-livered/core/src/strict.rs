//! Strict JSON intake: ASCII only, no BOM, no trailing data, bounded depth, duplicate object keys rejected
//! (after escape decoding) BEFORE serde builds a Value, bounded number tokens. Every JSON input goes through here.
use serde_json::Value;
use std::collections::BTreeSet;

pub const MAX_DEPTH: usize = 64;
pub const MAX_NUM_DIGITS: usize = 120;
pub const MAX_ABS_EXP: i64 = 400;

struct P<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> P<'a> {
    fn ws(&mut self) {
        while self.i < self.b.len() && matches!(self.b[self.i], b' ' | b'\t' | b'\n' | b'\r') {
            self.i += 1;
        }
    }
    fn err<T>(&self, m: &str) -> Result<T, String> {
        Err(format!("strict_json: {m} at byte {}", self.i))
    }
    fn lit(&mut self, s: &[u8]) -> Result<(), String> {
        if self.b[self.i..].starts_with(s) {
            self.i += s.len();
            Ok(())
        } else {
            self.err("bad literal")
        }
    }
    fn string(&mut self) -> Result<String, String> {
        // at '"'
        self.i += 1;
        let mut out = String::new();
        loop {
            if self.i >= self.b.len() {
                return self.err("unterminated string");
            }
            let c = self.b[self.i];
            self.i += 1;
            match c {
                b'"' => return Ok(out),
                b'\\' => {
                    if self.i >= self.b.len() {
                        return self.err("bad escape");
                    }
                    let e = self.b[self.i];
                    self.i += 1;
                    match e {
                        b'"' => out.push('"'),
                        b'\\' => out.push('\\'),
                        b'/' => out.push('/'),
                        b'b' => out.push('\u{8}'),
                        b'f' => out.push('\u{c}'),
                        b'n' => out.push('\n'),
                        b'r' => out.push('\r'),
                        b't' => out.push('\t'),
                        b'u' => {
                            if self.i + 4 > self.b.len() {
                                return self.err("bad \\u");
                            }
                            let h = std::str::from_utf8(&self.b[self.i..self.i + 4]).map_err(|_| "strict_json: bad \\u".to_string())?;
                            let v = u32::from_str_radix(h, 16).map_err(|_| "strict_json: bad \\u".to_string())?;
                            self.i += 4;
                            // surrogates kept as replacement marker with code (still distinct per code unit)
                            out.push(char::from_u32(v).unwrap_or('\u{fffd}'));
                            if char::from_u32(v).is_none() {
                                out.push_str(&format!("<{v:04x}>"));
                            }
                        }
                        _ => return self.err("bad escape"),
                    }
                }
                c if c < 0x20 => return self.err("control char in string"),
                c => out.push(c as char),
            }
        }
    }
    fn number(&mut self) -> Result<(), String> {
        let st = self.i;
        if self.b[self.i] == b'-' {
            self.i += 1;
        }
        let mut digits = 0usize;
        let d0 = self.i;
        while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
            self.i += 1;
            digits += 1;
        }
        if digits == 0 || (self.b[d0] == b'0' && digits > 1) {
            return self.err("bad number");
        }
        if self.i < self.b.len() && self.b[self.i] == b'.' {
            self.i += 1;
            let f0 = self.i;
            while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
                self.i += 1;
            }
            if self.i == f0 {
                return self.err("bad fraction");
            }
            digits += self.i - f0;
        }
        if self.i < self.b.len() && (self.b[self.i] == b'e' || self.b[self.i] == b'E') {
            self.i += 1;
            let es = self.i;
            if self.i < self.b.len() && (self.b[self.i] == b'+' || self.b[self.i] == b'-') {
                self.i += 1;
            }
            let e0 = self.i;
            while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
                self.i += 1;
            }
            if self.i == e0 || self.i - e0 > 4 {
                return self.err("bad exponent");
            }
            let ev: i64 = std::str::from_utf8(&self.b[es..self.i]).unwrap().parse().map_err(|_| "strict_json: exponent".to_string())?;
            if ev.abs() > MAX_ABS_EXP {
                return self.err("exponent out of bounds");
            }
        }
        if digits > MAX_NUM_DIGITS {
            return self.err("too many digits");
        }
        let _ = st;
        Ok(())
    }
    fn value(&mut self, depth: usize) -> Result<(), String> {
        if depth > MAX_DEPTH {
            return self.err("too deep");
        }
        self.ws();
        if self.i >= self.b.len() {
            return self.err("unexpected end");
        }
        match self.b[self.i] {
            b'{' => {
                self.i += 1;
                let mut keys: BTreeSet<String> = BTreeSet::new();
                self.ws();
                if self.i < self.b.len() && self.b[self.i] == b'}' {
                    self.i += 1;
                    return Ok(());
                }
                loop {
                    self.ws();
                    if self.i >= self.b.len() || self.b[self.i] != b'"' {
                        return self.err("expected key");
                    }
                    let k = self.string()?;
                    if !keys.insert(k.clone()) {
                        return Err(format!("strict_json: duplicate key {k:?} at byte {}", self.i));
                    }
                    self.ws();
                    if self.i >= self.b.len() || self.b[self.i] != b':' {
                        return self.err("expected ':'");
                    }
                    self.i += 1;
                    self.value(depth + 1)?;
                    self.ws();
                    if self.i >= self.b.len() {
                        return self.err("unterminated object");
                    }
                    match self.b[self.i] {
                        b',' => self.i += 1,
                        b'}' => {
                            self.i += 1;
                            return Ok(());
                        }
                        _ => return self.err("expected ',' or '}'"),
                    }
                }
            }
            b'[' => {
                self.i += 1;
                self.ws();
                if self.i < self.b.len() && self.b[self.i] == b']' {
                    self.i += 1;
                    return Ok(());
                }
                loop {
                    self.value(depth + 1)?;
                    self.ws();
                    if self.i >= self.b.len() {
                        return self.err("unterminated array");
                    }
                    match self.b[self.i] {
                        b',' => self.i += 1,
                        b']' => {
                            self.i += 1;
                            return Ok(());
                        }
                        _ => return self.err("expected ',' or ']'"),
                    }
                }
            }
            b'"' => self.string().map(|_| ()),
            b't' => self.lit(b"true"),
            b'f' => self.lit(b"false"),
            b'n' => self.lit(b"null"),
            b'-' | b'0'..=b'9' => self.number(),
            _ => self.err("unexpected byte"),
        }
    }
}

/// strict parse of bytes
pub fn parse(b: &[u8]) -> Result<Value, String> {
    if !b.is_ascii() {
        return Err("strict_json: non-ASCII bytes".into());
    }
    let mut p = P { b, i: 0 };
    p.value(0)?;
    p.ws();
    if p.i != b.len() {
        return p.err("trailing data");
    }
    serde_json::from_slice(b).map_err(|e| format!("strict_json: {e}"))
}
