//! A small JSON reader and writer; enough for requests and results, no dependency.
use std::fmt::Write;

#[derive(Clone, Debug, PartialEq)]
pub enum Json { Null, Bool(bool), Number(f64), Text(String), List(Vec<Json>), Object(Vec<(String, Json)>) }

impl Json {
    pub fn parse(s: &str) -> Result<Json, String> {
        Self::parse_exact(s).map(|x| x.0)
    }
    /// Also returns the first number that has more digits than a double can hold.
    pub fn parse_exact(s: &str) -> Result<(Json, Option<String>), String> {
        let mut p = Parser { s: s.as_bytes(), i: 0, depth: 0, long: None };
        let v = p.value()?;
        p.space();
        if p.i < p.s.len() { return Err(format!("text after the end of the JSON value at byte {}", p.i)); }
        Ok((v, p.long))
    }
    pub fn get(&self, key: &str) -> Option<&Json> { if let Json::Object(o) = self { o.iter().find(|(k, _)| k == key).map(|(_, v)| v) } else { None } }
    pub fn number(&self) -> Option<f64> { if let Json::Number(x) = self { Some(*x) } else { None } }
    pub fn text(&self) -> Option<&str> { if let Json::Text(x) = self { Some(x) } else { None } }
    pub fn list(&self) -> Option<&[Json]> { if let Json::List(x) = self { Some(x) } else { None } }
    pub fn write(&self, out: &mut String) {
        match self {
            Json::Null => out.push_str("null"),
            Json::Bool(b) => { let _ = write!(out, "{b}"); }
            Json::Number(x) if !x.is_finite() => out.push_str("null"),
            Json::Number(x) => { if *x == x.trunc() && x.abs() < 1e15 { let _ = write!(out, "{x}"); } else { let _ = write!(out, "{x:e}"); } }
            Json::Text(s) => {
                out.push('"');
                for c in s.chars() { match c { '"' => out.push_str("\\\""), '\\' => out.push_str("\\\\"), c if (c as u32) < 32 => { let _ = write!(out, "\\u{:04x}", c as u32); } c => out.push(c) } }
                out.push('"');
            }
            Json::List(v) => { out.push('['); for (i, x) in v.iter().enumerate() { if i > 0 { out.push(','); } x.write(out); } out.push(']'); }
            Json::Object(v) => { out.push('{'); for (i, (k, x)) in v.iter().enumerate() { if i > 0 { out.push(','); } Json::Text(k.clone()).write(out); out.push(':'); x.write(out); } out.push('}'); }
        }
    }
}

struct Parser<'a> { s: &'a [u8], i: usize, depth: usize, long: Option<String> }
impl Parser<'_> {
    fn space(&mut self) { while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() { self.i += 1; } }
    fn fail<X>(&self, what: &str) -> Result<X, String> { Err(format!("{what} at byte {}", self.i)) }
    fn word(&mut self, w: &str, v: Json) -> Result<Json, String> { if self.s[self.i..].starts_with(w.as_bytes()) { self.i += w.len(); Ok(v) } else { self.fail("unknown word") } }
    fn value(&mut self) -> Result<Json, String> {
        self.space();
        self.depth += 1;
        if self.depth > 64 { return self.fail("too many levels"); }
        let v = match self.s.get(self.i) {
            None => self.fail("unexpected end"),
            Some(b'n') => self.word("null", Json::Null),
            Some(b't') => self.word("true", Json::Bool(true)),
            Some(b'f') => self.word("false", Json::Bool(false)),
            Some(b'"') => self.string().map(Json::Text),
            Some(b'[') => {
                self.i += 1;
                let mut v = vec![];
                loop {
                    self.space();
                    if v.is_empty() && self.s.get(self.i) == Some(&b']') { self.i += 1; break Ok(Json::List(v)); }
                    v.push(self.value()?);
                    self.space();
                    match self.s.get(self.i) { Some(b',') => self.i += 1, Some(b']') => { self.i += 1; break Ok(Json::List(v)); } _ => break self.fail("expected , or ]") }
                }
            }
            Some(b'{') => {
                self.i += 1;
                let mut v: Vec<(String, Json)> = vec![];
                loop {
                    self.space();
                    match self.s.get(self.i) { Some(b'}') if v.is_empty() => { self.i += 1; break Ok(Json::Object(v)); } Some(b'"') => {} _ => break self.fail("expected a name") }
                    let k = self.string()?;
                    if v.iter().any(|(n, _)| *n == k) { break self.fail(&format!("second entry {k}")); }
                    self.space();
                    if self.s.get(self.i) != Some(&b':') { break self.fail("expected :"); }
                    self.i += 1;
                    let x = self.value()?;
                    v.push((k, x));
                    self.space();
                    match self.s.get(self.i) { Some(b',') => self.i += 1, Some(b'}') => { self.i += 1; break Ok(Json::Object(v)); } _ => break self.fail("expected , or }") }
                }
            }
            Some(_) => {
                let a = self.i;
                while self.i < self.s.len() && matches!(self.s[self.i], b'0'..=b'9' | b'+' | b'-' | b'.' | b'e' | b'E') { self.i += 1; }
                let t = String::from_utf8_lossy(&self.s[a..self.i]).into_owned();
                let man = t.split(['e', 'E']).next().unwrap_or("").trim_start_matches(['-', '+', '0', '.']);
                if man.bytes().filter(|c| c.is_ascii_digit()).count() > 17 && self.long.is_none() { self.long = Some(t); }
                match std::str::from_utf8(&self.s[a..self.i]).ok().and_then(|t| t.parse::<f64>().ok()) { Some(x) if x.is_finite() => Ok(Json::Number(x)), _ => { self.i = a; self.fail("not a value") } }
            }
        };
        self.depth -= 1;
        v
    }
    fn string(&mut self) -> Result<String, String> {
        self.i += 1;
        let mut r = vec![];
        loop {
            match self.s.get(self.i) {
                None => return self.fail("string without end"),
                Some(b'"') => { self.i += 1; return String::from_utf8(r).map_err(|e| e.to_string()); }
                Some(b'\\') => {
                    self.i += 1;
                    let c = match self.s.get(self.i) {
                        Some(b'n') => '\n', Some(b't') => '\t', Some(b'r') => '\r', Some(b'b') => '\u{8}', Some(b'f') => '\u{c}',
                        Some(&c @ (b'"' | b'\\' | b'/')) => c as char,
                        Some(b'u') => {
                            let h = self.s.get(self.i + 1..self.i + 5).and_then(|h| std::str::from_utf8(h).ok()).and_then(|h| u32::from_str_radix(h, 16).ok()).and_then(char::from_u32);
                            match h { Some(c) => { self.i += 4; c } None => return self.fail("bad \\u escape") }
                        }
                        _ => return self.fail("bad escape"),
                    };
                    self.i += 1;
                    r.extend(c.to_string().bytes());
                }
                Some(&c) => { r.push(c); self.i += 1; }
            }
        }
    }
}
