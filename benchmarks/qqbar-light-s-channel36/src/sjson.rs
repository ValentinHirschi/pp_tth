//! Strict JSON reading: a raw-byte scan that rejects duplicate object keys (after unescaping) at any
//! nesting depth, then the ordinary serde_json parse (which validates the syntax).
use serde_json::Value;
use std::collections::HashSet;

fn read_string(b: &[u8], mut i: usize) -> Result<(String, usize), String> {
    // b[i] == '"'
    i += 1;
    let mut out: Vec<u16> = vec![];
    let mut bytes: Vec<u8> = vec![];
    let flush = |bytes: &mut Vec<u8>, out: &mut Vec<u16>| -> Result<(), String> {
        if !bytes.is_empty() {
            let s = std::str::from_utf8(bytes).map_err(|_| "invalid utf8 in string".to_string())?;
            out.extend(s.encode_utf16());
            bytes.clear();
        }
        Ok(())
    };
    while i < b.len() {
        match b[i] {
            b'"' => {
                flush(&mut bytes, &mut out)?;
                return Ok((String::from_utf16(&out).map_err(|_| "invalid utf16 escape")?, i + 1));
            }
            b'\\' => {
                flush(&mut bytes, &mut out)?;
                let c = *b.get(i + 1).ok_or("truncated escape")?;
                i += 2;
                match c {
                    b'"' => out.push('"' as u16),
                    b'\\' => out.push('\\' as u16),
                    b'/' => out.push('/' as u16),
                    b'b' => out.push(8),
                    b'f' => out.push(12),
                    b'n' => out.push(10),
                    b'r' => out.push(13),
                    b't' => out.push(9),
                    b'u' => {
                        let h = std::str::from_utf8(b.get(i..i + 4).ok_or("truncated \\u")?).map_err(|_| "bad \\u")?;
                        out.push(u16::from_str_radix(h, 16).map_err(|_| "bad \\u")?);
                        i += 4;
                    }
                    _ => return Err("invalid escape".into()),
                }
            }
            c => {
                bytes.push(c);
                i += 1;
            }
        }
    }
    Err("unterminated string".into())
}

/// Reject duplicate keys anywhere in the document.
pub fn check_no_duplicate_keys(b: &[u8]) -> Result<(), String> {
    enum Fr {
        Obj(HashSet<String>, bool), // keys, expecting key
        Arr,
    }
    let mut st: Vec<Fr> = vec![];
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'{' => {
                st.push(Fr::Obj(HashSet::new(), true));
                i += 1;
            }
            b'[' => {
                st.push(Fr::Arr);
                i += 1;
            }
            b'}' | b']' => {
                st.pop();
                i += 1;
            }
            b',' => {
                if let Some(Fr::Obj(_, e)) = st.last_mut() {
                    *e = true;
                }
                i += 1;
            }
            b'"' => {
                let (s, j) = read_string(b, i)?;
                if let Some(Fr::Obj(keys, e)) = st.last_mut() {
                    if *e {
                        if !keys.insert(s.clone()) {
                            return Err(format!("duplicate key {s:?}"));
                        }
                        *e = false;
                    }
                }
                i = j;
            }
            _ => i += 1,
        }
    }
    Ok(())
}

pub fn parse_strict(b: &[u8]) -> Result<Value, String> {
    check_no_duplicate_keys(b)?;
    serde_json::from_slice(b).map_err(|e| format!("json: {e}"))
}

/// canonical compact, sorted keys, ASCII-only (non-ASCII escaped as \uXXXX)
pub fn canonical(v: &Value) -> String {
    fn sorted(v: &Value) -> Value {
        match v {
            Value::Object(m) => {
                let mut b: std::collections::BTreeMap<String, Value> = std::collections::BTreeMap::new();
                for (k, x) in m {
                    b.insert(k.clone(), sorted(x));
                }
                serde_json::to_value(b).unwrap()
            }
            Value::Array(a) => Value::Array(a.iter().map(sorted).collect()),
            x => x.clone(),
        }
    }
    let s = serde_json::to_string(&sorted(v)).unwrap();
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        if c.is_ascii() {
            o.push(c);
        } else {
            let mut buf = [0u16; 2];
            for u in c.encode_utf16(&mut buf) {
                o.push_str(&format!("\\u{:04x}", u));
            }
        }
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn duplicates() {
        assert!(check_no_duplicate_keys(br#"{"a":1,"b":{"a":2}}"#).is_ok());
        assert!(check_no_duplicate_keys(br#"{"a":1,"a":2}"#).is_err());
        assert!(check_no_duplicate_keys(br#"{"a":1,"a":2}"#).is_err());
        assert!(check_no_duplicate_keys(br#"{"x":[{"k":1},{"k":2}],"y":{"k":"a","k":"b"}}"#).is_err());
        assert!(check_no_duplicate_keys(br#"{"x":["a","a"],"a":"x"}"#).is_ok());
        assert!(check_no_duplicate_keys(br#"{"x\"y":1,"x\"y":2}"#).is_err());
    }
}
