//! Shared record checks of one `qqlive-lower/1` lower-order record (frame and provenance checks are in
//! `crate::qqlower`, which is the only entry).
//!
//! Every object has an exact key set. Schema, role, method, definitions, conventions, scheme and uncertainty
//! model texts are bound (`frozen.rs`), which fixes signs, chart, scale (mu = mt), masses, units and
//! normalisation. The event is bound by its SHA-256. Numbers are exact rationals of the decimal strings.
//! Contradictory records (values inconsistent with T_total = T_l + T_l_n_h, T_l = BN - UV_l, T_l_n_h = -UV_lh, or
//! with the public Becher-Neubert identities BN[-4] = 0 (Re and Im) and BN[-3] = -(4/3) a^2 2<B|B> (checked for the
//! real part only; the imaginary part of BN[-3] is not checked)) are refused. The record's
//! `status` must be `diagnostic`; it is a claim and never adopted as validation.
use crate::frozen::*;
use crate::q::*;
use qqlive_core::util::{parse_decimal_strict, sha_hex};
use serde_json::{Map, Value};

pub const MAX_LOWER_BYTES: usize = 1 << 20;
pub const TOP_KEYS: [&str; 16] = [
    "bare_pole_prediction",
    "bn_ir",
    "born",
    "conventions",
    "event_sha256",
    "hard_cross_finite",
    "issues",
    "method",
    "one_loop_projections_bare_2<B|X>",
    "one_loop_square_n_l1",
    "provenance",
    "role",
    "schema",
    "status",
    "uncertainties",
    "uv_addition",
];
/// relative tolerance for relations the producer evaluates in binary64 (2^-50)
pub fn rel_tol() -> Q {
    qn(1, 1 << 50)
}

/// Parsed lower record.
#[derive(Clone, Debug)]
pub struct Lower {
    pub sha256: String,
    pub event_sha256: String,
    pub status_claim: String,
    /// bound producer frame (always `qqlive-lower/1`)
    pub method_variant: String,
    pub issues: Vec<String>,
    /// 2<B|B> and 2<B|D B> (complex, eps^0)
    pub bb: Cx,
    pub bdb: Cx,
    pub loop_factor: Q,
    /// one-loop projections eps^-2..eps^1 (parsed and reported, not re-used: the lower already combined them)
    pub gauge_g: [Cx; 4],
    pub heavy_h: [Cx; 4],
    pub t_total: Ser,
    pub t_l: Ser,
    pub t_lh: Ser,
    pub uv_l: Ser,
    pub uv_lh: Ser,
    pub bn: Ser,
    pub sq_bare: [R; 5],
    pub sq_ren: [R; 5],
    pub cross: R,
    pub transport_verified_digits: i64,
    pub max_realization_chart_offset_rel: Q,
    /// consistency checks performed (all passed, else Err)
    pub checks: Vec<Value>,
}

/// Escape every non-ASCII character as \uXXXX (UTF-16, surrogate pairs) so the core's ASCII strict parser
/// (duplicate keys, trailing data, depth) can be used. Lossless ONLY for text that already passed `lex_utf8_json`
/// (an unpaired escape introducer before a non-ASCII character would otherwise turn into an escaped backslash);
/// therefore crate-private and only reached through `strict_utf8_json`.
fn ascii_escape(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        if c.is_ascii() {
            o.push(c);
        } else {
            let mut b = [0u16; 2];
            for u in c.encode_utf16(&mut b) {
                o.push_str(&format!("\\u{:04x}", u));
            }
        }
    }
    o
}

/// Lexical check of the ORIGINAL UTF-8 JSON text (before any conversion). Inside a string an escape introducer
/// must be followed by exactly one of `" \ / b f n r t u`, and `\u` by four hex digits; a high-surrogate escape must
/// be immediately followed by a low-surrogate escape, a low surrogate never stands alone; raw control characters
/// (below U+0020) are refused; outside strings only ASCII is allowed. A literal backslash is the pair `\\`, so a
/// pair followed by a raw non-ASCII character is a valid literal backslash plus that character. Errors name byte
/// offsets only (no content). Returns the number of objects and arrays opened in the text (outside strings).
fn lex_utf8_json(s: &str, what: &str) -> Result<usize, String> {
    let b = s.as_bytes();
    let hex4 = |j: usize| -> Option<u32> {
        let h = b.get(j..j + 4)?;
        if h.iter().all(u8::is_ascii_hexdigit) { u32::from_str_radix(std::str::from_utf8(h).ok()?, 16).ok() } else { None }
    };
    let (mut i, mut ins, mut containers) = (0usize, false, 0usize);
    while i < b.len() {
        let c = b[i];
        if !ins {
            if c == b'"' {
                ins = true;
            } else if c == b'{' || c == b'[' {
                containers += 1;
            } else if c >= 0x80 {
                return Err(format!("{what}: strict_utf8: non-ASCII character outside a JSON string at byte {i}"));
            }
            i += 1;
            continue;
        }
        match c {
            b'"' => {
                ins = false;
                i += 1;
            }
            b'\\' => match b.get(i + 1).copied() {
                None => return Err(format!("{what}: strict_utf8: escape introducer at the end of the text (byte {i})")),
                Some(b'"' | b'\\' | b'/' | b'b' | b'f' | b'n' | b'r' | b't') => i += 2,
                Some(b'u') => {
                    let u = hex4(i + 2).ok_or_else(|| format!("{what}: strict_utf8: \\u escape at byte {i} needs exactly four hex digits"))?;
                    if (0xD800..0xDC00).contains(&u) {
                        let low = b.get(i + 6) == Some(&b'\\') && b.get(i + 7) == Some(&b'u') && hex4(i + 8).is_some_and(|w| (0xDC00..0xE000).contains(&w));
                        if !low {
                            return Err(format!("{what}: strict_utf8: high-surrogate escape at byte {i} not followed by a low-surrogate escape"));
                        }
                        i += 12;
                    } else if (0xDC00..0xE000).contains(&u) {
                        return Err(format!("{what}: strict_utf8: lone low-surrogate escape at byte {i}"));
                    } else {
                        i += 6;
                    }
                }
                Some(x) if x >= 0x80 => {
                    return Err(format!("{what}: strict_utf8: unpaired escape introducer followed by a non-ASCII character at byte {i} (a literal backslash is written as an escaped pair)"));
                }
                Some(_) => return Err(format!("{what}: strict_utf8: invalid escape at byte {i}")),
            },
            c if c < 0x20 => return Err(format!("{what}: strict_utf8: raw control character in a JSON string at byte {i} (must be escaped)")),
            _ => i += 1,
        }
    }
    if ins {
        return Err(format!("{what}: strict_utf8: unterminated JSON string"));
    }
    Ok(containers)
}

/// objects and arrays in a parsed value
fn containers(v: &Value) -> usize {
    match v {
        Value::Object(m) => 1 + m.values().map(containers).sum::<usize>(),
        Value::Array(a) => 1 + a.iter().map(containers).sum::<usize>(),
        _ => 0,
    }
}

/// Strict, lossless JSON intake of UTF-8 text. Order: (1) lexical check of the original text (`lex_utf8_json`);
/// (2) full JSON syntax validation of the original text; only then (3) ASCII conversion and the core strict parser
/// (duplicate keys after escape decoding, depth, number tokens, trailing data); (4) the converted value must equal
/// the value of the original text, else Err. Never alters a string. Wire types are kept: with serde_json's
/// `arbitrary_precision` an object whose sole key is serde_json's private number token would be turned into a
/// number by the parser, so (after the duplicate-key check of step 3) the number of objects and arrays in the parsed
/// value must equal the number opened in the text; otherwise the text is refused before its value is used (an object
/// is never read as an integer).
pub fn strict_utf8_json(body: &str, what: &str) -> Result<Value, String> {
    let opened = lex_utf8_json(body, what)?;
    let original: Value = serde_json::from_str(body).map_err(|e| format!("{what}: strict_utf8: invalid JSON before ASCII conversion: {e}"))?;
    let v = qqlive_core::strict::parse(ascii_escape(body).as_bytes()).map_err(|e| format!("{what}: {e}"))?;
    if containers(&original) != opened || containers(&v) != opened {
        return Err(format!("{what}: strict_utf8: a JSON object or array was not kept as such by the parser (wire type changed; refused)"));
    }
    if v != original {
        return Err(format!("{what}: strict_utf8: ASCII conversion is not lossless (refused)"));
    }
    Ok(v)
}

fn obj<'a>(v: &'a Value, what: &str, keys: &[&str]) -> Result<&'a Map<String, Value>, String> {
    let o = v.as_object().ok_or_else(|| format!("lower: {what} must be an object"))?;
    let mut got: Vec<&str> = o.keys().map(|k| k.as_str()).collect();
    got.sort();
    let mut want: Vec<&str> = keys.to_vec();
    want.sort();
    if got != want {
        let extra: Vec<&&str> = got.iter().filter(|k| !want.contains(k)).collect();
        let missing: Vec<&&str> = want.iter().filter(|k| !got.contains(k)).collect();
        return Err(format!("lower: {what}: key set mismatch (extra {extra:?}, missing {missing:?})"));
    }
    Ok(o)
}

fn text<'a>(o: &'a Map<String, Value>, k: &str, what: &str) -> Result<&'a str, String> {
    o.get(k).and_then(Value::as_str).ok_or_else(|| format!("lower: {what}.{k} must be a string"))
}

fn bind(o: &Map<String, Value>, k: &str, what: &str, want: &str) -> Result<(), String> {
    if text(o, k, what)? != want {
        return Err(format!("lower: {what}.{k} differs from the bound qqlive-lower/1 text"));
    }
    Ok(())
}

/// decimal string -> exact rational; errors must be unsigned and >= 0
fn num(v: &Value, label: &str, is_err: bool) -> Result<Option<Q>, String> {
    match v {
        Value::Null => Ok(None),
        Value::String(s) => {
            let (q, _) = parse_decimal_strict(s).map_err(|e| format!("lower: {label}: {e}"))?;
            if is_err && (s.starts_with('-') || q.is_negative()) {
                return Err(format!("lower: {label}: signed or negative uncertainty"));
            }
            Ok(Some(q))
        }
        _ => Err(format!("lower: {label}: must be a decimal string or null (no bare numbers)")),
    }
}

/// [Re, Im, errRe, errIm]
fn tuple(v: &Value, label: &str) -> Result<Cx, String> {
    let a = v.as_array().ok_or_else(|| format!("lower: {label}: tuple must be an array"))?;
    if a.len() != 4 {
        return Err(format!("lower: {label}: tuple must have exactly 4 entries [Re, Im, errRe, errIm]"));
    }
    let re = num(&a[0], &format!("{label}.re"), false)?;
    let im = num(&a[1], &format!("{label}.im"), false)?;
    let er = num(&a[2], &format!("{label}.err_re"), true)?;
    let ei = num(&a[3], &format!("{label}.err_im"), true)?;
    match (re, im) {
        (None, None) => {
            if er.is_some() || ei.is_some() {
                return Err(format!("lower: {label}: unavailable value with an uncertainty"));
            }
            Ok(Cx { re: R::missing(&format!("{label}.re")), im: R::missing(&format!("{label}.im")) })
        }
        (Some(re), Some(im)) => Ok(Cx {
            re: R::known(re, er, &format!("{label}.err_re")),
            im: R::known(im, ei, &format!("{label}.err_im")),
        }),
        _ => Err(format!("lower: {label}: Re and Im must be both available or both null")),
    }
}

/// [value, err]
fn pair(v: &Value, label: &str) -> Result<R, String> {
    let a = v.as_array().ok_or_else(|| format!("lower: {label}: pair must be an array"))?;
    if a.len() != 2 {
        return Err(format!("lower: {label}: pair must have exactly 2 entries [value, err]"));
    }
    let x = num(&a[0], label, false)?;
    let e = num(&a[1], &format!("{label}.err"), true)?;
    match x {
        None => {
            if e.is_some() {
                return Err(format!("lower: {label}: unavailable value with an uncertainty"));
            }
            Ok(R::missing(label))
        }
        Some(x) => Ok(R::known(x, e, &format!("{label}.err"))),
    }
}

fn arr<'a>(v: &'a Value, n: usize, label: &str) -> Result<&'a Vec<Value>, String> {
    let a = v.as_array().ok_or_else(|| format!("lower: {label}: must be an array"))?;
    if a.len() != n {
        return Err(format!("lower: {label}: must have exactly {n} entries"));
    }
    Ok(a)
}

fn ser5(v: &Value, label: &str) -> Result<Ser, String> {
    let a = arr(v, 5, label)?;
    let mut out: Vec<Cx> = Vec::new();
    for (k, x) in a.iter().enumerate() {
        out.push(tuple(x, &format!("{label}[{}]", order_label(k)))?);
    }
    Ok(out.try_into().map_err(|_| "ser5")?)
}

fn pairs5(v: &Value, label: &str) -> Result<[R; 5], String> {
    let a = arr(v, 5, label)?;
    let mut out: Vec<R> = Vec::new();
    for (k, x) in a.iter().enumerate() {
        out.push(pair(x, &format!("{label}[{}]", order_label(k)))?);
    }
    Ok(out.try_into().map_err(|_| "pairs5")?)
}

fn one_loop4(v: &Value, label: &str) -> Result<[Cx; 4], String> {
    let a = arr(v, 4, label)?;
    let mut out: Vec<Cx> = Vec::new();
    for (k, x) in a.iter().enumerate() {
        out.push(tuple(x, &format!("{label}[eps^{}]", k as i32 - 2))?);
    }
    Ok(out.try_into().map_err(|_| "one_loop4")?)
}

/// relation lhs == sum(terms) with the binary64 emission tolerance; null pattern must match exactly
fn relation(name: &str, k: usize, lhs: &R, terms: &[R], checks: &mut Vec<Value>) -> Result<(), String> {
    let all = terms.iter().all(|t| t.avail());
    if lhs.avail() != all {
        return Err(format!(
            "lower: contradictory record: {name} at {}: availability of the left side ({}) differs from that of its terms ({})",
            order_label(k),
            lhs.avail(),
            all
        ));
    }
    if !all {
        return Ok(());
    }
    let mut s = qz();
    let mut mag = lhs.v.as_ref().unwrap().abs();
    for t in terms {
        let x = t.v.as_ref().unwrap();
        s = &s + x;
        mag = &mag + &x.abs();
    }
    let d = lhs.v.as_ref().unwrap() - &s;
    let tol = &mag * &rel_tol();
    if !le_abs(&d, &tol) {
        return Err(format!("lower: contradictory record: {name} at {} violated by {} (tolerance {})", order_label(k), short(&d), short(&tol)));
    }
    checks.push(serde_json::json!({"relation": name, "order": order_label(k), "abs_dev": short(&d.abs()), "tol": short(&tol)}));
    Ok(())
}

/// Parse a `qqlive-lower/1` record (shared part) and bind it to an event hash. Called by `crate::qqlower` after its
/// frame and provenance checks; not public on purpose (use `qqlower::check_untrusted_offline` or a fresh path).
pub(crate) fn parse_lower_record(text_in: &str, event_sha256: &str) -> Result<Lower, String> {
    if text_in.len() > MAX_LOWER_BYTES {
        return Err("lower: record larger than 1 MiB".into());
    }
    if text_in.contains('\r') {
        return Err("lower: CR not allowed".into());
    }
    let sha256 = sha_hex(text_in.as_bytes());
    let body = text_in.strip_suffix('\n').unwrap_or(text_in);
    let v = strict_utf8_json(body, "lower")?;
    let top = obj(&v, "record", &TOP_KEYS)?;
    bind(top, "schema", "record", QQLIVE_LOWER_SCHEMA)?;
    bind(top, "role", "record", "lower")?;
    let method_text = text(top, "method", "record")?;
    if method_text != QQLIVE_LOWER_METHOD {
        return Err("lower: record.method is not the bound qqlive-lower/1 producer text (no pattern or prefix match)".into());
    }
    let method_variant = QQLIVE_LOWER_VARIANT.to_string();
    let ev = text(top, "event_sha256", "record")?;
    if ev != event_sha256 {
        return Err(format!("lower: wrong event (record {ev} vs event {event_sha256})"));
    }
    let status_claim = text(top, "status", "record")?.to_string();
    if status_claim != "diagnostic" {
        return Err("lower: qqlive-lower/1 status must be \"diagnostic\" (the producer never validates; a self-declared validation is refused)".into());
    }
    let mut issues = Vec::new();
    for x in top.get("issues").and_then(Value::as_array).ok_or("lower: issues must be an array")? {
        let s = x.as_str().ok_or("lower: issues must be strings")?;
        if s.trim().is_empty() || issues.iter().any(|i: &String| i == s) {
            return Err("lower: issues must be non-blank and distinct".into());
        }
        issues.push(s.to_string());
    }
    // conventions: chart, scale, units, scheme, projection, flavour, masses
    let mut ck: Vec<&str> = CONVENTIONS.iter().map(|(k, _)| *k).collect();
    ck.push("masses_GeV");
    let conv = obj(&top["conventions"], "conventions", &ck)?;
    for (k, want) in CONVENTIONS.iter() {
        bind(conv, k, "conventions", want)?;
    }
    let mk: Vec<&str> = MASSES_GEV.iter().map(|(k, _)| *k).collect();
    let masses = obj(&conv["masses_GeV"], "conventions.masses_GeV", &mk)?;
    for (k, want) in MASSES_GEV.iter() {
        bind(masses, k, "conventions.masses_GeV", want)?;
    }
    // born
    let born = obj(&top["born"], "born", &["2<B|B>", "2<B|D B>", "D", "loop_factor_(16pi^2)^-1"])?;
    bind(born, "D", "born", BORN_D)?;
    let bb = tuple(&born["2<B|B>"], "lower.born.2<B|B>")?;
    let bdb = tuple(&born["2<B|D B>"], "lower.born.2<B|D B>")?;
    if !bb.avail() || !bdb.avail() {
        return Err("lower: Born projections must be available".into());
    }
    if text(born, "loop_factor_(16pi^2)^-1", "born")? != BORN_LOOP_FACTOR_TEXT {
        return Err("lower: born.loop_factor_(16pi^2)^-1 differs from the bound producer rendering".into());
    }
    let loop_factor = num(&born["loop_factor_(16pi^2)^-1"], "lower.born.loop_factor", false)?.ok_or("lower: loop factor null")?;
    // uv
    let uv = obj(&top["uv_addition"], "uv_addition", &["loop_factor", "n_l", "n_l_n_h", "scheme"])?;
    bind(uv, "scheme", "uv_addition", UV_SCHEME)?;
    let uv_lf = match &uv["loop_factor"] {
        Value::Number(n) => {
            let (q, _) = parse_decimal_strict(&n.to_string()).map_err(|e| format!("lower: uv_addition.loop_factor: {e}"))?;
            q
        }
        _ => return Err("lower: uv_addition.loop_factor must be a JSON number (qqlive-lower/1 frame)".into()),
    };
    if uv_lf != loop_factor {
        return Err("lower: contradictory record: uv_addition.loop_factor differs from born loop factor".into());
    }
    let a = loop_factor_q();
    let dev = (&loop_factor - &a).abs();
    if !(dev <= &a * &qn(1, 1_000_000_000_000_000)) {
        return Err(format!("lower: loop factor {} is not 1/(16 pi^2) within 1e-15 relative (scale or normalisation mismatch)", short(&loop_factor)));
    }
    let uv_l = ser5(&uv["n_l"], "lower.uv_addition.n_l")?;
    let uv_lh = ser5(&uv["n_l_n_h"], "lower.uv_addition.n_l_n_h")?;
    // one-loop projections
    let ol = obj(&top["one_loop_projections_bare_2<B|X>"], "one_loop_projections_bare_2<B|X>", &["gauge_G", "heavy_H_n_h", "orders"])?;
    let ord = ol["orders"].as_array().ok_or("lower: orders must be an array")?;
    if ord.len() != 2 || ord[0].to_string() != "-2" || ord[1].to_string() != "1" {
        return Err("lower: one-loop orders must be [-2,1]".into());
    }
    let gauge_g = one_loop4(&ol["gauge_G"], "lower.one_loop.gauge_G")?;
    let heavy_h = one_loop4(&ol["heavy_H_n_h"], "lower.one_loop.heavy_H_n_h")?;
    // poles, BN, squares, cross
    let bp = obj(&top["bare_pole_prediction"], "bare_pole_prediction", &["T_l", "T_l_n_h", "T_total", "definition"])?;
    bind(bp, "definition", "bare_pole_prediction", DEF_T)?;
    let t_total = ser5(&bp["T_total"], "lower.T_total")?;
    let t_l = ser5(&bp["T_l"], "lower.T_l")?;
    let t_lh = ser5(&bp["T_l_n_h"], "lower.T_l_n_h")?;
    let bno = obj(&top["bn_ir"], "bn_ir", &["definition", "values"])?;
    bind(bno, "definition", "bn_ir", DEF_BN)?;
    let bn = ser5(&bno["values"], "lower.bn_ir")?;
    let sqo = obj(&top["one_loop_square_n_l1"], "one_loop_square_n_l1", &["bare", "definition", "uv_renormalized"])?;
    bind(sqo, "definition", "one_loop_square_n_l1", DEF_SQ)?;
    let sq_bare = pairs5(&sqo["bare"], "lower.square.bare")?;
    let sq_ren = pairs5(&sqo["uv_renormalized"], "lower.square.uv_renormalized")?;
    let cro = obj(&top["hard_cross_finite"], "hard_cross_finite", &["definition", "value"])?;
    bind(cro, "definition", "hard_cross_finite", DEF_CROSS)?;
    let cross = pair(&cro["value"], "lower.hard_cross")?;
    let un = obj(&top["uncertainties"], "uncertainties", &["max_realization_chart_offset_rel", "model", "transport_verified_digits"])?;
    bind(un, "model", "uncertainties", UNC_MODEL)?;
    let max_realization_chart_offset_rel =
        num(&un["max_realization_chart_offset_rel"], "lower.uncertainties.max_realization_chart_offset_rel", true)?.ok_or("lower: chart offset null")?;
    let transport_verified_digits = un["transport_verified_digits"]
        .as_i64()
        .filter(|d| (0..=40).contains(d) && un["transport_verified_digits"].to_string() == d.to_string())
        .ok_or("lower: transport_verified_digits must be an integer 0..40")?;

    // ---- contradictions
    let mut checks = Vec::new();
    // Born: 2<B|B> is a norm: real positive, Im within its error
    let bbre = bb.re.v.as_ref().unwrap();
    if bbre.is_negative() || bbre.is_zero() {
        return Err("lower: contradictory record: Re 2<B|B> must be positive".into());
    }
    let bbim = bb.im.v.as_ref().unwrap();
    match &bb.im.e {
        Some(e) if le_abs(bbim, e) => {}
        _ => return Err("lower: contradictory record: Im 2<B|B> exceeds its stated uncertainty (a norm is real)".into()),
    }
    for k in 0..5 {
        for part in 0..2 {
            let p = |s: &Ser| if part == 0 { s[k].re.clone() } else { s[k].im.clone() };
            let nm = |n: &str| format!("{n} ({})", if part == 0 { "Re" } else { "Im" });
            relation(&nm("T_total = T_l + T_l_n_h"), k, &p(&t_total), &[p(&t_l), p(&t_lh)], &mut checks)?;
            relation(&nm("T_l = BN - UV_l"), k, &p(&t_l), &[p(&bn), p(&uv_l).neg()], &mut checks)?;
            relation(&nm("T_l_n_h = -UV_lh"), k, &p(&t_lh), &[p(&uv_lh).neg()], &mut checks)?;
        }
    }
    // public Becher-Neubert identities of the n_l light poles
    for (part, c) in [(0, &bn[0].re), (1, &bn[0].im)] {
        let x = c.v.as_ref().ok_or("lower: contradictory record: BN eps^-4 unavailable")?;
        let e = c.e.clone().unwrap_or_else(qz);
        if !le_abs(x, &e) {
            return Err(format!("lower: contradictory record: BN eps^-4 ({}) must vanish for the n_l part", if part == 0 { "Re" } else { "Im" }));
        }
    }
    let expect = &(&(&a * &a) * bbre) * &qn(-4, 3);
    let got = bn[1].re.v.as_ref().ok_or("lower: contradictory record: BN eps^-3 unavailable")?;
    let tol = &(&expect.abs() * &qn(1, 1_000_000_000_000)) + &bn[1].re.e.clone().unwrap_or_else(qz);
    let d = got - &expect;
    if !le_abs(&d, &tol) {
        return Err(format!(
            "lower: contradictory record: BN eps^-3 = {} differs from the public identity -(4/3) a^2 2<B|B> = {} (normalisation, scale or beta0 mismatch)",
            short(got),
            short(&expect)
        ));
    }
    checks.push(serde_json::json!({"relation": "BN[-3] = -3 beta0_l Gamma0' a^2 2<B|B>/16 = -(4/3) a^2 2<B|B>", "abs_dev": short(&d.abs()), "tol": short(&tol)}));
    Ok(Lower {
        sha256,
        event_sha256: ev.to_string(),
        status_claim,
        method_variant,
        issues,
        bb,
        bdb,
        loop_factor,
        gauge_g,
        heavy_h,
        t_total,
        t_l,
        t_lh,
        uv_l,
        uv_lh,
        bn,
        sq_bare,
        sq_ren,
        cross,
        transport_verified_digits,
        max_realization_chart_offset_rel,
        checks,
    })
}

impl Lower {
    /// availability map of every coefficient (true = value present)
    pub fn availability(&self) -> Value {
        let s5 = |s: &Ser| Value::Array(s.iter().map(|c| Value::Bool(c.avail())).collect());
        let p5 = |s: &[R; 5]| Value::Array(s.iter().map(|c| Value::Bool(c.avail())).collect());
        let o4 = |s: &[Cx; 4]| Value::Array(s.iter().map(|c| Value::Bool(c.avail())).collect());
        serde_json::json!({
            "T_total": s5(&self.t_total), "T_l": s5(&self.t_l), "T_l_n_h": s5(&self.t_lh),
            "uv_n_l": s5(&self.uv_l), "uv_n_l_n_h": s5(&self.uv_lh), "bn_ir": s5(&self.bn),
            "square_bare": p5(&self.sq_bare), "square_uv_renormalized": p5(&self.sq_ren),
            "hard_cross": self.cross.avail(), "gauge_G_eps-2..1": o4(&self.gauge_g), "heavy_H_n_h_eps-2..1": o4(&self.heavy_h)
        })
    }
    /// labels of every unavailable (null) value or error cell; empty for a fully populated record
    pub fn null_cells(&self) -> Vec<String> {
        let mut out = Vec::new();
        let mut r = |name: &str, x: &R| {
            if !x.avail() {
                out.push(format!("{name}: value"));
            } else if x.e.is_none() {
                out.push(format!("{name}: error"));
            }
        };
        for (n, s) in [("T_total", &self.t_total), ("T_l", &self.t_l), ("T_l_n_h", &self.t_lh), ("uv_n_l", &self.uv_l), ("uv_n_l_n_h", &self.uv_lh), ("bn_ir", &self.bn)] {
            for (k, c) in s.iter().enumerate() {
                r(&format!("{n}[{}].re", order_label(k)), &c.re);
                r(&format!("{n}[{}].im", order_label(k)), &c.im);
            }
        }
        for (n, s) in [("square_bare", &self.sq_bare), ("square_uv_renormalized", &self.sq_ren)] {
            for (k, c) in s.iter().enumerate() {
                r(&format!("{n}[{}]", order_label(k)), c);
            }
        }
        r("hard_cross", &self.cross);
        for (n, s) in [("gauge_G", &self.gauge_g), ("heavy_H_n_h", &self.heavy_h)] {
            for (k, c) in s.iter().enumerate() {
                r(&format!("{n}[eps^{}].re", k as i32 - 2), &c.re);
                r(&format!("{n}[eps^{}].im", k as i32 - 2), &c.im);
            }
        }
        for (n, c) in [("2<B|B>", &self.bb), ("2<B|D B>", &self.bdb)] {
            r(&format!("{n}.re"), &c.re);
            r(&format!("{n}.im"), &c.im);
        }
        out
    }
    /// strict full mode: every value and every error present (no null), else Err naming the cells
    pub fn require_full(&self) -> Result<(), String> {
        let n = self.null_cells();
        if n.is_empty() {
            Ok(())
        } else {
            Err(format!("lower: strict full mode: {} unavailable cells (no zero filling): {}", n.len(), n.join(", ")))
        }
    }
    pub fn fully_populated(&self) -> bool {
        let s = |x: &Ser| x.iter().all(|c| c.avail());
        s(&self.t_total)
            && s(&self.t_l)
            && s(&self.t_lh)
            && s(&self.uv_l)
            && s(&self.uv_lh)
            && s(&self.bn)
            && self.sq_bare.iter().all(|c| c.avail())
            && self.sq_ren.iter().all(|c| c.avail())
            && self.cross.avail()
            && self.gauge_g.iter().all(|c| c.avail())
            && self.heavy_h.iter().all(|c| c.avail())
    }
}
