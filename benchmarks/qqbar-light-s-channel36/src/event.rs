//! Physical event normalization (schema qqbar-light-s-channel36/event/1) and fail-closed guards.
//! Raw files are turned into normalized events only by `normalize` with every declaration explicit;
//! normalized events are re-read strictly (duplicate/unknown/missing keys rejected, binding re-hashed)
//! and re-validated before any evaluation. All checks are exact (rational arithmetic).
use crate::alg::{parse_q, q, qq};
use crate::kin::{det4, Event};
use crate::sjson::{canonical, parse_strict};
use serde_json::{json, Value};
use symbolica::prelude::*;

pub const SCHEMA: &str = "qqbar-light-s-channel36/event/1";
pub const CHANNEL: &str = "qqbar->ttH";
pub const UNITS: &str = "GeV";
pub const ROLES: [&str; 5] = ["q", "qbar", "t", "tbar", "H"];
/// exact tolerances (rational): on-shell |p^2-m^2|/s, conservation max|dp_mu|/sqrt(s), denominators d_k/s
pub fn tol_onshell() -> Rational {
    qq(1, 1_000_000_000_000)
}
pub fn tol_cons() -> Rational {
    qq(1, 1_000_000_000_000)
}
pub fn conventions() -> Value {
    json!({
        "observable": "2<B|M_G> summed over the 16 four-dimensional helicities and all colours, unaveraged, per unit n_l, GeV^-2; two_re/two_im = Re/Im of 2<B|M_G>",
        "scheme": "HV, D=4-2eps, Tr 1 = 4, Feynman gauge with ghosts, bare (no counterterms)",
        "couplings": "g_s = 1 and unit Htt vertex |g_Htt| = y_t/sqrt(2) = 1 (a literal y_t = 1 would halve every value)",
        "measure": "raw: (mu^2)^eps/(16 pi^2) d^Dk/(i pi^{D/2}) per loop; exp: raw x e^{2 gamma_E eps} overall",
        "branch": "(-s-i0)^{-2eps} = s^{-2eps} e^{+2 pi i eps}, s > 0",
        "averaging": "none (summed)",
        "parity": "observable is parity even (no gamma5); handedness is recorded, never used"
    })
}

pub fn gerr(code: &str, msg: impl std::fmt::Display) -> String {
    format!("GUARD[{code}]: {msg}")
}
pub fn exit_code(err: &str) -> i32 {
    let codes = [
        ("shape", 10), ("channel", 11), ("units", 12), ("roles", 13), ("mass", 14), ("energy", 15), ("threshold", 16), ("onshell", 17),
        ("conservation", 18), ("denominator", 19), ("physical", 20), ("chart", 21), ("dupkey", 22), ("unknownkey", 23), ("scale", 24),
        ("binding", 25), ("input", 26), ("pin", 27), ("args", 28), ("schema", 29), ("verify", 30),
    ];
    for (c, n) in codes {
        if err.starts_with(&format!("GUARD[{c}]")) {
            return n;
        }
    }
    2
}

/// exact rational from a JSON value: numbers are binary64 read exactly ("binary64-exact"), strings are
/// exact decimals ("decimal-exact") or exact p/q fractions ("rational-exact")
fn num_q(v: &Value, what: &str) -> Result<(Rational, &'static str), String> {
    match v {
        Value::String(s) => {
            let l = s.to_ascii_lowercase();
            if l.contains("nan") || l.contains("inf") {
                return Err(gerr("shape", format!("{what}: non-finite {s:?}")));
            }
            let enc = if s.contains('/') { "rational-exact" } else { "decimal-exact" };
            Ok((parse_q(s).map_err(|e| gerr("shape", format!("{what}: {e}")))?, enc))
        }
        Value::Number(n) => {
            let f = n.as_f64().ok_or_else(|| gerr("shape", format!("{what}: number")))?;
            if !f.is_finite() {
                return Err(gerr("shape", format!("{what}: non-finite")));
            }
            Ok((Rational::try_from(f).map_err(|_| gerr("shape", format!("{what}: f64->Q")))?, "binary64-exact"))
        }
        _ => Err(gerr("shape", format!("{what}: not a number"))),
    }
}
/// the binary64 value nearest to x (ties to even), exactly as a rational; None if not finite
pub fn nearest_binary64(x: &Rational) -> Option<Rational> {
    let f = x.to_f64();
    if !f.is_finite() {
        return None;
    }
    let mut best: Option<(Rational, Rational, f64)> = None;
    for c in [f.next_down(), f, f.next_up()] {
        if !c.is_finite() {
            continue;
        }
        let cq = Rational::try_from(c).ok()?;
        let d = (x.clone() - &cq).abs();
        let better = match &best {
            None => true,
            Some((_, bd, bc)) => d < *bd || (d == *bd && c.to_bits() % 2 == 0 && bc.to_bits() % 2 == 1),
        };
        if better {
            best = Some((cq, d, c));
        }
    }
    best.map(|b| b.0)
}
/// how the declared chart unit m_t relates to the file's top mass: "exact" (equal rationals) or
/// "binary64-nearest" (the file mass is a binary64 number and is the binary64 nearest to the unit).
/// Anything else is a silent unit or mass change and is refused.
pub fn chart_unit_rule(unit: &Rational, mt: &Rational, file_mt_is_binary64: bool) -> Result<&'static str, String> {
    if unit == mt {
        return Ok("exact");
    }
    if file_mt_is_binary64 && nearest_binary64(unit).as_ref() == Some(mt) {
        return Ok("binary64-nearest");
    }
    Err(gerr("chart", format!("chart unit m_t {} is neither equal to the file's m_t {} nor (for a binary64 file mass) rounds to it", qs(unit), qs(mt))))
}
fn qs(x: &Rational) -> String {
    format!("{}", x)
}
fn mdot(a: &[Rational; 4], b: &[Rational; 4]) -> Rational {
    a[0].clone() * &b[0] - &(a[1].clone() * &b[1]) - &(a[2].clone() * &b[2]) - &(a[3].clone() * &b[3])
}

/// scale token: "mt2" = (m_t used, exact)^2 (momenta: file mass; chart: declared unit); otherwise an exact positive literal in GeV^2
pub fn scale_from_token(tok: &str, mt: &Rational) -> Result<(String, Rational), String> {
    if tok == "mt2" {
        return Ok(("mt2".into(), mt.clone() * mt));
    }
    let x = parse_q(tok).map_err(|e| gerr("scale", format!("mu2 literal {tok:?}: {e}")))?;
    if !(x > Rational::zero()) {
        return Err(gerr("scale", format!("mu2 must be > 0: {tok}")));
    }
    Ok(("literal".into(), x))
}

pub struct NormArgs {
    pub name: String,
    pub channel: String,
    pub units: String,
    pub roles: Vec<String>,
    pub mt_key: String,
    pub mh_key: String,
    pub momenta_key: Option<String>,
    pub chart: Option<(String, String)>, // (chart key, exact decimal m_t that must round-trip to the file mass)
    pub scales: Vec<(String, String)>,    // (label, token)
}

/// raw file -> normalized event (all declarations explicit; every guard applied exactly once before
/// anything is written). Returns the normalized JSON, the validated event and its validation record.
pub fn normalize(raw: &[u8], raw_name: &str, a: &NormArgs) -> Result<(Value, Event, Value), String> {
    let v = parse_strict(raw).map_err(|e| if e.starts_with("duplicate") { gerr("dupkey", e) } else { gerr("shape", e) })?;
    if a.channel != CHANNEL {
        return Err(gerr("channel", format!("declared channel {:?} unsupported (only {CHANNEL})", a.channel)));
    }
    if a.units != UNITS {
        return Err(gerr("units", format!("declared units {:?} unsupported (only {UNITS}; no automatic conversion)", a.units)));
    }
    if a.roles.iter().map(|s| s.as_str()).collect::<Vec<_>>() != ROLES {
        return Err(gerr("roles", format!("declared roles {:?} != {:?}", a.roles, ROLES)));
    }
    if a.scales.is_empty() {
        return Err(gerr("scale", "no --mu2 given (no implicit scale)"));
    }
    let (mt, enc_mt) = num_q(v.get(&a.mt_key).ok_or_else(|| gerr("mass", format!("missing {}", a.mt_key)))?, "m_t")?;
    let (mh, enc_mh) = num_q(v.get(&a.mh_key).ok_or_else(|| gerr("mass", format!("missing {}", a.mh_key)))?, "m_H")?;
    let mut encs = vec![enc_mt, enc_mh];
    let declared: Vec<Value> = ["mu2_authors_GeV2", "mu2_GeV2", "mu_GeV"].iter().filter_map(|k| v.get(*k).map(|x| json!({"key": k, "value": x}))).collect();
    let mut out = json!({
        "schema": SCHEMA, "name": a.name, "channel": a.channel, "units": a.units, "roles": a.roles,
        "mt_GeV": qs(&mt), "mh_GeV": qs(&mh), "scales": Value::Null, "conventions": conventions(),
        "raw_source": {"basename": raw_name, "sha256": crate::phys::sha_hex(raw), "mt_key": a.mt_key, "mh_key": a.mh_key,
            "declared_scales_in_raw_file_not_used_automatically": declared},
    });
    if let Some((ck, cmt)) = &a.chart {
        let ch = v.get(ck).ok_or_else(|| gerr("chart", format!("missing {ck}")))?;
        let (h, _) = num_q(ch.get("h").ok_or_else(|| gerr("chart", "missing h"))?, "h")?;
        let inv = ch.get("s_t13_t14_t23_t24").and_then(|x| x.as_array()).ok_or_else(|| gerr("chart", "missing s_t13_t14_t23_t24"))?;
        if inv.len() != 5 {
            return Err(gerr("chart", "chart needs 5 invariants"));
        }
        let c: Vec<Rational> = inv.iter().map(|x| num_q(x, "chart").map(|y| y.0)).collect::<Result<_, _>>()?;
        if cmt.contains('/') || cmt.to_ascii_lowercase().contains('e') {
            return Err(gerr("chart", format!("--chart KEY UNIT_MT: the unit must be a plain exact decimal, got {cmt:?}")));
        }
        let um = parse_q(cmt).map_err(|e| gerr("chart", format!("--chart unit {cmt:?}: {e}")))?;
        let rule = chart_unit_rule(&um, &mt, enc_mt == "binary64-exact")?;
        // h unit^2 must reproduce the file's m_H^2 (checked in event_from_norm, relative 1e-12)
        out["input_route"] = json!("exact_chart");
        out["momenta_GeV"] = Value::Null;
        out["chart"] = json!({"key": ck, "unit_mt_GeV": qs(&um), "unit_rule": rule, "h": qs(&h), "s_t13_t14_t23_t24": c.iter().map(qs).collect::<Vec<_>>(),
            "note": "exact chart read from the raw file (not derived from its momenta); m_t = declared exact decimal unit; m_H^2 = h unit^2; mt_GeV/mh_GeV keep the file values for provenance"});
        encs.push("decimal-exact");
    } else {
        let mk = a.momenta_key.clone().ok_or_else(|| gerr("args", "--momenta-key required for the momenta route"))?;
        let mom = v.get(&mk).and_then(|x| x.as_array()).ok_or_else(|| gerr("shape", format!("missing {mk}")))?;
        if mom.len() != 5 {
            return Err(gerr("shape", format!("expected 5 momenta, got {}", mom.len())));
        }
        let mut p = vec![];
        for m in mom {
            let arr = m.as_array().ok_or_else(|| gerr("shape", "momentum not an array"))?;
            if arr.len() != 4 {
                return Err(gerr("shape", "momentum needs 4 components"));
            }
            let mut row = vec![];
            for x in arr {
                let (r, e) = num_q(x, "momentum")?;
                encs.push(e);
                row.push(qs(&r));
            }
            p.push(row);
        }
        out["input_route"] = json!("momenta");
        out["momenta_GeV"] = json!(p);
        out["chart"] = Value::Null;
    }
    // "mt2" means (m_t actually used)^2: the file mass (momenta route) or the declared chart unit (chart route)
    let mt_scale = match &a.chart { Some((_, cmt)) => parse_q(cmt).map_err(|e| gerr("chart", e))?, None => mt.clone() };
    let mut labels = std::collections::BTreeSet::new();
    let mut scales = vec![];
    for (l, t) in &a.scales {
        if l.is_empty() || !labels.insert(l.clone()) || l.contains('|') {
            return Err(gerr("scale", format!("scale label {l:?} empty, duplicated or contains '|'")));
        }
        let (rule, x) = scale_from_token(t, &mt_scale)?;
        scales.push(json!({"label": l, "rule": rule, "token": t, "mu2_GeV2": qs(&x)}));
    }
    out["scales"] = json!(scales);
    encs.sort();
    encs.dedup();
    out["raw_source"]["number_encoding"] = json!(encs.join("+"));
    // build the event to run every guard before anything is written
    let ev = event_from_norm(&out)?;
    let val = validate(&ev)?;
    out["handedness"] = val["handedness"].clone();
    out["event_binding_sha256"] = json!(binding(&out));
    Ok((out, ev, val))
}

pub fn binding(norm: &Value) -> String {
    let mut x = norm.clone();
    x.as_object_mut().unwrap().remove("event_binding_sha256");
    crate::phys::sha_hex(canonical(&x).as_bytes())
}

const KEYS: [&str; 15] = [
    "schema", "name", "channel", "units", "roles", "mt_GeV", "mh_GeV", "scales", "conventions", "raw_source", "input_route", "momenta_GeV", "chart", "handedness", "event_binding_sha256",
];

/// strict read of a normalized event file; validates exactly once and returns the validation record
pub fn read_normalized(bytes: &[u8]) -> Result<(Value, Event, Value), String> {
    let v = parse_strict(bytes).map_err(|e| if e.starts_with("duplicate") { gerr("dupkey", e) } else { gerr("shape", e) })?;
    let o = v.as_object().ok_or_else(|| gerr("schema", "not an object"))?;
    for k in o.keys() {
        if !KEYS.contains(&k.as_str()) {
            return Err(gerr("unknownkey", format!("unknown key {k:?}")));
        }
    }
    for k in KEYS {
        if !o.contains_key(k) {
            return Err(gerr("schema", format!("missing key {k:?} (no implicit defaults)")));
        }
    }
    if v["schema"] != json!(SCHEMA) {
        return Err(gerr("schema", format!("schema {} != {SCHEMA}", v["schema"])));
    }
    if v["conventions"] != conventions() {
        return Err(gerr("schema", "conventions block differs from this executable's conventions"));
    }
    if v["event_binding_sha256"].as_str() != Some(binding(&v).as_str()) {
        return Err(gerr("binding", "event_binding_sha256 does not match the canonical content"));
    }
    let ev = event_from_norm(&v)?;
    let val = validate(&ev)?;
    if val["handedness"] != v["handedness"] {
        return Err(gerr("binding", "recorded handedness differs from recomputed handedness"));
    }
    Ok((v, ev, val))
}

fn sq(v: &Value, what: &str) -> Result<Rational, String> {
    let s = v.as_str().ok_or_else(|| gerr("shape", format!("{what}: exact string required")))?;
    if s.to_ascii_lowercase().contains("nan") || s.to_ascii_lowercase().contains("inf") {
        return Err(gerr("shape", format!("{what}: non-finite")));
    }
    parse_q(s).map_err(|e| gerr("shape", format!("{what}: {e}")))
}

pub fn event_from_norm(v: &Value) -> Result<Event, String> {
    if v["channel"] != json!(CHANNEL) {
        return Err(gerr("channel", format!("channel {} unsupported", v["channel"])));
    }
    if v["units"] != json!(UNITS) {
        return Err(gerr("units", format!("units {} unsupported (no automatic conversion)", v["units"])));
    }
    if v["roles"] != json!(ROLES) {
        return Err(gerr("roles", format!("roles {} != {:?}", v["roles"], ROLES)));
    }
    let name = v["name"].as_str().filter(|s| !s.is_empty()).ok_or_else(|| gerr("schema", "name"))?.to_string();
    let mt = sq(&v["mt_GeV"], "mt_GeV")?;
    let mh = sq(&v["mh_GeV"], "mh_GeV")?;
    if !(mt > Rational::zero()) || !(mh > Rational::zero()) {
        return Err(gerr("mass", "non-positive mass"));
    }
    let route = v["input_route"].as_str().unwrap_or("");
    let (p, d, mt_eff, route) = match route {
        "momenta" => {
            if !v["chart"].is_null() {
                return Err(gerr("schema", "momenta route must have chart null"));
            }
            let mom = v["momenta_GeV"].as_array().ok_or_else(|| gerr("shape", "momenta_GeV"))?;
            if mom.len() != 5 {
                return Err(gerr("shape", format!("expected 5 momenta, got {}", mom.len())));
            }
            let mut p = vec![];
            for m in mom {
                let a = m.as_array().filter(|a| a.len() == 4).ok_or_else(|| gerr("shape", "momentum needs 4 components"))?;
                let c: Vec<Rational> = a.iter().map(|x| sq(x, "momentum")).collect::<Result<_, _>>()?;
                p.push([c[0].clone(), c[1].clone(), c[2].clone(), c[3].clone()]);
            }
            let mut d: [[Rational; 5]; 5] = Default::default();
            for i in 0..5 {
                for j in 0..5 {
                    d[i][j] = mdot(&p[i], &p[j]);
                }
            }
            (Some(p), d, mt.clone(), "momenta")
        }
        "exact_chart" => {
            if !v["momenta_GeV"].is_null() {
                return Err(gerr("schema", "chart route must have momenta null"));
            }
            let ch = &v["chart"];
            let um = sq(&ch["unit_mt_GeV"], "unit_mt_GeV")?;
            let h = sq(&ch["h"], "h")?;
            let inv = ch["s_t13_t14_t23_t24"].as_array().filter(|a| a.len() == 5).ok_or_else(|| gerr("chart", "invariants"))?;
            let c: Vec<Rational> = inv.iter().map(|x| sq(x, "chart")).collect::<Result<_, _>>()?;
            // the chart unit must be the file's top mass under the recorded rule, and h must reproduce the
            // file's Higgs mass: no silent unit or mass rescaling
            // binary64-nearest needs a binary64 file mass: the value must be dyadic-representable AND the recorded
            // number encoding must include binary64-exact (a decimal-string mass never qualifies via normalize)
            let enc_b64 = v["raw_source"]["number_encoding"].as_str().map(|e| e.split('+').any(|x| x == "binary64-exact")).unwrap_or(false);
            let dyadic = enc_b64 && Rational::try_from(mt.to_f64()).map(|x| x == mt).unwrap_or(false);
            let rule = chart_unit_rule(&um, &mt, dyadic)?;
            if ch["unit_rule"] != json!(rule) {
                return Err(gerr("chart", format!("recorded unit_rule {} != recomputed {rule}", ch["unit_rule"])));
            }
            let hm = (h.clone() * &um * &um - &(mh.clone() * &mh)).abs() / &(mh.clone() * &mh);
            if hm > tol_onshell() {
                return Err(gerr("chart", format!("h unit^2 differs from mh_GeV^2 by {:e} (relative) > 1e-12", hm.to_f64())));
            }
            let m2 = um.clone() * &um;
            let (s, t13, t14, t23, t24) = (c[0].clone() * &m2, c[1].clone() * &m2, c[2].clone() * &m2, c[3].clone() * &m2, c[4].clone() * &m2);
            let mh2 = h * &m2;
            let half = qq(1, 2);
            let z = Rational::zero();
            let d12 = s.clone() * &half;
            let d13 = (m2.clone() - &t13) * &half;
            let d14 = (m2.clone() - &t14) * &half;
            let d23 = (m2.clone() - &t23) * &half;
            let d24 = (m2.clone() - &t24) * &half;
            let d15 = d12.clone() - &d13 - &d14;
            let d25 = d12.clone() - &d23 - &d24;
            let d34 = (mh2.clone() - &s - &(m2.clone() * &q(2)) + &((d13.clone() + &d23) * &q(2)) + &((d14.clone() + &d24) * &q(2))) * &half;
            let d35 = d13.clone() + &d23 - &m2 - &d34;
            let d45 = d14.clone() + &d24 - &m2 - &d34;
            let d = [
                [z.clone(), d12.clone(), d13.clone(), d14.clone(), d15.clone()],
                [d12, z.clone(), d23.clone(), d24.clone(), d25.clone()],
                [d13, d23, m2.clone(), d34.clone(), d35.clone()],
                [d14, d24, d34, m2.clone(), d45.clone()],
                [d15, d25, d35, d45, mh2],
            ];
            (None, d, um, "exact_chart")
        }
        _ => return Err(gerr("schema", format!("input_route {route:?}"))),
    };
    let sc = v["scales"].as_array().filter(|a| !a.is_empty()).ok_or_else(|| gerr("scale", "scales must be a non-empty list (no implicit scale)"))?;
    let mut scales = vec![];
    let mut seen = std::collections::BTreeSet::new();
    for s in sc {
        let o = s.as_object().ok_or_else(|| gerr("scale", "scale entry"))?;
        let mut ks: Vec<&String> = o.keys().collect();
        ks.sort();
        if ks != ["label", "mu2_GeV2", "rule", "token"] {
            return Err(gerr("scale", format!("scale keys {ks:?}")));
        }
        let l = s["label"].as_str().filter(|x| !x.is_empty() && !x.contains('|')).ok_or_else(|| gerr("scale", "label"))?.to_string();
        if !seen.insert(l.clone()) {
            return Err(gerr("scale", format!("duplicate scale label {l}")));
        }
        let tok = s["token"].as_str().ok_or_else(|| gerr("scale", "token"))?;
        let (rule, x) = scale_from_token(tok, &mt_eff)?;
        if s["rule"] != json!(rule) || sq(&s["mu2_GeV2"], "mu2")? != x {
            return Err(gerr("scale", format!("scale {l}: rule/value inconsistent with token {tok} (no automatic scale change)")));
        }
        scales.push((l, rule, x));
    }
    // in the chart route the physical masses are the chart's (m_t = unit, m_H^2 = h unit^2)
    let mh_eff = if route == "exact_chart" { None } else { Some(mh.clone()) };
    Ok(Event { name, mt: mt_eff, mh: mh.clone(), mh2: mh_eff.map(|x| x.clone() * &x).unwrap_or_else(|| d[4][4].clone()), p, d, route: route.into(), scales })
}

fn gram(d: &[[Rational; 5]; 5], idx: &[usize]) -> Rational {
    let n = idx.len();
    // exact determinant by fraction-free elimination over Q
    let mut m: Vec<Vec<Rational>> = idx.iter().map(|&i| idx.iter().map(|&j| d[i][j].clone()).collect()).collect();
    let mut det = q(1);
    for c in 0..n {
        let piv = (c..n).find(|&r| !m[r][c].is_zero());
        let Some(r) = piv else { return Rational::zero() };
        if r != c {
            m.swap(r, c);
            det = -det;
        }
        det = det * &m[c][c];
        for r2 in c + 1..n {
            if m[r2][c].is_zero() {
                continue;
            }
            let f = m[r2][c].clone() / &m[c][c];
            for k in c..n {
                let t = m[c][k].clone() * &f;
                m[r2][k] = m[r2][k].clone() - &t;
            }
        }
    }
    det
}

fn rf(x: &Rational) -> f64 {
    x.to_f64()
}

/// fail-closed validation in fixed order; returns exact residuals and handedness
pub fn validate(ev: &Event) -> Result<Value, String> {
    let m2 = ev.mt.clone() * &ev.mt;
    let h2 = ev.mh2.clone();
    let d = &ev.d;
    let mut res = serde_json::Map::new();
    // energies (momenta route): every leg E > 0, checked before anything that could mask it
    if let Some(p) = &ev.p {
        for (i, pi) in p.iter().enumerate() {
            if !(pi[0] > Rational::zero()) {
                return Err(gerr("energy", format!("leg {} ({}) has non-positive energy", i + 1, ROLES[i])));
            }
        }
    }
    // threshold on the incoming invariant
    let s = d[0][0].clone() + &d[1][1] + &(d[0][1].clone() * &q(2));
    let thr2 = if ev.route == "exact_chart" {
        // (2 m_t + m_H)^2 with m_H^2 = h2: compare s > 4 m_t^2 + h2 + 4 m_t sqrt(h2) <=> (s - 4mt^2 - h2)^2 > 16 mt^2 h2 and s - 4mt^2 - h2 > 0
        None
    } else {
        let t = ev.mt.clone() * &q(2) + &ev.mh;
        Some(t.clone() * &t)
    };
    let above = match &thr2 {
        Some(t) => s > *t,
        None => {
            let a = s.clone() - &(m2.clone() * &q(4)) - &h2;
            a > Rational::zero() && a.clone() * &a > m2.clone() * &h2 * &q(16)
        }
    };
    if !above {
        return Err(gerr("threshold", format!("s = {:e} GeV^2 not above the t tbar H threshold", rf(&s))));
    }
    // on-shell
    let onshell = [Rational::zero(), Rational::zero(), m2.clone(), m2.clone(), h2.clone()];
    let mut osr = vec![];
    for i in 0..5 {
        let r = (d[i][i].clone() - &onshell[i]).abs() / &s;
        osr.push(rf(&r));
        if r > tol_onshell() {
            return Err(gerr("onshell", format!("leg {} ({}) off shell: |p^2-m^2|/s = {:e} > 1e-12", i + 1, ROLES[i], rf(&r))));
        }
    }
    res.insert("onshell_abs_residual_over_s".into(), json!(osr));
    // conservation
    if let Some(p) = &ev.p {
        let mut worst = Rational::zero();
        for mu in 0..4 {
            let r = p[0][mu].clone() + &p[1][mu] - &p[2][mu] - &p[3][mu] - &p[4][mu];
            let r2 = r.clone() * &r / &s;
            if r2 > worst {
                worst = r2;
            }
        }
        res.insert("conservation_max_abs_over_sqrt_s".into(), json!(rf(&worst).sqrt()));
        if worst > tol_cons() * &tol_cons() {
            return Err(gerr("conservation", format!("momentum not conserved: max|dp|/sqrt(s) = {:e} > 1e-12", rf(&worst).sqrt())));
        }
        let mut po = [Rational::zero(), Rational::zero(), Rational::zero(), Rational::zero()];
        for mu in 0..4 {
            po[mu] = p[2][mu].clone() + &p[3][mu] + &p[4][mu];
        }
        res.insert("s_out_minus_s_in_rel".into(), json!(rf(&((mdot(&po, &po) - &s) / &s))));
    } else {
        res.insert("conservation_max_abs_over_sqrt_s".into(), json!("exact by construction (chart)"));
    }
    // Born propagator denominators d_k = (p_t + p_H)^2 - m_t^2, (p_tbar + p_H)^2 - m_t^2
    let dk = [
        d[2][2].clone() + &(d[2][4].clone() * &q(2)) + &d[4][4] - &m2,
        d[3][3].clone() + &(d[3][4].clone() * &q(2)) + &d[4][4] - &m2,
    ];
    for (k, x) in dk.iter().enumerate() {
        if !(x.clone() / &s > tol_onshell()) {
            return Err(gerr("denominator", format!("Born denominator d_{k} / s = {:e} not > 1e-12", rf(&(x.clone() / &s)))));
        }
    }
    res.insert("born_denominators_over_s".into(), json!([rf(&(dk[0].clone() / &s)), rf(&(dk[1].clone() / &s))]));
    // physical region: forward cone and Gram sign pattern of a real (1,3) embedding
    let pp = |i: usize| -> Rational { d[i][0].clone() + &d[i][1] }; // p_i . P
    for i in 2..5 {
        let e = pp(i);
        let mi2 = d[i][i].clone();
        if !(e > Rational::zero()) || e.clone() * &e < mi2 * &s || !(d[0][i] > Rational::zero()) || !(d[1][i] > Rational::zero()) {
            return Err(gerr("physical", format!("leg {} ({}) outside the forward cone / below its mass in the CM frame", i + 1, ROLES[i])));
        }
    }
    let mut g2 = vec![];
    let mut g3 = vec![];
    for i in 0..5 {
        for j in i + 1..5 {
            let g = gram(d, &[i, j]);
            if g > Rational::zero() {
                return Err(gerr("physical", format!("Gram(p{},p{}) > 0", i + 1, j + 1)));
            }
            g2.push(rf(&g));
            for k in j + 1..5 {
                let g = gram(d, &[i, j, k]);
                if g < Rational::zero() {
                    return Err(gerr("physical", format!("Gram(p{},p{},p{}) < 0", i + 1, j + 1, k + 1)));
                }
                g3.push(rf(&g));
            }
        }
    }
    let g4 = gram(d, &[0, 1, 2, 3]);
    if g4 > Rational::zero() {
        return Err(gerr("physical", "Gram(p1,p2,p3,p4) > 0: not embeddable in 3+1 Minkowski space"));
    }
    let g5 = gram(d, &[0, 1, 2, 3, 4]);
    if !g5.is_zero() {
        return Err(gerr("physical", "Gram of all five momenta is nonzero: not four-dimensional"));
    }
    res.insert("gram4_p1p2p3p4_over_s4".into(), json!(rf(&(g4.clone() / &(s.clone() * &s * &s * &s)))));
    res.insert("gram2_min_gram3_min".into(), json!([g2.iter().cloned().fold(f64::INFINITY, f64::min), g3.iter().cloned().fold(f64::INFINITY, f64::min)]));
    // handedness (signed orientation) vs parity
    let hand = if let Some(p) = &ev.p {
        let det = det4(&[p[0].clone(), p[1].clone(), p[2].clone(), p[3].clone()]);
        // consistency: Gram4 = -det^2 exactly
        if (det.clone() * &det + &g4).abs() > Rational::zero() {
            return Err(gerr("physical", "Gram4 != -det^2 (internal)"));
        }
        let sg = if det.is_zero() { 0 } else if det.is_negative() { -1 } else { 1 };
        json!({"levi_civita_det_p1p2p3p4_sign": sg, "source": "momenta"})
    } else {
        json!({"levi_civita_det_p1p2p3p4_sign": Value::Null, "source": "unknown: an invariant chart carries no orientation (both parity images share it)"})
    };
    res.insert("handedness".into(), hand);
    res.insert("s_GeV2".into(), json!(rf(&s)));
    res.insert("s_exact".into(), json!(qs(&s)));
    Ok(Value::Object(res))
}
