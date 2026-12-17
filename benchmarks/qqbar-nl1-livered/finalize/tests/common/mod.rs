//! Shared LABELLED TEST FIXTURES.
//!
//! Nothing here is physics or producer output:
//! * role packets are hash-derived decimals (as in qqlive-core's tests) or constructed decimals for an algebra test;
//! * lower records are SYNTHETIC `qqlive-lower/1` records: chosen decimals in the bound frame (the frame texts must be
//!   the bound producer texts or intake refuses them), with every T entry derived EXACTLY from BN and UV and BN[-3]
//!   set to the public identity, and an issue that labels the record as a synthetic fixture.
//! The only real inputs are the event lines tests/data/{A,B,C}.nl1 (the published qqlive-core test events).
#![allow(dead_code)]
use numerica::domains::rational::Rational;
use qqlive_core::packet::{Status, render_packet};
use qqlive_core::util::{parse_decimal_strict, render_decimal, sha_hex};
use qqlive_finalize::frozen::*;
use serde_json::{Value, json};

pub type Q = Rational;
pub const FIXTURE_METHOD: &str = "TEST FIXTURE: decimals derived from a hash of the event and role or chosen for an algebra test, not physics";
pub const SYNTHETIC_ISSUE: &str = "LABELLED SYNTHETIC TEST FIXTURE: chosen decimals in the qqlive-lower/1 frame; not producer output, not physics";
pub const ROLES: [&str; 8] = ["crossline8", "mixed8", "penta4", "q11", "q36", "topline8", "topside6", "triangle6"];
pub const EVENTS: [&str; 3] = ["A", "B", "C"];

pub fn data(name: &str) -> String {
    std::fs::read_to_string(format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}
pub fn line(e: &str) -> String {
    data(&format!("{e}.nl1"))
}
pub fn to_text(v: &Value) -> String {
    serde_json::to_string(v).unwrap()
}
pub fn q(s: &str) -> Q {
    parse_decimal_strict(s).unwrap().0
}
/// exact decimal string of a rational with a power-of-ten-compatible denominator (asserts exactness)
pub fn d(x: &Q) -> String {
    if x.is_zero() {
        return "0".into();
    }
    let (s, v) = render_decimal(x, 80, 0);
    assert_eq!(&v, x, "not exactly representable in 80 digits");
    s
}
/// upward decimal rendering for uncertainties
pub fn du(x: &Q) -> String {
    if x.is_zero() { "0".into() } else { render_decimal(x, 6, 1).0 }
}
pub fn esha(l: &str) -> String {
    sha_hex(l.as_bytes())
}
fn digits(s: &str) -> Vec<u32> {
    sha_hex(s.as_bytes()).chars().map(|c| c.to_digit(16).unwrap()).collect()
}

pub type Coeffs = [[Option<String>; 4]; 5];

/// deterministic signed coefficients from sha256(event_sha:role) (hash-derived, not physics)
pub fn hash_coeffs(event_sha: &str, role: &str) -> Coeffs {
    let g = digits(&format!("{event_sha}:{role}"));
    let mut c: Coeffs = Default::default();
    for k in 0..5 {
        let b = &g[k * 12..k * 12 + 12];
        let sgn = |x: u32| if x % 2 == 1 { "-" } else { "" };
        c[k][0] = Some(format!("{}{}.{}{}{}{}e{}", sgn(b[0]), b[1] % 9 + 1, b[2] % 10, b[3] % 10, b[4] % 10, b[5] % 10, k as i64 - 12));
        c[k][1] = Some(format!("{}{}.{}{}{}e{}", sgn(b[6]), b[7] % 9 + 1, b[8] % 10, b[9] % 10, b[10] % 10, k as i64 - 13));
        c[k][2] = Some(format!("{}e-17", b[11] % 7 + 1));
        c[k][3] = Some(format!("{}e-18", b[11] % 5 + 1));
    }
    c
}

pub fn packet(l: &str, role: &str, c: &Coeffs, status: Status) -> String {
    render_packet(&esha(l), role, FIXTURE_METHOD, status, &[], c).unwrap()
}

/// eight hash-derived fixture packets for an event (roles in ROLES order; together the 87 contract IDs)
pub fn hash_packets(l: &str) -> Vec<String> {
    ROLES.iter().map(|r| packet(l, r, &hash_coeffs(&esha(l), r), Status::Diagnostic)).collect()
}

pub fn refs(v: &[String]) -> Vec<&str> {
    v.iter().map(String::as_str).collect()
}

/// tuple helpers on lower JSON
pub fn tup(v: &Value) -> [Option<Q>; 4] {
    let a = v.as_array().unwrap();
    std::array::from_fn(|i| a[i].as_str().map(q))
}
pub fn set_tup(v: &mut Value, x: [Option<Q>; 4]) {
    *v = Value::Array(
        x.iter()
            .enumerate()
            .map(|(i, o)| o.as_ref().map(|y| Value::String(if i < 2 { d(y) } else { du(y) })).unwrap_or(Value::Null))
            .collect(),
    );
}

/// re-derive T_l = BN - UV_l, T_l_n_h = -UV_lh, T_total = T_l + T_l_n_h exactly (errors: sums)
pub fn rederive_t(v: &mut Value) {
    for k in 0..5 {
        let bn = tup(&v["bn_ir"]["values"][k]);
        let ul = tup(&v["uv_addition"]["n_l"][k]);
        let uh = tup(&v["uv_addition"]["n_l_n_h"][k]);
        let add = |a: &Option<Q>, b: &Option<Q>| a.as_ref().zip(b.as_ref()).map(|(x, y)| x + y);
        let neg = |a: &Option<Q>| a.as_ref().map(|x| -x.clone());
        let tl: [Option<Q>; 4] = [add(&bn[0], &neg(&ul[0])), add(&bn[1], &neg(&ul[1])), add(&bn[2], &ul[2]), add(&bn[3], &ul[3])];
        let th: [Option<Q>; 4] = [neg(&uh[0]), neg(&uh[1]), uh[2].clone(), uh[3].clone()];
        let tt: [Option<Q>; 4] = std::array::from_fn(|i| add(&tl[i], &th[i]));
        set_tup(&mut v["bare_pole_prediction"]["T_l"][k], tl);
        set_tup(&mut v["bare_pole_prediction"]["T_l_n_h"][k], th);
        set_tup(&mut v["bare_pole_prediction"]["T_total"][k], tt);
    }
}

fn c4(re: &str, im: &str, er: &str, ei: &str) -> Value {
    json!([re, im, er, ei])
}

/// LABELLED SYNTHETIC `qqlive-lower/1` record for an event line (fully populated, relation-exact).
pub fn synthetic_lower(l: &str) -> Value {
    let sha = esha(l);
    let g = digits(&format!("{sha}:synthetic-lower"));
    let m = |i: usize| g[i] % 9 + 1;
    let bb = q(&format!("{}.{}{}e-4", m(0), g[1], g[2]));
    let a = qqlive_finalize::q::loop_factor_q();
    let bn3 = render_decimal(&(&(&(&a * &a) * &bb) * &Q::new(-4, 3)), 40, 0).0;
    let conv: serde_json::Map<String, Value> = CONVENTIONS
        .iter()
        .map(|(k, t)| (k.to_string(), json!(t)))
        .chain([("masses_GeV".to_string(), json!({"mH": MASSES_GEV[0].1, "mt": MASSES_GEV[1].1}))])
        .collect();
    let data: serde_json::Map<String, Value> = QQLIVE_LOWER_DATA_SHA256.iter().map(|(k, h)| (k.to_string(), json!(h))).collect();
    let ser = |f: &dyn Fn(usize) -> Value| Value::Array((0..5).map(f).collect());
    let mut v = json!({
        "schema": QQLIVE_LOWER_SCHEMA,
        "event_sha256": sha,
        "role": "lower",
        "status": "diagnostic",
        "method": QQLIVE_LOWER_METHOD,
        "issues": [SYNTHETIC_ISSUE],
        "conventions": conv,
        "born": {"2<B|B>": c4(&d(&bb), "0", "3e-18", "3e-18"), "2<B|D B>": c4(&format!("{}.5e-4", m(3)), "6e-21", "3e-18", "3e-18"),
            "D": BORN_D, "loop_factor_(16pi^2)^-1": BORN_LOOP_FACTOR_TEXT},
        "one_loop_projections_bare_2<B|X>": {
            "gauge_G": (0..4).map(|k| c4(&format!("-{}.25e-{}", m(4 + k), 5 - k.min(1)), &format!("{}.5e-6", m(8 + k)), "1e-18", "1e-18")).collect::<Vec<_>>(),
            "heavy_H_n_h": (0..4).map(|k| c4(&format!("{}.75e-6", m(12 + k)), "0", "8e-16", "8e-16")).collect::<Vec<_>>(),
            "orders": [-2, 1]},
        "bare_pole_prediction": {"definition": DEF_T, "T_total": [], "T_l": [], "T_l_n_h": []},
        "uv_addition": {"scheme": UV_SCHEME, "loop_factor": serde_json::from_str::<Value>("0.006332573977646111").unwrap(),
            "n_l": ser(&|k| if k == 0 { c4("0", "0", "0", "0") } else { c4(&format!("{}.125e-{}", m(16 + k), 8 - k.min(2)), &format!("-{}.5e-8", m(20 + k)), "1.4e-20", "1.4e-20") }),
            "n_l_n_h": ser(&|k| if k < 2 { c4("0", "0", "0", "0") } else { c4(&format!("-{}.5e-8", m(24 + k)), "0", "1.4e-17", "1.4e-17") })},
        "bn_ir": {"definition": DEF_BN, "values": ser(&|k| match k {
            0 => c4("0", "0", "0", "0"),
            1 => c4(&bn3, "0", "1.4e-21", "1.4e-21"),
            _ => c4(&format!("-{}.375e-8", m(28 + k)), &format!("{}.25e-7", m(32 + k)), "7.2e-21", "7.2e-21"),
        })},
        "one_loop_square_n_l1": {"definition": DEF_SQ,
            "bare": ser(&|k| if k == 0 { json!(["0", "0"]) } else { json!([format!("{}.5e-7", m(36 + k)), "4.5e-21"]) }),
            "uv_renormalized": ser(&|k| if k < 2 { json!(["0", "0"]) } else { json!([format!("-{}.25e-7", m(40 + k)), "1.1e-20"]) })},
        "hard_cross_finite": {"definition": DEF_CROSS, "value": [format!("-{}.0625e-7", m(46)), "2.3e-19"]},
        "uncertainties": {"max_realization_chart_offset_rel": "3e-16", "model": UNC_MODEL, "transport_verified_digits": 10},
        "provenance": {"package": QQLIVE_LOWER_PACKAGE, "data_sha256": data,
            "projection_master_order_sha256": QQLIVE_LOWER_BANK_ORDERED_KEYS_SHA256,
            "elementary": {"package": QQLIVE_LOWER_ELEMENTARY_PACKAGE, "schema": QQLIVE_LOWER_ELEMENTARY_SCHEMA,
                "bank_ordered_keys_sha256": QQLIVE_LOWER_BANK_ORDERED_KEYS_SHA256,
                "columns_0_10_key_binding_sha256": QQLIVE_LOWER_COLUMNS_KEY_BINDING_SHA256,
                "supply_object_sha256": sha_hex(format!("{sha}:synthetic-supply").as_bytes()),
                "columns": QQLIVE_LOWER_ELEMENTARY_COLUMNS, "orders": QQLIVE_LOWER_ELEMENTARY_ORDERS},
            "heavy_route": QQLIVE_LOWER_HEAVY_ROUTES[0], "transport_verified_digits": 10},
    });
    for t in ["T_total", "T_l", "T_l_n_h"] {
        v["bare_pole_prediction"][t] = json!([[], [], [], [], []]);
    }
    rederive_t(&mut v);
    v
}
pub fn synthetic_text(l: &str) -> String {
    to_text(&synthetic_lower(l))
}

/// eight packets whose Re/Im sum equals `target[k]` exactly at the given orders (crossline8 absorbs the
/// difference); mixed8 optionally replaced by explicit coefficients
pub fn packets_with_total(l: &str, target: &[[Option<Q>; 2]; 5], mixed8: Option<Coeffs>) -> Vec<String> {
    let sha = esha(l);
    let mut cs: Vec<(String, Coeffs)> = ROLES.iter().map(|r| (r.to_string(), hash_coeffs(&sha, r))).collect();
    if let Some(m) = mixed8 {
        cs[1].1 = m;
    }
    for k in 0..5 {
        for p in 0..2 {
            if let Some(t) = &target[k][p] {
                let mut s = Q::new(0, 1);
                for (r, c) in cs.iter() {
                    if r != "crossline8" {
                        s = &s + &q(c[k][p].as_ref().unwrap());
                    }
                }
                cs[0].1[k][p] = Some(d(&(t - &s)));
            }
        }
    }
    cs.iter().map(|(r, c)| packet(l, r, c, Status::Diagnostic)).collect()
}

/// target = T_total of a lower JSON at the poles (eps^-4..-1)
pub fn t_total_target(v: &Value) -> [[Option<Q>; 2]; 5] {
    std::array::from_fn(|k| {
        if k == 4 {
            return [None, None];
        }
        let t = tup(&v["bare_pole_prediction"]["T_total"][k]);
        [t[0].clone(), t[1].clone()]
    })
}

/// set a JSON path (numeric components index arrays)
pub fn set(v: &mut Value, path: &[&str], x: Value) {
    let mut c = v;
    for p in &path[..path.len() - 1] {
        c = if let Ok(i) = p.parse::<usize>() { &mut c[i] } else { &mut c[*p] };
    }
    let last = path[path.len() - 1];
    if let Ok(i) = last.parse::<usize>() { c[i] = x } else { c[last] = x }
}
