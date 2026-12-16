//! famid_portable 1.0.0: portable exact HEPKit regression for the M0d83a1568c FamId chart (graphs D3009 and D1314).
//!
//! Replay = Symbolica arithmetic with Rust orchestration. Every scientific operation (rational, polynomial and
//! finite-field arithmetic) uses licensed Symbolica 394f6e16 (Rational, UnivariatePolynomial<Q>, Zp64 with its
//! Ring/Field operations); Rust only parses, indexes, counts, compares and bounds loops. This replay is separate
//! from the historical production of the inputs, which was not HEPKit-only. sha2 and brotli are used only for
//! integrity and compression. Criteria: 00_criteria_freeze.json (original, unchanged) plus the dated corrective
//! log in README.md. In release mode (the CLI) the manifest seal, all decoded file digests and the RR coefficient
//! digest must equal compiled pins, and the immutable context (header, conventions, provenance, probe tuples,
//! chart table, both signed inputs, union header) is compared with compiled values; there is no override. The
//! pins live in this same package, so the package hashes must be verified independently before replay.
//! Data classes are kept apart:
//!   public reference   reference.json (D3009 23 R_r = i P/Q over the 94-vector union header)
//!   shared input       event.json, chart.json, signed.json.br (both Born sidecars)
//!   fresh independent  rr.json.br (548 x 50 RustRed reduction in d), probes.json.br (3 fresh-prime probes)
//! use_authorized is always false. No master values, no physical values, no graph credit.
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::str::FromStr;
use std::sync::Arc;
use symbolica::domains::finite_field::{FiniteFieldCore, ToFiniteField, Zp64};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::{Rational, Q};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::poly::univariate::UnivariatePolynomial;
use symbolica::poly::PolyVariable;
use symbolica::symbol;

pub type Poly = UnivariatePolynomial<Q>;
pub type ZPoly = UnivariatePolynomial<Zp64>;

pub const VERSION: &str = "1.0.0";
pub const FIXTURE_SCHEMA: &str = "famid-portable-fixture/1";
pub const REPORT_SCHEMA: &str = "famid-portable-report/1";
pub const FILES: [&str; 6] = ["event.json", "chart.json", "reference.json", "signed.json.br", "rr.json.br", "probes.json.br"];
pub const N_INDEX: usize = 11;
pub const N_PARENT: usize = 548;
pub const N_D3009: usize = 213;
pub const N_MASTERS: usize = 50;
pub const N_UNION: usize = 94;
pub const N_ACTIVE: usize = 23;
pub const N_ZERO: usize = 71;
pub const N_PROBES: usize = 3;
pub const WORDS_SHA: &str = "980cc5d58613b55b427dcdc016aa4663ea1261368e4d10e8206bdb5f156d67d4";
pub const R_SHA: &str = "b2345cb107e9277df2928c0f8e096757742eb295e18499a3c67b03524dd094d3";
pub const TIER1_EPS: [&str; 4] = ["29/5021", "-43/7027", "31/4099", "-37/6151"];
pub const TIER2_PRIMES: [u64; 4] = [4594003520987741071, 4314968064096925579, 2731971847702155239, 2378558379568255397];
pub const TIER2_EPS: [&str; 2] = ["29/5021", "-43/7027"];
pub const H_FINITE: i64 = 4;
pub const H_PLUS1: i64 = 5;
pub const D3009_ID: &str = "9ef4f27c44433e6adc7fc13bd50c3ae3";
pub const D1314_ID: &str = "f8b31209ce0943154c5e94d31599e8b2";
pub const D3009_POWERS: [i64; 11] = [0, 1, 1, 0, 1, 1, 2, 1, 0, 0, 0];
pub const D1314_POWERS: [i64; 11] = [1, 1, 1, 0, 1, 1, 2, 1, 0, 0, 0];
pub const CHART: &str = "FamId";
pub const CELL: &str = "gg-two_loop_born-0";
pub const FAMILY: &str = "M0d83a1568c";
pub const MOMENTA: [&str; 6] = ["k", "l", "p1", "p2", "t", "tb"];
pub const GRAM_LABELS: [&str; 4] = ["p1", "p2", "t", "tb"];
pub const INVARIANT_NAMES: [&str; 6] = ["mH2", "s12", "t13", "t14", "t23", "t24"];

// ------------------------------------------------------------------ compiled context (corrective log 2026-12-16)
pub const D1314_WORDS_SHA: &str = "2357bec6a44a72f1c13dce14c35cae8de5cb85529b428ce7c8565a8edc1afdcd";
pub const UNION_SHA: &str = "0340d0b967be0ff75fe16a1d30bdbc904c31eb5e6e7547a1a24763325ed667c6";
pub const D1314_SOURCE_SHA: &str = "79bcc4602ad2a36aff4fed284f14261ff2a79a7bd17a326750151de502ca6b49";
pub const D3009_SOURCE_SHA: &str = "f07d67cda75631506733811d7e3c71a3b2324a2ef6520ead18490832640ec075";
pub const RR_PARENT_SHA: &str = "f68fd256dbe7859e93a81da9e20f2eb31c85f06cd26b8d2bc36815448496db0d";
pub const PROBES_PARENT_SHA: &str = "44eab26ae206119f93f3b9ab735903e1a33dda089bc726db6d15231809ed4379";
pub const RUSTRED_REV: &str = "af92d53d7db0a6c53e1b14c98bbce10569c8edd4";
pub const SOLVER: &str = "scaling_pilot_v3";
/// Exact ordered probe tuples (label, prime_index, prime, d), bound before any finite field is constructed.
pub const PROBE_TUPLES: [(&str, i64, i64, &str); 3] = [
    ("fresh-EE-a", 1301, 4611686018427333823, "2719/613"),
    ("fresh-EE-b", 1302, 4611686018427333751, "-3511/829"),
    ("fresh-EE-c", 1303, 4611686018427333731, "5003/1187"),
];
/// FamId line table R1..R11: coefficients over [k,l,p1,p2,t,tb] and mass.
pub const CHART_LINES: [([i64; 6], &str); 11] = [
    ([0, 1, -1, -1, 0, 0], "zero"), ([0, 1, -1, 0, 0, 0], "zero"), ([0, 1, 0, 0, 0, 0], "zero"), ([1, -1, 0, 0, 0, 0], "zero"),
    ([1, 0, 0, 0, 0, 0], "zero"), ([0, 1, -1, -1, 0, 1], "top"), ([0, 1, 0, 0, -1, 0], "top"), ([1, -1, 0, 0, 1, 0], "top"),
    ([1, 0, -1, 0, 0, 0], "zero"), ([1, 0, 0, -1, 0, 0], "zero"), ([1, 0, 0, 0, 0, -1], "zero"),
];
/// Corrected E6 contract: the last-three-zero rule applies to masters only; parent targets may carry negative ISP powers.
pub const N_TARGET_ISP_TAIL: usize = 167;
pub const N_SELECTED_ISP_TAIL: usize = 62;
pub const N_MASTER_TARGET_OVERLAP: usize = 30;
pub const EVENT_UNITS: &str = "top-mass units: m_t = 1 for C_a, R_r, Gram and masters; invariants are binary64 rationals of (GeV^2)/m_t^2";
pub const EVENT_CONVENTIONS: [(&str, &str); 6] = [
    ("dimension", "d = 4 - 2 eps, eps = (4 - d)/2; D_s = D (tHV)"),
    ("family", "integrand sum_a C_a(eps) prod_j rho_j^(-a_j); C_a listed as [eps^0, eps^1, eps^2]; D_s = D = 4 - 2 eps; C_a is the Born interference in top-mass units (Born and numerator with m_t = 1); the stage-1/stage-2 out/requests coefficients equal C_a / binary64(m_t/GeV), i.e. C_a / 173.3"),
    ("gram_formula", "p1.p2 = s12/2, p1.t = (1-t13)/2, p1.tb = (1-t14)/2, p2.t = (1-t23)/2, p2.tb = (1-t24)/2, t.tb = (mH2+2-s12-t13-t14-t23-t24)/2, p1^2 = p2^2 = 0, t^2 = tb^2 = 1"),
    ("kinematic_rounding", "invariants and m_t are binary64 values read as exact rationals; m_t = nearest binary64 to 173.3 GeV"),
    ("phase", "R_r(eps) = i * P_r(eps)/Q_r(eps); P,Q exact rational (a or a/b string) coefficient lists ascending in eps; every Born-triple entry is purely imaginary (a/b*I or 0)"),
    ("reduction", "R_r(eps) = i * num/den (exact Q), coefficient of union master r in S(eps) = sum_a C_a I_a; C_a = exporter Born-projected coefficients (top-mass units)"),
];
pub const EVENT_PUBLIC_SOURCES: [&str; 2] = ["repo:benchmarks/oracle/native_planar/events.json archived.native", "repo:src/exact/point.rs ExactPoint::archived and gram"];
pub const SIGNED_CONVENTION: &str = "original ordered tuples and signs per graph; coefficients are i*q (purely imaginary) or 0, listed as q strings [eps^0, eps^1, eps^2]; overall factor I and the 1/binary64(m_t/GeV) scale per family convention are kept outside the solve";
pub const REF_CLASS_NOTE: &str = "public reference: publicly known historical batch-C D3009 reduction R_r = i P_r/Q_r over the 94-master union header; custody separation only, never blind or independent";
pub const REF_PHASE: &str = "R_r(eps) = i * P_r(eps)/Q_r(eps), P and Q ascending in eps; comparison is on P/Q after dividing the Born coefficient by i";
pub const MANIFEST_TITLE: &str = "M0d83a1568c FamId portable exact regression: D3009 213-word projection of the D1314 548x50 RustRed reduction";
pub const MANIFEST_NOT_INCLUDED: &str = "no master values, no bank digits, no physical values, no graph credit; use_authorized false";
pub const MANIFEST_EXPECTED: [(&str, i64); 12] = [("D3009_words", 213), ("active", 23), ("cells", 27400), ("laurent_H4_max_order", 4),
    ("laurent_H5_order", 5), ("masters", 50), ("parent_targets", 548), ("probe_cell_checks", 82200), ("structural_zero", 71),
    ("tier1_eps", 4), ("tier2_checks", 8), ("union_header", 94)];
/// Provenance sources (label, sha256, class), in order, as recorded by famid_pack.
pub const SOURCES: [(&str, &str, &str); 12] = [
    ("repo:benchmarks/oracle/native_planar/events.json", "e3412ca2d8e98efd17d54cae001f4af49a84226a689115e2333bea05acf498ca", "public"),
    ("repo:src/exact/point.rs (ExactPoint::archived, gram)", "c05182b969c67ff7a1539cd4dd8450d9bd2bea9e8aab5463db087630fcf08d24", "public"),
    ("producer union manifest (chart source, probe d values)", "6b0adcd964c2a6ebb5a3d86c147eb68827e80affcc2bab9875e6afb65e32e34d", "project"),
    ("producer native bind (lines vs props, Gram)", "41b8a106fee82792a921f6e5b5caf196b4a76704f2ef31301fca8b5aa02a3b83", "project"),
    ("historical D3009 FamId family file (lines, convention)", "f07d67cda75631506733811d7e3c71a3b2324a2ef6520ead18490832640ec075", "project"),
    ("historical D3009 graphs metadata", "10f86252c1604d875b58d450c67640688cc4fa3a2f039500f3109ff16124c65e", "project"),
    ("historical D1314 graphs metadata", "90b856fcc2ed063f87c1f57d0599a7073fe8523ea176df1cb942362a7dad793d", "project"),
    ("D3009 reference coefficient manifest (public batch-C reduction)", "4c98993be762d70d6ac132b78f557093e6de55960b3f3872c650fa88cc56088e", "project"),
    ("batch-C union descriptor (leading masters header only)", "7a5f889455ebd920adb997b8de4fb19bcf63e23e6aeaf16e53436d8c8da9f022", "project"),
    ("producer signed Born sidecars (D1314, D3009)", "d80fb08581b9ed101ff614b66b1343f43624cb52dc9cb8aa0d5f53b924a2d2fe", "project"),
    ("RustRed scaling_pilot_v3 FF reduction 548x50", "f68fd256dbe7859e93a81da9e20f2eb31c85f06cd26b8d2bc36815448496db0d", "project"),
    ("RustRed fresh-prime probes 1301-1303", "44eab26ae206119f93f3b9ab735903e1a33dda089bc726db6d15231809ed4379", "project"),
];

// ------------------------------------------------------------------ release input pins (fail closed in release mode)
pub const RELEASE_MANIFEST_CONTENT_SHA: &str = "475b541c1a24cca188a3a9b8231be2e0c8e12665ac692e43f1125ee0413b1dfa";
pub const RELEASE_DECODED_SHA: [(&str, &str); 6] = [
    ("event.json", "c7632118080b63ded489f9f072161739d9ae56ad8217c35c47046b8b14c4f480"),
    ("chart.json", "d0fc3d973196fda87fd1214a1d69e169b5d8620eea882e064d03b96e2901e11d"),
    ("reference.json", "08a29f811b88b024daec72bc5f1d5d98ff16711156dedda706e22a64cefafad8"),
    ("signed.json.br", "9e2c2e7d9bf5f1472d1b57a338d1232020ac267abaf9438abddba1a0e444d949"),
    ("rr.json.br", "439c8ed6602edb268a89d0cdef58e3d3e3aacdce0cea5e9bfb6cf9f6a8b66f10"),
    ("probes.json.br", "c0c8cebb629a345d29f0429ddf1692a235e9379729a9d70d77ddb764f8561665"),
];
pub const RELEASE_RR_COEFF_SHA: &str = "9893547ac27c88ab8dba896cfd4ffe1c607f9587fc59577d5cb210d45c27e70d";
/// Input pins. `Pins::release()` is the only constructor used by the CLI. Tests build re-computed pins for mutated
/// fixtures so that a mutation reaches the deeper semantic layers instead of stopping at integrity.
#[derive(Debug, Clone, PartialEq)]
pub struct Pins { pub manifest_content: String, pub decoded: BTreeMap<String, String>, pub rr_coefficients: String, pub release: bool }
impl Pins {
    pub fn release() -> Pins {
        Pins { manifest_content: RELEASE_MANIFEST_CONTENT_SHA.into(),
            decoded: RELEASE_DECODED_SHA.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect(),
            rr_coefficients: RELEASE_RR_COEFF_SHA.into(), release: true }
    }
}

// ------------------------------------------------------------------ bounds (robust reads; trusted pinned fixtures included)
pub const MAX_MANIFEST_BYTES: u64 = 64 * 1024;
pub const MAX_FILE_BYTES: u64 = 8 * 1024 * 1024;
pub const MAX_DECODED_BYTES: u64 = 24 * 1024 * 1024;
pub const MAX_DIR_ENTRIES: usize = 16;

// ------------------------------------------------------------------ failure layers (frozen exit codes)
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Layer {
    Usage, Integrity, Schema, Event, Chart, Signed, MissingRow, Rr, OutsideBasis, ZeroLeak, MissingActive, Valuation, Tier0,
    Tier1, Tier2, H4, H5, ProbeCells, ModProjection,
}
impl Layer {
    pub fn code(self) -> i32 {
        match self {
            Layer::Usage => 2, Layer::Integrity => 10, Layer::Schema => 20, Layer::Event => 21, Layer::Chart => 22, Layer::Signed => 30,
            Layer::MissingRow => 35, Layer::Rr => 40, Layer::OutsideBasis => 45, Layer::ZeroLeak => 50, Layer::MissingActive => 55,
            Layer::Valuation => 60, Layer::Tier0 => 70, Layer::Tier1 => 71, Layer::Tier2 => 72, Layer::H4 => 73, Layer::H5 => 74,
            Layer::ProbeCells => 80, Layer::ModProjection => 81,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Layer::Usage => "usage_io", Layer::Integrity => "integrity", Layer::Schema => "schema", Layer::Event => "event",
            Layer::Chart => "chart_lines_ids", Layer::Signed => "signed_sidecar", Layer::MissingRow => "missing_row", Layer::Rr => "rr_alias",
            Layer::OutsideBasis => "outside_basis", Layer::ZeroLeak => "structural_zero_leakage", Layer::MissingActive => "missing_active",
            Layer::Valuation => "leading_valuation", Layer::Tier0 => "tier0_exact_Qeps", Layer::Tier1 => "tier1_fixed_eps",
            Layer::Tier2 => "tier2_GFp", Layer::H4 => "laurent_H4_finite", Layer::H5 => "laurent_H5_plus1",
            Layer::ProbeCells => "probe_cells", Layer::ModProjection => "modular_projection",
        }
    }
}
#[derive(Debug, Clone)]
pub struct Fail { pub layer: Layer, pub what: String }
pub fn fail<T>(layer: Layer, what: impl Into<String>) -> Result<T, Fail> { Err(Fail { layer, what: what.into() }) }
fn sch<T>(what: impl Into<String>) -> Result<T, Fail> { fail(Layer::Schema, what) }

// ------------------------------------------------------------------ hashing (sha2 crate)
pub fn sha_hex(b: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(b).iter().map(|x| format!("{x:02x}")).collect()
}
pub fn is_hex64(s: &str) -> bool { s.len() == 64 && s.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c)) }

// ------------------------------------------------------------------ strict JSON (duplicate keys refused at any depth)
// Parser design follows the project's sealed hkc_famid comparator (strict, duplicate-free, opaque non-integer numbers).
#[derive(Debug, Clone, PartialEq)]
pub enum J { Null, Bool(bool), Int(i64), Num(String), Str(String), Arr(Vec<J>), Obj(Vec<(String, J)>) }
struct Parser<'a> { b: &'a [u8], i: usize, depth: usize }
impl<'a> Parser<'a> {
    fn err<T>(&self, m: &str) -> Result<T, Fail> { sch(format!("json @{}: {m}", self.i)) }
    fn ws(&mut self) { while self.i < self.b.len() && matches!(self.b[self.i], b' ' | b'\n' | b'\r' | b'\t') { self.i += 1; } }
    fn value(&mut self) -> Result<J, Fail> {
        self.ws();
        if self.depth > 64 { return self.err("nesting"); }
        match self.b.get(self.i) {
            Some(b'{') => {
                self.i += 1; self.depth += 1;
                let mut v: Vec<(String, J)> = vec![]; let mut seen = BTreeSet::new();
                self.ws();
                if self.b.get(self.i) == Some(&b'}') { self.i += 1; self.depth -= 1; return Ok(J::Obj(v)); }
                loop {
                    self.ws();
                    let k = self.string()?;
                    if !seen.insert(k.clone()) { return self.err(&format!("duplicate key {k:?}")); }
                    self.ws(); if self.b.get(self.i) != Some(&b':') { return self.err("colon"); } self.i += 1;
                    let x = self.value()?; v.push((k, x)); self.ws();
                    match self.b.get(self.i) { Some(b',') => self.i += 1, Some(b'}') => { self.i += 1; break } _ => return self.err("object") }
                }
                self.depth -= 1; Ok(J::Obj(v))
            }
            Some(b'[') => {
                self.i += 1; self.depth += 1; let mut v = vec![]; self.ws();
                if self.b.get(self.i) == Some(&b']') { self.i += 1; self.depth -= 1; return Ok(J::Arr(v)); }
                loop {
                    v.push(self.value()?); self.ws();
                    match self.b.get(self.i) { Some(b',') => self.i += 1, Some(b']') => { self.i += 1; break } _ => return self.err("array") }
                }
                self.depth -= 1; Ok(J::Arr(v))
            }
            Some(b'"') => Ok(J::Str(self.string()?)),
            Some(b't') if self.b[self.i..].starts_with(b"true") => { self.i += 4; Ok(J::Bool(true)) }
            Some(b'f') if self.b[self.i..].starts_with(b"false") => { self.i += 5; Ok(J::Bool(false)) }
            Some(b'n') if self.b[self.i..].starts_with(b"null") => { self.i += 4; Ok(J::Null) }
            Some(c) if *c == b'-' || c.is_ascii_digit() => self.number(),
            _ => self.err("value"),
        }
    }
    fn number(&mut self) -> Result<J, Fail> {
        let s = self.i;
        if self.b[self.i] == b'-' { self.i += 1; }
        let d0 = self.i;
        while self.i < self.b.len() && self.b[self.i].is_ascii_digit() { self.i += 1; }
        if self.i == d0 || (self.i - d0 > 1 && self.b[d0] == b'0') { return self.err("number"); }
        let mut opaque = false;
        if self.b.get(self.i) == Some(&b'.') {
            self.i += 1; let f0 = self.i;
            while self.i < self.b.len() && self.b[self.i].is_ascii_digit() { self.i += 1; }
            if self.i == f0 { return self.err("fraction"); }
            opaque = true;
        }
        if matches!(self.b.get(self.i), Some(b'e' | b'E')) {
            self.i += 1;
            if matches!(self.b.get(self.i), Some(b'+' | b'-')) { self.i += 1; }
            let e0 = self.i;
            while self.i < self.b.len() && self.b[self.i].is_ascii_digit() { self.i += 1; }
            if self.i == e0 { return self.err("exponent"); }
            opaque = true;
        }
        let t = std::str::from_utf8(&self.b[s..self.i]).unwrap().to_string();
        if opaque || t == "-0" { return Ok(J::Num(t)); }
        Ok(t.parse::<i64>().map(J::Int).unwrap_or(J::Num(t)))
    }
    fn hex4(&mut self) -> Result<u32, Fail> {
        let h = self.b.get(self.i..self.i + 4).and_then(|h| std::str::from_utf8(h).ok())
            .filter(|h| h.bytes().all(|x| x.is_ascii_hexdigit())).and_then(|h| u32::from_str_radix(h, 16).ok());
        match h { Some(u) => { self.i += 4; Ok(u) } None => self.err("\\u escape") }
    }
    fn string(&mut self) -> Result<String, Fail> {
        if self.b.get(self.i) != Some(&b'"') { return self.err("string"); }
        self.i += 1; let mut out: Vec<u8> = vec![];
        loop {
            let Some(&c) = self.b.get(self.i) else { return self.err("unterminated string") };
            match c {
                b'"' => { self.i += 1; break }
                0..=0x1f => return self.err("control character in string"),
                b'\\' => {
                    let e = self.b.get(self.i + 1).copied(); self.i += 2;
                    let ch: char = match e {
                        Some(b'"') => '"', Some(b'\\') => '\\', Some(b'/') => '/', Some(b'b') => '\u{8}', Some(b'f') => '\u{c}',
                        Some(b'n') => '\n', Some(b'r') => '\r', Some(b't') => '\t',
                        Some(b'u') => {
                            let u = self.hex4()?;
                            if (0xd800..0xdc00).contains(&u) {
                                if self.b.get(self.i..self.i + 2) != Some(b"\\u") { return self.err("lone surrogate"); }
                                self.i += 2; let l = self.hex4()?;
                                if !(0xdc00..0xe000).contains(&l) { return self.err("bad surrogate pair"); }
                                char::from_u32(0x10000 + ((u - 0xd800) << 10) + (l - 0xdc00)).ok_or(Fail { layer: Layer::Schema, what: "surrogate".into() })?
                            } else {
                                char::from_u32(u).ok_or(Fail { layer: Layer::Schema, what: "lone low surrogate".into() })?
                            }
                        }
                        _ => return self.err("bad escape"),
                    };
                    let mut buf = [0u8; 4]; out.extend_from_slice(ch.encode_utf8(&mut buf).as_bytes());
                }
                _ => { out.push(c); self.i += 1; }
            }
        }
        String::from_utf8(out).or_else(|_| self.err("invalid UTF-8 in string"))
    }
}
pub fn parse_json(b: &[u8], what: &str) -> Result<J, Fail> {
    let mut p = Parser { b, i: 0, depth: 0 };
    let v = p.value().map_err(|f| Fail { layer: f.layer, what: format!("{what}: {}", f.what) })?;
    p.ws();
    if p.i != b.len() { return sch(format!("{what}: trailing bytes after JSON")); }
    Ok(v)
}
/// Decode only the leading member of a JSON object, which must have the given key (used for the union header).
pub fn leading_member(b: &[u8], key: &str) -> Result<J, Fail> {
    let mut p = Parser { b, i: 0, depth: 0 };
    p.ws(); if p.b.get(p.i) != Some(&b'{') { return sch("leading member: object expected"); } p.i += 1; p.depth = 1; p.ws();
    if p.string()? != key { return sch(format!("leading member is not {key:?}")); }
    p.ws(); if p.b.get(p.i) != Some(&b':') { return sch("leading member: colon"); } p.i += 1;
    let v = p.value()?; p.ws();
    if !matches!(p.b.get(p.i), Some(b',') | Some(b'}')) { return sch("leading member: malformed"); }
    Ok(v)
}
/// Python json.dumps(..., separators=(',',':'), ensure_ascii=True[, sort_keys]) byte image.
pub fn compact(v: &J, sort: bool, out: &mut String) {
    match v {
        J::Null => out.push_str("null"), J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
        J::Int(i) => out.push_str(&i.to_string()), J::Num(t) => out.push_str(t),
        J::Str(s) => {
            out.push('"');
            for ch in s.chars() {
                match ch {
                    '"' => out.push_str("\\\""), '\\' => out.push_str("\\\\"), '\n' => out.push_str("\\n"), '\r' => out.push_str("\\r"),
                    '\t' => out.push_str("\\t"), '\u{8}' => out.push_str("\\b"), '\u{c}' => out.push_str("\\f"),
                    c if (c as u32) < 0x20 || (c as u32) > 0x7e => {
                        let mut buf = [0u16; 2];
                        for u in c.encode_utf16(&mut buf) { out.push_str(&format!("\\u{u:04x}")); }
                    }
                    c => out.push(c),
                }
            }
            out.push('"');
        }
        J::Arr(a) => { out.push('['); for (i, x) in a.iter().enumerate() { if i > 0 { out.push(','); } compact(x, sort, out); } out.push(']'); }
        J::Obj(o) => {
            let mut items: Vec<&(String, J)> = o.iter().collect();
            if sort { items.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16())); }
            out.push('{');
            for (i, (k, x)) in items.iter().enumerate() {
                if i > 0 { out.push(','); }
                compact(&J::Str(k.clone()), sort, out); out.push(':'); compact(x, sort, out);
            }
            out.push('}');
        }
    }
}
pub fn compact_string(v: &J, sort: bool) -> String { let mut s = String::new(); compact(v, sort, &mut s); s }
pub fn compact_sha(v: &J, sort: bool) -> String { sha_hex(compact_string(v, sort).as_bytes()) }
/// content_sha256 rule: sha256 of compact sorted ASCII JSON of the object without its content_sha256 member.
pub fn content_seal(v: &J) -> String {
    let mut c = v.clone();
    if let J::Obj(o) = &mut c { o.retain(|(k, _)| k != "content_sha256"); }
    compact_sha(&c, true)
}

pub fn get<'a>(v: &'a J, k: &str, ctx: &str) -> Result<&'a J, Fail> {
    match v {
        J::Obj(o) => o.iter().find(|(a, _)| a == k).map(|(_, x)| x).ok_or(Fail { layer: Layer::Schema, what: format!("{ctx}: missing key {k:?}") }),
        _ => sch(format!("{ctx}: object expected")),
    }
}
pub fn get_mut<'a>(v: &'a mut J, k: &str) -> Option<&'a mut J> {
    match v { J::Obj(o) => o.iter_mut().find(|(a, _)| a == k).map(|(_, x)| x), _ => None }
}
pub fn keys(v: &J) -> Vec<String> { match v { J::Obj(o) => o.iter().map(|(k, _)| k.clone()).collect(), _ => vec![] } }
pub fn arr<'a>(v: &'a J, ctx: &str) -> Result<&'a [J], Fail> { match v { J::Arr(a) => Ok(a), _ => sch(format!("{ctx}: array expected")) } }
pub fn int(v: &J, ctx: &str) -> Result<i64, Fail> { match v { J::Int(i) => Ok(*i), _ => sch(format!("{ctx}: integer expected")) } }
pub fn st<'a>(v: &'a J, ctx: &str) -> Result<&'a str, Fail> { match v { J::Str(s) => Ok(s), _ => sch(format!("{ctx}: string expected")) } }
fn ivec(v: &J, ctx: &str) -> Result<Vec<i64>, Fail> { arr(v, ctx)?.iter().map(|x| int(x, ctx)).collect() }
fn ivec11(v: &J, ctx: &str) -> Result<Vec<i64>, Fail> {
    let w = ivec(v, ctx)?;
    if w.len() != N_INDEX { return sch(format!("{ctx}: {} entries, need {N_INDEX}", w.len())); }
    Ok(w)
}
fn svec<'a>(v: &'a J, ctx: &str) -> Result<Vec<&'a str>, Fail> { arr(v, ctx)?.iter().map(|x| st(x, ctx)).collect() }
fn exact_keys(v: &J, want: &[&str], ctx: &str) -> Result<(), Fail> {
    let have: BTreeSet<String> = keys(v).into_iter().collect();
    let w: BTreeSet<String> = want.iter().map(|s| s.to_string()).collect();
    if have != w { return sch(format!("{ctx}: keys {have:?} != {w:?}")); }
    Ok(())
}
pub fn jstr(s: &str) -> J { J::Str(s.to_string()) }
pub fn jarr(v: Vec<J>) -> J { J::Arr(v) }
pub fn jobj(v: Vec<(&str, J)>) -> J { J::Obj(v.into_iter().map(|(k, x)| (k.to_string(), x)).collect()) }

// ------------------------------------------------------------------ exact rationals and polynomials (Symbolica)
fn canonical_int(t: &str) -> bool {
    let d = t.strip_prefix('-').unwrap_or(t);
    !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()) && (d == "0" || !d.starts_with('0')) && t != "-0"
}
pub fn rat_ok(s: &str) -> bool {
    match s.split_once('/') { None => canonical_int(s), Some((n, d)) => canonical_int(n) && canonical_int(d) && !d.starts_with('-') && d != "0" }
}
pub fn rat(s: &str, ctx: &str) -> Result<Rational, Fail> {
    if !rat_ok(s) { return sch(format!("{ctx}: non-canonical rational {:?}", &s[..s.len().min(40)])); }
    let bad = || Fail { layer: Layer::Schema, what: format!("{ctx}: rational") };
    let r = match s.split_once('/') {
        None => Rational::from(Integer::from_str(s).map_err(|_| bad())?),
        Some((n, d)) => Rational::new(Integer::from_str(n).map_err(|_| bad())?, Integer::from_str(d).map_err(|_| bad())?),
    };
    // lowest terms and unit denominator omitted: the Symbolica normal form must spell the literal exactly
    if r.to_string() != s { return sch(format!("{ctx}: rational not in lowest terms {:?}", &s[..s.len().min(40)])); }
    Ok(r)
}
pub fn var() -> Arc<PolyVariable> { Arc::new(PolyVariable::Symbol(symbol!("famid_portable_x"))) }
pub fn poly_from(cs: Vec<Rational>, x: &Arc<PolyVariable>) -> Poly { Poly::from_coefficients(&Q, cs, x.clone()) }
fn poly_strs(v: &J, x: &Arc<PolyVariable>, ctx: &str) -> Result<Poly, Fail> {
    let cs: Result<Vec<Rational>, Fail> = arr(v, ctx)?.iter().map(|c| rat(st(c, ctx)?, ctx)).collect();
    Ok(poly_from(cs?, x))
}
fn coeff(p: &Poly, i: usize) -> Rational { p.coefficients().get(i).cloned().unwrap_or_else(Rational::zero) }
fn val(p: &Poly) -> Option<usize> { p.coefficients().iter().position(|c| !c.is_zero()) }
/// p(4 - 2 eps) as a polynomial in eps (Horner with Symbolica polynomial arithmetic).
pub fn subst_d(p: &Poly) -> Poly {
    let lin = poly_from(vec![Rational::from(4), Rational::from(-2)], &p.get_vars());
    let mut r = p.zero();
    for c in p.coefficients().iter().rev() { r = r * &lin + p.constant(c.clone()); }
    r
}
/// gcd-reduced, Q monic.
pub fn canonical(p: &Poly, q: &Poly) -> (Poly, Poly) {
    let g = p.gcd(q);
    let (mut pn, _) = p.quot_rem(&g); let (mut qn, _) = q.quot_rem(&g);
    let lc = qn.coefficients().last().cloned().expect("nonzero Q").inv();
    pn = pn.clone() * &pn.constant(lc.clone()); qn = qn.clone() * &qn.constant(lc);
    (pn, qn)
}
pub struct Laurent { pub start: i64, pub t: Vec<Rational>, pub witness_ok: bool }
/// Exact truncated Laurent expansion of P/Q at 0 through order `hi`, with witness Qn*T == Pn mod x^K.
pub fn laurent(p: &Poly, q: &Poly, hi: i64) -> Option<Laurent> {
    let vp = val(p)?; let vq = val(q)?;
    let start = vp as i64 - vq as i64;
    if hi < start { return Some(Laurent { start, t: vec![], witness_ok: true }); }
    let k = (hi - start + 1) as usize;
    let pn = poly_from(p.coefficients()[vp..].to_vec(), &p.get_vars());
    let qn = poly_from(q.coefficients()[vq..].to_vec(), &q.get_vars());
    let q0inv = coeff(&qn, 0).inv();
    let mut t: Vec<Rational> = Vec::with_capacity(k);
    for i in 0..k {
        let mut s = coeff(&pn, i);
        for j in 1..=i.min(qn.degree()) { s = s - &(coeff(&qn, j) * &t[i - j]); }
        t.push(s * &q0inv);
    }
    let prod = qn.clone() * &poly_from(t.clone(), &p.get_vars());
    let witness_ok = (0..k).all(|i| coeff(&prod, i) == coeff(&pn, i));
    Some(Laurent { start, t, witness_ok })
}
fn laurent_at(l: &Laurent, order: i64) -> Rational {
    if order < l.start { return Rational::zero(); }
    l.t.get((order - l.start) as usize).cloned().unwrap_or_else(Rational::zero)
}
/// q mod p in Symbolica Zp64; None when p divides the denominator (bad reduction).
pub fn rat_mod(q: &Rational, f: &Zp64) -> Option<<Zp64 as symbolica::domains::Set>::Element> {
    if f.is_zero(&q.denominator().to_finite_field(f)) { return None; }
    Some(q.to_finite_field(f))
}
/// P mod p as a Symbolica Zp64 polynomial; None on bad reduction of any coefficient.
pub fn poly_mod(p: &Poly, f: &Zp64) -> Option<ZPoly> {
    if p.coefficients().iter().any(|c| f.is_zero(&c.denominator().to_finite_field(f))) { return None; }
    Some(p.map_coeff(|c| c.to_finite_field(f), f.clone()))
}
type Fe = <Zp64 as symbolica::domains::Set>::Element;
fn eval_mod(p: &Poly, x: &Fe, f: &Zp64) -> Option<Fe> { Some(poly_mod(p, f)?.evaluate(x)) }
/// Residue of the RR cell num(d)/den(d) at d mod p. Err(()) on bad reduction or pole.
pub fn cell_residue(num: &Poly, den: &Poly, d: &Rational, f: &Zp64) -> Result<u64, ()> {
    let dm = rat_mod(d, f).ok_or(())?;
    let n = eval_mod(num, &dm, f).ok_or(())?;
    let q = eval_mod(den, &dm, f).ok_or(())?;
    if f.is_zero(&q) { return Err(()); }
    Ok(f.from_element(&f.div(&n, &q)))
}
fn pow2(e: i64) -> Rational {
    let two = Rational::from(2);
    if e >= 0 { two.pow(e as u64) } else { Rational::from(1) / &two.pow((-e) as u64) }
}
/// floor(log2|x|) for nonzero x inside the binary64 exponent window [-1075, 1024]; None for zero or outside
/// (bounded loops: at most ~1100 Symbolica doublings/halvings, never an unbounded search).
pub fn floor_log2(x: &Rational) -> Option<i64> {
    if x.is_zero() { return None; }
    let a = x.abs(); let two = Rational::from(2);
    let mut e = 0i64; let mut p = Rational::from(1);
    while p > a { p = p / &two; e -= 1; if e < -1075 { return None; } }
    loop { let q = p.clone() * &two; if q > a { break; } p = q; e += 1; if e > 1024 { return None; } }
    Some(e)
}
/// binary64 representability of a rational: zero, or |x| < 2^1024 with exponent e = floor(log2|x|) and
/// x / 2^max(e-52, -1074) an integer (53-bit significand for normals, fixed 2^-1074 quantum for subnormals).
pub fn is_binary64(x: &Rational) -> bool {
    if x.is_zero() { return true; }
    let Some(e) = floor_log2(x) else { return false };
    if e > 1023 || e < -1074 { return false; }
    (x.abs() / &pow2((e - 52).max(-1074))).is_integer()
}
/// Unit in the last place of a nonzero binary64 value: 2^max(floor(log2|x|) - 52, -1074). None for zero/out of range.
pub fn ulp(x: &Rational) -> Option<Rational> {
    let e = floor_log2(x)?;
    if e > 1023 || e < -1074 { return None; }
    Some(pow2((e - 52).max(-1074)))
}
/// |x - y| / ulp(x), exact; None when x is zero or outside the binary64 range (refused, never looped on).
pub fn ulp_distance(x: &Rational, y: &Rational) -> Option<Rational> { Some((x.clone() - y).abs() / &ulp(x)?) }

// ------------------------------------------------------------------ fixture files: compression and manifest
pub fn brotli_encode(raw: &[u8], quality: u32) -> Vec<u8> {
    let mut out = vec![];
    let params = brotli::enc::BrotliEncoderParams { quality: quality as i32, lgwin: 22, ..Default::default() };
    brotli::BrotliCompress(&mut &raw[..], &mut out, &params).expect("brotli");
    out
}
/// Bounded brotli decode: refuses inputs over MAX_FILE_BYTES and outputs over MAX_DECODED_BYTES (no bomb expansion).
pub fn brotli_decode(b: &[u8]) -> Result<Vec<u8>, Fail> {
    use std::io::Read;
    if b.len() as u64 > MAX_FILE_BYTES { return fail(Layer::Integrity, "brotli input over size bound"); }
    let mut out = vec![];
    brotli::Decompressor::new(&b[..], 4096).take(MAX_DECODED_BYTES + 1).read_to_end(&mut out)
        .map_err(|e| Fail { layer: Layer::Integrity, what: format!("brotli: {}", e.kind()) })?;
    if out.len() as u64 > MAX_DECODED_BYTES { return fail(Layer::Integrity, "brotli output over decoded size bound"); }
    Ok(out)
}
/// Encode a fixture JSON value to file bytes: compact sorted ASCII, brotli for *.br.
pub fn encode_file(name: &str, v: &J, quality: u32) -> (Vec<u8>, Vec<u8>) {
    let raw = compact_string(v, true).into_bytes();
    if name.ends_with(".br") { (brotli_encode(&raw, quality), raw) } else { let mut r = raw.clone(); r.push(b'\n'); (r, raw) }
}
/// Recompute the manifest file entries and content seal for the given file bytes (used by the packer and by tests).
pub fn reseal(manifest: &mut J, files: &BTreeMap<String, Vec<u8>>) -> Result<(), Fail> {
    let fl = get_mut(manifest, "files").ok_or(Fail { layer: Layer::Schema, what: "manifest files".into() })?;
    for (name, bytes) in files {
        let decoded = if name.ends_with(".br") { brotli_decode(bytes)? } else { bytes.strip_suffix(b"\n").unwrap_or(bytes).to_vec() };
        let e = get_mut(fl, name).ok_or(Fail { layer: Layer::Schema, what: format!("manifest has no entry {name}") })?;
        for (k, v) in [("sha256", J::Str(sha_hex(bytes))), ("bytes", J::Int(bytes.len() as i64)), ("decoded_sha256", J::Str(sha_hex(&decoded)))] {
            *get_mut(e, k).ok_or(Fail { layer: Layer::Schema, what: format!("manifest entry {name} key {k}") })? = v;
        }
    }
    let seal = content_seal(manifest);
    *get_mut(manifest, "content_sha256").ok_or(Fail { layer: Layer::Schema, what: "manifest content_sha256".into() })? = J::Str(seal);
    Ok(())
}

pub struct Decoded { pub manifest: J, pub event: J, pub chart: J, pub reference: J, pub signed: J, pub rr: J, pub probes: J, pub pins: Pins }
/// Integrity layer: exact file set, raw and decoded digests, content seal, input pins, strict JSON and the
/// strict manifest header (exact keys, compiled title, not_included, expected block and provenance sources).
pub fn decode(manifest_bytes: &[u8], files: &BTreeMap<String, Vec<u8>>, pins: &Pins) -> Result<Decoded, Fail> {
    if manifest_bytes.len() as u64 > MAX_MANIFEST_BYTES { return fail(Layer::Integrity, "manifest over size bound"); }
    if files.len() > MAX_DIR_ENTRIES || files.values().any(|b| b.len() as u64 > MAX_FILE_BYTES) { return fail(Layer::Integrity, "fixture file over size or count bound"); }
    let m = parse_json(manifest_bytes, "manifest")?;
    let seal = st(get(&m, "content_sha256", "manifest")?, "")?;
    if content_seal(&m) != seal { return fail(Layer::Integrity, "manifest content_sha256 does not recompute"); }
    if seal != pins.manifest_content { return fail(Layer::Integrity, format!("manifest content_sha256 != {} input pin", if pins.release { "compiled release" } else { "supplied" })); }
    exact_keys(&m, &["schema", "version", "title", "files", "sources", "expected", "not_included", "content_sha256"], "manifest")?;
    if st(get(&m, "schema", "manifest")?, "")? != FIXTURE_SCHEMA { return sch("manifest schema"); }
    if st(get(&m, "version", "manifest")?, "")? != VERSION { return sch("manifest version"); }
    if st(get(&m, "title", "manifest")?, "")? != MANIFEST_TITLE { return sch("manifest title"); }
    if st(get(&m, "not_included", "manifest")?, "")? != MANIFEST_NOT_INCLUDED { return sch("manifest not_included"); }
    let ex = get(&m, "expected", "manifest")?;
    exact_keys(ex, &MANIFEST_EXPECTED.map(|x| x.0), "manifest.expected")?;
    for (k, v) in MANIFEST_EXPECTED { if int(get(ex, k, "expected")?, k)? != v { return sch(format!("manifest expected {k}")); } }
    let srcs = arr(get(&m, "sources", "manifest")?, "manifest.sources")?;
    if srcs.len() != SOURCES.len() { return sch("manifest sources count"); }
    for (s, (label, sha, class)) in srcs.iter().zip(SOURCES) {
        exact_keys(s, &["label", "sha256", "class"], "manifest.source")?;
        if st(get(s, "label", "")?, "")? != label || st(get(s, "sha256", "")?, "")? != sha || st(get(s, "class", "")?, "")? != class {
            return sch(format!("manifest source provenance differs from compiled pin for {label:?}"));
        }
    }
    let fl = get(&m, "files", "manifest")?;
    let listed: BTreeSet<String> = keys(fl).into_iter().collect();
    let want: BTreeSet<String> = FILES.iter().map(|s| s.to_string()).collect();
    if listed != want { return fail(Layer::Integrity, format!("manifest file set {listed:?} != {want:?}")); }
    let present: BTreeSet<String> = files.keys().cloned().collect();
    if present != want { return fail(Layer::Integrity, format!("fixture file set {present:?} != {want:?} (missing or unknown file)")); }
    let mut out = BTreeMap::new();
    for name in FILES {
        let e = get(fl, name, "manifest.files")?;
        exact_keys(e, &["sha256", "bytes", "decoded_sha256", "class"], name)?;
        let b = &files[name];
        if sha_hex(b) != st(get(e, "sha256", name)?, "")? { return fail(Layer::Integrity, format!("{name}: sha256 mismatch")); }
        if int(get(e, "bytes", name)?, "")? != b.len() as i64 { return fail(Layer::Integrity, format!("{name}: byte count mismatch")); }
        let raw = if name.ends_with(".br") { brotli_decode(b)? } else {
            match b.strip_suffix(b"\n") { Some(r) => r.to_vec(), None => return fail(Layer::Integrity, format!("{name}: missing final newline")) }
        };
        if sha_hex(&raw) != st(get(e, "decoded_sha256", name)?, "")? { return fail(Layer::Integrity, format!("{name}: decoded sha256 mismatch")); }
        if pins.decoded.get(name).map(|s| s.as_str()) != Some(sha_hex(&raw).as_str()) { return fail(Layer::Integrity, format!("{name}: decoded sha256 != input pin")); }
        let v = parse_json(&raw, name)?;
        if compact_string(&v, true).as_bytes() != &raw[..] { return sch(format!("{name}: not in compact sorted ASCII normal form")); }
        let class = st(get(e, "class", name)?, "")?;
        let want_class = match name { "reference.json" => "public_reference", "rr.json.br" | "probes.json.br" => "fresh_independent", _ => "shared_input" };
        if class != want_class { return sch(format!("{name}: class {class:?} != {want_class:?}")); }
        out.insert(name, v);
    }
    let mut take = |n: &str| out.remove(n).unwrap();
    Ok(Decoded { event: take("event.json"), chart: take("chart.json"), reference: take("reference.json"), signed: take("signed.json.br"),
        rr: take("rr.json.br"), probes: take("probes.json.br"), manifest: m, pins: pins.clone() })
}

// ------------------------------------------------------------------ verification
pub struct Report { pub failures: Vec<Fail>, pub info: serde_json::Map<String, Value> }
impl Report {
    pub fn code(&self) -> i32 { self.failures.iter().map(|f| f.layer.code()).min().unwrap_or(0) }
    pub fn has(&self, code: i32) -> bool { self.failures.iter().any(|f| f.layer.code() == code) }
    pub fn codes(&self) -> BTreeSet<i32> { self.failures.iter().map(|f| f.layer.code()).collect() }
    fn push(&mut self, f: Fail) { self.failures.push(f) }
    pub fn to_json(&self) -> Value {
        let mut m = self.info.clone();
        m.insert("schema".into(), REPORT_SCHEMA.into());
        m.insert("version".into(), VERSION.into());
        m.insert("exit_code".into(), self.code().into());
        m.insert("verdict".into(), if self.failures.is_empty() { "PASS" } else { "FAIL" }.into());
        let mut fs: Vec<&Fail> = self.failures.iter().collect();
        fs.sort_by_key(|f| f.layer);
        m.insert("failures".into(), json!(fs.iter().map(|f| json!({"code": f.layer.code(), "layer": f.layer.name(), "reason": f.what})).collect::<Vec<_>>()));
        m.insert("use_authorized".into(), false.into());
        m.insert("graph_credit".into(), false.into());
        Value::Object(m)
    }
}

fn check<T>(rep: &mut Report, r: Result<T, Fail>) -> Option<T> { match r { Ok(v) => Some(v), Err(f) => { rep.push(f); None } } }

// ---- E2 event
fn verify_event(ev: &J, info: &mut serde_json::Map<String, Value>) -> Result<Vec<Vec<Rational>>, Fail> {
    let evf = |m: String| Fail { layer: Layer::Event, what: m };
    exact_keys(ev, &["schema", "sample", "point", "units", "m_t_GeV_binary64", "m_t_GeV_decimal", "m_H_over_m_t", "sqrt_s_over_m_H",
        "invariant_names", "invariants_binary64", "gram_labels", "gram", "conventions", "public_sources"], "event")?;
    if st(get(ev, "schema", "event")?, "")? != "famid-portable-event/1" { return sch("event schema"); }
    if st(get(ev, "sample", "")?, "")? != "archived500" || st(get(ev, "point", "")?, "")? != "archived" { return Err(evf("sample/point label".into())); }
    if svec(get(ev, "invariant_names", "")?, "")? != INVARIANT_NAMES { return Err(evf("invariant order".into())); }
    if svec(get(ev, "gram_labels", "")?, "")? != GRAM_LABELS { return Err(evf("gram labels".into())); }
    // compiled context: units, every convention (incl. phase and reduction) and public sources must be exact
    if st(get(ev, "units", "")?, "")? != EVENT_UNITS { return Err(evf("units convention differs from compiled context".into())); }
    let cv = get(ev, "conventions", "")?;
    exact_keys(cv, &EVENT_CONVENTIONS.map(|x| x.0), "event.conventions")?;
    for (k, v) in EVENT_CONVENTIONS { if st(get(cv, k, "")?, "")? != v { return Err(evf(format!("convention {k:?} differs from compiled context"))); } }
    if svec(get(ev, "public_sources", "")?, "")? != EVENT_PUBLIC_SOURCES { return Err(evf("public sources differ from compiled context".into())); }
    let inv: Result<Vec<Rational>, Fail> = svec(get(ev, "invariants_binary64", "")?, "")?.iter().map(|s| rat(s, "invariant")).collect();
    let inv = inv?;
    if inv.len() != 6 { return Err(evf("6 invariants required".into())); }
    let mt = rat(st(get(ev, "m_t_GeV_binary64", "")?, "")?, "m_t")?;
    let mt_dec = rat(st(get(ev, "m_t_GeV_decimal", "")?, "")?, "m_t decimal")?;
    if mt_dec != Rational::new(Integer::from(1733u64), Integer::from(10u64)) { return Err(evf("m_t decimal != 1733/10".into())); }
    for (n, x) in INVARIANT_NAMES.iter().zip(inv.iter()).chain([(&"m_t", &mt)]) {
        if !is_binary64(x) { return Err(evf(format!("{n} is not a binary64 value"))); }
    }
    // zero guards: a zero top mass or zero Higgs/energy invariant is refused before any ulp or division
    if mt.is_zero() { return Err(evf("m_t is zero".into())); }
    if inv[0].is_zero() || inv[1].is_zero() { return Err(evf("mH2 or s12 is zero".into())); }
    let mt_d = ulp_distance(&mt, &mt_dec).ok_or_else(|| evf("m_t outside binary64 range".into()))?;
    if mt_d > Rational::new(Integer::from(1u64), Integer::from(2u64)) { return Err(evf(format!("m_t is not the nearest binary64 to 173.3 ({mt_d} ulp)"))); }
    let (mh2, s12) = (&inv[0], &inv[1]);
    if s12.clone() != mh2.clone() * &Rational::from(16) { return Err(evf("s12 != 16 mH2 (sqrt s = 4 m_H)".into())); }
    let rh = rat(st(get(ev, "m_H_over_m_t", "")?, "")?, "m_H/m_t")?;
    let rs = rat(st(get(ev, "sqrt_s_over_m_H", "")?, "")?, "sqrt_s/m_H")?;
    if rh != Rational::new(Integer::from(1250u64), Integer::from(1733u64)) || rs != Rational::from(4) { return Err(evf("m_H/m_t or sqrt_s/m_H labels".into())); }
    let two = Rational::new(Integer::from(2u64), Integer::from(1u64));
    let mt2 = mt.clone() * &mt;
    let mh2_ideal = Rational::from(15625) / &mt2;
    let s12_ideal = Rational::from(250000) / &mt2;
    let dmh = ulp_distance(mh2, &mh2_ideal).ok_or_else(|| evf("mH2 outside binary64 range".into()))?;
    let ds = ulp_distance(s12, &s12_ideal).ok_or_else(|| evf("s12 outside binary64 range".into()))?;
    if dmh > two || ds > two { return Err(evf(format!("kinematic rounding: mH2 {dmh} ulp, s12 {ds} ulp from exact (125, 500 GeV)/m_t"))); }
    // Gram from the point.rs formulas, exactly
    let [s, t13, t14, t23, t24] = [inv[1].clone(), inv[2].clone(), inv[3].clone(), inv[4].clone(), inv[5].clone()];
    let half = |x: Rational| x / &Rational::from(2);
    let one = Rational::from(1);
    let tt = half(mh2.clone() + &Rational::from(2) - &s - &t13 - &t14 - &t23 - &t24);
    let (a, b, c, d) = (half(one.clone() - &t13), half(one.clone() - &t14), half(one.clone() - &t23), half(one.clone() - &t24));
    let z = Rational::zero(); let hs = half(s);
    let g = vec![vec![z.clone(), hs.clone(), a.clone(), b.clone()], vec![hs, z, c.clone(), d.clone()], vec![a, c, one.clone(), tt.clone()], vec![b, d, tt, one]];
    let gj = arr(get(ev, "gram", "")?, "gram")?;
    if gj.len() != 4 { return Err(evf("gram rows".into())); }
    for (i, row) in gj.iter().enumerate() {
        let r = svec(row, "gram row")?;
        if r.len() != 4 { return Err(evf("gram columns".into())); }
        for (j, x) in r.iter().enumerate() {
            if rat(x, "gram")? != g[i][j] { return Err(evf(format!("gram({},{}) != point.rs formula", GRAM_LABELS[i], GRAM_LABELS[j]))); }
        }
    }
    info.insert("event".into(), json!({"sample": "archived500", "binary64_checked": 7, "m_t_nearest_binary64_ulp_distance": mt_d.to_string(),
        "mH2_ulp_distance": dmh.to_string(), "s12_ulp_distance": ds.to_string(), "s12_eq_16_mH2": true, "gram_entries_equal": 16,
        "diagonal": "0,0,1,1 (m_t = 1)"}));
    Ok(g)
}

// ---- E3 chart
fn render_line(coeff: &[i64], mass: &str) -> Result<String, Fail> {
    let mut s = String::new();
    for (c, m) in coeff.iter().zip(MOMENTA.iter()) {
        match c {
            0 => {}
            1 => { if !s.is_empty() { s.push('+'); } s.push_str(m); }
            -1 => { s.push('-'); s.push_str(m); }
            _ => return fail(Layer::Chart, "line coefficient outside {-1,0,1}"),
        }
    }
    if s.is_empty() { return fail(Layer::Chart, "empty line"); }
    let mut r = format!("({s})^2");
    match mass { "zero" => {} "top" => r.push_str("-1"), _ => return fail(Layer::Chart, format!("mass {mass:?}")) }
    Ok(r)
}
/// Extract name(args) calls of the given head from a source string, top level args split on commas outside parentheses.
fn calls(src: &str, head: &str) -> Vec<Vec<String>> {
    let pat = format!("{head}(");
    let mut out = vec![]; let b = src.as_bytes(); let mut i = 0;
    while let Some(k) = src[i..].find(&pat) {
        let s = i + k + pat.len();
        if i + k > 0 && (b[i + k - 1] as char).is_ascii_alphanumeric() { i = s; continue; }
        let mut depth = 1; let mut j = s; let mut args = vec![]; let mut a0 = s;
        while j < b.len() && depth > 0 {
            match b[j] { b'(' => depth += 1, b')' => depth -= 1, b',' if depth == 1 => { args.push(src[a0..j].to_string()); a0 = j + 1; } _ => {} }
            j += 1;
        }
        if depth == 0 { args.push(src[a0..j - 1].to_string()); out.push(args); }
        i = j;
    }
    out
}
fn verify_chart(ch: &J, gram: Option<&Vec<Vec<Rational>>>, info: &mut serde_json::Map<String, Value>) -> Result<(), Fail> {
    let cf = |m: String| Fail { layer: Layer::Chart, what: m };
    exact_keys(ch, &["schema", "chart", "cell", "family", "loops", "externals", "parameters", "lines", "source", "graphs", "parent"], "chart")?;
    if st(get(ch, "schema", "")?, "")? != "famid-portable-chart/1" { return sch("chart schema"); }
    if st(get(ch, "chart", "")?, "")? != CHART || st(get(ch, "cell", "")?, "")? != CELL || st(get(ch, "family", "")?, "")? != FAMILY {
        return Err(cf("chart/cell/family identity".into()));
    }
    if svec(get(ch, "loops", "")?, "")? != ["k", "l"] || svec(get(ch, "externals", "")?, "")? != ["p1", "p2", "t", "tb"] || svec(get(ch, "parameters", "")?, "")? != ["d"] {
        return Err(cf("loops/externals/parameters".into()));
    }
    let lines = arr(get(ch, "lines", "")?, "lines")?;
    if lines.len() != N_INDEX { return Err(cf(format!("{} lines, need 11", lines.len()))); }
    let src = st(get(ch, "source", "")?, "")?;
    let props = calls(src, "prop");
    if props.len() != N_INDEX { return Err(cf(format!("source has {} prop(...) terms", props.len()))); }
    if !src.starts_with("I(name(FFamId),loops(k,l),externals(p1,p2,t,tb),parameters(d),dimension(d),") { return Err(cf("source head".into())); }
    for (i, l) in lines.iter().enumerate() {
        exact_keys(l, &["label", "coeff", "mass", "expr", "template_power"], "line")?;
        let label = st(get(l, "label", "")?, "")?;
        if label != format!("R{}", i + 1) { return Err(cf(format!("line {i} label {label:?}"))); }
        let c = ivec(get(l, "coeff", "")?, "coeff")?;
        if c.len() != 6 { return Err(cf(format!("{label}: coeff length"))); }
        let mass = st(get(l, "mass", "")?, "")?;
        if c != CHART_LINES[i].0 || mass != CHART_LINES[i].1 { return Err(cf(format!("{label}: coefficients/mass differ from compiled FamId line table"))); }
        let r = render_line(&c, mass)?;
        if r != st(get(l, "expr", "")?, "")? { return Err(cf(format!("{label}: rendered {r:?} != bundled expr"))); }
        let tp = int(get(l, "template_power", "")?, "")?;
        if tp != if i < 8 { 1 } else { 0 } { return Err(cf(format!("{label}: template power {tp}"))); }
        if props[i] != [label.to_string(), r.clone(), tp.to_string()] { return Err(cf(format!("{label}: source prop {:?} != rendered", props[i]))); }
    }
    if let Some(g) = gram {
        let gs = calls(src, "gram");
        if gs.len() != 10 { return Err(cf("source gram(...) count".into())); }
        let mut n = 0; let mut pairs = BTreeSet::new();
        for a in &gs {
            if a.len() != 3 { return Err(cf("gram arity".into())); }
            let (i, j) = (GRAM_LABELS.iter().position(|x| *x == a[0]), GRAM_LABELS.iter().position(|x| *x == a[1]));
            let (Some(i), Some(j)) = (i, j) else { return Err(cf("gram labels".into())) };
            if !pairs.insert((i.min(j), i.max(j))) { return Err(cf(format!("source gram pair ({},{}) repeated", a[0], a[1]))); }
            if rat(&a[2], "gram")? != g[i][j] { return Err(Fail { layer: Layer::Event, what: format!("source gram({},{}) != event Gram", a[0], a[1]) }); }
            n += 1;
        }
        if pairs.len() != 10 { return Err(cf("source gram(...) does not cover each unordered pair once".into())); }
        info.insert("chart_source_gram_equal".into(), n.into());
        info.insert("chart_source_gram_unordered_pairs_once".into(), pairs.len().into());
    }
    let gr = get(ch, "graphs", "")?;
    exact_keys(gr, &["D1314", "D3009"], "graphs")?;
    for (name, id, pw, words) in [("D3009", D3009_ID, D3009_POWERS, N_D3009), ("D1314", D1314_ID, D1314_POWERS, N_PARENT)] {
        let g = get(gr, name, "graphs")?;
        exact_keys(g, &["stable_id", "powers", "words"], name)?;
        if st(get(g, "stable_id", "")?, "")? != id { return Err(cf(format!("{name} stable id"))); }
        if ivec(get(g, "powers", "")?, "")? != pw { return Err(cf(format!("{name} powers"))); }
        if int(get(g, "words", "")?, "")? != words as i64 { return Err(cf(format!("{name} word count"))); }
    }
    if st(get(ch, "parent", "")?, "")? != "D1314" { return Err(cf("parent graph label".into())); }
    info.insert("chart".into(), json!({"lines_rendered_equal": 11, "source_props_equal": 11, "template_powers": "1x8,0x3",
        "graphs": {"D3009": D3009_ID, "D1314": D1314_ID}}));
    Ok(())
}

// ---- E4 signed sidecars
pub struct Sidecar { pub words: Vec<Vec<i64>>, pub index: Vec<usize>, pub c: Vec<Vec<Rational>>, pub c_str: Vec<Vec<String>> }
fn parse_sidecar(g: &J, name: &str, n: usize, parent: usize) -> Result<Sidecar, Fail> {
    let sf = |m: String| Fail { layer: Layer::Signed, what: format!("{name}: {m}") };
    exact_keys(g, &["source_sha256", "ordered_words", "union_index", "imag_coefficients"], name)?;
    if !is_hex64(st(get(g, "source_sha256", "")?, "")?) { return sch(format!("{name}: source_sha256")); }
    let ow = arr(get(g, "ordered_words", "")?, "words")?;
    let ui = arr(get(g, "union_index", "")?, "union_index")?;
    let ic = arr(get(g, "imag_coefficients", "")?, "imag")?;
    if ow.len() != n || ui.len() != n || ic.len() != n {
        let layer = if ow.len() < n || ui.len() < n || ic.len() < n { Layer::MissingRow } else { Layer::Signed };
        return fail(layer, format!("{name}: {} words / {} indices / {} triples, need {n}", ow.len(), ui.len(), ic.len()));
    }
    let mut words = vec![]; let mut index = vec![]; let mut c = vec![]; let mut c_str = vec![];
    for i in 0..n {
        words.push(ivec11(&ow[i], "word")?);
        let k = int(&ui[i], "union_index")?;
        if k < 0 || k as usize >= parent { return Err(sf(format!("union_index {k} out of range"))); }
        index.push(k as usize);
        let t = svec(&ic[i], "triple")?;
        if t.len() != 3 { return Err(sf(format!("word {i}: triple length {}", t.len()))); }
        let mut row = vec![];
        for s in &t {
            if s.contains('I') || s.contains('*') { return Err(sf(format!("word {i}: phase marker inside q string"))); }
            row.push(rat(s, "imag coefficient")?);
        }
        c.push(row); c_str.push(t.iter().map(|s| s.to_string()).collect());
    }
    if index.windows(2).any(|w| w[0] >= w[1]) { return Err(sf("union_index not strictly increasing (order/swap)".into())); }
    if words.iter().collect::<BTreeSet<_>>().len() != n { return Err(sf("duplicate word".into())); }
    Ok(Sidecar { words, index, c, c_str })
}
fn verify_signed(sg: &J, targets: &[Vec<i64>], soft: &mut Vec<Fail>, info: &mut serde_json::Map<String, Value>) -> Result<(Sidecar, Sidecar), Fail> {
    exact_keys(sg, &["schema", "convention", "graphs"], "signed")?;
    if st(get(sg, "schema", "")?, "")? != "famid-portable-signed/1" { return sch("signed schema"); }
    let gr = get(sg, "graphs", "")?;
    exact_keys(gr, &["D1314", "D3009"], "signed.graphs")?;
    let p = parse_sidecar(get(gr, "D1314", "")?, "D1314", N_PARENT, N_PARENT)?;
    let d = parse_sidecar(get(gr, "D3009", "")?, "D3009", N_D3009, N_PARENT)?;
    let sf = |m: String| Fail { layer: Layer::Signed, what: m };
    // compiled context: convention text (phase i, scale kept outside) and both source digests
    if st(get(sg, "convention", "")?, "")? != SIGNED_CONVENTION { soft.push(sf("signed convention differs from compiled context (phase/scale)".into())); }
    for (name, want) in [("D1314", D1314_SOURCE_SHA), ("D3009", D3009_SOURCE_SHA)] {
        if st(get(get(gr, name, "")?, "source_sha256", "")?, "")? != want { soft.push(sf(format!("{name} source_sha256 differs from compiled provenance"))); }
    }
    if p.index != (0..N_PARENT).collect::<Vec<_>>() { return Err(sf("D1314 union_index != 0..547".into())); }
    if targets.len() != N_PARENT { return Err(sf("parent target list".into())); }
    for (i, w) in p.words.iter().enumerate() { if &targets[i] != w { return Err(sf(format!("D1314 word {i} != RR target {i}"))); } }
    for (i, (w, k)) in d.words.iter().zip(d.index.iter()).enumerate() {
        if &targets[*k] != w { return Err(sf(format!("D3009 word {i} != parent target at ordinal {k}"))); }
    }
    let count = |s: &Sidecar| { let z = s.c.iter().flatten().filter(|x| x.is_zero()).count(); (s.c.len() * 3 - z, z) };
    let (pi, pz) = count(&p); let (di, dz) = count(&d);
    // value-level findings are recorded but do not stop the semantic layers
    if (pi, pz) != (1346, 298) { soft.push(sf(format!("D1314 entries {pi} imaginary / {pz} zero != 1346/298"))); }
    if (di, dz) != (511, 128) { soft.push(sf(format!("D3009 entries {di} imaginary / {dz} zero != 511/128"))); }
    // AA-format binding of the D3009 words and signed triples to the public reference digest
    let aa = J::Arr(d.words.iter().zip(d.c_str.iter()).map(|(w, t)| J::Arr(vec![
        J::Arr(w.iter().map(|x| J::Int(*x)).collect()),
        J::Arr(t.iter().map(|s| J::Str(if s == "0" { s.clone() } else { format!("{s}*I") })).collect())])).collect());
    let wsha = compact_sha(&aa, false);
    if wsha != WORDS_SHA { soft.push(sf(format!("D3009 signed words/triples digest {wsha} != reference binding {WORDS_SHA}"))); }
    // parent binding: D1314 words and signed triples (same AA format); a parent Born sign change is caught here
    let aa1 = J::Arr(p.words.iter().zip(p.c_str.iter()).map(|(w, t)| J::Arr(vec![
        J::Arr(w.iter().map(|x| J::Int(*x)).collect()),
        J::Arr(t.iter().map(|s| J::Str(if s == "0" { s.clone() } else { format!("{s}*I") })).collect())])).collect());
    let psha = compact_sha(&aa1, false);
    if psha != D1314_WORDS_SHA { soft.push(sf(format!("D1314 signed words/triples digest {psha} != compiled parent binding"))); }
    // corrected E6: selected D3009 words with nonzero (negative) ISP tails
    let sel_tail = d.index.iter().filter(|k| targets[**k][8..].iter().any(|a| *a != 0)).count();
    if sel_tail != N_SELECTED_ISP_TAIL { soft.push(sf(format!("{sel_tail} selected words with ISP tail != {N_SELECTED_ISP_TAIL}"))); }
    info.insert("signed".into(), json!({"D1314": {"words": N_PARENT, "imaginary": pi, "zero": pz, "ordinals": "0..547"},
        "D3009": {"words": N_D3009, "imaginary": di, "zero": dz, "ordinals_strictly_increasing_into_parent": true,
                  "first_ordinals": d.index[..5].to_vec(), "words_sha256_compact": wsha, "selected_words_with_isp_tail": sel_tail},
        "D1314_words_sha256_compact": psha, "convention_and_sources_compiled": true}));
    Ok((p, d))
}

// ---- E5 reference
pub struct RefMaster { pub r: usize, pub vector: Vec<i64>, pub p: Poly, pub q: Poly, pub val: i64 }
pub struct Reference { pub union: Vec<Vec<i64>>, pub masters: Vec<RefMaster>, pub zero_idx: Vec<usize>, pub t1: Vec<Rational>, pub t2p: Vec<u64>, pub t2e: Vec<Rational>, pub h4: i64, pub h5: i64 }
fn verify_reference(rf: &J, info: &mut serde_json::Map<String, Value>) -> Result<Reference, Fail> {
    exact_keys(rf, &["schema", "graph", "class_note", "union_vectors", "active", "structural_zero_union_indices", "R_sha256_compact_sorted",
        "words_sha256_compact", "challenges", "laurent_depths", "phase"], "reference")?;
    if st(get(rf, "schema", "")?, "")? != "famid-portable-reference/1" || st(get(rf, "graph", "")?, "")? != "D3009" { return sch("reference schema/graph"); }
    if st(get(rf, "R_sha256_compact_sorted", "")?, "")? != R_SHA || st(get(rf, "words_sha256_compact", "")?, "")? != WORDS_SHA { return sch("reference digests"); }
    let union: Result<Vec<Vec<i64>>, Fail> = arr(get(rf, "union_vectors", "")?, "")?.iter().map(|v| ivec11(v, "union vector")).collect();
    let union = union?;
    if union.len() != N_UNION || union.iter().collect::<BTreeSet<_>>().len() != N_UNION { return sch("union: 94 distinct vectors"); }
    if union.iter().any(|v| v[8..].iter().any(|a| *a != 0)) { return sch("union vector with nonzero ISP tail"); }
    // the whole header is bound, including the 44 absent vectors that no RR column reaches
    let usha = compact_sha(get(rf, "union_vectors", "")?, false);
    if usha != UNION_SHA { return sch(format!("union header digest {usha} differs from compiled binding")); }
    if st(get(rf, "class_note", "")?, "")? != REF_CLASS_NOTE { return sch("reference class_note differs from compiled context"); }
    if st(get(rf, "phase", "")?, "")? != REF_PHASE { return sch("reference phase convention differs from compiled context"); }
    let x = var();
    let mut masters = vec![]; let mut robj = vec![];
    for e in arr(get(rf, "active", "")?, "active")? {
        exact_keys(e, &["r", "vector", "P", "Q"], "active")?;
        let r = int(get(e, "r", "")?, "r")?;
        if r < 0 || r as usize >= N_UNION { return sch("active r range"); }
        let v = ivec11(get(e, "vector", "")?, "vector")?;
        if union[r as usize] != v { return sch(format!("active r={r}: vector != union header")); }
        let (pj, qj) = (get(e, "P", "")?, get(e, "Q", "")?);
        let p = poly_strs(pj, &x, "P")?; let q = poly_strs(qj, &x, "Q")?;
        let (lp, lq) = (arr(pj, "")?.len(), arr(qj, "")?.len());
        if p.is_zero() || q.is_zero() || p.coefficients().len() != lp || q.coefficients().len() != lq { return sch(format!("r={r}: zero or trailing-zero P/Q literal")); }
        let vv = val(&p).unwrap() as i64 - val(&q).unwrap() as i64;
        robj.push((r.to_string(), J::Arr(vec![pj.clone(), qj.clone()])));
        masters.push(RefMaster { r: r as usize, vector: v, p, q, val: vv });
    }
    if masters.len() != N_ACTIVE || masters.windows(2).any(|w| w[0].r >= w[1].r) { return sch("reference: 23 active ascending"); }
    let rsha = compact_sha(&J::Obj(robj), true);
    if rsha != R_SHA { return sch(format!("reference R digest {rsha}")); }
    let zero_idx: Result<Vec<i64>, Fail> = arr(get(rf, "structural_zero_union_indices", "")?, "")?.iter().map(|v| int(v, "z")).collect();
    let zero_idx: Vec<usize> = zero_idx?.into_iter().map(|v| v as usize).collect();
    let act: BTreeSet<usize> = masters.iter().map(|m| m.r).collect();
    let comp: Vec<usize> = (0..N_UNION).filter(|i| !act.contains(i)).collect();
    if zero_idx.len() != N_ZERO || comp != zero_idx { return sch("structural zeros != complement of the 23 active ids"); }
    let ch = get(rf, "challenges", "")?;
    exact_keys(ch, &["tier1_eps", "tier2_primes", "tier2_eps"], "challenges")?;
    if svec(get(ch, "tier1_eps", "")?, "")? != TIER1_EPS || svec(get(ch, "tier2_eps", "")?, "")? != TIER2_EPS { return sch("challenge eps"); }
    let pr: Vec<u64> = ivec(get(ch, "tier2_primes", "")?, "")?.into_iter().map(|v| v as u64).collect();
    if pr != TIER2_PRIMES { return sch("challenge primes"); }
    let ld = get(rf, "laurent_depths", "")?;
    exact_keys(ld, &["H4_finite_max_order", "H5_plus1_order"], "laurent_depths")?;
    let (h4, h5) = (int(get(ld, "H4_finite_max_order", "")?, "")?, int(get(ld, "H5_plus1_order", "")?, "")?);
    if (h4, h5) != (H_FINITE, H_PLUS1) { return sch("laurent depths"); }
    let t1: Result<Vec<Rational>, Fail> = TIER1_EPS.iter().map(|s| rat(s, "eps")).collect();
    let t2e: Result<Vec<Rational>, Fail> = TIER2_EPS.iter().map(|s| rat(s, "eps")).collect();
    info.insert("reference".into(), json!({"active": N_ACTIVE, "ids": masters.iter().map(|m| m.r).collect::<Vec<_>>(), "union": N_UNION,
        "structural_zero": N_ZERO, "R_sha256_compact_sorted": rsha, "union_sha256_compact": usha}));
    Ok(Reference { union, masters, zero_idx, t1: t1?, t2p: pr, t2e: t2e?, h4, h5 })
}

// ---- E6 RR
pub struct Rr { pub masters: Vec<Vec<i64>>, pub targets: Vec<Vec<i64>>, pub cells: Vec<Vec<(Poly, Poly)>>, pub master_r: Vec<usize> }
fn verify_rr(rr: &J, union: Option<&Vec<Vec<i64>>>, pins: &Pins, info: &mut serde_json::Map<String, Value>) -> Result<Rr, Fail> {
    let rf = |m: String| Fail { layer: Layer::Rr, what: m };
    exact_keys(rr, &["schema", "free", "producer", "parent_sha256", "coefficients_compact_sha256", "masters", "targets", "coefficients"], "rr")?;
    if st(get(rr, "schema", "")?, "")? != "famid-portable-rr/1" || st(get(rr, "free", "")?, "")? != "d" { return sch("rr schema/free"); }
    if st(get(rr, "parent_sha256", "")?, "")? != RR_PARENT_SHA { return sch("rr parent_sha256 differs from compiled provenance"); }
    let pr = get(rr, "producer", "")?;
    exact_keys(pr, &["solver", "rustred_rev", "mode", "entries", "nonzero_entries", "zero_functions", "reconstruction_primes"], "rr.producer")?;
    if st(get(pr, "solver", "")?, "")? != SOLVER || st(get(pr, "rustred_rev", "")?, "")? != RUSTRED_REV || st(get(pr, "mode", "")?, "")? != "ff"
        || int(get(pr, "entries", "")?, "")? != 27400 || int(get(pr, "nonzero_entries", "")?, "")? != 5275
        || int(get(pr, "zero_functions", "")?, "")? != 22125 || int(get(pr, "reconstruction_primes", "")?, "")? != 79 {
        return sch("rr producer claims differ from compiled provenance");
    }
    let masters: Result<Vec<Vec<i64>>, Fail> = arr(get(rr, "masters", "")?, "")?.iter().map(|v| ivec11(v, "rr master")).collect();
    let masters = masters?;
    let targets: Result<Vec<Vec<i64>>, Fail> = arr(get(rr, "targets", "")?, "")?.iter().map(|v| ivec11(v, "rr target")).collect();
    let targets = targets?;
    if targets.len() < N_PARENT { return fail(Layer::MissingRow, format!("rr: {} targets < {N_PARENT}", targets.len())); }
    if masters.len() != N_MASTERS || targets.len() != N_PARENT { return Err(rf(format!("rr shape {}x{}", targets.len(), masters.len()))); }
    if masters.iter().collect::<BTreeSet<_>>().len() != N_MASTERS { return Err(rf("alias: duplicated RR master vector".into())); }
    if targets.iter().collect::<BTreeSet<_>>().len() != N_PARENT { return Err(rf("alias: duplicated RR target word".into())); }
    if masters.iter().chain(targets.iter()).any(|v| v[8..].iter().any(|a| *a > 0)) { return Err(rf("positive power on an ISP line".into())); }
    // corrected E6: last-three-zero applies to masters only; targets may carry negative ISP powers
    if masters.iter().any(|v| v[8..].iter().any(|a| *a != 0)) { return Err(rf("master with ISP power".into())); }
    let tail = targets.iter().filter(|v| v[8..].iter().any(|a| *a != 0)).count();
    let mset: BTreeSet<&Vec<i64>> = masters.iter().collect();
    let overlap = targets.iter().filter(|t| mset.contains(t)).count();
    if tail != N_TARGET_ISP_TAIL || overlap != N_MASTER_TARGET_OVERLAP {
        return Err(rf(format!("{tail} targets with ISP tail / {overlap} master-target overlaps != {N_TARGET_ISP_TAIL}/{N_MASTER_TARGET_OVERLAP}")));
    }
    let mut master_r = vec![];
    if let Some(u) = union {
        for (j, v) in masters.iter().enumerate() {
            let hits: Vec<usize> = u.iter().enumerate().filter(|(_, w)| *w == v).map(|(k, _)| k).collect();
            if hits.len() != 1 { return Err(rf(format!("alias binding: RR master column {j} matches {} union vectors", hits.len()))); }
            master_r.push(hits[0]);
        }
    }
    let coeffs = arr(get(rr, "coefficients", "")?, "")?;
    if coeffs.len() != N_PARENT { return fail(Layer::MissingRow, format!("rr: {} coefficient rows", coeffs.len())); }
    let x = var();
    let mut cells = vec![]; let mut nonzero = 0usize;
    for (t, row) in coeffs.iter().enumerate() {
        let row = arr(row, "rr row")?;
        if row.len() != N_MASTERS { return Err(rf(format!("rr row {t}: {} cells", row.len()))); }
        let mut r = vec![];
        for (j, cell) in row.iter().enumerate() {
            let c = arr(cell, "rr cell")?;
            if c.len() != 2 { return sch(format!("rr cell [{t}][{j}]")); }
            let n = poly_strs(&c[0], &x, "rr num")?; let d = poly_strs(&c[1], &x, "rr den")?;
            if d.is_zero() { return sch(format!("rr cell [{t}][{j}]: zero denominator")); }
            if !n.is_zero() { nonzero += 1; }
            r.push((n, d));
        }
        cells.push(r);
    }
    let csha = compact_sha(get(rr, "coefficients", "")?, false);
    if csha != st(get(rr, "coefficients_compact_sha256", "")?, "")? { return fail(Layer::Integrity, "rr coefficients digest != self-declared digest"); }
    // the self-declared digest is not an authentication; the coefficient digest recorded by the packer from the
    // pinned parent is compiled as an input pin
    if csha != pins.rr_coefficients { return fail(Layer::Integrity, "rr coefficients digest != input pin (packer digest of the pinned parent)"); }
    info.insert("rr".into(), json!({"targets": N_PARENT, "masters": N_MASTERS, "cells": N_PARENT * N_MASTERS, "nonzero_cells": nonzero,
        "targets_with_negative_isp_tail": tail, "master_target_overlaps": overlap,
        "masters_bound_to_union_r": master_r, "coefficients_compact_sha256": csha}));
    Ok(Rr { masters, targets, cells, master_r })
}

// ---- E7 probes and E8 modular projections
pub struct Probe { pub label: String, pub prime: u64, pub d: Rational, pub residues: Vec<Vec<u64>> }
fn parse_probes(pj: &J) -> Result<Vec<Probe>, Fail> {
    exact_keys(pj, &["schema", "parent_sha256", "producer", "probes"], "probes")?;
    if st(get(pj, "schema", "")?, "")? != "famid-portable-probes/1" { return sch("probes schema"); }
    if st(get(pj, "parent_sha256", "")?, "")? != PROBES_PARENT_SHA { return sch("probes parent_sha256 differs from compiled provenance"); }
    let pr = get(pj, "producer", "")?;
    exact_keys(pr, &["solver", "rustred_rev", "points_computed", "points_replayed"], "probes.producer")?;
    if st(get(pr, "solver", "")?, "")? != SOLVER || st(get(pr, "rustred_rev", "")?, "")? != RUSTRED_REV
        || int(get(pr, "points_computed", "")?, "")? != 3 || int(get(pr, "points_replayed", "")?, "")? != 0 {
        return sch("probes producer claims differ from compiled provenance");
    }
    let list = arr(get(pj, "probes", "")?, "probes")?;
    if list.len() < N_PROBES { return fail(Layer::MissingRow, format!("{} probes, need {N_PROBES}", list.len())); }
    if list.len() > N_PROBES { return sch(format!("{} probes, need exactly {N_PROBES}", list.len())); }
    // bind the exact ordered (label, prime_index, prime, d) tuples BEFORE any finite field is constructed
    let mut seen = BTreeSet::new();
    for (k, p) in list.iter().enumerate() {
        exact_keys(p, &["label", "prime_index", "prime", "d", "residues"], "probe")?;
        let t = (st(get(p, "label", "")?, "")?, int(get(p, "prime_index", "")?, "")?, int(get(p, "prime", "")?, "")?, st(get(p, "d", "")?, "")?);
        if !seen.insert(t.0) { return sch(format!("probe label {:?} duplicated", t.0)); }
        let (wl, wi, wp, wd) = PROBE_TUPLES[k];
        if t != (wl, wi, wp, wd) {
            let swapped = PROBE_TUPLES.iter().any(|x| *x == t);
            return sch(format!("probe {k}: (label, prime_index, prime, d) {} compiled tuple {wl:?}", if swapped { "is a reordered" } else { "differs from" }));
        }
    }
    let mut out = vec![];
    for p in list {
        let label = st(get(p, "label", "")?, "")?.to_string();
        let prime = int(get(p, "prime", "")?, "")?;
        let d = rat(st(get(p, "d", "")?, "")?, "probe d")?;
        let rows = arr(get(p, "residues", "")?, "residues")?;
        if rows.len() != N_PARENT { return fail(Layer::MissingRow, format!("probe {label}: {} residue rows", rows.len())); }
        let mut res = vec![];
        for r in rows {
            let v = ivec(r, "residue row")?;
            if v.len() != N_MASTERS || v.iter().any(|x| *x < 0 || *x >= prime) { return sch(format!("probe {label}: residue row shape/range")); }
            res.push(v.into_iter().map(|x| x as u64).collect());
        }
        out.push(Probe { label, prime: prime as u64, d, residues: res });
    }
    Ok(out)
}
fn verify_probe_cells(rr: &Rr, probes: &[Probe], info: &mut serde_json::Map<String, Value>) -> Vec<Fail> {
    let mut fails = vec![]; let mut per = vec![];
    for (k, p) in probes.iter().enumerate() {
        let f = Zp64::new(p.prime);
        let (mut eq, mut differ, mut pole, mut nz) = (0usize, 0usize, 0usize, 0usize);
        let mut first: Option<String> = None;
        for (t, row) in rr.cells.iter().enumerate() {
            for (j, (n, d)) in row.iter().enumerate() {
                match cell_residue(n, d, &p.d, &f) {
                    Ok(v) => { if v == p.residues[t][j] { eq += 1; if v != 0 { nz += 1; } } else { differ += 1; first.get_or_insert(format!("probe {} cell [{t}][{j}]", p.label)); } }
                    Err(()) => { pole += 1; first.get_or_insert(format!("probe {} cell [{t}][{j}] pole/bad reduction", p.label)); }
                }
            }
        }
        // shifted-d negative control: residues of probe k against RR at the d of probe k+1 (same prime)
        let q = &probes[(k + 1) % probes.len()];
        let mut sdiff = 0usize;
        for (t, row) in rr.cells.iter().enumerate() {
            for (j, (n, d)) in row.iter().enumerate() {
                if let Ok(v) = cell_residue(n, d, &q.d, &f) { if v != p.residues[t][j] { sdiff += 1; } } else { sdiff += 1; }
            }
        }
        if let Some(w) = first { fails.push(Fail { layer: Layer::ProbeCells, what: format!("{w}; {differ} differ, {pole} poles") }); }
        if sdiff == 0 { fails.push(Fail { layer: Layer::ProbeCells, what: format!("shifted-d control did not detect for probe {}", p.label) }); }
        per.push(json!({"label": p.label, "prime": p.prime, "d": p.d.to_string(), "cells_equal": eq, "cells_differ": differ, "poles": pole,
            "nonzero_residue_cells": nz, "shifted_d_control_cells_differ": sdiff}));
    }
    info.insert("probe_cells".into(), json!({"checks": rr.cells.len() * N_MASTERS * probes.len(), "per_probe": per}));
    fails
}
/// eps = (4 - d)/2 mod p, C(eps)/i mod p from the q triple.
fn born_mod(c: &[Rational], eps: &Fe, f: &Zp64) -> Option<Fe> {
    let mut acc = f.zero();
    for q in c.iter().rev() { acc = f.add(&f.mul(&acc, eps), &rat_mod(q, f)?); }
    Some(acc)
}
fn verify_mod_projections(rr: &Rr, probes: &[Probe], parent: &Sidecar, d3009: &Sidecar, rf: Option<&Reference>,
                          info: &mut serde_json::Map<String, Value>) -> Vec<Fail> {
    let mut fails = vec![]; let mut per = vec![];
    for p in probes {
        let f = Zp64::new(p.prime);
        let Some(dm) = rat_mod(&p.d, &f) else { fails.push(Fail { layer: Layer::ModProjection, what: "d bad reduction".into() }); continue };
        let eps = f.div(&f.sub(&f.to_element(4), &dm), &f.to_element(2));
        let mut row = serde_json::Map::new();
        let mut d3009_proj: Vec<Fe> = vec![];
        for (name, sc) in [("D1314", parent), ("D3009", d3009)] {
            let mut from_rr = vec![f.zero(); N_MASTERS]; let mut from_res = vec![f.zero(); N_MASTERS];
            let mut bad = false;
            for (w, k) in sc.index.iter().enumerate() {
                let Some(cw) = born_mod(&sc.c[w], &eps, &f) else { bad = true; break };
                if f.is_zero(&cw) { continue; }
                for j in 0..N_MASTERS {
                    let (n, d) = &rr.cells[*k][j];
                    match cell_residue(n, d, &p.d, &f) { Ok(v) => f.add_mul_assign(&mut from_rr[j], &cw, &f.to_element(v)), Err(()) => bad = true }
                    f.add_mul_assign(&mut from_res[j], &cw, &f.to_element(p.residues[*k][j]));
                }
            }
            let equal = !bad && from_rr == from_res;
            if !equal { fails.push(Fail { layer: Layer::ModProjection, what: format!("{name} probe {}: projection from RR != from residues", p.label) }); }
            let nz = from_res.iter().filter(|x| !f.is_zero(x)).count();
            row.insert(name.into(), json!({"rr_equals_residue_projection": equal, "nonzero_projected_masters": nz}));
            if name == "D3009" { d3009_proj = from_res; }
        }
        if let Some(rf) = rf {
            if rr.master_r.len() == N_MASTERS {
                let mut ok = 0usize; let mut bad = vec![];
                for (j, r) in rr.master_r.iter().enumerate() {
                    let want = match rf.masters.iter().find(|m| m.r == *r) {
                        Some(m) => match (eval_mod(&m.p, &eps, &f), eval_mod(&m.q, &eps, &f)) {
                            (Some(a), Some(b)) if !f.is_zero(&b) => Some(f.div(&a, &b)), _ => None },
                        None => Some(f.zero()),
                    };
                    if want.as_ref() == Some(&d3009_proj[j]) { ok += 1 } else { bad.push(*r) }
                }
                if !bad.is_empty() { fails.push(Fail { layer: Layer::ModProjection, what: format!("D3009 probe {}: projection != reference at union r {:?}", p.label, &bad[..bad.len().min(5)]) }); }
                row.insert("D3009_vs_reference_columns_equal".into(), ok.into());
            }
        }
        row.insert("label".into(), p.label.clone().into());
        per.push(Value::Object(row));
    }
    info.insert("modular_projections".into(), json!(per));
    fails
}

// ---- E9 exact D3009 projection in Q(eps)
pub struct Summed { pub col: usize, pub p: Poly, pub q: Poly }
pub fn exact_sums(rr: &Rr, sc: &Sidecar) -> Vec<Option<Summed>> {
    let x = var();
    let mut per: BTreeMap<usize, Vec<(Poly, Poly)>> = BTreeMap::new();
    for (w, k) in sc.index.iter().enumerate() {
        let cw = poly_from(sc.c[w].clone(), &x);
        if cw.is_zero() { continue; }
        for (j, (n, d)) in rr.cells[*k].iter().enumerate() {
            if n.is_zero() { continue; }
            let (ne, de) = (subst_d(n), subst_d(d));
            let term = cw.clone() * &ne;
            let e = per.entry(j).or_default();
            if let Some(slot) = e.iter_mut().find(|(dd, _)| *dd == de) { slot.1 = slot.1.clone() + term; } else { e.push((de, term)); }
        }
    }
    let mut out: Vec<Option<Summed>> = (0..N_MASTERS).map(|_| None).collect();
    for (j, parts) in per {
        let mut qd = parts[0].0.clone();
        for (d, _) in &parts[1..] { let g = qd.gcd(d); let (cof, _) = d.quot_rem(&g); qd = qd * &cof; }
        let mut pn = qd.zero();
        for (d, nn) in &parts { let (cof, _) = qd.quot_rem(d); pn = pn + nn.clone() * &cof; }
        if pn.is_zero() { continue; }
        let (p, q) = canonical(&pn, &qd);
        out[j] = Some(Summed { col: j, p, q });
    }
    out
}
fn verify_exact(rr: &Rr, sc: &Sidecar, rf: &Reference, info: &mut serde_json::Map<String, Value>) -> Vec<Fail> {
    let mut fails = vec![];
    let sums = exact_sums(rr, sc);
    let zero: BTreeSet<usize> = rf.zero_idx.iter().copied().collect();
    let mut by_r: BTreeMap<usize, &Summed> = BTreeMap::new();
    let (mut leak, mut present_zero) = (vec![], 0usize);
    for (j, s) in sums.iter().enumerate() {
        let r = rr.master_r[j];
        match s {
            Some(s) => { if zero.contains(&r) { leak.push(r) } else { by_r.insert(r, s); } }
            None => { if zero.contains(&r) { present_zero += 1; } }
        }
    }
    let rr_rs: BTreeSet<usize> = rr.master_r.iter().copied().collect();
    let absent = (0..N_UNION).filter(|r| !rr_rs.contains(r) && zero.contains(r)).count();
    if !leak.is_empty() { fails.push(Fail { layer: Layer::ZeroLeak, what: format!("nonzero D3009 sum on structural zero union r {leak:?}") }); }
    let missing: Vec<usize> = rf.masters.iter().filter(|m| !by_r.contains_key(&m.r)).map(|m| m.r).collect();
    if !missing.is_empty() { fails.push(Fail { layer: Layer::MissingActive, what: format!("missing active r {missing:?}") }); }
    let mut tally: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    let mut first: BTreeMap<Layer, String> = BTreeMap::new();
    let mut rows = vec![];
    for m in &rf.masters {
        let Some(c) = by_r.get(&m.r) else { continue };
        let (Some(vpc), Some(vqc)) = (val(&c.p), val(&c.q)) else { first.entry(Layer::Valuation).or_insert(format!("r={} zero P or Q", m.r)); continue };
        let vc = vpc as i64 - vqc as i64;
        let v_ok = vc == m.val;
        let t0 = (c.p.clone() * &m.q - m.p.clone() * &c.q).is_zero();
        let mut t1 = 0usize;
        for e in &rf.t1 {
            let (qr, qc) = (m.q.evaluate(e), c.q.evaluate(e));
            if !qr.is_zero() && !qc.is_zero() && m.p.evaluate(e) / &qr == c.p.evaluate(e) / &qc { t1 += 1; }
        }
        let mut t2 = 0usize; let mut badred = 0usize;
        for &pr in &rf.t2p {
            let f = Zp64::new(pr);
            for e in &rf.t2e {
                let r = (|| { let x = rat_mod(e, &f)?; let a = eval_mod(&c.p, &x, &f)?; let b = eval_mod(&m.q, &x, &f)?;
                    let cc = eval_mod(&m.p, &x, &f)?; let d = eval_mod(&c.q, &x, &f)?;
                    if f.is_zero(&b) || f.is_zero(&d) { return None; } Some(f.mul(&a, &b) == f.mul(&cc, &d)) })();
                match r { Some(true) => t2 += 1, Some(false) => {}, None => badred += 1 }
            }
        }
        // one truncated expansion through order H5 per side; its witness is shared by the H4 and H5 windows
        let (h4, h5, wit) = match (laurent(&m.p, &m.q, rf.h5), laurent(&c.p, &c.q, rf.h5)) {
            (Some(lr), Some(lc)) => {
                let wit = lr.witness_ok && lc.witness_ok;
                let lo = lr.start.min(lc.start);
                (wit && (lo..=rf.h4).all(|o| laurent_at(&lr, o) == laurent_at(&lc, o)), wit && laurent_at(&lr, rf.h5) == laurent_at(&lc, rf.h5), wit)
            }
            _ => (false, false, false),
        };
        let n1 = rf.t1.len(); let n2 = rf.t2p.len() * rf.t2e.len();
        for (l, ok, k) in [(Layer::Valuation, v_ok, "valuation"), (Layer::Tier0, t0, "tier0"), (Layer::Tier1, t1 == n1, "tier1"),
                           (Layer::Tier2, t2 == n2, "tier2"), (Layer::H4, h4, "H4"), (Layer::H5, h5, "H5")] {
            let e = tally.entry(k).or_default(); if ok { e.0 += 1 } else { e.1 += 1; first.entry(l).or_insert(format!("r={}", m.r)); }
        }
        rows.push(json!({"r": m.r, "rr_column": c.col, "valuation": vc, "valuation_ok": v_ok, "tier0": t0, "tier1_ok": t1, "tier2_ok": t2,
            "tier2_bad_reduction": badred, "H4": h4, "H5": h5, "laurent_witness": wit}));
    }
    for (l, s) in first { fails.push(Fail { layer: l, what: format!("first failing {s}") }); }
    info.insert("exact_D3009".into(), json!({"nonzero_columns": sums.iter().filter(|s| s.is_some()).count(), "active_present": by_r.len(),
        "present_zero_columns": present_zero, "absent_structural": absent, "structural_zero_total": present_zero + absent,
        "leakage": leak, "missing_active": missing, "tally_pass_fail": tally.iter().map(|(k, (a, b))| (k.to_string(), json!([a, b]))).collect::<serde_json::Map<_, _>>(),
        "per_master": rows, "windows_pooled": false, "laurent_witness_shared_by_H4_H5": true}));
    fails
}

/// Run every layer after integrity; failures are collected, dependent layers are skipped when their inputs failed
/// and every skip is reported with its reason (a skipped layer is not a pass).
pub fn verify(dec: &Decoded) -> Report {
    let mut rep = Report { failures: vec![], info: serde_json::Map::new() };
    let mut info = serde_json::Map::new();
    let gram = check(&mut rep, verify_event(&dec.event, &mut info));
    check(&mut rep, verify_chart(&dec.chart, gram.as_ref(), &mut info));
    let rf = check(&mut rep, verify_reference(&dec.reference, &mut info));
    let rr = check(&mut rep, verify_rr(&dec.rr, rf.as_ref().map(|r| &r.union), &dec.pins, &mut info));
    let mut soft = vec![];
    let sides = match &rr { Some(rr) => check(&mut rep, verify_signed(&dec.signed, &rr.targets, &mut soft, &mut info)), None => None };
    for f in soft { rep.push(f); }
    let probes = check(&mut rep, parse_probes(&dec.probes));
    if let (Some(rr), Some(pr)) = (&rr, &probes) {
        for f in verify_probe_cells(rr, pr, &mut info) { rep.push(f); }
        if let Some((p, d)) = &sides { for f in verify_mod_projections(rr, pr, p, d, rf.as_ref(), &mut info) { rep.push(f); } }
    }
    let bound = rr.as_ref().map(|r| r.master_r.len() == N_MASTERS).unwrap_or(false);
    if let (Some(rr), Some((_, d)), Some(rf)) = (&rr, &sides, &rf) {
        if bound { for f in verify_exact(rr, d, rf, &mut info) { rep.push(f); } }
    }
    let why = |ok: bool, r: &str| if ok { None } else { Some(r.to_string()) };
    let layers: Vec<(&str, Option<String>)> = vec![
        ("event", None), ("chart", None), ("reference", None), ("rr", None),
        ("signed", why(rr.is_some(), "rr failed: parent targets unavailable")),
        ("probes", None),
        ("probe_cells", why(rr.is_some() && probes.is_some(), "rr or probe tuples failed")),
        ("modular_projections", why(rr.is_some() && probes.is_some() && sides.is_some(), "rr, probe tuples or signed sidecars failed")),
        ("modular_reference_columns", why(rr.is_some() && probes.is_some() && sides.is_some() && rf.is_some() && bound, "rr, probes, signed, reference or alias binding failed")),
        ("exact_D3009", why(rr.is_some() && sides.is_some() && rf.is_some() && bound, "rr, signed, reference or alias binding failed")),
    ];
    info.insert("layers_run".into(), json!(layers.iter().filter(|x| x.1.is_none()).map(|x| x.0).collect::<Vec<_>>()));
    info.insert("layers_skipped".into(), Value::Object(layers.iter().filter_map(|(k, r)| r.as_ref().map(|r| (k.to_string(), json!(r)))).collect()));
    info.insert("data_classes".into(), json!({"public_reference": ["reference.json"], "shared_input": ["event.json", "chart.json", "signed.json.br"],
        "fresh_independent": ["rr.json.br", "probes.json.br"]}));
    info.insert("input_pins".into(), json!(if dec.pins.release { "compiled release pins" } else { "test-supplied pins (not a release verdict)" }));
    rep.info = info;
    rep
}

fn read_bounded(path: &std::path::Path, cap: u64) -> Result<Vec<u8>, Fail> {
    use std::io::Read;
    let io = |e: std::io::Error| Fail { layer: Layer::Usage, what: format!("read fixture: {}", e.kind()) };
    let md = std::fs::symlink_metadata(path).map_err(io)?;
    if !md.file_type().is_file() { return fail(Layer::Integrity, "fixture entry is not a regular file (symlinks refused)"); }
    if md.len() > cap { return fail(Layer::Integrity, "fixture entry over size bound"); }
    let f = std::fs::File::open(path).map_err(io)?;
    let fm = f.metadata().map_err(io)?;
    { use std::os::unix::fs::MetadataExt; if !fm.is_file() || fm.ino() != md.ino() || fm.dev() != md.dev() { return fail(Layer::Integrity, "fixture entry changed while opening"); } }
    let mut out = vec![];
    f.take(cap + 1).read_to_end(&mut out).map_err(io)?;
    if out.len() as u64 > cap { return fail(Layer::Integrity, "fixture entry over size bound"); }
    Ok(out)
}
/// Read a fixture directory: manifest.json plus exactly the six listed files. Every entry must be a regular file
/// (symlinks refused), entry count and sizes are bounded, and reads never exceed the bounds.
pub fn read_fixture_dir(dir: &std::path::Path) -> Result<(Vec<u8>, BTreeMap<String, Vec<u8>>), Fail> {
    let io = |e: std::io::Error| Fail { layer: Layer::Usage, what: format!("read fixture: {}", e.kind()) };
    let m = read_bounded(&dir.join("manifest.json"), MAX_MANIFEST_BYTES)?;
    let mut files = BTreeMap::new();
    for (n, e) in std::fs::read_dir(dir).map_err(io)?.enumerate() {
        if n >= MAX_DIR_ENTRIES { return fail(Layer::Integrity, "too many fixture entries"); }
        let e = e.map_err(io)?;
        let name = e.file_name().to_string_lossy().to_string();
        if name == "manifest.json" { continue; }
        if !e.file_type().map_err(io)?.is_file() { return fail(Layer::Integrity, format!("fixture entry {name:?} is not a regular file")); }
        files.insert(name, read_bounded(&e.path(), MAX_FILE_BYTES)?);
    }
    Ok((m, files))
}
/// Release verification: compiled input pins, no override.
pub fn verify_bytes(manifest: &[u8], files: &BTreeMap<String, Vec<u8>>) -> Report { verify_bytes_with(manifest, files, &Pins::release()) }
/// Verification against explicit input pins (tests re-pin mutated fixtures to reach deeper layers).
pub fn verify_bytes_with(manifest: &[u8], files: &BTreeMap<String, Vec<u8>>, pins: &Pins) -> Report {
    match decode(manifest, files, pins) {
        Ok(d) => { let mut r = verify(&d); r.info.insert("fixture_content_sha256".into(), json!(st(get(&d.manifest, "content_sha256", "").unwrap(), "").unwrap())); r }
        Err(f) => Report { failures: vec![f], info: serde_json::Map::new() },
    }
}
