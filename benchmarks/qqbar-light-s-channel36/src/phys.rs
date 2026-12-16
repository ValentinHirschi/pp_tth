//! The 36 registered terms, their exact coefficient functions (archived process rules, parsed at
//! run time from pinned files), grouped reductions per distinct class, and the event evaluator.
use crate::alg::*;
use crate::kin::*;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use symbolica::prelude::*;

pub const FORMS_SHA: &str = "e9870d0cc24b3fcc795f2719bd70679c07734164fcc63c554e0e8d584e2f4072";
pub const COEFFS_SHA: &str = "2743ecec371a1421dbca9fb223b2e1a8a4758faccab4ad71edc7b1fd575dc9ed";
pub const IDS_SHA: &str = "5e2496c190744411113f2a81c3e12a5b875b95e17b90efb9938ebed0228a5fbe";

pub const L1: &str = "benchmarks/qqbar-bridge-partners | s-channel-bubble-chain-gluon-ghost | n_l (pure light)";
pub const L2: &str = "benchmarks/qqbar-light-gluon-polarization14 | s-channel-gluon-two-loop-self-energy | n_l (pure light)";
pub const L3: &str = "benchmarks/qqbar-bridge-partners | one-loop-incoming-vertex-x-light-bubble | n_l (pure light)";
pub const L4: &str = "benchmarks/qqbar-incoming-nonabelian | coupled-incoming-vertex-light-loop | n_l (pure light)";

/// (label, name, id, side, unit)
pub const REG: [(&str, &str, &str, usize, &str); 36] = [
    (L1, "D000", "7fabd43c620d3009b026387be27f118c", 0, "ghost_bubble"),
    (L1, "D001", "5f2aeb5d0d853f934f53e6ca4eacbec6", 0, "ghost_bubble"),
    (L1, "D002", "f9537b6011856bd92172d60092820248", 1, "ghost_bubble"),
    (L1, "D003", "8cdda415e6b1a41348bfa40d05b29372", 1, "ghost_bubble"),
    (L1, "D012", "3468fcf6cc4a642beaef0b8cdb1afaee", 0, "gluon_bubble"),
    (L1, "D013", "73d5cb705f80d8abc9111fc4615e0836", 0, "gluon_bubble"),
    (L1, "D015", "9e03a633f319ecab068cd130f21197da", 1, "gluon_bubble"),
    (L1, "D016", "dd7074ad8650612b108dd1cd20ea21e2", 1, "gluon_bubble"),
    (L2, "D014", "42c31d674c5d96cd54294e7b5db0b880", 0, "pol_dressed"),
    (L2, "D017", "acd7e44e6c1e3c2d59ebbc7112596a8c", 1, "pol_dressed"),
    (L2, "D031", "4384ebbbdea5a0052da9d239f4b9cd2c", 0, "pol_triangle"),
    (L2, "D033", "7b73a880e51a22b531de68fe3c64be4c", 0, "pol_triangle"),
    (L2, "D036", "7fb2a23dc509fd257149a1cb3ed72468", 1, "pol_triangle"),
    (L2, "D038", "72784d84442fa855bef7dc0c47c80308", 1, "pol_triangle"),
    (L2, "D086", "1df2413a8f3d1838e101463ea843a32b", 0, "pol_tadpole"),
    (L2, "D087", "99cae7bee4e2c49262d897b925581125", 1, "pol_tadpole"),
    (L2, "D091", "410e49c37a2fe94f307f0f631410c756", 0, "pol_CF"),
    (L2, "D092", "59a4b93ae0d1493537f31ec5148c8ad0", 0, "pol_CF"),
    (L2, "D093", "e210d68e707279af76684148dbf1f43a", 0, "pol_mixed"),
    (L2, "D099", "329007c0634c005f53afa9eec7950d02", 1, "pol_CF"),
    (L2, "D100", "50a95e3e3fe6ced55a15be2895f9ff5c", 1, "pol_CF"),
    (L2, "D101", "cd515a2b764694bf161e389525c7cc96", 1, "pol_mixed"),
    (L3, "D030", "6be738a3ccac6fe96021576939fc57fc", 0, "vertex_NA"),
    (L3, "D035", "87255ca32989f3390dbf135fdeb866f8", 1, "vertex_NA"),
    (L3, "D094", "a34433dc1e937f1ba8d4b3326018683e", 0, "vertex_A"),
    (L3, "D102", "5afcf6afa5ab039b36f526d71ee38a2a", 1, "vertex_A"),
    (L4, "D032", "9a6b855d24011a097e77176684e4bc1c", 0, "dressed_ggg"),
    (L4, "D034", "b3433cc47ef3ba8522f2e8b864524230", 0, "dressed_ggg"),
    (L4, "D037", "14132c80d37955d9958657d66a615018", 1, "dressed_ggg"),
    (L4, "D039", "ef70f346655817a5fa23fa4095d26b3c", 1, "dressed_ggg"),
    (L4, "D096", "116608dd2fe537eb953fb6fb521a3b42", 0, "light_triangle"),
    (L4, "D097", "84a4d95ef0b6efd522588d1e59ad14d4", 0, "light_triangle"),
    (L4, "D098", "7b8171dbccf7da2b6ad8b3c3cfff2c62", 0, "control_D098_D106"),
    (L4, "D104", "3a17e684ba3a9b6b9328df726910c63e", 1, "light_triangle"),
    (L4, "D105", "985b6b15bf4829f5270421cee2ae8790", 1, "light_triangle"),
    (L4, "D106", "e51c1b18f3c762ab0e9d3a0ab5b970de", 1, "control_D098_D106"),
];

/// 12 unit kinds x 2 Born sides = 24 grouped units
pub const UNITS: [&str; 12] = [
    "gluon_bubble", "ghost_bubble", "vertex_A", "vertex_NA", "pol_CF", "pol_mixed", "pol_triangle", "pol_dressed", "pol_tadpole", "dressed_ggg", "light_triangle", "control_D098_D106",
];
pub const N_GROUPED_UNITS: usize = 24;

/// intended partition: unit key -> member graphs (exactly the 36 registered IDs, each once)
pub fn partition_json() -> Value {
    let mut m: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for u in UNITS.iter() {
        for side in 0..2 {
            m.insert(format!("{u}/{}", ["t", "tbar"][side]), REG.iter().filter(|r| r.4 == *u && r.3 == side).map(|r| r.1.to_string()).collect());
        }
    }
    serde_json::to_value(m).unwrap()
}
pub fn groups_json() -> Value {
    json!(groups().into_iter().map(|(g, us)| (g.to_string(), us)).collect::<BTreeMap<String, Vec<&str>>>())
}
/// provenance of the two hard-coded exact zeros (NOT stated in forms.json)
pub fn zero_provenance() -> Value {
    json!({
        "ids": ["D086", "D087"],
        "statement": "four-gluon tadpole with a light bubble: scaleless, exactly zero in dimensional regularization; hard-coded as an empty term list (phys.rs graph_terms)",
        "pinned_sources_at_2715ff41": [
            "benchmarks/qqbar-light-gluon-polarization14/README.md line 15 (table: exactly zero, scaleless) and line 72 (Pi_T = Pi_L = 0)",
            "benchmarks/qqbar-light-gluon-polarization14/analyse.py line 46 (subset four_gluon_tadpoles_2 = D086:zero, D087:zero)"
        ],
        "not_in": "qqbar-light-gluon-polarization14/forms.json (0 mentions; an earlier citation of forms.json for this statement was wrong)"
    })
}
pub fn groups() -> Vec<(&'static str, Vec<&'static str>)> {
    vec![
        ("G1a_bubble_chains8", vec!["gluon_bubble", "ghost_bubble"]),
        ("G1b_incoming_products4", vec!["vertex_A", "vertex_NA"]),
        ("G1_bridge12", vec!["gluon_bubble", "ghost_bubble", "vertex_A", "vertex_NA"]),
        ("G2_polarization14", vec!["pol_CF", "pol_mixed", "pol_triangle", "pol_dressed", "pol_tadpole"]),
        ("G2_new_CA_dressed_plus_triangles", vec!["pol_triangle", "pol_dressed"]),
        ("G3_incoming_class8", vec!["dressed_ggg", "light_triangle"]),
        ("G3_coupled10", vec!["dressed_ggg", "light_triangle", "control_D098_D106"]),
        ("all36", vec!["gluon_bubble", "ghost_bubble", "vertex_A", "vertex_NA", "pol_CF", "pol_mixed", "pol_triangle", "pol_dressed", "pol_tadpole", "dressed_ggg", "light_triangle", "control_D098_D106"]),
    ]
}

pub fn ids_json() -> Value {
    let mut m: BTreeMap<String, BTreeMap<String, String>> = BTreeMap::new();
    for (l, n, i, _, _) in REG.iter() {
        m.entry(l.to_string()).or_default().insert(n.to_string(), i.to_string());
    }
    serde_json::to_value(m).unwrap()
}
pub fn sha_hex(b: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(b).iter().map(|x| format!("{x:02x}")).collect()
}
pub fn compact(v: &Value) -> String {
    serde_json::to_string(v).unwrap()
}

// ------------------------------------------------------------------ coefficient construction
fn cf() -> Rational {
    qq(4, 3)
}
fn ca() -> Rational {
    q(3)
}
fn tf() -> Rational {
    qq(1, 2)
}
fn rg_gammas() -> Vec<(Lf, i32)> {
    vec![(Lf::new(q(1), q(1)), 1), (Lf::new(q(1), q(-1)), 2), (Lf::new(q(1), q(-2)), -1)]
}
/// one-loop closed forms (Euclidean, s = -1, mu = 1, no 1/16pi^2): B0 and s*C0
fn b0() -> Term {
    Term { coef: RatFn::new(Poly::c(q(1)), Poly(vec![q(0), q(1), q(-2)])), gammas: rg_gammas() }
}
fn sc0() -> Term {
    Term { coef: RatFn::new(Poly::c(q(1)), Poly(vec![q(0), q(0), q(1)])), gammas: rg_gammas() }
}
fn dpoly(c0: i64, c1: i64) -> Poly {
    // c0 + c1 D  with D = 4 - 2 eps
    Poly(vec![q(c0 + 4 * c1), q(-2 * c1)])
}
pub fn g1_factor(name: &str) -> Vec<Term> {
    match name {
        "pi_q" => vec![b0().with_coef(&RatFn::new(dpoly(-2, 1).scale(&(tf() * &q(-2))), dpoly(-1, 1)))],
        "pi_gl" => vec![b0().with_coef(&RatFn::new(dpoly(-5, 6).scale(&ca()), dpoly(-4, 4)))],
        "pi_gh" => vec![b0().with_coef(&RatFn::new(Poly::c(ca()), dpoly(-4, 4)))],
        "F_A" => {
            let c = cf() - &(ca() * &qq(1, 2));
            vec![sc0().with_coef(&RatFn::c(c.clone() * &q(-2))), b0().with_coef(&RatFn::new(Poly(vec![q(3), q(2)]).scale(&(-c)), Poly::c(q(1))))]
        }
        "F_NA" => vec![b0().with_coef(&RatFn::c(ca() * &qq(-1, 2)))],
        _ => panic!("factor"),
    }
}
fn prod(a: &[Term], b: &[Term]) -> Vec<Term> {
    let mut o = vec![];
    for x in a {
        for y in b {
            o.push(x.mul(y));
        }
    }
    o
}

pub struct Inputs {
    pub forms: Value,
    pub coeffs: Value,
}
/// The two analytic coefficient inputs, read directly from the same repository by public relative
/// paths (repository root given explicitly). Both are sha256-pinned; nothing reference-derived is read.
pub const FORMS_PATH: &str = "benchmarks/qqbar-light-gluon-polarization14/forms.json";
pub const COEFFS_PATH: &str = "benchmarks/qqbar-incoming-nonabelian/coeffs.json";
pub fn coefficient_provenance() -> Value {
    json!([
        {"path": FORMS_PATH, "sha256": FORMS_SHA, "role": "symbolic per-graph coefficient forms and master normalizations (14 polarization graphs); no event values"},
        {"path": COEFFS_PATH, "sha256": COEFFS_SHA, "role": "exact rational coefficient functions (10 incoming non-abelian graphs); no event values"}
    ])
}
pub fn load_inputs(repo_root: &str, files_read: &mut Vec<String>) -> Result<Inputs, String> {
    let rd = |f: &str, sha: &str, fr: &mut Vec<String>| -> Result<Value, String> {
        let p = std::path::Path::new(repo_root).join(f);
        let b = std::fs::read(&p).map_err(|e| format!("GUARD[input]: <repo>/{f}: {e}"))?;
        let h = sha_hex(&b);
        if h != sha {
            return Err(format!("GUARD[pin]: pin mismatch for <repo>/{f}: {h} != {sha}"));
        }
        fr.push(format!("{f} sha256={h}"));
        serde_json::from_slice(&b).map_err(|e| format!("GUARD[input]: {f}: {e}"))
    };
    Ok(Inputs { forms: rd(FORMS_PATH, FORMS_SHA, files_read)?, coeffs: rd(COEFFS_PATH, COEFFS_SHA, files_read)? })
}

fn qv(v: &Value) -> Rational {
    parse_q(v.as_str().expect("rational string")).expect("rational")
}
fn polyv(v: &Value) -> Poly {
    Poly(v.as_array().unwrap().iter().map(qv).collect())
}

/// group-2 masters as defined by forms.json (norm x prod Gamma(1+c eps)^e)
fn forms_master(inp: &Inputs, m: &str) -> Term {
    let mm = &inp.forms["masters"][m];
    let num = polyv(&mm["norm"]["num_eps_low_first"]);
    let den = polyv(&mm["norm"]["den_eps_low_first"]);
    let mut g = vec![];
    for (c, e) in mm["gamma_signature"].as_object().unwrap() {
        g.push((Lf::new(q(1), parse_q(c).unwrap()), e.as_i64().unwrap() as i32));
    }
    Term { coef: RatFn::new(num, den), gammas: g }
}
/// native derivation of the same masters by nested bubbles: P = G2(1,1)^2, U = G2(1,1) G2(eps,1)
pub fn native_pol_master(m: &str) -> Term {
    let one = Lf::int(1);
    match m {
        "P" => g2(&one, &one).mul(&g2(&one, &one)),
        "U" => g2(&one, &one).mul(&g2(&Lf::new(q(0), q(1)), &one)),
        _ => panic!(),
    }
}
fn ratfn_v(v: &Value) -> RatFn {
    let num = polyv(&v["num_eps_low_first"]);
    let den = polyv(&v["den_eps_low_first"]);
    if num.0.is_empty() {
        return RatFn::c(q(0));
    }
    RatFn::new(num, den)
}

/// exact terms of K_G (Euclidean, s = -1, mu = 1, per (16 pi^2)^2 stripped), per graph name
pub fn graph_terms(inp: &Inputs, name: &str, which: &str) -> Result<Vec<Term>, String> {
    let g1 = |x: &str| prod(&g1_factor("pi_q"), &g1_factor(x));
    match name {
        "D000" | "D001" | "D002" | "D003" => Ok(g1("pi_gh")),
        "D012" | "D013" | "D015" | "D016" => Ok(g1("pi_gl")),
        "D094" | "D102" if which != "ibp" => Ok(g1("F_A")),
        "D030" | "D035" if which != "ibp" => Ok(g1("F_NA")),
        "D086" | "D087" => Ok(vec![]), // scaleless four-gluon tadpole: exact zero
        _ => {
            if let Some(gr) = inp.forms["graphs"].get(name) {
                let su3 = qv(&gr["phase_times_colour"]["SU3"]);
                let kt = &gr["K_T"]["alpha^0"];
                let mut t = vec![];
                for (cm, m) in [("c_P", "P"), ("c_U", "U")] {
                    let c = ratfn_v(&kt[cm]);
                    if c.is_zero() {
                        continue;
                    }
                    t.push(forms_master(inp, m).with_coef(&c.scale(&su3)));
                }
                return Ok(t);
            }
            if let Some(gr) = inp.coeffs["graphs"].get(name) {
                let pre = &gr["prefactor"];
                if !qv(&pre[1]).is_zero() {
                    return Err("complex prefactor".into());
                }
                let pre = qv(&pre[0]);
                let props: Vec<V4> = gr["family"]["props"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|p| {
                        let mut v = [0i64; 4];
                        for pair in p.as_array().unwrap() {
                            let k = pair[0].as_str().unwrap();
                            let c = pair[1].as_i64().unwrap();
                            let i = match k {
                                "k1" => 0,
                                "k2" => 1,
                                "p1" => 2,
                                "p2" => 3,
                                _ => panic!("basis"),
                            };
                            v[i] += c;
                        }
                        v
                    })
                    .collect();
                let mut t = vec![];
                for (nu_s, pq) in gr["masters"].as_object().unwrap() {
                    let nu: Vec<i64> = nu_s.split(',').map(|x| x.parse().unwrap()).collect();
                    let m = master(&props, &nu)?;
                    let p = Poly::from_d(&pq["P"].as_array().unwrap().iter().map(qv).collect::<Vec<_>>());
                    let qd = Poly::from_d(&pq["Q"].as_array().unwrap().iter().map(qv).collect::<Vec<_>>());
                    t.push(m.with_coef(&RatFn::new(p.scale(&pre), qd)));
                }
                return Ok(t);
            }
            Err(format!("no coefficients for {name}"))
        }
    }
}

// ------------------------------------------------------------------ setup (invariant independent)
pub struct UnitSer {
    pub key: String, // unit/side or graph name
    pub members: Vec<String>,
    pub side: usize,
    pub exact: Vec<Atom>, // LO..=HI
    pub num: Vec<Float>,
    pub terms: Vec<Term>,
    pub kept: usize,
    pub pruned: usize,
}
pub struct Setup {
    pub prec: u32,
    pub sy: Syms,
    pub cs: Consts,
    pub units: Vec<UnitSer>,
    pub diag: Vec<UnitSer>,
    pub born: BornPolys,
    pub stage_s: BTreeMap<String, f64>,
    pub files_read: Vec<String>,
}

pub fn build_unit(inp: &Inputs, sy: &Syms, cs: &Consts, key: &str, members: &[&str], side: usize, which: &str) -> Result<UnitSer, String> {
    let mut terms = vec![];
    for m in members {
        terms.extend(graph_terms(inp, m, which)?);
    }
    let red = reduce_terms(&terms);
    let (exact, kept, pruned) = exact_series(sy, &red)?;
    let num = exact.iter().map(|a| eval_atom(a, cs)).collect::<Result<Vec<_>, _>>()?;
    Ok(UnitSer { key: key.to_string(), members: members.iter().map(|s| s.to_string()).collect(), side, exact, num, terms, kept, pruned })
}

pub fn setup(repo_root: &str, prec: u32, diag: bool) -> Result<Setup, String> {
    let mut st = BTreeMap::new();
    let t = std::time::Instant::now();
    let mut files_read = vec![];
    // identity gate
    let ih = sha_hex(compact(&ids_json()).as_bytes());
    if ih != IDS_SHA {
        return Err(format!("registered ID set hash mismatch {ih}"));
    }
    let inp = load_inputs(repo_root, &mut files_read)?;
    // cross-check names/ids against the coefficient files
    for (_, n, id, _, _) in REG.iter() {
        for src in [&inp.forms["graphs"], &inp.coeffs["graphs"]] {
            if let Some(g) = src.get(*n) {
                if g["id"].as_str() != Some(*id) {
                    return Err(format!("id mismatch for {n}"));
                }
            }
        }
    }
    st.insert("load_inputs_and_identity".into(), t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    let sy = Syms::new();
    let cs = consts(&sy, prec);
    st.insert("numeric_constants".into(), t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    let born = born_polys();
    st.insert("born_trace_derivation".into(), t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    let mut units = vec![];
    for u in UNITS.iter().filter(|u| !u.is_empty()) {
        for side in 0..2 {
            let mem: Vec<&str> = REG.iter().filter(|r| r.4 == *u && r.3 == side).map(|r| r.1).collect();
            units.push(build_unit(&inp, &sy, &cs, &format!("{u}/{}", ["t", "tbar"][side]), &mem, side, "closed")?);
        }
    }
    st.insert("grouped_reduction_and_exact_series_24_units".into(), t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    let mut dg = vec![];
    if diag {
        for r in REG.iter() {
            dg.push(build_unit(&inp, &sy, &cs, r.1, &[r.1], r.3, "closed")?);
        }
    }
    st.insert("per_graph_diagnostic_series_36".into(), t.elapsed().as_secs_f64());
    Ok(Setup { prec, sy, cs, units, diag: dg, born, stage_s: st, files_read })
}

// ------------------------------------------------------------------ event evaluation
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Mut {
    None,
    Branch,
    Conj,
    ColourSignG2,
    OverallSign,
    Scale2,
    OrderShift,
    BornSwapUnit, // swap side of vertex_A units only
    ExpTwice,
}

pub type Ser = Vec<Complex<Float>>; // orders LO..=1

pub struct EvalOut {
    pub units: BTreeMap<String, Ser>, // per chart key "mu|meas" -> unit key
    pub charts: BTreeMap<String, BTreeMap<String, Ser>>,
}

pub fn cz(p: u32) -> Complex<Float> {
    Complex::new(Float::with_val(p, 0), Float::with_val(p, 0))
}

/// value series of one unit: 2 <B|B_side> / (16 pi^2)^2 * K(eps) * exp(2 eps (ln(mu^2/s) + i pi)) [* e^{2 gE eps}]
pub fn unit_series(k: &[Float], ov: &Float, s: &Float, mu2: &Float, exp_meas: bool, cs: &Consts, m: Mut) -> Ser {
    let p = cs.prec;
    let z = Float::with_val(p, 0);
    let pi = cs.pi.clone();
    let ipi = if m == Mut::Branch { -pi.clone() } else { pi.clone() };
    let mu2e = if m == Mut::Scale2 { mu2.clone() * z.from_i64(2) } else { mu2.clone() };
    let x = Complex::new((mu2e / s.clone()).log() * z.from_i64(2), ipi * z.from_i64(2));
    let nmax = (1 - LO) as usize + 1;
    // F_j = x^j / j!
    let mut f = vec![Complex::new(z.one(), z.clone())];
    for j in 1..=nmax {
        let prev = f[j - 1].clone();
        f.push(prev * &x / Complex::new(z.from_i64(j as i64), z.clone()));
    }
    let mut times = if exp_meas { 1 } else { 0 };
    if m == Mut::ExpTwice && exp_meas {
        times = 2;
    }
    for _ in 0..times {
        let g = cs.ge.clone() * z.from_i64(2);
        let mut gser = vec![Complex::new(z.one(), z.clone())];
        for j in 1..=nmax {
            let prev = gser[j - 1].clone();
            gser.push(prev * Complex::new(g.clone() / z.from_i64(j as i64), z.clone()));
        }
        let mut nf = vec![];
        for i in 0..=nmax {
            let mut acc = cz(p);
            for j in 0..=i {
                acc = acc + f[j].clone() * &gser[i - j];
            }
            nf.push(acc);
        }
        f = nf;
    }
    let sixteenpi2 = pi.clone() * &pi * z.from_i64(16);
    let mut norm = ov.clone() * z.from_i64(2) / (sixteenpi2.clone() * &sixteenpi2);
    if m == Mut::OverallSign {
        norm = -norm;
    }
    let mut out = vec![];
    for o in LO..=1 {
        let mut acc = cz(p);
        for j in 0..=((o - LO) as usize) {
            let ki = (o - LO) as usize - j; // K index of order o - j
            acc = acc + f[j].clone() * Complex::new(k[ki].clone(), z.clone());
        }
        let mut v = acc * Complex::new(norm.clone(), z.clone());
        if m == Mut::Conj {
            v = v.conj();
        }
        out.push(v);
    }
    if m == Mut::OrderShift {
        out.rotate_right(1);
        out[0] = cz(p);
    }
    out
}

pub fn add_ser(a: &Ser, b: &Ser) -> Ser {
    a.iter().zip(b.iter()).map(|(x, y)| x.clone() + y).collect()
}

pub struct EventResult {
    pub ov: [Float; 2],
    pub ov_exact: [Rational; 2],
    pub s: Float,
    pub charts: BTreeMap<String, BTreeMap<String, Ser>>, // chart -> name -> series
}

pub fn evaluate(su: &Setup, ev: &Event, mus: &[(&str, Rational)], m: Mut, diag: bool) -> EventResult {
    let p = su.prec;
    let z = Float::with_val(p, 0);
    let ovq = born_exact(&su.born, ev);
    let ov = [z.from_rational(&ovq[0]), z.from_rational(&ovq[1])];
    let s = z.from_rational(&s_of(ev));
    let mut charts = BTreeMap::new();
    for (mname, mu2q) in mus {
        let mu2 = z.from_rational(mu2q);
        for (meas, ex) in [("raw", false), ("exp", true)] {
            let mut tab: BTreeMap<String, Ser> = BTreeMap::new();
            for u in &su.units {
                let mut side = u.side;
                if m == Mut::BornSwapUnit && u.key.starts_with("vertex_A") {
                    side = 1 - side;
                }
                let mut k = u.num.clone();
                if m == Mut::ColourSignG2 && u.key.starts_with("pol_") {
                    k = k.into_iter().map(|x| -x).collect();
                }
                tab.insert(format!("unit:{}", u.key), unit_series(&k, &ov[side], &s, &mu2, ex, &su.cs, m));
            }
            if diag {
                for u in &su.diag {
                    tab.insert(format!("graph:{}", u.key), unit_series(&u.num, &ov[u.side], &s, &mu2, ex, &su.cs, Mut::None));
                }
            }
            // sub-unit totals and groups
            let units: Vec<String> = tab.keys().filter(|k| k.starts_with("unit:")).cloned().collect();
            let zero: Ser = (LO..=1).map(|_| cz(p)).collect();
            let mut sums: BTreeMap<String, Ser> = BTreeMap::new();
            for u in UNITS.iter().filter(|u| !u.is_empty()) {
                let mut acc = zero.clone();
                for k in &units {
                    if k[5..].split('/').next() == Some(u) {
                        acc = add_ser(&acc, &tab[k]);
                    }
                }
                sums.insert(format!("sub:{u}"), acc);
            }
            for (g, us) in groups() {
                let mut acc = zero.clone();
                for u in us {
                    acc = add_ser(&acc, &sums[&format!("sub:{u}")]);
                }
                tab.insert(format!("group:{g}"), acc);
            }
            for (k, v) in sums {
                tab.insert(k, v);
            }
            charts.insert(format!("{mname}|{meas}"), tab);
        }
    }
    EventResult { ov, ov_exact: ovq, s, charts }
}

pub fn fstr(x: &Float) -> String {
    format!("{:.30e}", x)
}
pub fn ser_json(s: &Ser) -> Value {
    json!({
        "orders": (LO..=1).collect::<Vec<i32>>(),
        "two_re": s.iter().map(|c| fstr(&c.re)).collect::<Vec<_>>(),
        "two_im": s.iter().map(|c| fstr(&c.im)).collect::<Vec<_>>(),
        "exact_zero_re": s.iter().map(|c| c.re.is_zero()).collect::<Vec<_>>(),
        "exact_zero_im": s.iter().map(|c| c.im.is_zero()).collect::<Vec<_>>(),
    })
}
