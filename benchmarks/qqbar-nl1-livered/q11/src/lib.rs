//! hepkit-q11: q11 role of the pp-tth-nl1-v1 contract.
//!
//! Bare complex 2<B|M2> (unaveraged, HV, unit g_s and Htt vertex, (16 pi^2)^-2 included, GeV^-2, per n_l, n_h = 1)
//! of the eleven factorisable light-bubble x one-loop top-current graphs D042 D045 D048 D125 D126 D127 D129 D143 D148
//! D155 D158 for q qbar -> t tbar H, summed as one group, at exp measure and mu = mt, mt = 1733/10 GeV,
//! h = mH^2/mt^2 = 1562500/3003289, orders eps^-4..eps^0.
//!
//! HV projection: the physical Born is 4-dimensional (external spin states, light current j^a with a = 0..3);
//! every Dirac matrix, loop momentum and internal index inside the loops is D-dimensional. The open top chain is
//! projected with P(X) = tr_extra(X)/d_extra and contracted with the 4-dim light tensor: output = Itil x S4 only.
//! The extra-index continuation E is computed only in the separate diagnostic route `validate`.
//!
//! Fast route: analytic eps-Taylor log moments (fast.rs) instead of 128 eps samples per node; numerator D-polynomial
//! fitted from odd and even Clifford algebras D = 4,5,6,7 with holdout D = 8; physical row only. Uncertainty per word
//! and order = |N_hi - N_lo| + |contour lam - lam2 at N_lo| (absolute), propagated with absolute values.
//! One math thread; Numerica (+ sha2, serde_json) only.
//!
//! Portable use: `evaluate(input)` is the contract entry point. `Q11::setup()` performs the one-time process setup and
//! returns a reusable evaluator whose `evaluate`/`evaluate_full` run the complete fresh event path for every call
//! (no per-event cache). Every evaluation runs on a dedicated worker thread with a 64 MiB stack while the caller waits,
//! and panics are returned as errors. Status is always diagnostic.
#![allow(dead_code, clippy::all)]

include!("core.rs");
include!("fast.rs");
include!("event.rs");

use numerica::domains::float::{Float, RoundingDirection};
use std::sync::OnceLock;

/// rows of every support: 0 = physical S4 (4-dim light indices, P-projected top chain), 1 = Ward (q x p1),
/// 2 = extra-index continuation E (diagnostic only)
const NR: usize = 3;

static CLIFFS: OnceLock<Vec<Cliff>> = OnceLock::new();
/// shared Clifford algebras D = 4..12 (set up once per process)
fn cliff(d: usize) -> &'static Cliff {
    let v = CLIFFS.get_or_init(|| (4usize..=12).map(Cliff::new).collect());
    assert!(d >= 4 && d <= 12, "clifford dimension");
    &v[d - 4]
}
/// force the one-time setup (Clifford algebras D = 4..12); returns seconds spent
pub fn setup() -> f64 {
    let t = Instant::now();
    let _ = cliff(4);
    t.elapsed().as_secs_f64()
}

pub const SCHEMA: &str = "pp-tth-nl1-v1";
pub const ROLE: &str = "q11";
pub const MT_GEV: (i64, i64) = (1733, 10);
pub const H_EXACT: (i64, i64) = (1562500, 3003289);
pub const ROSTER: [(&str, &str); 11] = [
    ("D042", "e0e82bb7a54bb704b208d7cdad52b92b"),
    ("D045", "2e8974bcfcd4823ab03670ce6480ef39"),
    ("D048", "4bcea4e8af6cb872440b6ba5a425f069"),
    ("D125", "b91370a43765c42d2602d982e5751b48"),
    ("D126", "7180ebeaeea5a7590ece0c6991011a5c"),
    ("D127", "15458ecb913b40674af08aca18765146"),
    ("D129", "f37f94d36ead9dc1968e2b5d9add8d7c"),
    ("D143", "eed3f16c13ab07755b83445bb8229b1c"),
    ("D148", "e8d7d7fd54764ffba7b17fe588b2bd8a"),
    ("D155", "cd99b46ae47570ddbda81e059b2c5268"),
    ("D158", "983bf3b4472a0fe93adba95cc5fc3b7c"),
];
pub const METHOD: &str = "grouped direct method (no reduction, no grid or result cache): \
Born-projected one-loop open top-current words, all Dirac algebra and loop momenta D-dimensional, numerator polynomial in D \
fitted from Clifford algebras D=4,5,6,7 (holdout 8), exact iterated sector decomposition, global causal contour deformation, \
analytic eps-Taylor log moments through eps^+3 (no eps sampling), soft subtraction D126/D125 with one shared C0_IR add-back; \
directed ID map (D045=Higgs on top leg, D048=Higgs on antitop leg); HV physical projection: 4-dim light current and \
external spins, top chain projected P(X)=tr_extra(X)/d_extra, output Itil*S4 only (extra-index continuation E not added, \
diagnostic only); light n_l=1 bubble once analytically; bare sum; uncertainty |N80-N54|+|contour lam 2.5 vs 1.5 at N54| \
per word and order, absolute; binary64, single thread, Numerica only.";

/// fixed numerical schedule (frozen for production)
#[derive(Clone, Debug)]
pub struct Schedule {
    pub n_lo: usize,
    pub n_hi: usize,
    pub lam: f64,
    pub lam2: f64,
    pub pw: i32,
    pub fit_ds: Vec<usize>,
    pub hold: usize,
}
impl Default for Schedule {
    fn default() -> Self {
        Schedule { n_lo: 54, n_hi: 80, lam: 2.5, lam2: 1.5, pw: 3, fit_ds: vec![4, 5, 6, 7], hold: 8 }
    }
}
impl Schedule {
    /// independent discretization used by the error-estimate test (different grids, contour, even Clifford fit)
    pub fn independent() -> Self {
        Schedule { n_lo: 66, n_hi: 100, lam: 2.0, lam2: 3.0, pw: 3, fit_ds: vec![4, 6, 8, 10], hold: 12 }
    }
    /// higher-resolution moment integration (same contour and fit as production)
    pub fn higher_resolution() -> Self {
        Schedule { n_lo: 80, n_hi: 120, lam: 2.5, lam2: 1.5, pw: 3, fit_ds: vec![4, 5, 6, 7], hold: 8 }
    }
    /// structural sanity of a schedule (rejects values the integrator or the D fit cannot use)
    pub fn check(&self) -> Result<(), String> {
        let ok_n = |n: usize| (8..=400).contains(&n);
        let lam_ok = |l: f64| l.is_finite() && l > 0.0 && l <= 10.0;
        let mut ds = self.fit_ds.clone();
        ds.sort();
        ds.dedup();
        let ok = ok_n(self.n_lo) && ok_n(self.n_hi) && self.n_lo != self.n_hi && lam_ok(self.lam) && lam_ok(self.lam2)
            && self.lam != self.lam2 && (1..=4).contains(&self.pw) && ds.len() == self.fit_ds.len() && ds.len() == 4
            && ds.iter().all(|d| (4..=12).contains(d)) && (4..=12).contains(&self.hold) && !ds.contains(&self.hold);
        if ok { Ok(()) } else { Err(format!("invalid schedule {self:?}")) }
    }
}

fn panic_text(p: Box<dyn std::any::Any + Send>) -> String {
    p.downcast_ref::<String>().cloned().or(p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_else(|| "unknown panic".into())
}
/// run `f` on one worker thread with a 64 MiB stack (the caller only waits); panics become errors
fn isolated<T: Send>(f: impl FnOnce() -> Result<T, String> + Send) -> Result<T, String> {
    std::thread::scope(|sc| {
        let h = std::thread::Builder::new()
            .stack_size(64 * 1024 * 1024)
            .spawn_scoped(sc, move || std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)))
            .map_err(|e| format!("runtime failure: cannot start worker thread: {e}"))?;
        match h.join() {
            Ok(Ok(r)) => r,
            Ok(Err(p)) | Err(p) => Err(format!("runtime failure: {}", panic_text(p))),
        }
    })
}

/// reusable evaluator: one-time setup at construction, then a complete fresh event path per call
pub struct Q11 {
    pub schedule: Schedule,
    pub setup_seconds: f64,
}
impl Q11 {
    /// one-time setup with the frozen production schedule
    pub fn setup() -> Q11 {
        Q11 { schedule: Schedule::default(), setup_seconds: setup() }
    }
    /// one-time setup with another (diagnostic) schedule; the contract output always uses `Schedule::default()`
    pub fn with_schedule(schedule: Schedule) -> Result<Q11, String> {
        schedule.check()?;
        Ok(Q11 { schedule, setup_seconds: setup() })
    }
    /// contract line (no trailing LF) for one event
    pub fn evaluate(&self, input: &str) -> Result<String, String> {
        self.evaluate_full(input).map(|x| x.0)
    }
    /// contract line and full diagnostics (gates, per-word values and uncertainties, stage seconds)
    pub fn evaluate_full(&self, input: &str) -> Result<(String, Value), String> {
        self.schedule.check()?;
        let sch = self.schedule.clone();
        let input = input.to_string();
        isolated(move || evaluate_full(&input, &sch))
    }
}

// ------------------------------------------------------------------------------------------ helpers
fn row(v: &[[C; NR]], r: usize) -> Vec<C> {
    v.iter().map(|x| x[r]).collect()
}
fn fam_max(f: &str) -> Vec<Sh> {
    match f {
        "F0" => vec![K0, KQ, SA, SB],
        "F3" => vec![K0, SA, SB, SC],
        "F4" => vec![K0, SA, SD, SC],
        _ => vec![],
    }
}
fn cdiff(a: &[C], b: &[C]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| cabs(*x - *y)).collect()
}
fn sj(v: &[C]) -> Value {
    json!(v.iter().map(|z| cj(*z)).collect::<Vec<_>>())
}
fn conv_abs(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    (0..n).map(|o| (0..=o).map(|i| a.get(i).cloned().unwrap_or(0.0) * b.get(o - i).cloned().unwrap_or(0.0)).sum()).collect()
}
fn dec(x: f64) -> Result<String, String> {
    if !x.is_finite() {
        return Err("non-finite coefficient".into());
    }
    // normalise -0.0 so an exact zero is always printed as 0.0000000000000000e0
    Ok(format!("{:.16e}", if x == 0.0 { 0.0 } else { x }))
}
fn oi(o: i32) -> usize {
    (o - LO) as usize
}

/// Light n_l = 1 bubble Itil = 2(D-2)/(D-1) Gamma(e)Gamma(1-e)^2/Gamma(2-2e) (-s-i0)^{-e}, s in mt^2 units, mu = mt
fn itil_series(s_mt: f64) -> Vec<C> {
    let pi = std::f64::consts::PI;
    let itil = move |x: C| -> C {
        let d = ONE * 4.0 - x * 2.0;
        let g = gamma_int_eps(0, x) * cexp(lng1(-x) * 2.0 - lng1(-x * 2.0)) / (ONE - x * 2.0);
        let ls = cx(s_mt.ln(), -pi);
        (d - ONE * 2.0) * 2.0 / (d - ONE) * g * cexp(-x * ls)
    };
    analytic_laurent(&itil, 0.15, -1, 4)
}

/// V = -2 Itil S mt^2/(s^2 (16 pi^2)^2) GeV^-2 at mu = mt with exp(2 gamma_E eps); orders -4..+1; abs-value propagation
struct VSer {
    v: Vec<C>,
    u: Vec<f64>,
    raw: Vec<C>,
}
const VLO: i32 = LO - 1;
const VHI: i32 = 1;
fn make_v(it: &[C], s_mt: f64, sser: &[C], u: &[f64]) -> VSer {
    let pi = std::f64::consts::PI;
    let mt = MT_GEV.0 as f64 / MT_GEV.1 as f64;
    let pref = -2.0 / (s_mt * s_mt * mt * mt * (16.0 * pi * pi).powi(2));
    let nv = (VHI - VLO + 1) as usize;
    let eg = exp_ser(2.0 * EG, 8);
    let egabs: Vec<f64> = eg.iter().map(|z| cabs(*z)).collect();
    let raw: Vec<C> = smul(it, -1, sser, LO, VLO, VHI).iter().map(|z| *z * pref).collect();
    let uraw: Vec<f64> = smul_abs(it, -1, u, LO, VLO, VHI).iter().map(|z| z * pref.abs()).collect();
    let v = smul(&eg, 0, &raw, VLO, VLO, VHI);
    let uexp = conv_abs(&egabs, &uraw, nv);
    VSer { v, u: uexp, raw }
}

// ------------------------------------------------------------------------------------------ fast support evaluation
struct WordFast {
    id: &'static str,
    family: &'static str,
    colour: C,
    props: Vec<Sh>,
    yex: String,
    s_hi: Vec<C>,
    s_lo: Vec<C>,
    s_c: Vec<C>,
    u: Vec<f64>,
    info: Value,
}
fn nq_eff(n: usize, nq: usize) -> usize {
    match n {
        4 => nq,
        3 => 3 * nq,
        _ => 6 * nq,
    }
}
/// C0_IR Taylor coefficients (shared by D126 and D125: same A, C lines) for a given base grid and contour
fn c0_tay(e: &Event, nq: usize, lam: f64) -> Vec<C> {
    let yac = sh_dot_exact(e, &SA, &SC);
    let y_ac = (ri(1) + ri(1) - (ri(1) + ri(1) - yac * ri(2))) * qr("1/2");
    c0ir(y_ac.to_f64(), 4 * nq, lam, &[], NT).1
}
struct C0Shared {
    hi: Vec<C>,
    lo: Vec<C>,
    c: Vec<C>,
}
fn run_word_fast(e: &Event, kn: &Kin, wd: &Word, sch: &Schedule, c0: &C0Shared) -> WordFast {
    let t0 = Instant::now();
    let subtract = wd.sub.is_some();
    let fit = fit_word_e(e, kn, wd, wd.kind, &sch.fit_ds, sch.hold, subtract, false);
    let t_fit = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();
    let secs = sectors_for(&yexact(e, &wd.props));
    let nsec: usize = secs.iter().map(|x| x.1.len()).sum();
    let t_sec = t1.elapsed().as_secs_f64();
    let ff = fast_fit(&fit, 1, true);
    let n = fit.n;
    let run = |nq: usize, lam: f64, c0t: &[C]| -> (Vec<C>, Value) {
        let gl = gl_nodes(nq_eff(n, nq), sch.pw);
        let ti = integrate_tay(&ff, &secs, &gl, lam);
        let la = laurent_tay(&fit, &ti, 1, if subtract { Some(c0t) } else { None });
        (row(&la, 0), json!({"nq": nq, "lam": lam, "points": ti.points, "seconds": ti.seconds, "max_Im_F": ti.max_im_f}))
    };
    let (s_hi, r_hi) = run(sch.n_hi, sch.lam, &c0.hi);
    let (s_lo, r_lo) = run(sch.n_lo, sch.lam, &c0.lo);
    let (s_c, r_c) = run(sch.n_lo, sch.lam2, &c0.c);
    let dg = cdiff(&s_hi, &s_lo);
    let dc = cdiff(&s_c, &s_lo);
    let u: Vec<f64> = (0..s_hi.len()).map(|o| dg[o] + dc[o]).collect();
    let info = json!({"id": wd.id, "family": wd.family, "kind": format!("{:?}", wd.kind), "n": n, "colour": cj(wd.colour),
        "fit": fit.info, "fit_seconds": t_fit, "sectors": nsec, "sector_seconds": t_sec, "runs": [r_hi, r_lo, r_c],
        "seconds": t0.elapsed().as_secs_f64(), "S4_hi": sj(&s_hi), "u_refine": dg, "u_contour": dc, "u": u});
    WordFast { id: wd.id, family: wd.family, colour: wd.colour, props: wd.props.iter().map(|p| p.0).collect(), yex: format!("{:?}", fit.yr), s_hi, s_lo, s_c, u, info }
}

/// group S4 per order, absolute uncertainty
fn group_sum(ws: &[WordFast]) -> (Vec<C>, Vec<f64>) {
    let no = (HI - LO + 1) as usize;
    let mut s = vec![Z; no];
    let mut u = vec![0.0; no];
    for w in ws {
        for o in 0..no {
            s[o] += w.s_hi[o] * w.colour;
            u[o] += w.u[o] * cabs(w.colour);
        }
    }
    (s, u)
}

/// gate thresholds (frozen before the A/B/C/archive runs): every word, orders -1..+1 (S), absolute uncertainty
/// <= REL_WORD * max(|S_w[o]|, 1e-3 * max_o' |S_w[o']|); group orders -1..+1 relative <= REL_GROUP
const REL_WORD: f64 = 1e-6;
const REL_GROUP: f64 = 1e-6;
/// member sign / drop controls must move the group S by > CTRL_FACTOR x group uncertainty at some order -1..+1
const CTRL_FACTOR: f64 = 1e3;

/// full evaluation: (contract output line without LF, diagnostics)
pub fn evaluate_full(input: &str, sch: &Schedule) -> Result<(String, Value), String> {
    let tstart = Instant::now();
    let ev = parse_event(input)?;
    let (e, einfo) = build_event(&ev)?;
    let kn = kin(&e);
    let wds = words();
    let no = (HI - LO + 1) as usize;
    let mut issues: Vec<String> = vec![];
    let t_prep = tstart.elapsed().as_secs_f64();
    // shared soft add-back (D126, D125), one per grid/contour
    let tc = Instant::now();
    let c0 = C0Shared { hi: c0_tay(&e, sch.n_hi, sch.lam), lo: c0_tay(&e, sch.n_lo, sch.lam), c: c0_tay(&e, sch.n_lo, sch.lam2) };
    let t_c0 = tc.elapsed().as_secs_f64();
    let mut ws = vec![];
    for wd in &wds {
        ws.push(run_word_fast(&e, &kn, wd, sch, &c0));
    }
    let t_words = tstart.elapsed().as_secs_f64();
    // ---- gates
    let mut gates = serde_json::Map::new();
    let ids: Vec<&str> = ws.iter().map(|s| s.id).collect();
    let roster_ids: Vec<&str> = ROSTER.iter().map(|x| x.0).collect();
    let mut sorted = ids.clone();
    sorted.sort();
    let mut p1 = sorted == roster_ids;
    let ys: std::collections::BTreeSet<&str> = ws.iter().map(|s| s.yex.as_str()).collect();
    p1 &= ys.len() == 11;
    for s in &ws {
        let fm = fam_max(s.family);
        p1 &= s.props.iter().all(|p| fm.contains(p));
    }
    gates.insert("P1_identity".into(), json!({"pass": p1}));
    let p2 = kn.ql_rel <= 1e-12;
    gates.insert("P2_longitudinal".into(), json!({"pass": p2, "qL_rel": kn.ql_rel}));
    let s_mt = e.gram[0][1].to_f64() * 2.0;
    let pi = std::f64::consts::PI;
    let it = itil_series(s_mt);
    let p3 = (it[0].re - 4.0 / 3.0).abs() < 1e-12 && it[0].im.abs() < 1e-12 && ((it[1].im - 4.0 * pi / 3.0) / (4.0 * pi / 3.0)).abs() < 1e-12;
    gates.insert("P3_light_convention".into(), json!({"pass": p3, "Itil_orders_m1_to_4": sj(&it)}));
    // P4: every word finite, fit holdout, refinement + contour absolute uncertainty within budget
    let mut p4 = ws.len() == 11;
    let mut per = vec![];
    for w in &ws {
        let finite = w.s_hi.iter().chain(&w.s_lo).chain(&w.s_c).all(|x| x.re.is_finite() && x.im.is_finite()) && w.u.iter().all(|x| x.is_finite());
        let smax = (-1..=1).map(|o| cabs(w.s_hi[oi(o)])).fold(0.0, f64::max);
        let mut worst = 0.0f64;
        for o in -1..=1 {
            let b = REL_WORD * cabs(w.s_hi[oi(o)]).max(1e-3 * smax);
            worst = worst.max(w.u[oi(o)] / b);
        }
        let hold = w.info["fit"]["holdout_max_rel"].as_f64().unwrap_or(f64::INFINITY);
        let fitres = w.info["fit"]["fit_resid_max_rel"].as_f64().unwrap_or(f64::INFINITY);
        let pass = finite && worst <= 1.0 && hold <= 1e-9 && fitres <= 1e-9;
        p4 &= pass;
        per.push(json!({"id": w.id, "pass": pass, "u_over_budget_max": worst, "holdout_max_rel": hold, "fit_resid_max_rel": fitres}));
    }
    gates.insert("P4_words_finite_converged".into(), json!({"pass": p4, "words": per, "rel_word_budget": REL_WORD}));
    // ---- group S4 (physical), light inserted once
    let (s4, u4) = group_sum(&ws);
    let mut gworst = 0.0f64;
    for o in -1..=1 {
        gworst = gworst.max(u4[oi(o)] / (REL_GROUP * cabs(s4[oi(o)])));
    }
    let p6 = gworst <= 1.0;
    gates.insert("P6_group_uncertainty".into(), json!({"pass": p6, "u_over_budget_max": gworst, "rel_group_budget": REL_GROUP}));
    // ---- signed member controls: sign flip of member w changes S by 2 c_w S_w; drop by c_w S_w
    let mut ctl = vec![];
    let mut ctl_pass = true;
    for w in &ws {
        let mut best = 0.0f64;
        for o in -1..=1 {
            let d = cabs(w.s_hi[oi(o)] * w.colour);
            best = best.max(d / u4[oi(o)].max(1e-300));
        }
        ctl_pass &= best > CTRL_FACTOR;
        ctl.push(json!({"id": w.id, "drop_over_u": best, "sign_flip_over_u": 2.0 * best}));
    }
    gates.insert("P7_signed_member_controls".into(), json!({"pass": ctl_pass, "factor": CTRL_FACTOR}));
    // ---- normalisation and output series
    let vs = make_v(&it, s_mt, &s4, &u4);
    let mt = MT_GEV.0 as f64 / MT_GEV.1 as f64;
    let lmu = -2.0 * mt.ln();
    let v1 = smul(&exp_ser(2.0 * lmu, 8), 0, &vs.raw, VLO, VLO, VHI);
    let back = smul(&exp_ser(-2.0 * lmu, 8), 0, &v1, VLO, VLO, VHI);
    let rt = (2..=5).map(|i| cabs(back[i] - vs.raw[i]) / cabs(vs.raw[i]).max(1e-300)).fold(0.0, f64::max);
    let p8 = rt < 1e-12;
    gates.insert("P8_mu_round_trip".into(), json!({"pass": p8, "rel": rt}));
    let all_gates = p1 && p2 && p3 && p4 && p6 && ctl_pass && p8;
    if !p1 { issues.push("gate P1 identity failed".into()); }
    if !p2 { issues.push("gate P2 q.L=0 failed".into()); }
    if !p3 { issues.push("gate P3 light convention failed".into()); }
    if !p4 { issues.push("gate P4 (every word finite, holdout, refinement+contour uncertainty <= 1e-6 rel) failed".into()); }
    if !p6 { issues.push("gate P6 group uncertainty > 1e-6 rel at some order".into()); }
    if !ctl_pass { issues.push("signed member control below 1e3 u".into()); }
    if !p8 { issues.push("mu round-trip control failed".into()); }
    issues.push("HV projection: 4-dim light current and external spins, top chain P(X)=tr_extra/d_extra, output Itil*S4 only; the extra-index continuation E is never added (E only in the separate diagnostic route)".into());
    issues.push("no independent same-event transverse validation of the eleven words through J+1; group value not independently confirmed; normalisation and absolute phase reviewed statically only".into());
    issues.push("eps^-4 and eps^-3 are exact structural zeros (every support factor at most a simple pole, light bubble a simple pole, exp factor regular; executable witness pole_witness), reported as 0 with zero uncertainty".into());
    issues.push("uncertainties are absolute numerical estimates |N80-N54|+|contour lam 2.5 vs 1.5 at N54| per word and order, added with |colour|, |Itil| and |exp| weights; binary64; not rigorous bounds; identical for Re and Im".into());
    issues.push("external one-loop libraries (ninjars, oneloopmaster, TIRust) not run for these supports: scoping/build gap".into());
    let status = "diagnostic";
    let mut coeff_strs = vec![];
    for o in -4..=0 {
        let i = (o - VLO) as usize;
        let z = vs.v[i];
        let u = vs.u[i];
        coeff_strs.push(format!("[\"{}\",\"{}\",\"{}\",\"{}\"]", dec(z.re)?, dec(z.im)?, dec(u)?, dec(u)?));
    }
    let ids_json: String = ROSTER.iter().map(|(d, h)| format!("{}:{}", serde_json::to_string(d).unwrap(), serde_json::to_string(h).unwrap())).collect::<Vec<_>>().join(",");
    let line = format!(
        "{{\"schema\":{},\"event_sha256\":{},\"role\":{},\"ids\":{{{}}},\"method\":{},\"status\":{},\"issues\":{},\"coeffs\":[{}]}}",
        serde_json::to_string(SCHEMA).unwrap(),
        serde_json::to_string(&ev.sha256).unwrap(),
        serde_json::to_string(ROLE).unwrap(),
        ids_json,
        serde_json::to_string(METHOD).unwrap(),
        serde_json::to_string(status).unwrap(),
        serde_json::to_string(&issues).unwrap(),
        coeff_strs.join(",")
    );
    // per-word V (colour included, same normalisation as the group), absolute uncertainty
    let mut pw_v = serde_json::Map::new();
    let mut pw_u = serde_json::Map::new();
    for w in &ws {
        let sw: Vec<C> = w.s_hi.iter().map(|x| *x * w.colour).collect();
        let uw: Vec<f64> = w.u.iter().map(|x| x * cabs(w.colour)).collect();
        let vw = make_v(&it, s_mt, &sw, &uw);
        pw_v.insert(w.id.to_string(), sj(&vw.v));
        pw_u.insert(w.id.to_string(), json!(vw.u));
    }
    let sum_info = |f: &dyn Fn(&Value) -> f64| -> f64 { ws.iter().map(|w| f(&w.info)).sum() };
    let t_fit = sum_info(&|v| v["fit_seconds"].as_f64().unwrap_or(0.0));
    let t_sec = sum_info(&|v| v["sector_seconds"].as_f64().unwrap_or(0.0));
    let t_main = sum_info(&|v| v["runs"][0]["seconds"].as_f64().unwrap_or(0.0));
    let t_err = sum_info(&|v| v["runs"][1]["seconds"].as_f64().unwrap_or(0.0) + v["runs"][2]["seconds"].as_f64().unwrap_or(0.0));
    let diag = json!({"event": einfo, "event_sha256": ev.sha256, "schedule": format!("{:?}", sch), "gates": gates,
        "all_internal_gates_pass": all_gates, "words": ws.iter().map(|w| w.info.clone()).collect::<Vec<_>>(), "member_controls": ctl,
        "S_orders": (LO..=HI).collect::<Vec<_>>(), "S4_mt": sj(&s4), "u_S4": u4,
        "V_orders": (VLO..=VHI).collect::<Vec<_>>(), "V_S4_exp_mt": sj(&vs.v), "u_V_S4": vs.u, "V_S4_raw_mt": sj(&vs.raw),
        "per_word_S4_hi": ws.iter().map(|w| (w.id.to_string(), sj(&w.s_hi))).collect::<serde_json::Map<String, Value>>(),
        "per_word_u": ws.iter().map(|w| (w.id.to_string(), json!(w.u))).collect::<serde_json::Map<String, Value>>(),
        "mu_round_trip_rel": rt, "per_word_V_exp_mt": pw_v, "per_word_u_V": pw_u,
        "seconds": {"prepare_event": t_prep, "c0ir_shared": t_c0, "words": t_words - t_prep - t_c0, "words_fit": t_fit, "words_sectors": t_sec,
            "words_main_grid": t_main, "words_error_estimate_grids": t_err, "total": tstart.elapsed().as_secs_f64()}});
    Ok((line, diag))
}

/// contract entry point: one event line in, one JSON object (no trailing LF) out
pub fn evaluate(input: &str) -> Result<String, String> {
    check_input(input)?;
    let sch = Schedule::default();
    let input = input.to_string();
    isolated(move || evaluate_full(&input, &sch)).map(|x| x.0)
}

/// input validation only (syntax and physical admissibility), no computation
pub fn check_input(input: &str) -> Result<(), String> {
    let input = input.to_string();
    isolated(move || {
        let ev = parse_event(&input)?;
        build_event(&ev).map(|_| ())
    })
}

/// executable witness that eps^-4 and eps^-3 of the output are exact zeros: lowest Laurent order of every contributing
/// factor (support Gamma prefactors of both numerator pieces, soft add-back, moment series; light bubble; exp factor),
/// the assembled V series on a synthetic S with the witnessed support pole order, and an injected double-pole falsifier
pub fn pole_witness(input: &str) -> Result<Value, String> {
    let input = input.to_string();
    isolated(move || {
        let ev = parse_event(&input)?;
        let (e, _) = build_event(&ev)?;
        let s_mt = e.gram[0][1].to_f64() * 2.0;
        let mut out = vec![];
        let mut lowest_all = i32::MAX;
        for wd in words() {
            let n = wd.props.len() as i32;
            let c0s = gamma_int_series(n - 2, NT);
            let c1s = gamma_int_series(n - 3, NT);
            let first = |x: &Ser| -> i32 { x.lo + x.c.iter().position(|z| *z != Z).map(|i| i as i32).unwrap_or(i32::MAX / 2) };
            let mut pieces = vec![json!({"piece": "Gamma(n-2+e) x moments N0", "lo": first(&c0s)}), json!({"piece": "Gamma(n-3+e) x moments N2", "lo": first(&c1s)}),
                json!({"piece": "moment series (Taylor, order >= 0)", "lo": 0})];
            if wd.sub.is_some() {
                let g1 = Ser { lo: -1, c: gamma1p_series(NT).iter().map(|x| *x * 0.5).collect() };
                pieces.push(json!({"piece": "soft add-back Gamma(1+e)/(2e) x coef(D) x Y(e)", "lo": first(&g1)}));
            }
            let lo = pieces.iter().map(|p| p["lo"].as_i64().unwrap() as i32).min().unwrap();
            lowest_all = lowest_all.min(lo);
            out.push(json!({"id": wd.id, "n": n, "lowest_order": lo, "pieces": pieces}));
        }
        let it_lo = analytic_laurent(&|x: C| {
            let d = ONE * 4.0 - x * 2.0;
            let g = gamma_int_eps(0, x) * cexp(lng1(-x) * 2.0 - lng1(-x * 2.0)) / (ONE - x * 2.0);
            (d - ONE * 2.0) * 2.0 / (d - ONE) * g * cexp(-x * cx(s_mt.ln(), -std::f64::consts::PI))
        }, 0.15, -3, 0);
        let it = itil_series(s_mt);
        let it_first = if it[0] != Z { -1 } else { 0 };
        let eg = exp_ser(2.0 * EG, 8);
        let exp_lo = if eg[0] != Z { 0 } else { 1 };
        // synthetic S: nonzero at the witnessed orders >= lowest_all, exactly zero below
        let no = (HI - LO + 1) as usize;
        let s: Vec<C> = (0..no).map(|i| if (i as i32 + LO) >= lowest_all { cx(1.0 + i as f64, 0.5 - i as f64) } else { Z }).collect();
        let v = make_v(&it, s_mt, &s, &vec![0.0; no]);
        let zero_ok = v.v[0] == Z && v.v[1] == Z && v.u[0] == 0.0 && v.u[1] == 0.0 && v.v[2] != Z;
        // falsifier: a tiny injected double pole in S must make V at eps^-3 nonzero
        let mut sf = s.clone();
        sf[(-2 - LO) as usize] = cx(1e-30, 0.0);
        let vf = make_v(&it, s_mt, &sf, &vec![0.0; no]);
        let falsified = vf.v[1] != Z;
        Ok(json!({"words": out, "support_lowest_order": lowest_all, "light_bubble_lowest_order": it_first,
            "light_bubble_circle_orders_m3_m2_abs": [cabs(it_lo[0]), cabs(it_lo[1])], "light_bubble_order_m1": cj(it_lo[2]),
            "exp_lowest_order": exp_lo, "V_lowest_order": lowest_all + it_first + exp_lo,
            "contributions": {"eps^-4": "Itil[-1] S[-3]", "eps^-3": "Itil[-1] S[-2] + Itil[0] S[-3]"},
            "V_m4_m3_exact_zero": zero_ok, "falsifier_V_m3_abs": cabs(vf.v[1]), "falsifier_detected": falsified}))
    })
}

/// truth control: scalar bubble (massless line, massive line at B = p3 + p5) through the production fast route vs the
/// closed form Gamma(e) int_0^1 (x - x(1-x) b - i0)^-e dx, b = B^2/mt^2, at orders eps^-1 and eps^0; wrong-sheet
/// (lam -> -lam) and wrong-mass (both lines massive) mutants
pub fn truth_bubble(input: &str, nq: usize) -> Result<Value, String> {
    if !(8..=400).contains(&nq) {
        return Err("nq out of range".into());
    }
    let input = input.to_string();
    isolated(move || {
        let ev = parse_event(&input)?;
        let (e, _) = build_event(&ev)?;
        let kn = kin(&e);
        let mk = |props: Vec<(Sh, f64)>| Word { w: 20, id: "T", kind: Kind::Scalar, props, colour: ONE, family: "T", sub: None, mirror: 0 };
        let run = |wd: &Word, lam: f64| -> Vec<C> {
            let fit = fit_word_e(&e, &kn, wd, Kind::Scalar, &[4, 5, 6, 7], 8, false, false);
            let secs = sectors_for(&yexact(&e, &wd.props));
            let ff = fast_fit(&fit, 1, true);
            let ti = integrate_tay(&ff, &secs, &gl_nodes(nq_eff(fit.n, nq), 3), lam);
            row(&laurent_tay(&fit, &ti, 1, None), 0)
        };
        let good = run(&mk(vec![(K0, 0.0), (SB, 1.0)]), 2.5);
        let sheet = run(&mk(vec![(K0, 0.0), (SB, 1.0)]), -2.5);
        let mass = run(&mk(vec![(K0, 1.0), (SB, 1.0)]), 2.5);
        let b = sh_dot_exact(&e, &SB, &SB).to_f64();
        let pi = std::f64::consts::PI;
        let em1 = ONE;
        let e0 = cx(2.0 - EG, 0.0) + cx((b - 1.0).ln(), -pi) * ((1.0 - b) / b);
        let rel = |x: C, y: C| cabs(x - y) / cabs(y);
        Ok(json!({"b": b, "nq": nq, "S": sj(&good), "expected_order_m1": cj(em1), "expected_order_0": cj(e0),
            "expected_order0_abs": cabs(e0), "expected_order0_im_abs": e0.im.abs(),
            "rel_order_m1": rel(good[oi(-1)], em1), "rel_order_0": rel(good[oi(0)], e0),
            "abs_orders_m3_m2": cabs(good[oi(-3)]) + cabs(good[oi(-2)]),
            "wrong_sheet_rel_order_0": rel(sheet[oi(0)], e0), "wrong_mass_rel_order_0": rel(mass[oi(0)], e0)}))
    })
}

include!("validate.rs");
