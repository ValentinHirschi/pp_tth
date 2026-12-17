//! crossline8: evaluator of the q qbar -> t tbar H, n_l^1 "crossline8" group
//! (D113 D114 D115 D116 D119 D120 D121 D122: one-loop boxes with a light-quark-bubble dressed gluon) at arbitrary exact
//! NL1v1 kinematics. Output: the contract JSON object (schema pp-tth-nl1-v1) with the signed, colour-applied GROUP SUM
//! of complex bare 2<B|M2> (HV, Feynman gauge, unit g_s and Htt vertex, summed unaveraged spins and colours, per light
//! flavour, (16 pi^2)^-2 included, GeV^-2) for eps^-4..eps^0 in the chart exp|mu=mt.
//!
//! The quantity is a gauge-dependent subset (bookkeeping group), not a physical observable on its own.
//! The status is always "diagnostic": no independent matched comparison is part of this crate and the uncertainty
//! is an estimate, not a bound.
pub mod check;
pub mod cx;
pub mod dirac;
pub mod event;
pub mod exact;
pub mod graph;
pub mod json;
pub mod poles;
pub mod secdec;
pub mod sys;

use cx::*;
use exact::*;
use graph::*;
use std::collections::BTreeMap;
use std::sync::OnceLock;

pub const SCHEMA: &str = "pp-tth-nl1-v1";
pub const ROLE: &str = "crossline8";
pub const IDS: [(&str, &str); 8] = [
    ("D113", "8610e30e182b55f8ed8f05a5162604ab"),
    ("D114", "251e2bf9346589b29b707169096d6701"),
    ("D115", "989c7a7e6b33f3c889b86f241d3dee13"),
    ("D116", "961b5651e6daebd678e330b99b75dbf5"),
    ("D119", "24f674765cfae34027514723ac2c0d93"),
    ("D120", "be40f0e0a8ccd56a9ed0163aa0c4b611"),
    ("D121", "d4b1d06260d1755039d2ee72b389b7bb"),
    ("D122", "0de6c018fc47d6ae389c2dc6a7a33e45"),
];
pub const PARTNER: [(&str, &str); 8] = [("D113", "D120"), ("D120", "D113"), ("D114", "D119"), ("D119", "D114"), ("D115", "D122"), ("D122", "D115"), ("D116", "D121"), ("D121", "D116")];
/// Graph census (topology only, no values): the repository's tracked
/// benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz, included by relative path (no second copy).
pub const CENSUS: &[u8] = include_bytes!("../../../qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz");
pub const CENSUS_SHA256: &str = "430f08aa980814de5bbe59a18e61e74de254bb5d3122aa52cf3b820e69918aa9";
const GAMMA_E: f64 = 0.577_215_664_901_532_9;

/// eps treatment: `Series` (production) = exact analytic Laurent/Taylor recurrences with contracted subtraction
/// faces; `Circle` = the earlier eps-circle sampling kernel, unchanged, kept as a slow control route.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Engine {
    Series,
    Circle,
}

#[derive(Clone, Debug)]
pub struct Setting {
    pub tag: &'static str,
    pub n: usize,
    /// eps-circle nodes (circle engine only; still validated for the series engine)
    pub k: usize,
    /// eps-circle radius (circle engine only; still validated for the series engine)
    pub rho: f64,
    pub lam: f64,
    pub engine: Engine,
}
pub const C_SET: Setting = Setting { tag: "C", n: 80, k: 24, rho: 0.1, lam: 8.0, engine: Engine::Series };
pub const Q64_SET: Setting = Setting { tag: "Q64", n: 64, k: 24, rho: 0.1, lam: 8.0, engine: Engine::Series };
/// the earlier production settings on the slow circle control route
pub const CIRCLE_C_SET: Setting = Setting { engine: Engine::Circle, ..C_SET };
pub const CIRCLE_Q64_SET: Setting = Setting { engine: Engine::Circle, ..Q64_SET };

#[derive(Clone, Debug)]
pub struct Options {
    /// first = central setting, second (optional) = error setting
    pub settings: Vec<Setting>,
    /// wrong-branch (+i0) control hook (controls only): reverses the contour deformation and the logarithm
    /// prescription. Never physical; reports made with it say so in `method` and `issues`.
    pub conj_i0: bool,
}

/// Method/issue text for the physical causal branch (every normal run).
pub const BRANCH_PHYSICAL: &str = "-i0";
/// Method text for the wrong-branch control.
pub const BRANCH_WRONG_CONTROL: &str = "+i0 WRONG-BRANCH CONTROL: contour deformation and log prescription reversed, not the physical -i0 branch";
/// Issue emitted for every wrong-branch control report.
pub const ISSUE_WRONG_BRANCH: &str = "wrong-branch control: +i0 (conj_i0) reverses the contour deformation and the logarithm prescription; coefficients are NOT the physical -i0 result and are a sensitivity control only";
/// Issue emitted for every single-setting report.
pub const ISSUE_SINGLE_SETTING: &str = "uncertainty unavailable: single setting (errors null; G5 and Z skipped)";
impl Options {
    pub fn production() -> Options {
        Options { settings: vec![C_SET, Q64_SET], conj_i0: false }
    }
    /// the earlier production settings on the circle control route (non-production control)
    pub fn circle_production() -> Options {
        Options { settings: vec![CIRCLE_C_SET, CIRCLE_Q64_SET], conj_i0: false }
    }
    pub fn reduced(n: usize, n_err: usize) -> Options {
        Options { settings: vec![Setting { tag: "C", n, ..C_SET }, Setting { tag: "Q64", n: n_err, ..Q64_SET }], conj_i0: false }
    }
    fn is_production(&self) -> bool {
        let p = Options::production();
        !self.conj_i0
            && self.settings.len() == 2
            && self.settings.iter().zip(&p.settings).all(|(a, b)| a.tag == b.tag && a.n == b.n && a.k == b.k && a.rho == b.rho && a.lam == b.lam && a.engine == b.engine)
    }
    /// guards: 1..=2 settings, distinct tags, 2 <= n <= 512, 16 <= K <= 128, 0 < rho <= 0.25, 0 < lam <= 64
    pub fn validate(&self) -> Result<(), String> {
        if self.settings.is_empty() || self.settings.len() > 2 {
            return Err(format!("invalid settings: need 1 or 2 settings, got {}", self.settings.len()));
        }
        if self.settings.len() == 2 && self.settings[0].tag == self.settings[1].tag {
            return Err("invalid settings: duplicate tag".into());
        }
        for s in &self.settings {
            if s.tag.is_empty() || !(2..=512).contains(&s.n) || !(16..=128).contains(&s.k) || !(s.rho.is_finite() && s.rho > 0.0 && s.rho <= 0.25) || !(s.lam.is_finite() && s.lam > 0.0 && s.lam <= 64.0) {
                return Err(format!("invalid settings: {s:?} outside 2<=n<=512, 16<=K<=128, 0<rho<=0.25, 0<lam<=64"));
            }
        }
        Ok(())
    }
}

/// event-independent setup (done once per process)
pub struct Setup {
    pub routes: Vec<(String, String, Route)>,
}

pub fn setup() -> Result<&'static Setup, String> {
    static S: OnceLock<Result<Setup, String>> = OnceLock::new();
    S.get_or_init(|| {
        if sha_hex(CENSUS) != CENSUS_SHA256 {
            return Err("embedded census sha256 mismatch".into());
        }
        let mut gz = flate2::read::GzDecoder::new(CENSUS);
        let mut raw = vec![];
        std::io::Read::read_to_end(&mut gz, &mut raw).map_err(|e| e.to_string())?;
        let inv = json::parse(&raw)?;
        let mut routes = vec![];
        for (name, id) in IDS {
            let r = inv.get("routes").and_then(|x| x.arr()).ok_or("census routes")?.iter().find(|r| r.get("id").and_then(|x| x.s()) == Some(id)).ok_or(format!("{name} not in census"))?;
            routes.push((name.to_string(), id.to_string(), parse_route(r)?));
        }
        Ok(Setup { routes })
    })
    .as_ref()
    .map_err(|e| e.clone())
}

struct GraphSetup {
    name: String,
    colour: f64,
    colour_fierz: Rational,
    soft: char,
    p3: C,
    long_pieces: Vec<(String, bool, Option<Vec<C>>)>,
}

pub type Laurent = Vec<(i32, C)>;

/// one check outcome (gate values are kept even when they pass)
#[derive(Clone, Debug)]
pub struct Check {
    pub name: String,
    pub value: f64,
    pub threshold: f64,
    pub pass: bool,
}

/// full evaluation report (library level); `evaluate` serialises the contract subset
pub struct Report {
    pub event_sha256: String,
    pub status: &'static str,
    pub issues: Vec<String>,
    pub method: String,
    /// eps^-4..0: (value, err) with err per Re/Im (None = unavailable)
    pub coeffs: Vec<(C, Option<(f64, f64)>)>,
    /// error budget per order: [two-setting, extraction floor, cancellation floor, value floor] for (Re, Im)
    pub err_parts: Vec<[(f64, f64); 4]>,
    /// per setting, per graph, colour-stripped raw total (mu^2 = 1 GeV^2), orders -4..2
    pub per_graph: BTreeMap<String, BTreeMap<String, Laurent>>,
    /// per setting, per member piece (graph|metric, graph|long|term), colour-stripped raw, orders -4..2
    pub pieces: BTreeMap<String, BTreeMap<String, Laurent>>,
    /// per setting, per member piece: scaled tail max_{m=K-8..K-5} |c_m| rho^m
    pub tails: BTreeMap<String, BTreeMap<String, f64>>,
    /// series settings only: per member piece, orders -4..2, 64u x transported sum|terms| (rounding/cancellation floor)
    pub floors: BTreeMap<String, BTreeMap<String, Vec<f64>>>,
    /// per graph colour-applied chart (exp|mu=mt) total at the central setting, eps^-4..0
    pub per_graph_chart: BTreeMap<String, Vec<C>>,
    pub colours: BTreeMap<String, f64>,
    pub checks: Vec<Check>,
    pub diagnostics: Vec<(String, String)>,
}

fn fnum(x: f64) -> String {
    format!("{x:e}")
}

/// Contract entry point: production settings, contract JSON object or an error message.
pub fn evaluate(input: &str) -> Result<String, String> {
    let r = evaluate_with(input, &Options::production())?;
    Ok(to_json(&r))
}

pub fn to_json(r: &Report) -> String {
    let ids: Vec<String> = IDS.iter().map(|(k, v)| format!("{}:{}", json::esc(k), json::esc(v))).collect();
    let issues: Vec<String> = r.issues.iter().map(|s| json::esc(s)).collect();
    let coeffs: Vec<String> = r
        .coeffs
        .iter()
        .map(|(v, e)| match e {
            Some((er, ei)) => format!("[{},{},{},{}]", json::esc(&fnum(v.re)), json::esc(&fnum(v.im)), json::esc(&fnum(*er)), json::esc(&fnum(*ei))),
            None => format!("[{},{},null,null]", json::esc(&fnum(v.re)), json::esc(&fnum(v.im))),
        })
        .collect();
    format!(
        "{{\"schema\":{},\"event_sha256\":{},\"role\":{},\"ids\":{{{}}},\"method\":{},\"status\":{},\"issues\":[{}],\"coeffs\":[{}]}}",
        json::esc(SCHEMA),
        json::esc(&r.event_sha256),
        json::esc(ROLE),
        ids.join(","),
        json::esc(&r.method),
        json::esc(r.status),
        issues.join(","),
        coeffs.join(",")
    )
}

pub fn kin_of(ev: &event::Event) -> Kin {
    Kin { p: ev.p, m: round1(&ev.mt), gram: ev.gram.clone(), m2: ev.m2.clone() }
}

/// Full evaluation. Invalid input gives Err starting with "invalid input"; any runtime failure (including a
/// non-finite intermediate or an internal panic) gives another Err.
pub fn evaluate_with(input: &str, opt: &Options) -> Result<Report, String> {
    opt.validate()?;
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| evaluate_inner(input, opt))) {
        Ok(r) => r,
        Err(p) => {
            let m = p.downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| p.downcast_ref::<String>().cloned()).unwrap_or_else(|| "unknown".into());
            Err(format!("runtime failure: internal panic: {m}"))
        }
    }
}

fn finite_c(z: C) -> bool {
    z.re.is_finite() && z.im.is_finite()
}

fn evaluate_inner(input: &str, opt: &Options) -> Result<Report, String> {
    let su = setup()?;
    let ev = event::parse(input).map_err(|e| format!("invalid input: {e}"))?;
    let kin = kin_of(&ev);
    let mut issues: Vec<String> = vec![];
    let mut diag: Vec<(String, String)> = vec![];
    let mut checks: Vec<Check> = vec![];
    let chk = |checks: &mut Vec<Check>, name: String, value: f64, threshold: f64| {
        let pass = value <= threshold; // NaN fails
        checks.push(Check { name, value, threshold, pass });
    };
    // graph setup and family grouping (exactly equal kinematic matrices up to line permutation)
    let mut fams: Vec<secdec::Family> = vec![];
    let mut gsetups: Vec<GraphSetup> = vec![];
    let add = |fams: &mut Vec<secdec::Family>, lab: &str, props: &[Prop], tab: &dirac::Table, pref: C, bfac: bool| -> Result<(), String> {
        for f in fams.iter_mut() {
            if let Some(perm) = f.matches(props, &kin) {
                f.add_member(lab, props, tab, pref, bfac, &perm);
                return Ok(());
            }
        }
        let mut f = secdec::Family::new(&format!("F{}-n{}", fams.len(), props.len()), props, &kin)?;
        let perm: Vec<usize> = (0..props.len()).collect();
        f.add_member(lab, props, tab, pref, bfac, &perm);
        fams.push(f);
        Ok(())
    };
    let all_circle = opt.settings.iter().all(|s| s.engine == Engine::Circle);
    // closed-form bubble reference for G4: the central circle for the circle route, a K64 rho0.1 circle otherwise
    let central_eps = if opt.settings[0].engine == Engine::Circle { circle(opt.settings[0].k, opt.settings[0].rho) } else { circle(64, 0.1) };
    for (name, _id, r) in &su.routes {
        let bm = build(r, &kin, "metric", false)?;
        let tm = dirac::two_trace_table(&bm.s1, &bm.s2, bm.props.len());
        let (col, _) = colour(&bm, false)?;
        let col_f = colour_fierz(&bm);
        if (col - round1(&col_f)).abs() > 1e-12 {
            return Err(format!("{name}: Gell-Mann colour {col} != Fierz {}", rstr(&col_f)));
        }
        let soft = poles::soft_type(&bm.props, &kin)?;
        let p3 = poles::p3(&bm.props, &tm, bm.pref, &kin, soft)?;
        add(&mut fams, &format!("{name}|metric"), &bm.props, &tm, bm.pref, true)?;
        let lw = build_long(r, &kin)?;
        let mut lp = vec![];
        for pc in &lw.pieces {
            let tp = dirac::two_trace_table(&pc.s1, &pc.s2, pc.props.len());
            let lab = format!("{name}|long|{}", pc.term);
            let closed = if pc.props.len() == 2 { Some(poles::bubble_closed(&pc.props, &tp, pc.pref, &central_eps, &kin)?) } else { None };
            add(&mut fams, &lab, &pc.props, &tp, pc.pref, true)?;
            lp.push((lab, pc.props.len() == 2, closed));
        }
        gsetups.push(GraphSetup { name: name.clone(), colour: col, colour_fierz: col_f, soft, p3, long_pieces: lp });
    }
    for (a, b) in PARTNER {
        let ca = gsetups.iter().find(|g| g.name == a).ok_or("partner missing")?.colour_fierz.clone();
        let cb = gsetups.iter().find(|g| g.name == b).ok_or("partner missing")?.colour_fierz.clone();
        if ca != cb {
            return Err(format!("partner colour mismatch {a} {b}"));
        }
    }
    // shell bookkeeping: exact zeros vs tiny nonzero entries (never cleaned)
    let mut zeros = 0usize;
    for f in &fams {
        for i in 0..f.fm.len() {
            for j in i..f.fm.len() {
                if f.fm[i][j] == 0.0 {
                    zeros += 1;
                }
                if !f.fm[i][j].is_finite() {
                    return Err(format!("runtime failure: non-finite kinematic matrix entry in {}", f.key));
                }
            }
        }
        for (e, v) in &f.cleaned {
            issues.push(format!("family {}: nonzero tiny F term {e} = {v:e} kept (genuine virtuality, not projected)", f.key));
        }
    }
    diag.push(("families".into(), fams.iter().map(|f| format!("{}[{}]", f.key, f.members.len())).collect::<Vec<_>>().join(" ")));
    diag.push(("exact_zero_Y_entries".into(), zeros.to_string()));
    diag.push(("i0_branch".into(), if opt.conj_i0 { "+i0 wrong-branch control".into() } else { "-i0 physical".into() }));
    // integration: Laurent window -4..2 for assembly; tails from the top extractable orders K-8..K-5
    let mut lau: BTreeMap<String, BTreeMap<String, Laurent>> = BTreeMap::new();
    let mut tails: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();
    let mut floors: BTreeMap<String, BTreeMap<String, Vec<f64>>> = BTreeMap::new();
    let u = f64::EPSILON / 2.0;
    let mut reach_min = i32::MAX;
    let mut series_used = false;
    let mut pole_max = 0i32;
    for st in &opt.settings {
        let t0 = std::time::Instant::now();
        if st.engine == Engine::Series {
            series_used = true;
            let (mut tg, mut ta, mut tp) = (0.0, 0.0, 0.0);
            let mut wrong = (0u64, 0.0f64, 0u64, 0.0f64);
            for f in &fams {
                let res = f.integrate_series(&secdec::Settings { n: st.n, k: st.k, rho: st.rho, lam: st.lam, conj_i0: opt.conj_i0, threads: 1, strat_last: false }, -4, 2)?;
                if !(res.min_abs_f_interior > 0.0) {
                    issues.push(format!("{} {}: |F| vanished on the contour (interior)", st.tag, f.key));
                }
                if !(res.min_abs_f_face > 0.0) && res.face_points > 0 {
                    issues.push(format!("{} {}: |F| vanished on a subtraction face", st.tag, f.key));
                }
                for (mi, mb) in f.members.iter().enumerate() {
                    let v = &res.lau[mi];
                    if !v.iter().all(|z| finite_c(z.1)) || !res.absmag[mi].iter().all(|x| x.is_finite()) {
                        return Err(format!("runtime failure: non-finite series coefficient for {} at setting {}", mb.label, st.tag));
                    }
                    lau.entry(st.tag.into()).or_default().insert(mb.label.clone(), v.clone());
                    floors.entry(st.tag.into()).or_default().insert(mb.label.clone(), res.absmag[mi].iter().map(|x| 64.0 * u * x).collect());
                    reach_min = reach_min.min(res.reach[mi]);
                }
                pole_max = pole_max.max(res.max_pole_depth);
                tg += res.t_geometry;
                ta += res.t_accumulate;
                tp += res.t_post;
                wrong.0 += res.wrong_im_interior.0;
                wrong.1 = wrong.1.max(res.wrong_im_interior.1);
                wrong.2 += res.wrong_im_face.0;
                wrong.3 = wrong.3.max(res.wrong_im_face.1);
                diag.push((
                    format!("series_{}_{}", st.tag, f.key),
                    format!(
                        "pole_depth {} taylor_len {} interior_pts {} face_pts {} member_evals {} min|F|/scale interior {:e} faces {:e} wrong_sign_ImF interior {} (max {:e}) faces {} (max {:e}) max|argU| {:.4} nearest_singular_eps {:e}",
                        res.max_pole_depth, res.taylor_len, res.interior_points, res.face_points, res.member_evals, res.min_abs_f_interior, res.min_abs_f_face, res.wrong_im_interior.0, res.wrong_im_interior.1, res.wrong_im_face.0, res.wrong_im_face.1, res.max_abs_arg_u, res.nearest_singular_eps
                    ),
                ));
            }
            diag.push((format!("profile_s_{}", st.tag), format!("geometry {tg:.3} accumulate {ta:.3} setup+post {tp:.3}")));
            let worst = wrong.1.max(wrong.3);
            chk(&mut checks, format!("G6 {} contour Im F wrong-sign max ratio (interior {} pts, faces {} pts)", st.tag, wrong.0, wrong.2), worst, 1e-12);
            diag.push((format!("integration_wall_s_{}", st.tag), format!("{:.3}", t0.elapsed().as_secs_f64())));
            continue;
        }
        for f in &fams {
            let res = f.integrate(&secdec::Settings { n: st.n, k: st.k, rho: st.rho, lam: st.lam, conj_i0: opt.conj_i0, threads: 1, strat_last: false })?;
            if !(res.min_abs_f > 0.0) {
                issues.push(format!("{} {}: |F| vanished on the contour", st.tag, f.key));
            }
            for (mb, v) in f.members.iter().zip(&res.vals) {
                if !v.iter().all(|z| finite_c(*z)) {
                    return Err(format!("runtime failure: non-finite integrand value for {} at setting {}", mb.label, st.tag));
                }
                lau.entry(st.tag.into()).or_default().insert(mb.label.clone(), laurent(&res.eps, v, -4, 2));
                let top = st.k as i32 - 5;
                let tl = laurent(&res.eps, v, top - 3, top).iter().map(|(m, z)| cabs(*z) * st.rho.powi(*m)).fold(0.0, f64::max);
                if !tl.is_finite() {
                    return Err(format!("runtime failure: non-finite extraction tail for {}", mb.label));
                }
                tails.entry(st.tag.into()).or_default().insert(mb.label.clone(), tl);
            }
        }
        diag.push((format!("integration_wall_s_{}", st.tag), format!("{:.3}", t0.elapsed().as_secs_f64())));
    }
    // assemble per graph (colour stripped): metric, long, total
    let addl = |x: &Laurent, y: &Laurent| -> Laurent { x.iter().zip(y).map(|(a, b)| (a.0, a.1 + b.1)).collect() };
    let mut parts: BTreeMap<String, BTreeMap<String, BTreeMap<&str, Laurent>>> = BTreeMap::new();
    for st in &opt.settings {
        for g in &gsetups {
            let met = lau[st.tag][&format!("{}|metric", g.name)].clone();
            let mut lng: Laurent = (-4..=2).map(|n| (n, ZERO)).collect();
            for (lab, _, _) in &g.long_pieces {
                lng = addl(&lng, &lau[st.tag][lab]);
            }
            let tot = addl(&met, &lng);
            let e = parts.entry(st.tag.into()).or_default().entry(g.name.clone()).or_default();
            e.insert("metric", met);
            e.insert("long", lng);
            e.insert("total", tot);
        }
    }
    let at = |l: &Laurent, n: i32| l.iter().find(|x| x.0 == n).map(|x| x.1).unwrap_or(ZERO);
    let cset = opt.settings[0].tag;
    for g in &gsetups {
        let pm = &parts[cset][&g.name];
        let colf = round1(&g.colour_fierz);
        let m3 = at(&pm["metric"], -3);
        let m2 = at(&pm["metric"], -2);
        let p3c = g.p3 * colf;
        chk(&mut checks, format!("G1 {} analytic eps^-3 soft pole rel", g.name), cabs(m3 * g.colour - p3c) / cabs(p3c), 1e-8);
        chk(&mut checks, format!("G3 {} Ward long eps^-3 / |metric eps^-2|", g.name), cabs(at(&pm["long"], -3)) / cabs(m2), 1e-8);
        if g.soft != 'C' {
            chk(&mut checks, format!("G3 {} Ward long eps^-2 / |metric eps^-2| (type {})", g.name, g.soft), cabs(at(&pm["long"], -2)) / cabs(m2), 1e-8);
        }
        for st in &opt.settings {
            let pt = &parts[st.tag][&g.name]["total"];
            chk(&mut checks, format!("G2 {} {} |eps^-4|/|eps^-3|", g.name, st.tag), cabs(at(pt, -4)) / cabs(at(pt, -3)), 1e-9);
        }
        for (lab, bub, closed) in &g.long_pieces {
            if let (true, Some(cl)) = (bub, closed) {
                let lc = laurent(&central_eps, cl, -4, 2);
                let lk = &lau[cset][lab];
                let mx = lc.iter().map(|x| cabs(x.1)).fold(0.0, f64::max);
                let d = lc.iter().zip(lk).map(|(x, y)| cabs(x.1 - y.1)).fold(0.0, f64::max) / mx;
                chk(&mut checks, format!("G4 {lab} closed-form bubble rel"), d, 1e-7);
            }
        }
    }
    // chart exp|mu=mt
    let l2 = 2.0 * (round1(&ev.m2).ln() + GAMMA_E);
    let tcoef = |j: i32| -> f64 {
        let mut f = 1.0;
        for i in 1..=j {
            f *= i as f64;
        }
        l2.powi(j) / f
    };
    let chart = |l: &Laurent| -> Vec<C> { (-4..=0).map(|n| (0..=(n + 4)).fold(ZERO, |v, j| v + at(l, n - j) * tcoef(j))).collect() };
    // T(y)_n for a non-negative per-order magnitude y (orders -4..0 used)
    let transport = |y: &dyn Fn(i32) -> (f64, f64), n: i32| -> (f64, f64) {
        (0..=(n + 4)).fold((0.0, 0.0), |a, j| {
            let (yr, yi) = y(n - j);
            let cj = tcoef(j).abs();
            (a.0 + cj * yr, a.1 + cj * yi)
        })
    };
    let mut group = vec![ZERO; 5];
    let mut per_graph_chart = BTreeMap::new();
    let mut s_canc = vec![0.0f64; 5];
    for g in &gsetups {
        let ch = chart(&parts[cset][&g.name]["total"]);
        for i in 0..5 {
            group[i] += ch[i] * g.colour;
        }
        per_graph_chart.insert(g.name.clone(), ch.iter().map(|z| *z * g.colour).collect::<Vec<_>>());
        let mut labs = vec![format!("{}|metric", g.name)];
        labs.extend(g.long_pieces.iter().map(|x| x.0.clone()));
        for lab in &labs {
            let ch = chart(&lau[cset][lab]);
            for i in 0..5 {
                s_canc[i] += cabs(ch[i]) * g.colour.abs();
            }
        }
    }
    let have_err = opt.settings.len() >= 2;
    let mut err_parts = vec![[(0.0f64, 0.0f64); 4]; 5];
    let circle_sets: Vec<&Setting> = opt.settings.iter().filter(|s| s.engine == Engine::Circle).collect();
    let series_sets: Vec<&Setting> = opt.settings.iter().filter(|s| s.engine == Engine::Series).collect();
    // series: transported summation-rounding floor (64u x sum|terms| per order), max over series settings
    for g in &gsetups {
        if series_sets.is_empty() {
            break;
        }
        let mut labs = vec![format!("{}|metric", g.name)];
        labs.extend(g.long_pieces.iter().map(|x| x.0.clone()));
        let fl = |m: i32| -> (f64, f64) {
            let v: f64 = labs.iter().map(|lab| series_sets.iter().map(|st| floors[st.tag][lab][(m + 4) as usize]).fold(0.0, f64::max)).sum::<f64>() * g.colour.abs();
            (v, v)
        };
        for i in 0..5 {
            let t = transport(&fl, i as i32 - 4);
            err_parts[i][1].0 += t.0;
            err_parts[i][1].1 += t.1;
        }
    }
    // circle: extraction floor (circle settings), cancellation and value floors
    for g in &gsetups {
        if circle_sets.is_empty() {
            break;
        }
        let mut labs = vec![format!("{}|metric", g.name)];
        labs.extend(g.long_pieces.iter().map(|x| x.0.clone()));
        let tail: f64 = labs.iter().map(|lab| circle_sets.iter().map(|st| tails[st.tag][lab]).fold(0.0, f64::max)).sum();
        let rho = circle_sets.iter().map(|s| s.rho).fold(f64::INFINITY, f64::min);
        let phi = |m: i32| {
            let v = tail * rho.powi(-m) * g.colour.abs();
            (v, v)
        };
        for i in 0..5 {
            let t = transport(&phi, i as i32 - 4);
            err_parts[i][1].0 += t.0;
            err_parts[i][1].1 += t.1;
        }
    }
    for i in 0..5 {
        err_parts[i][2] = (64.0 * u * s_canc[i], 64.0 * u * s_canc[i]);
        err_parts[i][3] = (64.0 * u * group[i].re.abs(), 64.0 * u * group[i].im.abs());
    }
    if have_err {
        let es = opt.settings[1].tag;
        for g in &gsetups {
            let a = &parts[cset][&g.name]["total"];
            let b = &parts[es][&g.name]["total"];
            let col = g.colour.abs();
            let d = |m: i32| {
                let z = at(a, m) - at(b, m);
                (col * z.re.abs(), col * z.im.abs())
            };
            for i in 0..5 {
                let t = transport(&d, i as i32 - 4);
                err_parts[i][0].0 += t.0;
                err_parts[i][0].1 += t.1;
            }
        }
        // convergence check on the group (G5)
        let mut gb = vec![ZERO; 5];
        for g in &gsetups {
            let ch = chart(&parts[es][&g.name]["total"]);
            for i in 0..5 {
                gb[i] += ch[i] * g.colour;
            }
        }
        for i in 1..5 {
            let n = i as i32 - 4;
            let scale: f64 = gsetups.iter().map(|g| cabs(chart(&parts[cset][&g.name]["total"])[i]) * g.colour.abs()).sum();
            chk(&mut checks, format!("G5 group eps^{n} |{cset}-{es}| / order scale"), cabs(group[i] - gb[i]) / scale, if n == 0 { 1e-4 } else { 1e-5 });
        }
    } else {
        issues.push(ISSUE_SINGLE_SETTING.into());
    }
    // exact structural zero of eps^-4 (series route only): no (rank, face) term of any piece reaches eps^-4 after
    // explicit subtraction (lowest reachable order recorded); the coefficient is then exactly zero, not filled
    let structural_m4 = series_used && opt.settings.iter().all(|s| s.engine == Engine::Series) && reach_min > -4;
    if series_used {
        diag.push(("series_lowest_reachable_order".into(), format!("eps^{reach_min} (max explicit pole depth incl. b'(eps): {pole_max})")));
    }
    if structural_m4 {
        let nz = opt.settings.iter().any(|st| lau[st.tag].values().any(|l| l.iter().any(|(m, z)| *m == -4 && (z.re != 0.0 || z.im != 0.0))));
        if nz || group[0].re.abs() != 0.0 || group[0].im.abs() != 0.0 {
            return Err("runtime failure: eps^-4 structurally unreachable but nonzero".into());
        }
        group[0] = ZERO;
        diag.push(("eps^-4".into(), format!("exact structural zero: lowest reachable order eps^{reach_min} in every piece and setting (simple bubble pole x at most double dressed-box pole after subtraction)")));
    }
    let mut coeffs = vec![];
    for i in 0..5 {
        let v = group[i];
        let e = err_parts[i].iter().fold((0.0, 0.0), |a, p| (a.0 + p.0, a.1 + p.1));
        coeffs.push((v, if have_err { Some(e) } else { None }));
    }
    for (i, c) in coeffs.iter().enumerate() {
        if !finite_c(c.0) {
            return Err(format!("runtime failure: non-finite coefficient eps^{}", i as i32 - 4));
        }
        if let Some((er, ei)) = c.1 {
            if !(er.is_finite() && ei.is_finite() && er >= 0.0 && ei >= 0.0) {
                return Err(format!("runtime failure: non-finite or negative error eps^{}", i as i32 - 4));
            }
        }
    }
    for ck in &checks {
        if !ck.value.is_finite() {
            return Err(format!("runtime failure: non-finite check value {}", ck.name));
        }
    }
    // Z: analytic zero of the group eps^-4 must be covered by 3 err (raw value kept, never zero filled)
    if let Some((er, ei)) = coeffs[0].1 {
        let v = coeffs[0].0;
        let z = (v.re.abs() / er.max(f64::MIN_POSITIVE)).max(v.im.abs() / ei.max(f64::MIN_POSITIVE));
        checks.push(Check { name: "Z group eps^-4 analytic zero: max(|Re|/errRe, |Im|/errIm)".into(), value: z, threshold: 3.0, pass: z <= 3.0 });
    }
    // issues: unmet validation (always) + every failed check
    issues.push("diagnostic: no independent matched comparison in this crate; errors are a two-setting plus extraction/roundoff estimate, not a bound".into());
    if opt.conj_i0 {
        issues.push(ISSUE_WRONG_BRANCH.into());
    }
    if !opt.is_production() {
        issues.push("non-production settings or control hook in use".into());
    }
    for ck in checks.iter().filter(|c| !c.pass) {
        issues.push(format!("check failed: {} = {:e} > {:e}", ck.name, ck.value, ck.threshold));
    }
    let sets: Vec<String> = opt.settings.iter().map(|s| format!("{}(n{} K{} rho{} lam{})", s.tag, s.n, s.k, s.rho, s.lam)).collect();
    let method = if !all_circle {
        let sets: Vec<String> = opt
            .settings
            .iter()
            .map(|s| match s.engine {
                Engine::Series => format!("{}(n{} lam{} series)", s.tag, s.n, s.lam),
                Engine::Circle => format!("{}(n{} K{} rho{} lam{} circle)", s.tag, s.n, s.k, s.rho, s.lam),
            })
            .collect();
        format!(
            "crossline8 {} fast-series native Rust (numerica): route-A dressed-box kernel on exact NL1v1 invariants; Feynman-parameter sector decomposition with contour deformation ({}), propagator power 1+eps (metric) and Ward-reduced longitudinal pieces, analytic eps expansion (exact Laurent series of Gamma, subtraction and b'(eps) factors, Taylor recurrences of point factors to the explicit pole depth, no eps sampling), subtraction faces evaluated once with exactly contracted weights, family-shared geometry; exact Gram/Y matrices rounded once (exact on-shell zeros, no cleaning, no projection); Dirac traces on 256-bit-realised momenta rounded once (max rel {:.1e}); colour Gell-Mann = Fierz; settings {}; {}; census sha256 {}; {}; GAUGE-DEPENDENT SUBSET; status diagnostic",
            env!("CARGO_PKG_VERSION"),
            if opt.conj_i0 { BRANCH_WRONG_CONTROL } else { BRANCH_PHYSICAL },
            ev.realisation_rel,
            sets.join(","),
            match opt.settings.get(1) {
                Some(es) => format!("err = transported sum_g |col| |{}-{}| + transported summation-rounding floor (64u x sum|terms| per order incl. faces) + 64u x piece-cancellation scale + 64u|v| (estimate, not a bound); {}", cset, es.tag, if structural_m4 { "eps^-4 exact structural zero (no term reaches it; error 0)" } else { "raw eps^-4 kept (analytic zero, coverage checked)" }),
                None => format!("err = null (single setting: no uncertainty estimate); {}", if structural_m4 { "eps^-4 exact structural zero (no term reaches it; error 0)" } else { "raw eps^-4 kept (analytic zero, coverage not checked)" }),
            },
            CENSUS_SHA256,
            if have_err { "checks G1-G5,Z,G6" } else { "checks G1-G4 (G5,Z skipped: single setting),G6" }
        )
    } else { format!(
        "crossline8 {} native Rust (numerica): route-A dressed-box kernel on exact NL1v1 invariants; Feynman-parameter sector decomposition with contour deformation ({}), propagator power 1+eps (metric) and Ward-reduced longitudinal pieces, eps-circle Laurent extraction, family-shared geometry; exact Gram/Y matrices rounded once (exact on-shell zeros, no cleaning, no projection); Dirac traces on 256-bit-realised momenta rounded once (max rel {:.1e}); colour Gell-Mann = Fierz; settings {}; {}; census sha256 {}; {}; GAUGE-DEPENDENT SUBSET; status diagnostic",
        env!("CARGO_PKG_VERSION"),
        if opt.conj_i0 { BRANCH_WRONG_CONTROL } else { BRANCH_PHYSICAL },
        ev.realisation_rel,
        sets.join(","),
        match opt.settings.get(1) {
            Some(es) => format!("err = transported sum_g |col| |{}-{}| + transported circle-extraction tail floor + 64u x piece-cancellation scale + 64u|v| (estimate, not a bound); raw eps^-4 kept (analytic zero, coverage checked)", cset, es.tag),
            None => "err = null (single setting: no uncertainty estimate); raw eps^-4 kept (analytic zero, coverage not checked)".to_string(),
        },
        CENSUS_SHA256,
        if have_err { "checks G1-G5,Z" } else { "checks G1-G4 (G5,Z skipped: single setting)" }
    ) };
    let mut per_graph = BTreeMap::new();
    for st in &opt.settings {
        let mut m = BTreeMap::new();
        for g in &gsetups {
            m.insert(g.name.clone(), parts[st.tag][&g.name]["total"].clone());
        }
        per_graph.insert(st.tag.to_string(), m);
    }
    let colours = gsetups.iter().map(|g| (g.name.clone(), g.colour)).collect();
    Ok(Report { event_sha256: ev.sha256.clone(), status: "diagnostic", issues, method, coeffs, err_parts, per_graph, pieces: lau, tails, floors, per_graph_chart, colours, checks, diagnostics: diag })
}
