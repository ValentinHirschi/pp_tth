//! gg-light-massless72-1tev: bare two-loop x Born interference 2<B|M_G> of the 72 gg n_l=1 massless graphs (+4
//! anchors outside the counts) at the stored authors 1 TeV binary64 event, from the shipped exact reduction and
//! closed-form masters of P/benchmarks/gg-light-massless72 at a pinned Git commit; calibration at the archived
//! 500 GeV event as a separate stage. Native Symbolica/Numerica only.
mod colour;
mod exact;
mod ff;
mod gz;
mod io;
mod kin;
mod masters;
mod num;
mod sha;
mod sun;

use exact::*;
use ff::*;
use kin::*;
use num::*;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::Ordering;
use symbolica::domains::float::{Float, FloatLike, Real, RealLike, SingleFloat};

const HI: i32 = 2; // computed orders LO..HI; eps^2 quarantined
const LO: i32 = -4;
const HEAD_HI: i32 = 1; // headline orders LO..HEAD_HI

// ------------------------------------------------------------------------------------------ timing (native)
fn cpu_ns() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/schedstat").ok()?;
    s.split_whitespace().next()?.parse().ok()
}
struct Timer {
    rows: Vec<Value>,
    t: std::time::Instant,
    c: Option<u64>,
}
impl Timer {
    fn new() -> Timer {
        Timer { rows: vec![], t: std::time::Instant::now(), c: cpu_ns() }
    }
    fn lap(&mut self, stage: &str) {
        let c = cpu_ns();
        let cpu = match (self.c, c) {
            (Some(a), Some(b)) => json!((b - a) as f64 / 1e9),
            _ => json!(null),
        };
        self.rows.push(json!({"stage": stage, "cpu_s": cpu, "wall_s": self.t.elapsed().as_secs_f64()}));
        self.t = std::time::Instant::now();
        self.c = c;
    }
}

// ------------------------------------------------------------------------------------------ helpers
fn num_f(v: &Value) -> Float {
    match v {
        Value::String(s) => fparse(s),
        Value::Number(n) => fl(n.as_f64().unwrap()),
        _ => panic!("not a number: {v}"),
    }
}
fn s_of(v: &Value) -> Float {
    fparse(v.as_str().unwrap())
}
fn ratio(d: &Float, s: &Float) -> Float {
    if s.is_zero() {
        if d.is_zero() { fzero() } else { fi(1) / &fzero() }
    } else {
        d.clone() / s
    }
}
fn ser_scale(a: &NSer, lo: i32, hi: i32) -> Float {
    let mut sc = fzero();
    for k in lo..=hi {
        let x = a.get(k);
        sc = fmax(sc, &fabs(&x.re));
        sc = fmax(sc, &fabs(&x.im));
    }
    sc
}
fn rel_dev(a: &NSer, b: &NSer, lo: i32, hi: i32) -> (Float, Float) {
    let mut dev = fzero();
    for k in lo..=hi {
        let d = a.get(k).sub(&b.get(k));
        dev = fmax(dev, &fabs(&d.re));
        dev = fmax(dev, &fabs(&d.im));
    }
    (dev, ser_scale(b, lo, hi))
}

/// split-scale comparison of a recomputed series against the stored value: headline orders LO..HEAD_HI and eps^2 are
/// compared with separate denominators; rows (or the eps^2 order) whose stored value is exactly zero are compared in
/// absolute terms against the chart reference scale (max over all 76 rows), so zero rows are never skipped.
#[derive(Default)]
struct SplitStats {
    rows: usize,
    zero_head: usize,
    zero_eps2: usize,
    w_head: Option<Float>,
    w_eps2: Option<Float>,
    wz_head: Option<Float>,
    wz_eps2: Option<Float>,
    bad: Vec<String>,
}
fn omax(a: &mut Option<Float>, x: Float) {
    *a = Some(match a.take() {
        None => x,
        Some(y) => fmax(y, &x),
    });
}
fn oshow(a: &Option<Float>) -> Value {
    match a {
        None => json!(null),
        Some(x) => json!(e3(x)),
    }
}
impl SplitStats {
    fn report(&self, what: &str) -> Value {
        json!({"what": what, "rows_compared": self.rows, "worst_rel_nonzero_headline": oshow(&self.w_head), "worst_rel_nonzero_eps2": oshow(&self.w_eps2),
            "zero_rows_headline": self.zero_head, "zero_rows_eps2": self.zero_eps2, "worst_zero_abs_over_chart_ref_headline": oshow(&self.wz_head),
            "worst_zero_abs_over_chart_ref_eps2": oshow(&self.wz_eps2), "violations": self.bad.len(), "first_violations": self.bad.iter().take(12).collect::<Vec<_>>()})
    }
}
fn split_check(new: &NSer, base: &NSer, refh: &Float, ref2: &Float, tol: &str, st: &mut SplitStats, label: &str) {
    let tol = fparse(tol);
    let zt = fparse("1e-60");
    st.rows += 1;
    for (lo, hi, rf, head) in [(LO, HEAD_HI, refh, true), (HI, HI, ref2, false)] {
        let sc = ser_scale(base, lo, hi);
        if !sc.is_zero() {
            let r = rel_dev(new, base, lo, hi).0 / &sc;
            if r > tol {
                st.bad.push(format!("{label} {} rel {}", if head { "head" } else { "eps2" }, e3(&r)));
            }
            omax(if head { &mut st.w_head } else { &mut st.w_eps2 }, r);
        } else {
            let z = ratio(&ser_scale(new, lo, hi), rf);
            if !(z <= zt) {
                st.bad.push(format!("{label} {} zero-row abs/ref {}", if head { "head" } else { "eps2" }, e3(&z)));
            }
            if head { st.zero_head += 1 } else { st.zero_eps2 += 1 }
            omax(if head { &mut st.wz_head } else { &mut st.wz_eps2 }, z);
        }
    }
}

#[derive(Clone)]
struct Graph {
    name: String,
    stable_id: String,
    class: String,
    born_side: usize,
    gg_side: Option<String>,
    anchor: bool,
}
fn graphs(census: &Value, key: &str, anchor: bool) -> Vec<Graph> {
    census[key]
        .as_array()
        .unwrap()
        .iter()
        .map(|g| Graph {
            name: g["name"].as_str().unwrap().into(),
            stable_id: g["stable_id"].as_str().unwrap().into(),
            class: g.get("class").and_then(|x| x.as_str()).unwrap_or("anchor").into(),
            born_side: if g["born_side"].as_str().unwrap() == "H next to t" { 0 } else { 1 },
            gg_side: g["gg_side"].as_str().map(|s| s.to_string()),
            anchor,
        })
        .collect()
}
fn event_from(moms: &Value, mt: Float) -> Event {
    let p = moms
        .as_array()
        .unwrap()
        .iter()
        .map(|v| {
            let a: Vec<Float> = v.as_array().unwrap().iter().map(num_f).collect();
            [a[0].clone(), a[1].clone(), a[2].clone(), a[3].clone()]
        })
        .collect();
    Event { p, mt }
}

#[derive(Clone, Copy)]
struct Chart {
    r: Ref,
    mu_mt: bool,
    exp: bool,
}
fn charts() -> Vec<Chart> {
    let mut v = vec![];
    for r in [Ref::Beam, Ref::Top] {
        for mu_mt in [true, false] {
            for exp in [false, true] {
                v.push(Chart { r, mu_mt, exp });
            }
        }
    }
    v
}
fn ck(c: &Chart) -> String {
    format!("{}|{}|{}", if c.r == Ref::Beam { "beam" } else { "top" }, if c.mu_mt { "mu=mt" } else { "mu2=1" }, if c.exp { "exp" } else { "raw" })
}
fn rk(c: &Chart) -> &'static str {
    if c.r == Ref::Beam { "beam" } else { "top" }
}

type FFNum = BTreeMap<(String, usize, usize), NSer>;
fn ff_all(bank: &FFBank, cs: &Consts, sheet: i64) -> FFNum {
    let mut m = BTreeMap::new();
    for (name, side) in &bank.sides {
        for (ic, c) in ["f", "d"].iter().enumerate() {
            for (ip, p) in PROJS.iter().enumerate() {
                if let Some(x) = ff_num(side, c, p, bank, cs, sheet) {
                    m.insert((name.clone(), ic, ip), x);
                }
            }
        }
    }
    m
}
fn phys(s: &Float, mu2: &Float, exp: bool, cs: &Consts) -> NSer {
    let l = (mu2.clone() / s).log();
    let mut f = ser_exp(&C::real(l * &fi(2)), HI - LO + 2);
    if exp {
        f = f.mul(&ser_exp(&C::real(cs.euler.clone() * &fi(2)), HI - LO + 2));
    }
    let n = fi(16) * &pi() * &pi();
    f.scale(&C::real(fi(1) / &(n.clone() * &n)))
}
fn trunc(x: &NSer) -> NSer {
    NSer { lo: LO, hi: HI, c: (LO..=HI).map(|k| x.get(k)).collect() }
}

#[derive(Clone)]
struct GVal {
    ser: NSer,             // physical 2<B|M>, orders LO..HI
    euc: Option<NSer>,     // Euclidean (no sheet phase)
    exact_zero: Vec<bool>, // per order LO..HI: exactly zero by exact reduction / weights
}
impl GVal {
    fn lead(&self) -> Option<i32> {
        (LO..=HI).find(|o| !self.exact_zero[(o - LO) as usize])
    }
}
#[allow(clippy::too_many_arguments)]
fn graph_value(bank: &FFBank, ffn: &FFNum, ffe: Option<&FFNum>, w: &Weights, g: &Graph, chart: &Chart, mu2: &Float, cs: &Consts) -> GVal {
    let mut acc = NSer::zero(LO, HI);
    let mut acce = NSer::zero(LO, HI);
    let mut exact_zero = vec![true; (HI - LO + 1) as usize];
    let Some(side) = &g.gg_side else {
        return GVal { ser: acc, euc: ffe.map(|_| acce), exact_zero };
    };
    let m2s = C::real(fi(-2) / &w.s);
    let ph = phys(&w.s, mu2, chart.exp, cs);
    for ic in 0..2 {
        for ip in 0..6 {
            let wt = &w.w[g.born_side][ic][ip];
            if wt.is_zero() {
                continue;
            }
            let Some(f) = ffn.get(&(side.clone(), ic, ip)) else { continue };
            if let Some(lo) = exact_lowest(&bank.sides[side], ["f", "d"][ic], PROJS[ip]) {
                for k in lo..=HI {
                    exact_zero[(k - LO) as usize] = false;
                }
            }
            acc = acc.add(&f.scale(&wt.mul(&m2s)));
            if let Some(fe) = ffe.and_then(|m| m.get(&(side.clone(), ic, ip))) {
                acce = acce.add(&fe.scale(&wt.mul(&m2s)));
            }
        }
    }
    GVal { ser: trunc(&acc.mul(&ph)), euc: ffe.map(|_| trunc(&acce.mul(&ph))), exact_zero }
}

// ------------------------------------------------------------------------------------------ configuration / tampers
#[derive(Clone, Default)]
struct Cfg {
    io: io::IoTamper,
    ff: Tamper,
    event_fixture: bool,
    mt_perturb: bool,
    mu2_mt_b64: bool,
    flip_graph: Option<String>,
    nonplanar_gets_side: Option<(String, String)>,
    wopts: WOpts,
    dup_id: bool,
    drop_row: Option<String>,
    overlap: bool,
    drop_chart: bool,
    zero_top_q: bool,
    eps2_corrupt: bool,
    top_as_beam: bool,
    wd_times_i: bool,
    flip_vals_1tev: Option<String>, // X25: 1 TeV-only sign of one graph value (all 8 charts), calibration untouched
    inject_zero_row: bool,          // X26: non-zero injected into a no-side structural zero row (D0374 top|mu=mt|raw eps^0)
    drop_qrow: Option<String>,      // X27: quarantine row dropped
}

const N_GATES: usize = 32; // 26 historic + 6 repair gates; every non-short-circuit case must evaluate exactly these

struct Out {
    gates: BTreeMap<String, bool>,
    calib: Value,
    checks: Value,
    values: Value,
    eps2: Value,
    g6dump: Value,
    tables: BTreeMap<String, String>,
    timing: Vec<Value>,
}

fn set_gate(gates: &mut BTreeMap<String, bool>, k: &str, v: bool) {
    gates.insert(k.into(), v);
}

fn weights_pair(k: &Kin, ev: &Event, cfg: &Cfg, o: &WOpts) -> BTreeMap<&'static str, Weights> {
    let mut m: BTreeMap<&'static str, Weights> = BTreeMap::new();
    for (n, r) in [("beam", Ref::Beam), ("top", Ref::Top)] {
        let r = if cfg.top_as_beam { Ref::Beam } else { r };
        let mut w = weights(k, ev, r, o);
        if cfg.wd_times_i {
            for side in w.w.iter_mut() {
                for x in side[1].iter_mut() {
                    *x = x.mul(&C::i());
                }
            }
        }
        m.insert(n, w);
    }
    m
}

fn compute_all(root: &str, cfg: &Cfg, p1: u32, p2: u32) -> Out {
    PREC.store(p1, Ordering::Relaxed);
    let mut tm = Timer::new();
    let mut gates: BTreeMap<String, bool> = BTreeMap::new();
    let mut rep = serde_json::Map::new();
    let mut cal = serde_json::Map::new();

    // ---------------- E0 inputs
    let inp = io::load_all(root, &cfg.io);
    set_gate(&mut gates, "E0_inputs_pinned", inp.ok);
    rep.insert("E0_inputs".into(), json!({"git_commit": inp.git_commit, "files": inp.report}));
    tm.lap("inputs_read_verify_inflate");
    if !inp.ok {
        // fail closed: nothing else is evaluated
        return Out { gates, calib: json!(null), checks: Value::Object(rep), values: json!(null), eps2: json!(null), g6dump: json!(null), tables: BTreeMap::new(), timing: tm.rows };
    }
    let v = &inp.v;
    let census = &v["census"];
    let g72 = graphs(census, "graphs", false);
    let anchors = graphs(census, "public_calibration_graphs", true);
    let mut all: Vec<Graph> = g72.iter().chain(anchors.iter()).cloned().collect();
    if let Some((np, side)) = &cfg.nonplanar_gets_side {
        for x in all.iter_mut() {
            if &x.name == np {
                x.gg_side = Some(side.clone());
            }
        }
    }

    // ---------------- E2 IDs / partition
    let ptxt = io::PARTITION.to_string();
    let mut part: BTreeMap<String, Vec<String>> = serde_json::from_str(&ptxt).unwrap();
    let part_sha_ok = sha::sha256_hex(serde_json::to_string(&part).unwrap().as_bytes()) == io::PARTITION_SHA256;
    if cfg.dup_id {
        let first = part["beam_only"][0].clone();
        part.get_mut("beam_only").unwrap()[1] = first;
    }
    if cfg.overlap {
        let x = part["beam_only"][0].clone();
        part.get_mut("partial_kernels").unwrap().push(x);
    }
    let sizes_ok = part.get("kernels_in_principle").map(|x| x.len()) == Some(46)
        && part.get("partial_kernels").map(|x| x.len()) == Some(18)
        && part.get("beam_only").map(|x| x.len()) == Some(2)
        && part.get("structural_colour").map(|x| x.len()) == Some(6)
        && part.len() == 4;
    let all_ids: Vec<String> = part.values().flatten().cloned().collect();
    let distinct: BTreeSet<String> = all_ids.iter().cloned().collect();
    let census_ids: BTreeSet<String> = g72.iter().map(|g| g.stable_id.clone()).collect();
    let anchor_map: BTreeMap<String, String> = serde_json::from_str(io::ANCHORS).unwrap();
    let anchor_ids: BTreeSet<String> = anchors.iter().map(|g| g.stable_id.clone()).collect();
    let anchors_ok = anchor_ids == anchor_map.keys().cloned().collect::<BTreeSet<_>>()
        && anchors.iter().all(|g| anchor_map.get(&g.stable_id) == Some(&g.name))
        && anchor_ids.is_disjoint(&distinct);
    let class_of = |sid: &str| -> Option<String> { part.iter().find(|(_, l)| l.iter().any(|x| x == sid)).map(|(k, _)| k.clone()) };
    let class_ok = g72.iter().all(|g| match class_of(&g.stable_id).as_deref() {
        Some("structural_colour") => g.class == "nonplanar_vertex",
        Some("beam_only") => g.class == "q_only_vertex",
        Some(_) => g.class == "planar_vertex" || g.class == "self_energy",
        None => false,
    });
    let e2 = part_sha_ok && sizes_ok && all_ids.len() == 72 && distinct.len() == 72 && distinct == census_ids && g72.len() == 72 && anchors_ok && class_ok;
    set_gate(&mut gates, "E2_ids_partition", e2);
    rep.insert("E2_ids_partition".into(), json!({"partition_sha256_ok": part_sha_ok, "sizes_46_18_2_6": sizes_ok, "ids_listed": all_ids.len(),
        "distinct": distinct.len(), "equal_census_72": distinct == census_ids, "anchors_outside_counts_ok": anchors_ok, "class_consistent": class_ok}));
    let pclass = |g: &Graph| -> String { if g.anchor { "anchor_outside_counts".into() } else { class_of(&g.stable_id).unwrap_or_else(|| "UNLISTED".into()) } };

    // ---------------- exact bank (shared canonical reduction)
    let bank = match build(&v["reduction"], &v["masters"], HI, &cfg.ff) {
        Ok(b) => b,
        Err(e) => {
            set_gate(&mut gates, "C1_masters", false);
            rep.insert("bank_error".into(), json!(e));
            return Out { gates, calib: json!(null), checks: Value::Object(rep), values: json!(null), eps2: json!(null), g6dump: json!(null), tables: BTreeMap::new(), timing: tm.rows };
        }
    };
    let cs = Consts::new();
    tm.lap("exact_reduction_bank_grouped_by_side_and_basis");

    // =============================================================== CALIBRATION STAGE (archived 500 GeV)
    let bern = bernoulli(20);
    let mut zworst = fzero();
    for k in [2usize, 4, 6, 8, 10, 12] {
        let ex = zeta_t(k, &bern).eval(&cs.vals);
        let nu = zeta_num(k as u32);
        zworst = fmax(zworst, &(fabs(&(ex.clone() - &nu)) / &ex));
    }
    let ztol = fi(2).pow(16) / &fi(2).pow(prec() as u64);
    let mut tworst = fzero();
    for (i, sid) in SERIES.iter().enumerate() {
        let full = NSer { lo: -2, hi: 8, c: (-2..=8).map(|k| C::real(bank.series[i].s.get(k).eval(&cs.vals))).collect() };
        let gf = ser_exp(&C::real(-(cs.euler.clone() * &fi(bank.g as i64))), 12);
        let full = full.mul(&gf);
        let coeffs: BTreeMap<String, String> = serde_json::from_value(v["masters"]["series"][*sid]["coefficients"].clone()).unwrap();
        for (k, x) in coeffs {
            let k: i32 = k.parse().unwrap();
            let t = fparse(&x);
            tworst = fmax(tworst, &(fabs(&(full.get(k).re - &t)) / &fabs(&t)));
        }
    }
    let basis_exact = bank.map97_exact.0 == 97 && bank.map97_exact.1 == 97 && bank.basis_used_equals_exact;
    let depth_proof = borwein_depth_ratio_is_conservative();
    let depth_ok = depth_proof && borwein_depth(256) == 113 && borwein_depth(384) == 163;
    set_gate(&mut gates, "C1_masters", tworst < fparse("1e-58") && zworst < ztol && basis_exact && bank.g == 2 && depth_ok);
    cal.insert("C1_masters".into(), json!({"series_vs_table_rel": e3(&tworst), "zeta_even_identities_rel": e3(&zworst), "gamma_exponent_g": bank.g,
        "borwein_depth_integer": {"ratio": format!("{DEPTH_NUM}/{DEPTH_DEN}"), "exact_upper_bound_proof_ok": depth_proof,
            "n_at_256_bits": borwein_depth(256), "n_at_384_bits": borwein_depth(384)},
        "route_a_masters_mapped_exactly": bank.masters_checked, "route_a_distinct_propagator_sets": bank.masters_distinct,
        "map97_exact_equal": format!("{}/{}", bank.map97_exact.1, bank.map97_exact.0), "used_mapping_equals_exact_mapping": bank.basis_used_equals_exact,
        "min_reduction_pole_order": bank.min_r_lo, "gamma_series_depth": bank.depth_k}));

    let ffn = ff_all(&bank, &cs, if cfg.ff.sheet_minus { -1 } else { 1 });
    let ffe = ff_all(&bank, &cs, 0);
    // C2 / Q2 form factors vs producer (eps^2 separately)
    let mut ffp = v["form_factors"].clone();
    if cfg.eps2_corrupt {
        let x = &mut ffp["form_factors"]["D0069"]["series"]["f|A1"]["2"][0];
        let s = x.as_str().unwrap().to_string();
        *x = json!(format!("{}", (fparse(&s) * &fparse("1.000001")).to_f64()));
    }
    let (mut fw, mut fw2, mut lw) = (fzero(), fzero(), fzero());
    let (mut fat, mut fat2) = (String::new(), String::new());
    let mut ncmp = 0;
    let (mut fwh, mut fw2s, mut lwh, mut lw2s) = (fzero(), fzero(), fzero(), fzero());
    for (name, side) in &bank.sides {
        let prod = &ffp["form_factors"][name]["series"];
        let mut scale = fzero();
        let (mut scale_h, mut scale_2) = (fzero(), fzero()); // split denominators: headline -4..1 and +2 separately
        for (_, s) in prod.as_object().unwrap() {
            for (ok, x) in s.as_object().unwrap() {
                let a = fabs(&s_of(&x[0])) + &fabs(&s_of(&x[1]));
                scale = fmax(scale, &a);
                if ok.parse::<i32>().unwrap() <= HEAD_HI { scale_h = fmax(scale_h, &a) } else { scale_2 = fmax(scale_2, &a) }
            }
        }
        for (ic, c) in ["f", "d"].iter().enumerate() {
            for (ip, p) in PROJS.iter().enumerate() {
                let key = format!("{c}|{p}");
                let mine = ffn.get(&(name.clone(), ic, ip));
                let pv = prod.get(&key);
                if mine.is_none() && pv.is_none() {
                    continue;
                }
                for o in -4..=2 {
                    let m = mine.map(|x| x.get(o)).unwrap_or_else(C::zero);
                    let t = pv.and_then(|x| x.get(o.to_string())).map(|x| C::new(s_of(&x[0]), s_of(&x[1]))).unwrap_or_else(C::zero);
                    let ad = m.sub(&t).abs();
                    let d = ad.clone() / &scale;
                    ncmp += 1;
                    if o <= HEAD_HI {
                        fwh = fmax(fwh, &ratio(&ad, &scale_h));
                    } else {
                        fw2s = fmax(fw2s, &ratio(&ad, &scale_2));
                    }
                    if o <= HEAD_HI {
                        if d > fw {
                            fw = d;
                            fat = format!("{name} {key} eps^{o}");
                        }
                    } else if d > fw2 {
                        fw2 = d;
                        fat2 = format!("{name} {key} eps^{o}");
                    }
                }
            }
            for p in ["E111", "E112", "E221", "E222"] {
                let k = format!("{name}:{c}:{p}");
                if let Some(ps) = v["longitudinal"]["series"].get(&k) {
                    let mut tot = NSer::zero(-4, 2);
                    for reim in ["re", "im"] {
                        if let Some(x) = side.core.get(&(c.to_string(), p.to_string(), reim.to_string())) {
                            let e = eval_x(x, &cs, -4, 2);
                            tot = tot.add(&if reim == "im" { e.scale(&C::i()) } else { e });
                        }
                    }
                    let ph = ser_exp(&C::new(fzero(), pi() * &fi(if cfg.ff.sheet_minus { -2 } else { 2 })), 8);
                    let gf = ser_exp(&C::real(-(cs.euler.clone() * &fi(bank.g as i64))), 8);
                    let tot = tot.mul(&ph).mul(&gf);
                    for o in -4..=2 {
                        let x = &ps[o.to_string()];
                        let t = C::new(s_of(&x[0]), s_of(&x[1]));
                        let ad = tot.get(o).sub(&t).abs();
                        lw = fmax(lw, &(ad.clone() / &scale));
                        if o <= HEAD_HI { lwh = fmax(lwh, &ratio(&ad, &scale_h)) } else { lw2s = fmax(lw2s, &ratio(&ad, &scale_2)) }
                    }
                }
            }
        }
    }
    set_gate(&mut gates, "C2_form_factors", fw < fparse("1e-30") && lw < fparse("1e-23"));
    set_gate(&mut gates, "Q2_eps2_form_factors_quarantine", fw2 < fparse("1e-30"));
    cal.insert("C2_form_factors".into(), json!({"eps-4..1_rel": e3(&fw), "worst_at": fat, "longitudinal_rel": e3(&lw), "compared": ncmp, "sides": bank.sides.len()}));
    set_gate(&mut gates, "C2H_split_scales", fwh < fparse("1e-30") && lwh < fparse("1e-23"));
    cal.insert("C2H_split_scales".into(), json!({"headline_eps-4..1_rel_headline_denominator": e3(&fwh), "longitudinal_eps-4..1_rel_headline_denominator": e3(&lwh),
        "eps2_rel_eps2_denominator_diagnostic_not_gated": e3(&fw2s), "longitudinal_eps2_rel_eps2_denominator_diagnostic_not_gated": e3(&lw2s),
        "note": "per side, headline orders use a denominator from producer orders -4..1 only; eps^2 uses its own denominator and is never promoted"}));
    cal.insert("Q2_eps2_form_factors_quarantine".into(), json!({"eps2_rel": e3(&fw2), "worst_at": fat2, "note": "form-factor-only check; no amplitude-level eps^2 reference exists"}));

    let k = Kin::new();
    let e5 = &v["event500"];
    let ev5 = event_from(&e5["momenta_GeV"], s_of(&e5["mt_GeV"]));
    let mu2_5 = ev5.mt.clone() * &ev5.mt;
    let w5 = weights_pair(&k, &ev5, &Cfg { top_as_beam: cfg.top_as_beam, wd_times_i: cfg.wd_times_i, ..Default::default() }, &cfg.wopts);
    let vals5 = &v["values500"];
    let (mut wre, mut wim) = (fzero(), fzero());
    let mut wat = String::new();
    let mut zeros_ok = true;
    let mut ncal = 0;
    let mut by_class: BTreeMap<String, Float> = BTreeMap::new();
    for g in &all {
        let which = if g.anchor { "public_calibration_graphs" } else { "graphs" };
        let ent = &vals5[which][&g.name]["charts"];
        for ch in charts() {
            let mu2 = if ch.mu_mt { mu2_5.clone() } else { fi(1) };
            let mut gv = graph_value(&bank, &ffn, None, &w5[rk(&ch)], g, &ch, &mu2, &cs);
            if cfg.flip_graph.as_deref() == Some(g.name.as_str()) {
                gv.ser = gv.ser.scale(&C::ri(-1, 0));
            }
            let tab = &ent[ck(&ch)];
            let mut scale = fzero();
            let (mut dre, mut dim) = (fzero(), fzero());
            for o in LO..=HEAD_HI {
                let t = &tab[o.to_string()];
                let (tr, ti) = (s_of(&t[0]), s_of(&t[1]));
                scale = fmax(scale, &fabs(&tr));
                scale = fmax(scale, &fabs(&ti));
                let m = gv.ser.get(o);
                dre = fmax(dre, &fabs(&(m.re.clone() - &tr)));
                dim = fmax(dim, &fabs(&(m.im.clone() - &ti)));
                if t[0].as_str() == Some("0") && t[1].as_str() == Some("0") && !(gv.exact_zero[(o - LO) as usize] || m.is_zero()) {
                    zeros_ok = false;
                }
                ncal += 2;
            }
            let (rre, rim) = (ratio(&dre, &scale), ratio(&dim, &scale));
            let cls = format!("{}{}", g.class, if (g.class == "q_only_vertex" || g.name == "D0311" || g.name == "D0313") && ch.r == Ref::Top { "|top" } else { "" });
            let e = by_class.entry(cls).or_insert_with(fzero);
            *e = fmax(e.clone(), &fmax(rre.clone(), &rim));
            if rre > wre || rim > wim {
                wat = format!("{} {}", g.name, ck(&ch));
            }
            wre = fmax(wre, &rre);
            wim = fmax(wim, &rim);
        }
    }
    let tol = fparse("1e-13");
    let born_pub = s_of(&e5["public_born_sum_abs_B_squared_GeV-2"]);
    let born_rel = fabs(&(w5["beam"].born.re.clone() - &born_pub)) / &born_pub;
    let born_ref = fabs(&(w5["beam"].born.re.clone() - &w5["top"].born.re)) / &w5["beam"].born.re;
    let mut uworst = fzero();
    for g in anchors.iter().filter(|g| g.name == "D0064" || g.name == "D0067") {
        let e = &v["short_light_union"]["short"][&g.stable_id];
        for (meas, exp) in [("raw", false), ("exp", true)] {
            let ch = Chart { r: Ref::Beam, mu_mt: true, exp };
            let gv = graph_value(&bank, &ffn, None, &w5["beam"], g, &ch, &mu2_5, &cs);
            let pv: Vec<Float> = e[meas].as_array().unwrap().iter().map(num_f).collect();
            let sc = pv.iter().fold(fzero(), |a, x| fmax(a, &fabs(x)));
            for (i, o) in (-4..=0).enumerate() {
                uworst = fmax(uworst, &(fabs(&(gv.ser.get(o).re - &pv[i])) / &sc));
            }
        }
    }
    set_gate(&mut gates, "C3_calibration_500_2Re", wre <= tol && zeros_ok);
    set_gate(&mut gates, "C3_calibration_500_2Im", wim <= tol);
    set_gate(&mut gates, "C3_born_and_public_union_500", born_rel < tol && born_ref < fparse("1e-15") && uworst < fparse("1e-12"));
    cal.insert("C3_calibration_500".into(), json!({"graphs": all.len(), "compared_real_values": ncal, "orders": [LO, HEAD_HI],
        "worst_rel_2re": e3(&wre), "worst_rel_2im": e3(&wim), "worst_at": wat,
        "worst_rel_by_class": by_class.iter().map(|(k, x)| (k.clone(), json!(e3(x)))).collect::<serde_json::Map<_, _>>(),
        "published_zero_entries_exact_zero": zeros_ok, "born_sum_GeV-2": sig(&w5["beam"].born.re, 21), "born_rel_vs_public": e3(&born_rel),
        "born_beam_vs_top_rel": e3(&born_ref), "D0064_D0067_vs_public_union_rel": e3(&uworst)}));
    let cal_gate_names = ["C1_masters", "C2_form_factors", "C2H_split_scales", "C3_calibration_500_2Re", "C3_calibration_500_2Im", "C3_born_and_public_union_500", "Q2_eps2_form_factors_quarantine"];
    let cal_pass = cal_gate_names.iter().all(|g| gates[*g]);
    let calib = json!({"schema": "gg-light-massless72-1tev/calibration-archived500/v2",
        "stage": "separate calibration at the archived 500 GeV event of P/benchmarks/gg-light-massless72 (eps^-4..1; eps^2 form-factor-only)",
        "gates": cal_gate_names.iter().map(|g| (g.to_string(), json!(gates[*g]))).collect::<serde_json::Map<_, _>>(),
        "all_calibration_gates_pass": cal_pass, "report": Value::Object(cal.clone())});
    tm.lap("calibration_archived500");

    // =============================================================== 1 TeV STAGE
    // E1 event / scale identity
    let pt = &v["point1tev"];
    let fx = &v["oneloop1tev"];
    let mt_pin = num_f(&pt["mt_GeV"]);
    let mut mt1 = mt_pin.clone();
    if cfg.mt_perturb {
        mt1 = mt1 * &(fi(1) + &fparse("1e-9"));
    }
    let ev1 = if cfg.event_fixture { event_from(&fx["kinematics"]["momenta"], mt1.clone()) } else { event_from(&pt["momenta_GeV"], mt1.clone()) };
    let pinned = event_from(&pt["momenta_GeV"], mt_pin.clone());
    let mu2_mt = if cfg.mu2_mt_b64 { mt_pin.clone() * &mt_pin } else { fparse("30625") };
    let mu2_low = fi(1);
    let ident = (0..5).all(|i| (0..4).all(|c| ev1.p[i][c] == pinned.p[i][c])) && ev1.mt == pinned.mt;
    let mu_ok = mu2_mt == fi(30625) && num_f(&pt["mu2_authors_GeV2"]) == fi(30625) && mu2_low == fi(1);
    set_gate(&mut gates, "E1_event_scale_identity", ident && mu_ok);
    let w1 = weights_pair(&k, &ev1, cfg, &cfg.wopts);
    tm.lap("born_spin_colour_projection_1tev");

    // B1 Born
    let fxg = &fx["channels"]["gg"];
    let born_fx = num_f(&fxg["born_spin_colour_sum"]);
    let b1 = &w1["beam"].born;
    let n1_tot = fabs(&(b1.re.clone() - &born_fx)) / &born_fx;
    let mut n1_hel = fzero();
    let mut n1_matched = 0;
    for h in fxg["helicities"].as_array().unwrap() {
        let lab: Vec<i64> = h["helicities"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
        let ih = HEL.iter().position(|x| x.to_vec() == lab).unwrap();
        if w1["beam"].per_hel.len() != 16 {
            n1_hel = fi(1);
            continue;
        }
        let t = num_f(&h["born_colour_sum"]);
        n1_hel = fmax(n1_hel, &(fabs(&(w1["beam"].per_hel[ih].born.re.clone() - &t)) / &t));
        n1_matched += 1;
    }
    let n1_ref = fabs(&(b1.re.clone() - &w1["top"].born.re)) / &b1.re;
    set_gate(&mut gates, "B1_born_1tev", n1_tot <= fparse("5e-12") && n1_hel <= fparse("5e-12") && n1_matched == 16 && n1_ref <= fparse("1e-14"));
    rep.insert("B1_born_1tev".into(), json!({"born_sum_GeV-2": sig(&b1.re, 21), "fixture_born_spin_colour_sum": sig(&born_fx, 17), "rel_total": e3(&n1_tot),
        "per_helicity_max_rel": e3(&n1_hel), "helicities_matched_by_label": n1_matched, "beam_vs_top_rel": e3(&n1_ref)}));
    // B2 Born Ward
    let mut b2 = fzero();
    for (lab, o) in [("e1->p1", WOpts { e1_to_p1: true, ..Default::default() }), ("e2->p2", WOpts { e2_to_p2: true, ..Default::default() })] {
        let wp = weights_pair(&k, &ev1, &Cfg::default(), &o);
        for r in ["beam", "top"] {
            let x = fabs(&wp[r].born.re) / &b1.re;
            rep.insert(format!("B2_born_ward_{lab}_{r}"), json!(e3(&x)));
            b2 = fmax(b2, &x);
        }
    }
    set_gate(&mut gates, "B2_born_ward", b2 <= fparse("1e-24"));
    // R1 exact reduction reality
    let mut r1 = true;
    let mut r1n = 0;
    for side in bank.sides.values() {
        for (c, _, reim) in side.core.keys() {
            r1n += 1;
            if (c == "f" && reim != "re") || (c == "d" && reim != "im") {
                r1 = false;
            }
        }
    }
    set_gate(&mut gates, "R1_reduction_f_real_d_imaginary_exact", r1 && r1n > 0);
    // R2 weight phases
    let mut r2 = BTreeMap::new();
    let mut r2ok = true;
    for (r, w) in &w1 {
        let (mut fim, mut dre, mut fmx, mut dmx, mut amx) = (fzero(), fzero(), fzero(), fzero(), fzero());
        for side in &w.w {
            for x in &side[0] {
                fim = fmax(fim, &fabs(&x.im));
                fmx = fmax(fmx, &x.abs());
            }
            for x in &side[1] {
                dre = fmax(dre, &fabs(&x.re));
                dmx = fmax(dmx, &x.abs());
            }
        }
        amx = fmax(amx, &fmax(fmx.clone(), &dmx));
        let a = fim / &amx;
        let b = dre / &amx;
        r2ok &= a <= fparse("1e-60") && b <= fparse("1e-60") && !fmx.is_zero() && !dmx.is_zero();
        r2.insert(r.to_string(), json!({"max_abs_im_Wf_over_max_abs_W": e3(&a), "max_abs_re_Wd_over_max_abs_W": e3(&b)}));
    }
    set_gate(&mut gates, "R2_weight_phases_Wf_real_Wd_imaginary", r2ok);
    rep.insert("R2_weight_phases".into(), json!(r2));

    // values at 1 TeV, 76 graphs x 8 charts, physical and Euclidean
    let mut vals: BTreeMap<(String, String), GVal> = BTreeMap::new();
    for g in &all {
        for ch in charts() {
            let mu2 = if ch.mu_mt { mu2_mt.clone() } else { mu2_low.clone() };
            let mut gv = graph_value(&bank, &ffn, Some(&ffe), &w1[rk(&ch)], g, &ch, &mu2, &cs);
            if cfg.zero_top_q && g.name == "D0837" && ch.r == Ref::Top {
                gv.ser = NSer::zero(LO, HI);
                gv.exact_zero = vec![true; (HI - LO + 1) as usize];
            }
            if cfg.flip_vals_1tev.as_deref() == Some(g.name.as_str()) {
                gv.ser = gv.ser.scale(&C::ri(-1, 0)); // 1 TeV only; Euclidean copy and calibration untouched
            }
            if cfg.inject_zero_row && g.name == "D0374" && ck(&ch) == "top|mu=mt|raw" {
                let mut c = gv.ser.c.clone();
                c[(0 - LO) as usize] = C::real(fi(1)); // flags left exact_zero
                gv.ser = NSer { lo: LO, hi: HI, c };
            }
            vals.insert((g.name.clone(), ck(&ch)), gv);
        }
    }
    // chart reference scales (max over all 76 rows), headline -4..1 and +2 separately; used for zero-case residuals
    let mut refh: BTreeMap<String, Float> = BTreeMap::new();
    let mut ref2: BTreeMap<String, Float> = BTreeMap::new();
    for ((_, chk), gv) in &vals {
        let e = refh.entry(chk.clone()).or_insert_with(fzero);
        *e = fmax(e.clone(), &ser_scale(&gv.ser, LO, HEAD_HI));
        let e = ref2.entry(chk.clone()).or_insert_with(fzero);
        *e = fmax(e.clone(), &ser_scale(&gv.ser, HI, HI));
    }
    tm.lap("values_1tev_76x8_physical_and_euclidean");

    // R3 Euclidean reality, R4 genuine leading 2Im zero, R5 +2 pi dispersion, Z zero sets / order groups
    let two_pi = pi() * &fi(2);
    let (mut r3w, mut r4w, mut r5w) = (fzero(), fzero(), fzero());
    let (mut r3ok, mut r4ok, mut r5ok) = (true, true, true);
    let a18: BTreeSet<&str> = ["D0069", "D0070", "D0071", "D0073", "D0074", "D0075", "D0124", "D0125", "D0126", "D0127", "D0128", "D0129", "D0130", "D0131", "D0132", "D0133", "D0134", "D0135"].into_iter().collect();
    let predicted = |g: &Graph, ch: &Chart| -> Option<i32> {
        match g.class.as_str() {
            "nonplanar_vertex" => None,
            "q_only_vertex" => if ch.r == Ref::Beam { None } else { Some(-2) },
            "planar_vertex" => Some(if a18.contains(g.name.as_str()) { -3 } else { -2 }),
            "self_energy" => Some(-2),
            _ => match g.name.as_str() {
                "D0311" | "D0313" => if ch.r == Ref::Beam { None } else { Some(-2) },
                _ => Some(-2),
            },
        }
    };
    let mut zbad: Vec<String> = vec![];
    let mut groups: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut lead_tab: BTreeMap<String, BTreeMap<String, Value>> = BTreeMap::new();
    for g in &all {
        for ch in charts() {
            let gv = &vals[&(g.name.clone(), ck(&ch))];
            let lead = gv.lead();
            lead_tab.entry(g.name.clone()).or_default().insert(ck(&ch), json!(lead));
            let pred = predicted(g, &ch);
            groups.entry(format!("{}|{}|lead={:?}", if g.anchor { "anchor" } else { g.class.as_str() }, rk(&ch), lead)).or_default().insert(g.name.clone());
            // zero sets: below lead exact flag and exactly zero numbers; eps^-4 always zero
            let mut ok = lead == pred && gv.exact_zero[0];
            for o in LO..=HI {
                let x = gv.ser.get(o);
                if gv.exact_zero[(o - LO) as usize] && !x.is_zero() {
                    ok = false;
                }
            }
            if let Some(l) = lead {
                for o in l..=HEAD_HI {
                    if gv.ser.get(o).re.is_zero() {
                        ok = false;
                    }
                }
                let sc = ser_scale(gv.euc.as_ref().unwrap(), LO, HI);
                let mut im = fzero();
                for o in LO..=HI {
                    im = fmax(im, &fabs(&gv.euc.as_ref().unwrap().get(o).im));
                }
                let x3 = ratio(&im, &sc);
                r3ok &= x3 <= fparse("1e-60");
                r3w = fmax(r3w, &x3);
                let xl = gv.ser.get(l);
                let x4 = ratio(&fabs(&xl.im), &fabs(&xl.re));
                r4ok &= x4 <= fparse("1e-60") && !xl.re.is_zero();
                r4w = fmax(r4w, &x4);
                let x5 = ratio(&fabs(&(gv.ser.get(l + 1).im - &(two_pi.clone() * &xl.re))), &fabs(&xl.re));
                r5ok &= x5 <= fparse("1e-60");
                r5w = fmax(r5w, &x5);
            }
            if !ok {
                zbad.push(format!("{} {} lead={:?} predicted={:?}", g.name, ck(&ch), lead, pred));
            }
        }
    }
    set_gate(&mut gates, "R3_euclidean_interference_real", r3ok);
    set_gate(&mut gates, "R4_genuine_leading_2Im_zero", r4ok);
    set_gate(&mut gates, "R5_dispersion_plus_2pi", r5ok);
    set_gate(&mut gates, "Z_zero_sets_and_order_groups", zbad.is_empty());
    rep.insert("R3_R4_R5".into(), json!({"R3_max_im_over_scale": e3(&r3w), "R4_max_abs_2Im_lead_over_2Re_lead": e3(&r4w), "R5_max_rel_dev": e3(&r5w)}));
    rep.insert("Z_zero_sets_and_order_groups".into(), json!({"violations": zbad,
        "groups": groups.iter().map(|(k, s)| (k.clone(), json!({"n": s.len(), "graphs": s}))).collect::<serde_json::Map<_, _>>()}));
    // T top and beam (q-only)
    let qtop = ["D0837", "D0838"].iter().all(|n| charts().iter().filter(|c| c.r == Ref::Top).all(|c| !vals[&(n.to_string(), ck(c))].ser.get(-2).re.is_zero()));
    let qbeam = ["D0837", "D0838"].iter().all(|n| charts().iter().filter(|c| c.r == Ref::Beam).all(|c| vals[&(n.to_string(), ck(c))].exact_zero.iter().all(|z| *z)));
    set_gate(&mut gates, "T_q_only_beam_zero_top_nonzero", qtop && qbeam);
    tm.lap("structural_gates_R_Z_T");

    // W Ward exact, F Furry exact
    let planar: Vec<String> = {
        let mut v: Vec<String> = g72.iter().filter(|g| g.class == "planar_vertex").filter_map(|g| g.gg_side.clone()).collect();
        v.sort();
        v.dedup();
        v
    };
    let se_sides: Vec<String> = ["D0120", "D0121", "D0365", "D0366", "D0367", "D0064"].iter().map(|s| s.to_string()).collect();
    let ward = |sides: &[String], pairs: &[(&str, &str)], parts: &[&str]| -> (bool, usize) {
        let mut ok = true;
        let mut nz = 0;
        for (a, b) in pairs {
            for c in parts {
                for reim in ["re", "im"] {
                    let mut tot = XSer::new(-6, HI);
                    for s in sides {
                        let side = &bank.sides[s];
                        let mut own = XSer::new(-6, HI);
                        for p in [a, b] {
                            if let Some(x) = side.core.get(&(c.to_string(), p.to_string(), reim.to_string())) {
                                own = own.add(x);
                            }
                        }
                        if !own.c.is_empty() {
                            nz += 1;
                        }
                        tot = tot.add(&own);
                    }
                    if !tot.c.is_empty() {
                        ok = false;
                    }
                }
            }
        }
        (ok, nz)
    };
    let (c4b, c4b_nz) = ward(&planar, &[("A1", "A2"), ("E211", "E212")], &["f", "d"]);
    let (c4a, c4a_nz) = ward(&se_sides, &[("E111", "E112"), ("E221", "E222")], &["f"]);
    let c4a_d_zero = se_sides.iter().all(|s| bank.sides[s].core.keys().all(|k| k.0 != "d"));
    let drop373: Vec<String> = planar.iter().filter(|s| *s != "D0373").cloned().collect();
    let (c4b_drop, _) = ward(&drop373, &[("A1", "A2"), ("E211", "E212")], &["f", "d"]);
    let drop64: Vec<String> = se_sides.iter().filter(|s| *s != "D0064").cloned().collect();
    let (c4a_drop, _) = ward(&drop64, &[("E111", "E112"), ("E221", "E222")], &["f"]);
    set_gate(&mut gates, "W_ward_exact", c4b && c4a && c4a_d_zero && planar.len() == 27 && !c4b_drop && !c4a_drop);
    rep.insert("W_ward_exact".into(), json!({"C4b_27_planar_exact_zero": c4b, "C4b_nonzero_own_combinations": c4b_nz, "C4a_6_self_energy_exact_zero": c4a,
        "C4a_nonzero_own_combinations": c4a_nz, "C4a_d_part_absent": c4a_d_zero, "control_drop_D0373_breaks": !c4b_drop, "control_drop_D0064_breaks": !c4a_drop, "orders": [-6, HI]}));
    // W2 own-side Ward witness (exact): own(s) per Ward pair, colour part and re/im; the Ward total with side s negated is
    // computed explicitly, so "W detects the sign of s" is evaluated, not assumed.
    let minus1 = XSer::constant(T::rat(q(-1, 1)));
    let own_series = |s: &str, pairs: &[(&str, &str)], parts: &[&str]| -> Vec<XSer> {
        let mut out = vec![];
        for (a, b) in pairs {
            for c in parts {
                for reim in ["re", "im"] {
                    let mut own = XSer::new(-6, HI);
                    for p in [a, b] {
                        if let Some(x) = bank.sides[s].core.get(&(c.to_string(), p.to_string(), reim.to_string())) {
                            own = own.add(x);
                        }
                    }
                    out.push(own);
                }
            }
        }
        out
    };
    let mut w2_ok = true;
    let mut own_zero: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut detect_mismatch: Vec<String> = vec![];
    let mut own_zero_d0069 = false;
    let mut own_nonzero_d0373 = false;
    for (lab, sides, pairs, parts) in [("C4b_planar", &planar, &[("A1", "A2"), ("E211", "E212")][..], &["f", "d"][..]),
                                       ("C4a_self_energy", &se_sides, &[("E111", "E112"), ("E221", "E222")][..], &["f"][..])] {
        let per: BTreeMap<String, Vec<XSer>> = sides.iter().map(|s| (s.clone(), own_series(s, pairs, parts))).collect();
        let nser = pairs.len() * parts.len() * 2;
        for s in sides.iter() {
            let is_zero = per[s].iter().all(|x| x.c.values().all(|t| t.0.is_empty()));
            // Ward totals with s negated
            let mut detects = false;
            for i in 0..nser {
                let mut tot = XSer::new(-6, HI);
                for t in sides.iter() {
                    let x = if t == s { minus1.mul(&per[t][i]) } else { per[t][i].clone() };
                    tot = tot.add(&x);
                }
                if tot.c.values().any(|t| !t.0.is_empty()) {
                    detects = true;
                }
            }
            if detects == is_zero {
                detect_mismatch.push(s.clone());
            }
            if is_zero {
                own_zero.entry(lab.into()).or_default().push(s.clone());
            }
            if s == "D0069" { own_zero_d0069 = is_zero; }
            if s == "D0373" { own_nonzero_d0373 = !is_zero; }
        }
    }
    w2_ok &= own_zero_d0069 && own_nonzero_d0373 && detect_mismatch.is_empty();
    set_gate(&mut gates, "W2_own_side_ward_witness", w2_ok);
    rep.insert("W2_own_side_ward_witness".into(), json!({"orders": [-6, HI], "D0069_own_exactly_zero_all_series": own_zero_d0069,
        "D0373_own_nonzero": own_nonzero_d0373, "flip_detect_equals_own_nonzero": detect_mismatch.is_empty(), "mismatches": detect_mismatch,
        "own_zero_sides_W_blind_to_sign": own_zero,
        "meaning": "for own-zero sides W cannot see a whole-side sign flip (exact: twice own is zero in every tested series through eps^2); C2/C2H/C3/Q2 catch such a flip (X1); G6/G7/I/IP/P catch only a downstream 1 TeV value flip (X25); they share the form factors"}));
    let mut with_d: Vec<String> = vec![];
    for (name, side) in &bank.sides {
        if side.ratfun.iter().any(|(k, x)| k.0 == "d" && x.0.iter().any(|y| !y.is_zero())) {
            with_d.push(name.clone());
        }
    }
    let mut partners: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for a in &with_d {
        let mut ps = vec![];
        for b in &with_d {
            if a == b {
                continue;
            }
            let (sa, sb) = (&bank.sides[a].ratfun, &bank.sides[b].ratfun);
            let keys: BTreeSet<_> = sa.keys().chain(sb.keys()).collect();
            let zero = (vec![q(0, 1)], vec![q(1, 1)]);
            if keys.iter().all(|k| ratfun_equal(sa.get(*k).unwrap_or(&zero), sb.get(*k).unwrap_or(&zero), if k.0 == "d" { -1 } else { 1 })) {
                ps.push(b.clone());
            }
        }
        partners.insert(a.clone(), ps);
    }
    let mut pairs: Vec<String> = partners.iter().filter(|(_, p)| p.len() == 1).map(|(a, p)| {
        let mut x = [a.clone(), p[0].clone()];
        x.sort();
        x.join("-")
    }).collect();
    pairs.sort();
    pairs.dedup();
    set_gate(&mut gates, "F_furry_exact", with_d.len() == 24 && partners.values().all(|p| p.len() == 1) && pairs.len() == 12);
    rep.insert("F_furry_exact".into(), json!({"sides_with_d_part": with_d.len(), "pairs": pairs}));
    tm.lap("ward_furry_exact");

    // S exact SU(N) colour
    let su = colour::Su3::new();
    let mut srows = serde_json::Map::new();
    let mut s_ok = true;
    let mut n_np = 0;
    let mut route_count: BTreeMap<String, usize> = BTreeMap::new();
    let mut inseparable: BTreeSet<String> = BTreeSet::new();
    let mut s_exact_zero: BTreeSet<String> = BTreeSet::new();
    let mut n_sep_nonzero = 0;
    let mut n_routes_other = 0;
    for r in v["routes"]["routes"].as_array().unwrap() {
        let name = r["name"].as_str().unwrap();
        let Some(g) = all.iter().find(|g| g.name == name) else {
            n_routes_other += 1;
            continue;
        };
        *route_count.entry(name.to_string()).or_insert(0) += 1;
        match colour::route_words(r) {
            None => {
                inseparable.insert(name.to_string());
                srows.insert(name.into(), json!("four-gluon vertex: colour not separable (q-only route)"));
            }
            Some((traces, fs)) => {
                let ex = sun::exact_colour(&traces, &fs);
                let num = colour::route_colour(r, &su).unwrap();
                let at3 = ex.norm.at(3);
                let v3 = fq(&at3.0);
                let dev = ratio(&fabs(&(v3.clone() - &num.norm)), &fabs(&num.norm));
                let im3_zero = at3.1.is_zero();
                if g.class == "nonplanar_vertex" {
                    n_np += 1;
                    let z = ex.norm.is_zero() && ex.proj_f.is_zero() && ex.proj_d.is_zero() && num.norm < fparse("1e-60");
                    if z {
                        s_exact_zero.insert(name.to_string());
                    }
                    s_ok &= z;
                } else {
                    n_sep_nonzero += 1;
                    s_ok &= !ex.norm.is_zero() && im3_zero && dev <= fparse("1e-60");
                }
                srows.insert(name.into(), json!({"class": g.class, "sum_abs_C_sq_exact_SU(N)": ex.norm.show(), "C_dot_f_exact": ex.proj_f.show(),
                    "C_dot_d_exact": ex.proj_d.show(), "reduced_C_terms": ex.c_reduced_terms,
                    "gellmann_numeric_sum_abs_C_sq_N3_256bit": e3(&num.norm),
                    "exact_at_N3_vs_gellmann_rel": if g.class == "nonplanar_vertex" { json!("n/a (exact 0; numeric value is 256-bit noise)") } else { json!(e3(&dev)) }}));
            }
        }
    }
    s_ok &= n_np == 6;
    set_gate(&mut gates, "S_exact_SU(N)_colour", s_ok);
    let ctdev = colour_table_numeric_dev();
    set_gate(&mut gates, "S_colour_table_exact_vs_gellmann", ctdev < fparse("1e-70"));
    rep.insert("S_exact_SU(N)_colour".into(), Value::Object(srows));
    // S2 route coverage: each of the 76 names exactly once, exact inseparable and class sets
    let want_insep: BTreeSet<String> = ["D0311", "D0313", "D0837", "D0838"].iter().map(|s| s.to_string()).collect();
    let structural_names: BTreeSet<String> = g72.iter().filter(|g| class_of(&g.stable_id).as_deref() == Some("structural_colour")).map(|g| g.name.clone()).collect();
    let once = all.iter().all(|g| route_count.get(&g.name) == Some(&1)) && route_count.len() == all.len() && all.len() == 76;
    let s2 = once && inseparable == want_insep && s_exact_zero == structural_names && structural_names.len() == 6 && n_sep_nonzero == 66;
    set_gate(&mut gates, "S2_routes_76_unique_skip_set", s2);
    rep.insert("S2_routes_76_unique_skip_set".into(), json!({"each_of_76_exactly_once": once, "routes_for_other_graphs_ignored": n_routes_other,
        "inseparable": inseparable, "inseparable_expected": want_insep, "exact_SU(N)_zero_routes": s_exact_zero, "structural_colour_partition_names": structural_names,
        "separable_nonzero_controls": n_sep_nonzero}));
    tm.lap("exact_SU(N)_colour");

    // I invariance
    let mut ipst = SplitStats::default();
    let mut inv = serde_json::Map::new();
    let mut iok = true;
    for (lab, rot) in [("rotation_axis(1,2,3)_angle0.7", true), ("boost_z_beta0.3", false)] {
        let evt = transform_event(&ev1, rot);
        let wt = weights_pair(&k, &evt, cfg, &cfg.wopts);
        let mut worst = fzero();
        for g in &all {
            for ch in charts() {
                let mu2 = if ch.mu_mt { mu2_mt.clone() } else { mu2_low.clone() };
                let gv = graph_value(&bank, &ffn, None, &wt[rk(&ch)], g, &ch, &mu2, &cs);
                let base = &vals[&(g.name.clone(), ck(&ch))].ser;
                let (d, s) = rel_dev(&gv.ser, base, LO, HI);
                if !s.is_zero() {
                    worst = fmax(worst, &(d / &s));
                }
                split_check(&gv.ser, base, &refh[&ck(&ch)], &ref2[&ck(&ch)], "1e-12", &mut ipst, &format!("I {lab} {} {}", g.name, ck(&ch)));
            }
        }
        iok &= worst <= fparse("1e-12");
        inv.insert(lab.into(), json!(e3(&worst)));
    }
    set_gate(&mut gates, "I_invariance", iok);
    rep.insert("I_invariance".into(), Value::Object(inv));
    tm.lap("invariance_rotation_boost");

    // G6 full: components and per-helicity direct contraction, all graphs, charts, orders
    let mut g6 = fzero();
    let mut ncomp = 0;
    let mut comp_dump: BTreeMap<String, BTreeMap<String, Value>> = BTreeMap::new();
    for g in all.iter().filter(|g| g.gg_side.is_some()) {
        let side = g.gg_side.as_ref().unwrap();
        for ch in charts() {
            let w = &w1[rk(&ch)];
            let mu2 = if ch.mu_mt { mu2_mt.clone() } else { mu2_low.clone() };
            let ph = phys(&w.s, &mu2, ch.exp, &cs);
            let m2s = C::real(fi(-2) / &w.s);
            let mut sumc = NSer::zero(LO, HI);
            let mut hel = NSer::zero(LO, HI);
            let mut cd = serde_json::Map::new();
            for ic in 0..2 {
                for ip in 0..6 {
                    let Some(f) = ffn.get(&(side.clone(), ic, ip)) else { continue };
                    let wt = &w.w[g.born_side][ic][ip];
                    if wt.is_zero() {
                        continue;
                    }
                    let comp = trunc(&f.scale(&wt.mul(&m2s)).mul(&ph));
                    ncomp += 1;
                    if ch.mu_mt && !ch.exp {
                        cd.insert(format!("{}|{}", ["f", "d"][ic], PROJS[ip]),
                            Value::Object((LO..=HEAD_HI).map(|o| (o.to_string(), json!([sig(&comp.get(o).re, 16), sig(&comp.get(o).im, 16)]))).collect()));
                    }
                    sumc = sumc.add(&comp);
                    for hr in &w.per_hel {
                        let t = hr.ov[ic].mul(&hr.t[g.born_side][ip]).mul(&m2s);
                        hel = hel.add(&f.scale(&t));
                    }
                }
            }
            let hel = trunc(&hel.mul(&ph));
            let tot = &vals[&(g.name.clone(), ck(&ch))].ser;
            let sc = ser_scale(tot, LO, HI);
            if !sc.is_zero() {
                g6 = fmax(g6, &(rel_dev(&sumc, tot, LO, HI).0 / &sc));
                g6 = fmax(g6, &(rel_dev(&hel, tot, LO, HI).0 / &sc));
            }
            if ch.mu_mt && !ch.exp {
                comp_dump.entry(g.name.clone()).or_default().insert(ck(&ch), Value::Object(cd));
            }
        }
    }
    set_gate(&mut gates, "G6_full_sum_vs_components_vs_per_helicity", g6 <= fparse("1e-60"));
    rep.insert("G6_full".into(), json!({"worst_rel_all_graphs_charts_orders": e3(&g6), "components_compared": ncomp,
        "scope_note": "historic gate kept unchanged: skips no-side graphs, zero summed weights and zero-scale rows; see G7"}));
    tm.lap("G6_full_components_per_helicity");

    // G7 direct per-helicity contraction BEFORE any pruning, every graph, chart and order -4..2, zero rows included
    let mut g7st = SplitStats::default();
    let (mut n_bound, mut n_disch, mut n_flag_cells, mut n_hel_terms) = (0usize, 0usize, 0usize, 0usize);
    let mut per_chart: BTreeMap<String, usize> = BTreeMap::new();
    let mut per_order: BTreeMap<i32, usize> = BTreeMap::new();
    let mut disch: BTreeSet<String> = BTreeSet::new();
    let mut g7bad: Vec<String> = vec![];
    for g in &all {
        for ch in charts() {
            let key = (g.name.clone(), ck(&ch));
            let gv = &vals[&key];
            *per_chart.entry(ck(&ch)).or_insert(0) += 1;
            for o in LO..=HI {
                *per_order.entry(o).or_insert(0) += 1;
            }
            let Some(side) = &g.gg_side else {
                // no binding: discharged only if it is a structural_colour graph whose exact SU(N) colour is zero and
                // whose stored value is exactly zero at every order
                let ok = structural_names.contains(&g.name) && s_exact_zero.contains(&g.name) && (LO..=HI).all(|o| gv.ser.get(o).is_zero());
                if !ok {
                    g7bad.push(format!("{} {} no-side row not discharged", g.name, ck(&ch)));
                }
                disch.insert(g.name.clone());
                n_disch += 1;
                continue;
            };
            n_bound += 1;
            let w = &w1[rk(&ch)];
            let mu2 = if ch.mu_mt { mu2_mt.clone() } else { mu2_low.clone() };
            let ph = phys(&w.s, &mu2, ch.exp, &cs);
            let m2s = C::real(fi(-2) / &w.s);
            let mut hel = NSer::zero(LO, HI);
            for ic in 0..2 {
                for ip in 0..6 {
                    let Some(f) = ffn.get(&(side.clone(), ic, ip)) else { continue };
                    for hr in &w.per_hel {
                        let t = hr.ov[ic].mul(&hr.t[g.born_side][ip]).mul(&m2s);
                        hel = hel.add(&f.scale(&t));
                        n_hel_terms += 1;
                    }
                }
            }
            let hel = trunc(&hel.mul(&ph));
            split_check(&hel, &gv.ser, &refh[&ck(&ch)], &ref2[&ck(&ch)], "1e-60", &mut g7st, &format!("G7 {} {}", g.name, ck(&ch)));
            for o in LO..=HI {
                if gv.exact_zero[(o - LO) as usize] {
                    n_flag_cells += 1;
                    let rf = if o <= HEAD_HI { &refh[&ck(&ch)] } else { &ref2[&ck(&ch)] };
                    let x = gv.ser.get(o);
                    let h = hel.get(o);
                    let z = ratio(&fmax(fabs(&h.re), &fabs(&h.im)), rf);
                    if !(x.is_zero() && z <= fparse("1e-60")) {
                        g7bad.push(format!("{} {} eps^{o} exact-zero cell: direct/ref {}", g.name, ck(&ch), e3(&z)));
                    }
                }
            }
        }
    }
    let cov = n_bound + n_disch == 8 * 76 && all.len() == 76 && disch == structural_names && n_disch == 8 * 6
        && per_chart.len() == 8 && per_chart.values().all(|n| *n == 76) && per_order.len() == (HI - LO + 1) as usize && per_order.values().all(|n| *n == 8 * 76);
    set_gate(&mut gates, "G7_direct_preprune_zero_coverage", g7st.bad.is_empty() && g7bad.is_empty() && cov);
    rep.insert("G7_direct_preprune_zero_coverage".into(), json!({"split_scale_comparison": g7st.report("direct sum_h 2 B_h^* M_h without weight pruning vs stored value; nonzero rows <= 1e-60 rel (headline and eps^2 denominators separate); zero rows/orders <= 1e-60 x chart reference scale"),
        "graph_chart_rows_bound": n_bound, "graph_chart_rows_discharged_by_S": n_disch, "discharged_graphs": disch, "exact_zero_flag_cells_checked": n_flag_cells,
        "helicity_terms": n_hel_terms, "rows_per_chart": per_chart, "rows_per_order": per_order.iter().map(|(k, v)| (k.to_string(), json!(v))).collect::<serde_json::Map<_, _>>(),
        "coverage_ok": cov, "other_violations": g7bad.iter().take(12).collect::<Vec<_>>(), "n_other_violations": g7bad.len()}));
    tm.lap("G7_direct_preprune_zero_coverage");

    // sensitivities (all 76): fixture rounding of the event, mu^2 = m_t(binary64)^2 vs 30625, reference shift
    let evf = event_from(&fx["kinematics"]["momenta"], ev1.mt.clone());
    let wf = weights_pair(&k, &evf, cfg, &cfg.wopts);
    let mu2_b = mt_pin.clone() * &mt_pin;
    let mut sens: BTreeMap<String, Value> = BTreeMap::new();
    let mut refshift: BTreeMap<String, Value> = BTreeMap::new();
    for g in &all {
        let (mut a, mut b) = (fzero(), fzero());
        for ch in charts() {
            let key = (g.name.clone(), ck(&ch));
            let mu2 = if ch.mu_mt { mu2_mt.clone() } else { mu2_low.clone() };
            let gf = graph_value(&bank, &ffn, None, &wf[rk(&ch)], g, &ch, &mu2, &cs);
            let (d, s) = rel_dev(&gf.ser, &vals[&key].ser, LO, HEAD_HI);
            a = fmax(a, &ratio(&d, &s));
            if ch.mu_mt {
                let gm = graph_value(&bank, &ffn, None, &w1[rk(&ch)], g, &ch, &mu2_b, &cs);
                let (d, s) = rel_dev(&gm.ser, &vals[&key].ser, LO, HEAD_HI);
                b = fmax(b, &ratio(&d, &s));
            }
        }
        sens.insert(g.name.clone(), json!({"fixture_rounding_of_event_rel": e3(&a), "mu2_mt_binary64_sq_vs_30625_rel": e3(&b)}));
        let mut rs = serde_json::Map::new();
        for o in LO..=HEAD_HI {
            let bb = vals[&(g.name.clone(), "beam|mu=mt|raw".to_string())].ser.get(o);
            let tt = vals[&(g.name.clone(), "top|mu=mt|raw".to_string())].ser.get(o);
            rs.insert(o.to_string(), json!([sig(&(tt.re.clone() - &bb.re), 6), sig(&(tt.im.clone() - &bb.im), 6),
                if bb.re.is_zero() { json!(null) } else { json!(e3(&((tt.re - &bb.re) / &fabs(&bb.re)))) }]));
        }
        refshift.insert(g.name.clone(), Value::Object(rs));
    }
    tm.lap("sensitivity_event_scale_reference");

    // P stability at p2 bits, per component
    PREC.store(p2, Ordering::Relaxed);
    let cs2 = Consts::new();
    let ffn2 = ff_all(&bank, &cs2, if cfg.ff.sheet_minus { -1 } else { 1 });
    let ev2 = if cfg.event_fixture { event_from(&fx["kinematics"]["momenta"], num_f(&pt["mt_GeV"])) } else { event_from(&pt["momenta_GeV"], num_f(&pt["mt_GeV"])) };
    let mut ev2 = ev2;
    if cfg.mt_perturb {
        ev2.mt = ev2.mt.clone() * &(fi(1) + &fparse("1e-9"));
    }
    let k2 = Kin::new();
    let w2 = weights_pair(&k2, &ev2, cfg, &cfg.wopts);
    let mu2_2 = if cfg.mu2_mt_b64 { num_f(&pt["mt_GeV"]) * &num_f(&pt["mt_GeV"]) } else { fparse("30625") };
    let mut err: BTreeMap<(String, String), Vec<(Float, Float)>> = BTreeMap::new();
    let mut pw = fzero();
    for g in &all {
        for ch in charts() {
            let mu2 = if ch.mu_mt { mu2_2.clone() } else { fi(1) };
            let gv2 = graph_value(&bank, &ffn2, None, &w2[rk(&ch)], g, &ch, &mu2, &cs2);
            let key = (g.name.clone(), ck(&ch));
            let base = &vals[&key].ser;
            split_check(&gv2.ser, base, &refh[&ck(&ch)], &ref2[&ck(&ch)], "1e-50", &mut ipst, &format!("P {} {}", g.name, ck(&ch)));
            let sc = ser_scale(base, LO, HI);
            let mut row = vec![];
            for o in LO..=HI {
                let d = gv2.ser.get(o).sub(&base.get(o));
                let (mut dr, mut di) = (fabs(&d.re), fabs(&d.im));
                if !sc.is_zero() {
                    pw = fmax(pw, &(fmax(dr.clone(), &di) / &sc));
                }
                dr.set_prec(64);
                di.set_prec(64);
                row.push((dr, di));
            }
            err.insert(key, row);
        }
    }
    PREC.store(p1, Ordering::Relaxed);
    let mut pw64 = pw.clone();
    pw64.set_prec(64);
    set_gate(&mut gates, "P_stability_256_vs_384_per_component", pw <= fparse("1e-50"));
    rep.insert("P_stability".into(), json!({"worst_rel": e3(&pw64), "precisions_bits": [p1, p2]}));
    let ip_cells = ipst.rows;
    set_gate(&mut gates, "IP_zero_rows_and_split_scales", ipst.bad.is_empty() && ip_cells == 3 * 76 * 8);
    rep.insert("IP_zero_rows_and_split_scales".into(), ipst.report("I: two transforms x 76 x 8; P: 76 x 8 (384 vs 256 bit); nonzero rows rel to their own headline (-4..1) or eps^2 scale, I <= 1e-12, P <= 1e-50; zero rows/orders <= 1e-60 x chart reference scale"));
    tm.lap("stability_384bit");

    // outputs: headline (eps^-4..1) and quarantine (eps^2)
    let r4_pass = gates["R4_genuine_leading_2Im_zero"];
    let mut rows = vec![];
    let mut qrows = vec![];
    for (ordinal, g) in all.iter().enumerate() {
        if cfg.drop_row.as_deref() == Some(g.name.as_str()) {
            continue;
        }
        let mut chs = serde_json::Map::new();
        let mut q = serde_json::Map::new();
        for (ic, ch) in charts().iter().enumerate() {
            if cfg.drop_chart && ordinal == 0 && ic == 7 {
                continue;
            }
            let key = (g.name.clone(), ck(ch));
            let gv = &vals[&key];
            let lead = gv.lead();
            let mut m = serde_json::Map::new();
            for o in LO..=HI {
                let x = gv.ser.get(o);
                let (er, ei) = &err[&key][(o - LO) as usize];
                let cell = if gv.exact_zero[(o - LO) as usize] {
                    json!(["0", "0", "exact_zero", "0", "0"])
                } else if Some(o) == lead && r4_pass {
                    json!([sig(&x.re, 20), "0", "2Im_structural_zero", e3(er), e3(&fabs(&x.im))])
                } else {
                    json!([sig(&x.re, 20), sig(&x.im, 20), "computed", e3(er), e3(ei)])
                };
                if o <= HEAD_HI {
                    m.insert(o.to_string(), cell);
                } else {
                    q.insert(ck(ch), cell);
                }
            }
            chs.insert(ck(ch), Value::Object(m));
        }
        rows.push(json!({"ordinal": ordinal + 1, "name": g.name, "stable_id": g.stable_id, "census_class": g.class, "partition_class": pclass(g),
            "counted_in_72": !g.anchor, "born_side": SIDES[g.born_side], "gg_side": g.gg_side, "charts": chs,
            "sensitivity": sens[&g.name], "reference_shift_top_minus_beam_mu=mt_raw": refshift[&g.name]}));
        if cfg.drop_qrow.as_deref() != Some(g.name.as_str()) {
            qrows.push(json!({"name": g.name, "stable_id": g.stable_id, "eps2": q}));
        }
    }
    // E4 exact quarantine identity (no exception for any tamper)
    let chart_keys: BTreeSet<String> = charts().iter().map(ck).collect();
    let e4 = qrows.len() == 76 && rows.len() == 76
        && rows.iter().zip(qrows.iter()).all(|(r, qr)| r["name"] == qr["name"] && r["stable_id"] == qr["stable_id"])
        && qrows.iter().all(|qr| {
            let m = qr["eps2"].as_object().unwrap();
            m.keys().cloned().collect::<BTreeSet<_>>() == chart_keys && m.values().all(|c| c.as_array().map(|a| a.len()) == Some(5))
        });
    set_gate(&mut gates, "E4_quarantine_identity_exact", e4);
    // E3 completeness
    let mut e3ok = rows.len() == 76;
    let row_ids: BTreeSet<String> = rows.iter().filter(|r| r["counted_in_72"] == json!(true)).map(|r| r["stable_id"].as_str().unwrap().to_string()).collect();
    e3ok &= row_ids == census_ids && row_ids.len() == 72;
    for r in &rows {
        let c = r["charts"].as_object().unwrap();
        e3ok &= c.len() == 8 && c.values().all(|m| {
            let ks: BTreeSet<i32> = m.as_object().unwrap().keys().map(|x| x.parse().unwrap()).collect();
            ks == (LO..=HEAD_HI).collect::<BTreeSet<_>>()
        });
    }
    e3ok &= qrows.iter().all(|r| r["eps2"].as_object().unwrap().len() == 8 || cfg.drop_chart);
    set_gate(&mut gates, "E3_completeness_76x8_headline_orders_-4..1", e3ok);
    // E2 coverage of the output rows by the partition
    if !rows.iter().all(|r| r["partition_class"] != json!("UNLISTED")) || row_ids.len() != 72 {
        set_gate(&mut gates, "E2_ids_partition", false);
    }
    let conventions = json!({"observable": "2<B|M_G>: 16 helicities and SU(3) colours summed (not averaged); bare (no UV/IR subtraction); n_l = 1 light flavour (per-flavour normalisation), n_h = 1; g_s = g_Htt = 1; T_F = 1/2; (16 pi^2)^-2 included; HV, D = 4 - 2 eps; Feynman gauge; GeV^-2",
        "cell": "[2Re, 2Im, flag, abs_err_2Re, abs_err_2Im]; flag exact_zero | computed | 2Im_structural_zero (leading 2Im replaced by its structural 0 after gate R4; the last field then gives the computed |2Im|); abs_err = |256-bit - 384-bit|",
        "event": "authors1tev-point.json binary64 momenta converted exactly; s = 1e6 GeV^2; mu=mt means mu^2 = 30625 GeV^2 exactly; mu2=1 means mu^2 = 1 GeV^2",
        "charts": "<reference beam|top>|<scale mu=mt|mu2=1>|<measure raw|exp>; exp = exp(+2 gamma_E eps) raw",
        "sheet": "(-s - i0)^(-2 eps) = s^(-2 eps) exp(+2 pi i eps)",
        "warning": "Gauge- and reference-dependent single graphs. Not addable to any channel total; no total channel value is provided. Values differ between beam and top references by up to O(10) relative at eps^0.",
        "zeros": "exact_zero = exactly zero from the exact reduction and exact zero weights (no tolerance); 46 kernels + 18 T1-partial + 2 beam-only zeros (D0837, D0838: zero only in the beam reference) + 6 exact SU(N) colour zeros = 72 counted; 4 calibration anchors are never counted or added",
        "rounding_and_uncertainty": "cells print the 256-bit value rounded to 19 significant digits for nonzero central values; abs_err = |256-bit - 384-bit| is arithmetic only and far below the print rounding; no guaranteed digits; no independent 1 TeV two-loop reference exists; the 500 GeV calibration file reports measured agreement of the same method with the producer's binary64 table, not a bound on these values",
        "sensitivity": "per row: fixture_rounding_of_event_rel = max over 8 charts and orders -4..1 of max(|d2Re|,|d2Im|) / graph-chart scale when the one-loop fixture's rounding of the same event is used; mu2_mt_binary64_sq_vs_30625_rel = same over the 4 mu=mt charts with mu^2 = (m_t binary64)^2; representation choices, not errors",
        "reference_shift": "per order -4..1 at top|mu=mt|raw minus beam|mu=mt|raw: [d2Re, d2Im, d2Re/|2Re_beam| or null when 2Re_beam = 0], 5 significant digits for nonzero differences and 4 for nonzero ratios; the other three scale/measure shifts are derivable from the charts block and not shipped",
        "headline_and_quarantine": "headline orders eps^-4..eps^1 only; eps^2 is in the separate quarantine file, uncalibrated, never promoted"});
    let values = json!({"schema": "gg-light-massless72-1tev/values/v2", "git_commit": inp.git_commit, "conventions": conventions, "orders": [LO, HEAD_HI],
        "counts": {"counted": 72, "kernels_in_principle": 46, "partial_kernels_T1": 18, "beam_only_reference_dependent_zero": 2, "structural_colour_zero_SU(N)": 6, "anchors_outside_counts": 4},
        "graphs": rows});
    let eps2 = json!({"schema": "gg-light-massless72-1tev/quarantine-eps2/v1", "git_commit": inp.git_commit,
        "QUARANTINE": "eps^2 is not calibrated against any amplitude table (500 GeV published values stop at eps^1); only the producer's form factors are compared (gate Q2). Not a headline value.",
        "cell": "[2Re, 2Im, flag, abs_err_2Re, abs_err_2Im] at order eps^2", "graphs": qrows});
    // tables
    let mut tables = BTreeMap::new();
    for chn in ["beam|mu=mt|raw", "top|mu=mt|raw"] {
        let mut t = String::from("name\tstable_id\tpartition_class\tlead\t2Re_eps0\t2Im_eps0\tabs_err_2Re\tabs_err_2Im\n");
        for r in &rows {
            let c = &r["charts"][chn]["0"];
            t += &format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", r["name"].as_str().unwrap(), r["stable_id"].as_str().unwrap(), r["partition_class"].as_str().unwrap(),
                lead_tab[r["name"].as_str().unwrap()][chn], c[0].as_str().unwrap_or("-"), c[1].as_str().unwrap_or("-"), c[3].as_str().unwrap_or("-"), c[4].as_str().unwrap_or("-"));
        }
        tables.insert(format!("eps0-{}.tsv", chn.replace('|', "-")), t);
    }
    let mut t = String::from("name\tpartition_class");
    for ch in charts() {
        t += &format!("\tlead[{}]", ck(&ch));
    }
    t += "\n";
    for g in &all {
        t += &format!("{}\t{}", g.name, pclass(g));
        for ch in charts() {
            t += &format!("\t{}", lead_tab[&g.name][&ck(&ch)]);
        }
        t += "\n";
    }
    tables.insert("leading-orders.tsv".into(), t);

    let one_tev_gates: Vec<String> = gates.keys().filter(|k| !cal_gate_names.contains(&k.as_str())).cloned().collect();
    let all_pass = gates.values().all(|x| *x);
    rep.insert("event_1tev".into(), json!({"s_GeV2": sig(&(rdot(&ev1.p[0], &ev1.p[1]) * &fi(2)), 20), "mt_GeV": sig(&ev1.mt, 20), "mu2_GeV2": [sig(&mu2_mt, 10), "1"],
        "gram_det_dimless": sig(&gram_dimless(&ev1), 12)}));
    rep.insert("nf_campaign_git_object".into(), json!({"schema": v["nf_campaign"]["schema"], "gg_input_graphs": v["nf_campaign"]["native_survey"]["input_graphs_by_channel"]["gg"],
        "use": "provenance only (pinned Git object at the commit); not a physics input"}));
    let checks = json!({"schema": "gg-light-massless72-1tev/checks/v2", "git_commit": inp.git_commit,
        "gates": gates, "one_tev_gates": one_tev_gates, "calibration_gates": cal_gate_names, "all_gates_pass": all_pass,
        "report": Value::Object(rep)});
    let g6dump = json!({"schema": "gg-light-massless72-1tev/g6-components/v1", "cell": "component (c|P) contribution to [2Re, 2Im] per order, mu=mt raw charts, GeV^-2", "graphs": comp_dump});
    tm.lap("outputs");
    Out { gates, calib, checks, values, eps2, g6dump, tables, timing: tm.rows }
}

fn transform_event(ev: &Event, rot: bool) -> Event {
    let mut out = ev.clone();
    if rot {
        let n = fi(14).sqrt(); // MPFR
        let ax = [fi(1) / &n, fi(2) / &n, fi(3) / &n];
        let th = fi(7) / &fi(10);
        let (c, s) = (th.cos(), th.sin());
        for p in out.p.iter_mut() {
            let v = [p[1].clone(), p[2].clone(), p[3].clone()];
            let kd = ax[0].clone() * &v[0] + &(ax[1].clone() * &v[1]) + &(ax[2].clone() * &v[2]);
            let cr = [
                ax[1].clone() * &v[2] - &(ax[2].clone() * &v[1]),
                ax[2].clone() * &v[0] - &(ax[0].clone() * &v[2]),
                ax[0].clone() * &v[1] - &(ax[1].clone() * &v[0]),
            ];
            for i in 0..3 {
                p[i + 1] = v[i].clone() * &c + &(cr[i].clone() * &s) + &(ax[i].clone() * &kd * &(fi(1) - &c));
            }
        }
    } else {
        let b = fi(3) / &fi(10);
        let gm = fi(1) / &(fi(1) - &(b.clone() * &b)).sqrt();
        for p in out.p.iter_mut() {
            let (e, z) = (p[0].clone(), p[3].clone());
            p[0] = gm.clone() * &(e.clone() - &(b.clone() * &z));
            p[3] = gm.clone() * &(z - &(b.clone() * &e));
        }
    }
    out
}

// ------------------------------------------------------------------------------------------ files
fn pretty(v: &Value) -> String {
    serde_json::to_string_pretty(v).unwrap() + "\n"
}
fn compact(v: &Value) -> String {
    serde_json::to_string(v).unwrap() + "\n"
}
fn deliverables(o: &Out) -> BTreeMap<String, String> {
    let mut m = BTreeMap::new();
    m.insert("calibration/archived500.json".into(), pretty(&o.calib));
    m.insert("results/checks-1tev.json".into(), pretty(&o.checks));
    m.insert("results/values-1tev.json".into(), compact(&o.values));
    m.insert("results/g6-components-mu=mt-raw.json".into(), compact(&o.g6dump));
    m.insert("quarantine/eps2-1tev.json".into(), compact(&o.eps2));
    for (k, t) in &o.tables {
        m.insert(format!("tables/{k}"), t.clone());
    }
    m
}
fn write_new(path: &str, s: &str) {
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new().write(true).create_new(true).open(path).unwrap_or_else(|e| panic!("{path}: {e} (outputs are never overwritten)"));
    f.write_all(s.as_bytes()).unwrap();
}

/// short gate names used in the frozen expectation table -> full gate names
fn gate_full(s: &str) -> &'static str {
    match s {
        "B1" => "B1_born_1tev",
        "B2" => "B2_born_ward",
        "C1" => "C1_masters",
        "C2" => "C2_form_factors",
        "C2H" => "C2H_split_scales",
        "C3_union" => "C3_born_and_public_union_500",
        "C3_2Im" => "C3_calibration_500_2Im",
        "C3_2Re" => "C3_calibration_500_2Re",
        "E0" => "E0_inputs_pinned",
        "E1" => "E1_event_scale_identity",
        "E2" => "E2_ids_partition",
        "E3" => "E3_completeness_76x8_headline_orders_-4..1",
        "E4" => "E4_quarantine_identity_exact",
        "F" => "F_furry_exact",
        "G6" => "G6_full_sum_vs_components_vs_per_helicity",
        "G7" => "G7_direct_preprune_zero_coverage",
        "I" => "I_invariance",
        "IP" => "IP_zero_rows_and_split_scales",
        "P" => "P_stability_256_vs_384_per_component",
        "Q2" => "Q2_eps2_form_factors_quarantine",
        "R2" => "R2_weight_phases_Wf_real_Wd_imaginary",
        "R3" => "R3_euclidean_interference_real",
        "R4" => "R4_genuine_leading_2Im_zero",
        "R5" => "R5_dispersion_plus_2pi",
        "T" => "T_q_only_beam_zero_top_nonzero",
        "W" => "W_ward_exact",
        "W2" => "W2_own_side_ward_witness",
        "S2" => "S2_routes_76_unique_skip_set",
        "Z" => "Z_zero_sets_and_order_groups",
        _ => panic!("unknown gate {s}"),
    }
}

/// tamper suite: frozen exact failed-gate sets (prereg PREREG-REPAIR P3), exact gate coverage, deterministic record.
/// Returns (deterministic record, per-case timing record).
fn tampers(root: &str, p1: u32, p2: u32) -> (Value, Value) {
    let b = Cfg::default();
    let sides = |s: &str| Tamper { flip_side: Some(s.into()), ..Default::default() };
    // (name, cfg, exact expected failed set (short names), short-circuit at E0, historic preregistered list and whether
    // that list was an exact-set prediction). X1: GG prereg (W, C3_2Re must fail), failed. X24: repair prereg P3 exact set
    // without W2, failed on its first run (W2 also fails: its flip-detection presumes a zero untampered Ward total).
    let cases: Vec<(&str, Cfg, Vec<&str>, bool, Option<(Vec<&str>, bool)>)> = vec![
        ("X0_untampered", b.clone(), vec![], false, Some((vec![], false))),
        ("X1_sign_whole_side_D0069", Cfg { ff: sides("D0069"), ..b.clone() }, vec!["C2", "C2H", "C3_2Im", "C3_2Re", "Q2"], false, Some((vec!["W", "C3_2Re"], false))),
        ("X2_sign_d_part_D0124", Cfg { ff: Tamper { flip_d_side: Some("D0124".into()), ..Default::default() }, ..b.clone() }, vec!["C2", "C2H", "C3_2Im", "C3_2Re", "F", "Q2"], false, Some((vec!["F"], false))),
        ("X3_sign_graph_value_D0070_500only", Cfg { flip_graph: Some("D0070".into()), ..b.clone() }, vec!["C3_2Im", "C3_2Re"], false, Some((vec!["C3_2Re"], false))),
        ("X4_identity_fixture_momenta", Cfg { event_fixture: true, ..b.clone() }, vec!["E1"], false, Some((vec!["E1"], false))),
        ("X5_identity_duplicate_id", Cfg { dup_id: true, ..b.clone() }, vec!["E2"], false, Some((vec!["E2"], false))),
        ("X6_dropped_inactive_row_D0374", Cfg { drop_row: Some("D0374".into()), ..b.clone() }, vec!["E2", "E3", "E4"], false, Some((vec!["E2", "E3"], false))),
        ("X7_overlap_D0837_also_T1", Cfg { overlap: true, ..b.clone() }, vec!["E2"], false, Some((vec!["E2"], false))),
        ("X8_mt_times_1+1e-9", Cfg { mt_perturb: true, ..b.clone() }, vec!["B1", "B2", "E1"], false, Some((vec!["E1"], false))),
        ("X9_scale_mu2_mt_binary64_sq", Cfg { mu2_mt_b64: true, ..b.clone() }, vec!["E1"], false, Some((vec!["E1"], false))),
        ("X10_sheet_minus", Cfg { ff: Tamper { sheet_minus: true, ..Default::default() }, ..b.clone() }, vec!["C2", "C2H", "C3_2Im", "Q2", "R5"], false, Some((vec!["R5", "C3_2Im"], false))),
        ("X11_missing_input_routes_in_memory", Cfg { io: io::IoTamper { missing: Some("routes".into()), ..Default::default() }, ..b.clone() }, vec!["E0"], true, Some((vec!["E0"], false))),
        ("X12_missing_chart", Cfg { drop_chart: true, ..b.clone() }, vec!["E3", "E4"], false, Some((vec!["E3"], false))),
        ("X13_top_reference_q_only_zeroed", Cfg { zero_top_q: true, ..b.clone() }, vec!["G7", "IP", "T", "Z"], false, Some((vec!["Z", "T"], false))),
        ("X14_eps2_corruption_producer_ff", Cfg { eps2_corrupt: true, ..b.clone() }, vec!["Q2"], false, Some((vec!["Q2"], false))),
        ("X15_basis_S3_to_S1", Cfg { ff: Tamper { basis_s3_to_s1: true, ..Default::default() }, ..b.clone() }, vec!["C1", "C2", "C2H", "C3_2Im", "C3_2Re", "Q2"], false, Some((vec!["C1"], false))),
        ("X16_order_shift_S2", Cfg { ff: Tamper { order_shift_s2: true, ..Default::default() }, ..b.clone() }, vec!["C1", "C2", "C2H", "C3_union", "C3_2Im", "C3_2Re", "Q2", "Z"], false, Some((vec!["C1"], false))),
        ("X17_helicity_average", Cfg { wopts: WOpts { average: true, ..Default::default() }, ..b.clone() }, vec!["B1", "C3_union", "C3_2Im", "C3_2Re", "G6", "G7"], false, Some((vec!["B1"], false))),
        ("X18_drop_helicity_5", Cfg { wopts: WOpts { drop_hel: Some(5), ..Default::default() }, ..b.clone() }, vec!["B1", "C3_union", "C3_2Im", "C3_2Re", "I", "IP", "R2", "R3", "R4", "R5"], false, Some((vec!["B1"], false))),
        ("X19_top_reference_replaced_by_beam", Cfg { top_as_beam: true, ..b.clone() }, vec!["C3_2Im", "C3_2Re", "T", "Z"], false, Some((vec!["Z"], false))),
        ("X20_nonplanar_D0374_gets_D0373_side", Cfg { nonplanar_gets_side: Some(("D0374".into(), "D0373".into())), ..b.clone() }, vec!["C3_2Im", "C3_2Re", "G7", "Z"], false, Some((vec!["Z"], false))),
        ("X21_input_byte_flipped_values500_in_memory", Cfg { io: io::IoTamper { flip_byte: Some("values500".into()), ..Default::default() }, ..b.clone() }, vec!["E0"], true, Some((vec!["E0"], false))),
        ("X22_Wd_times_i", Cfg { wd_times_i: true, ..b.clone() }, vec!["C3_2Im", "C3_2Re", "G6", "G7", "R2", "R3", "R4", "R5"], false, Some((vec!["R2"], false))),
        ("X24_sign_whole_side_D0373_nonzero_own_ward", Cfg { ff: sides("D0373"), ..b.clone() }, vec!["C2", "C2H", "C3_2Im", "C3_2Re", "F", "Q2", "W", "W2"], false, Some((vec!["C2", "C2H", "C3_2Im", "C3_2Re", "F", "Q2", "W"], true))),
        ("X25_sign_graph_value_D0069_1TeV_only", Cfg { flip_vals_1tev: Some("D0069".into()), ..b.clone() }, vec!["G6", "G7", "I", "IP", "P"], false, None),
        ("X26_nonzero_injected_no_side_zero_row_D0374", Cfg { inject_zero_row: true, ..b.clone() }, vec!["G7", "I", "IP", "P", "Z"], false, None),
        ("X27_quarantine_row_D0069_dropped", Cfg { drop_qrow: Some("D0069".into()), ..b.clone() }, vec!["E4"], false, None),
    ];
    let mut rows = serde_json::Map::new();
    let mut timing = serde_json::Map::new();
    let mut all_expected = true;
    let mut names_seen: BTreeSet<String> = BTreeSet::new();
    for (name, cfg, expect, short, historic) in cases {
        let t0 = std::time::Instant::now();
        let c0 = cpu_ns();
        let o = compute_all(root, &cfg, p1, p2);
        let failed: Vec<String> = o.gates.iter().filter(|(_, v)| !**v).map(|(k, _)| k.clone()).collect();
        let mut want: Vec<String> = expect.iter().map(|s| gate_full(s).to_string()).collect();
        want.sort();
        let n_expected = if short { 1 } else { N_GATES };
        let exact_set = failed == want;
        let coverage = o.gates.len() == n_expected;
        let ok = exact_set && coverage;
        all_expected &= ok;
        for g in o.gates.keys() {
            names_seen.insert(g.clone());
        }
        let vsha = if o.values.is_null() { json!(null) } else { json!(sha::sha256_hex(compact(&o.values).as_bytes())) };
        let hist = historic.map(|(h, exact_pred)| {
            let mut hf: Vec<String> = h.iter().map(|s| gate_full(s).to_string()).collect();
            hf.sort();
            let met = if exact_pred || hf.is_empty() { failed == hf } else { hf.iter().all(|g| failed.contains(g)) };
            json!({"preregistered_list": hf, "preregistered_as_exact_set": exact_pred, "historic_prediction_met_by_this_run": met})
        });
        rows.insert(name.into(), json!({"expected_failed_exact": want, "failed_gates": failed, "exact_set_ok": exact_set,
            "gates_evaluated": o.gates.len(), "gates_expected": n_expected, "short_circuit_at_E0": short, "coverage_ok": coverage, "as_expected": ok,
            "values_sha256": vsha, "historic": hist}));
        timing.insert(name.into(), json!({"cpu_s_main_thread": c0.and_then(|a| cpu_ns().map(|b| (b - a) as f64 / 1e9)), "wall_s": t0.elapsed().as_secs_f64()}));
        eprintln!("tamper {name}: as_expected={ok}");
    }
    let gate_names_ok = names_seen.len() == N_GATES;
    let rec = json!({"schema": "gg-light-massless72-1tev/tampers/v2",
        "note": "deterministic record (no timings): every case runs calibration and the full 1 TeV gate list; a case passes only if its failed-gate list equals the frozen list exactly and it evaluated exactly 32 gates (1 for the two declared E0 short circuits). X11/X21 alter bytes in memory; real missing/changed files are exercised separately on adverse input copies. Failed predictions are kept, not rescored: X1 (W was predicted to catch the D0069 sign; it does not) and X24 (repair prediction omitted W2, which also fails because its flip-detection presumes a zero untampered Ward total); their regression sets are the observed sets.",
        "n_gates": N_GATES, "all_gate_names_seen": gate_names_ok, "rows": rows, "all_as_expected": all_expected && gate_names_ok});
    (rec, json!({"schema": "gg-light-massless72-1tev/tamper-timing/v1", "cpu_source": "/proc/self/schedstat main thread", "rows": timing}))
}

/// regular files under the package, relative paths, excluding a top-level build directory `target/` and the manifest
fn walk(pkg: &std::path::Path, rel: &str, out: &mut BTreeSet<String>, bad: &mut Vec<String>) {
    let dir = if rel.is_empty() { pkg.to_path_buf() } else { pkg.join(rel) };
    let Ok(rd) = std::fs::read_dir(&dir) else {
        bad.push(format!("unreadable directory {rel}"));
        return;
    };
    for e in rd.flatten() {
        let name = e.file_name().to_string_lossy().to_string();
        let r = if rel.is_empty() { name.clone() } else { format!("{rel}/{name}") };
        if rel.is_empty() && name == "target" {
            continue;
        }
        match std::fs::symlink_metadata(e.path()) {
            Ok(m) if m.file_type().is_symlink() => bad.push(format!("symlink {r}")),
            Ok(m) if m.is_dir() => walk(pkg, &r, out, bad),
            Ok(m) if m.is_file() => {
                if r != "MANIFEST.sha256" {
                    out.insert(r);
                }
            }
            _ => bad.push(format!("not a regular file {r}")),
        }
    }
}

fn verify(root: &str, pkg: &str, p1: u32, p2: u32, expect_root: &str) -> (bool, Value) {
    use std::os::unix::fs::PermissionsExt;
    let mut reasons: Vec<String> = vec![];
    let pkgp = std::path::Path::new(pkg);
    // 1) release root: sha256 of MANIFEST.sha256, supplied from outside the payload
    let man_bytes = std::fs::read(pkgp.join("MANIFEST.sha256")).unwrap_or_default();
    let hexok = |h: &str| h.len() == 64 && h.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c));
    if !hexok(expect_root) {
        reasons.push("expect-root is not a lowercase sha256".into());
    }
    let got_root = sha::sha256_hex(&man_bytes);
    if got_root != expect_root {
        reasons.push(format!("release root mismatch: MANIFEST.sha256 sha256 {got_root}"));
    }
    // 2) manifest: well formed, strictly sorted (hence unique), no self entry
    let man = String::from_utf8(man_bytes).unwrap_or_default();
    let mut listed: BTreeMap<String, String> = BTreeMap::new();
    let mut prev = String::new();
    if man.is_empty() || !man.ends_with('\n') {
        reasons.push("manifest empty or not newline-terminated".into());
    }
    for line in man.lines() {
        let Some((h, p)) = line.split_once("  ") else {
            reasons.push(format!("malformed manifest line: {line}"));
            continue;
        };
        if !hexok(h) || p.is_empty() || p.starts_with('/') || p.split('/').any(|c| c == ".." || c == "." || c.is_empty()) || p == "MANIFEST.sha256" {
            reasons.push(format!("bad manifest entry: {line}"));
            continue;
        }
        if p <= prev.as_str() {
            reasons.push(format!("manifest not strictly sorted / duplicate at {p}"));
        }
        prev = p.to_string();
        listed.insert(p.to_string(), h.to_string());
    }
    // 3) exact path set against the files present
    let mut present = BTreeSet::new();
    walk(pkgp, "", &mut present, &mut reasons);
    let lset: BTreeSet<String> = listed.keys().cloned().collect();
    for p in present.difference(&lset) {
        reasons.push(format!("file not in manifest: {p}"));
    }
    for p in lset.difference(&present) {
        reasons.push(format!("manifest entry missing on disk: {p}"));
    }
    // 4) hashes, inclusion map (modes, sizes, hashes) and on-disk modes
    let imap: Value = std::fs::read(pkgp.join("inclusion-map.json")).ok().and_then(|b| serde_json::from_slice(&b).ok()).unwrap_or(json!(null));
    let ifiles = imap["files"].as_object().cloned().unwrap_or_default();
    let mut want_keys: BTreeSet<String> = lset.clone();
    want_keys.remove("inclusion-map.json");
    if ifiles.keys().cloned().collect::<BTreeSet<_>>() != want_keys {
        reasons.push("inclusion-map file set differs from manifest (minus inclusion-map.json)".into());
    }
    for (p, h) in &listed {
        let fp = pkgp.join(p);
        let Ok(b) = std::fs::read(&fp) else {
            reasons.push(format!("unreadable {p}"));
            continue;
        };
        let hh = sha::sha256_hex(&b);
        if &hh != h {
            reasons.push(format!("sha256 mismatch {p}"));
        }
        let mode = std::fs::metadata(&fp).map(|m| m.permissions().mode() & 0o7777).unwrap_or(0);
        let want_mode = if p == "inclusion-map.json" { "0644".to_string() } else { ifiles.get(p).and_then(|e| e["mode"].as_str()).unwrap_or("?").to_string() };
        if format!("{mode:04o}") != want_mode {
            reasons.push(format!("mode {mode:04o} != {want_mode} for {p}"));
        }
        if let Some(e) = ifiles.get(p) {
            if e["sha256"].as_str() != Some(hh.as_str()) || e["size"].as_u64() != Some(b.len() as u64) {
                reasons.push(format!("inclusion-map size/sha mismatch {p}"));
            }
        }
    }
    let mmode = std::fs::metadata(pkgp.join("MANIFEST.sha256")).map(|m| m.permissions().mode() & 0o7777).unwrap_or(0);
    if mmode != 0o644 {
        reasons.push(format!("mode {mmode:04o} != 0644 for MANIFEST.sha256"));
    }
    if !reasons.is_empty() {
        return (false, json!({"verified": false, "short_circuit": "package integrity failed before recomputation", "reasons": reasons}));
    }
    // 5) recompute deliverables byte for byte, all 32 gates
    let o = compute_all(root, &Cfg::default(), p1, p2);
    let mut diffs = vec![];
    for (p, s) in deliverables(&o) {
        if !listed.contains_key(&p) {
            diffs.push(format!("{p} (not in manifest)"));
            continue;
        }
        if std::fs::read_to_string(pkgp.join(&p)).unwrap_or_default() != s {
            diffs.push(p);
        }
    }
    let gates_ok = o.gates.len() == N_GATES && o.gates.values().all(|x| *x);
    let cal_ok = o.calib["all_calibration_gates_pass"].as_bool() == Some(true);
    // 6) separate tamper replay, byte-identical deterministic record
    let (rec, _) = tampers(root, p1, p2);
    let tam_ok = rec["all_as_expected"].as_bool() == Some(true);
    let tam_same = std::fs::read_to_string(pkgp.join("results/tampers.json")).unwrap_or_default() == pretty(&rec);
    if !diffs.is_empty() { reasons.push(format!("recomputed outputs differ: {diffs:?}")); }
    if !gates_ok { reasons.push("not all 32 gates pass".into()); }
    if !cal_ok { reasons.push("calibration gates fail".into()); }
    if !tam_ok { reasons.push("tamper suite not exactly as frozen".into()); }
    if !tam_same { reasons.push("tamper record differs from results/tampers.json".into()); }
    let ok = reasons.is_empty();
    (ok, json!({"verified": ok, "release_root": got_root, "manifest_entries": listed.len(), "recomputed_differs": diffs, "all_32_gates_pass": gates_ok,
        "calibration_pass": cal_ok, "tamper_suite_exact": tam_ok, "tamper_record_byte_identical": tam_same, "reasons": reasons}))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str| args.iter().position(|a| a == k).and_then(|i| args.get(i + 1).cloned());
    let mode = args.get(1).cloned().unwrap_or_default();
    let usage = "usage: gg-light-massless72-1tev run --repo ROOT --outdir NEW_DIR | calibrate --repo ROOT | tampers --repo ROOT --out NEW_FILE --timing-out NEW_FILE | verify --repo ROOT --package PKG --expect-root SHA256";
    let root = get("--repo");
    if !["run", "calibrate", "tampers", "verify"].contains(&mode.as_str()) || root.is_none() {
        eprintln!("{usage}");
        std::process::exit(2);
    }
    // repository launcher policy: Symbolica must run with an active licence supplied by the launcher; never printed
    if std::env::var("SYMBOLICA_LICENSE").map(|s| s.trim().is_empty()).unwrap_or(true) {
        eprintln!("SYMBOLICA_LICENSE is not set: run through the repository Symbolica launcher (with-symbolica)");
        std::process::exit(7);
    }
    let root = root.unwrap();
    let p1: u32 = 256;
    let p2: u32 = 384;
    let t0 = std::time::Instant::now();
    let c0 = cpu_ns();
    let need = |k: &str| get(k).unwrap_or_else(|| { eprintln!("{usage}"); std::process::exit(2) });
    let code = match mode.as_str() {
        "run" => {
            let outdir = need("--outdir");
            let o = compute_all(&root, &Cfg::default(), p1, p2);
            for (p, s) in deliverables(&o) {
                if let Some(d) = std::path::Path::new(&format!("{outdir}/{p}")).parent() {
                    std::fs::create_dir_all(d).unwrap();
                }
                write_new(&format!("{outdir}/{p}"), &s);
            }
            let all = o.gates.len() == N_GATES && o.gates.values().all(|x| *x);
            let tim = json!({"stages": o.timing, "total_cpu_s": c0.and_then(|a| cpu_ns().map(|b| (b - a) as f64 / 1e9)), "total_wall_s": t0.elapsed().as_secs_f64(),
                "cpu_source": "/proc/self/schedstat (main thread of a single-threaded process; the launcher/tree totals are measured outside)", "gates_pass": all});
            write_new(&format!("{outdir}/timing-run.json"), &pretty(&tim));
            eprintln!("run all_gates_pass={all} gates={} failed={:?}", o.gates.len(), o.gates.iter().filter(|(_, v)| !**v).map(|(k, _)| k).collect::<Vec<_>>());
            if all { 0 } else { 3 }
        }
        "calibrate" => {
            let o = compute_all(&root, &Cfg::default(), p1, p2);
            let ok = o.gates.get("E0_inputs_pinned") == Some(&true) && o.calib["all_calibration_gates_pass"].as_bool() == Some(true);
            println!("{}", pretty(&json!({"calibration_pass": ok, "E0_inputs_pinned": o.gates.get("E0_inputs_pinned"), "calibration": o.calib})));
            if ok { 0 } else { 6 }
        }
        "tampers" => {
            let out = need("--out");
            let tout = need("--timing-out");
            let (r, mut t) = tampers(&root, p1, p2);
            let ok = r["all_as_expected"].as_bool().unwrap();
            t["total_cpu_s_main_thread"] = json!(c0.and_then(|a| cpu_ns().map(|b| (b - a) as f64 / 1e9)));
            t["total_wall_s"] = json!(t0.elapsed().as_secs_f64());
            write_new(&out, &pretty(&r));
            write_new(&tout, &pretty(&t));
            if ok { 0 } else { 4 }
        }
        _ => {
            let pkg = need("--package");
            let er = need("--expect-root");
            let (ok, mut r) = verify(&root, &pkg, p1, p2, &er);
            r["total_cpu_s_main_thread"] = json!(c0.and_then(|a| cpu_ns().map(|b| (b - a) as f64 / 1e9)));
            r["total_wall_s"] = json!(t0.elapsed().as_secs_f64());
            println!("{}", pretty(&r));
            if ok { 0 } else { 5 }
        }
    };
    std::process::exit(code);
}
