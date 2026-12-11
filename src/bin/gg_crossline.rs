//! gg cross-line kernel driver: validation checks, the WP4 pilot and the
//! end-to-end convention check against a released bubble package.
//!
//!   gg_crossline checks  --routes R.json.gz --event name=path ... --out O.json
//!   gg_crossline graph   --routes R.json.gz --event name=path ... --id ID
//!                        [--relation-ids ghost=ID,gluon=ID] [--routes-ab A,B] --out O.json
//!   gg_crossline scan     --routes R.json.gz --event name=path --ids FILE --out O.json   (feasibility and cost per host)
//!   gg_crossline identity --routes R.json.gz --event name=path ... --ids FILE --out O.json
//!                        (Ward-reduction integrand identity, and direct vs reduced at fixed ε)
//!   gg_crossline lib-request --routes R.json.gz --event name=path ... --ids FILE --out REQ.json
//!   gg_crossline lib-combine --request REQ.json --lib LIB.json --out O.json
//!                        (integer-power control against a one-loop tensor library run as a separate binary)
//!   Route A options: --lam λ (contour), --last-set 1 (alternative sector strategy); graph method
//!   AB-reduced = metric part on route A, Ward-reduced longitudinal part on route B.
//!
//! All values are bare HV, Feynman gauge, g_s = |g_Htt| = 1, one light flavour,
//! observable 2 Σ_{h,c} B* M_G in GeV⁻², raw measure (μ²)^ε/(16π²) dᴰk/(iπ^{D/2})
//! per loop; charts event|mu2=1|raw, event|mu=mt|raw and the exp versions
//! (× e^{γ_E ε} per loop).

use pp_tth::amplitude::GgBorn;
use pp_tth::two_loop::crossline::cx::{C, I, Series, circle, laurent};
use pp_tth::two_loop::crossline::engine::{self, Mat, V4, rv};
use pp_tth::two_loop::crossline::gg::{self, Event, Externals, Host, Part, Piece, Route};
use pp_tth::two_loop::crossline::hyper::HyperIntegrator;
use pp_tth::two_loop::crossline::secdec::{self, Prop, SectorIntegrator, Settings, mdot, symanzik_f};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::io::Read;
use std::time::Instant;

const GAMMA_E: f64 = 0.577_215_664_901_532_9;

struct Args {
    cmd: String,
    kv: BTreeMap<String, Vec<String>>,
}

fn args() -> Args {
    let a: Vec<String> = std::env::args().collect();
    let mut kv: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut i = 2;
    while i < a.len() {
        let k = a[i].trim_start_matches("--").to_string();
        let v = a.get(i + 1).cloned().unwrap_or_default();
        kv.entry(k).or_default().push(v);
        i += 2;
    }
    Args { cmd: a.get(1).cloned().unwrap_or_default(), kv }
}

impl Args {
    fn get(&self, k: &str) -> Option<&str> {
        self.kv.get(k).and_then(|v| v.last()).map(|s| s.as_str())
    }
    fn num<T: std::str::FromStr>(&self, k: &str, d: T) -> T {
        self.get(k).and_then(|s| s.parse().ok()).unwrap_or(d)
    }
}

fn load_routes(path: &str) -> Result<BTreeMap<String, Value>, String> {
    let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let mut s = String::new();
    flate2::read::GzDecoder::new(f).read_to_string(&mut s).map_err(|e| e.to_string())?;
    let v: Value = serde_json::from_str(&s).map_err(|e| e.to_string())?;
    let mut out = BTreeMap::new();
    for r in v["routes"].as_array().ok_or("routes")? {
        out.insert(r["id"].as_str().unwrap_or("").to_string(), r.clone());
    }
    Ok(out)
}

fn load_events(a: &Args) -> Result<Vec<Event>, String> {
    let mut out = vec![];
    for s in a.kv.get("event").cloned().unwrap_or_default() {
        let (name, path) = s.split_once('=').ok_or("--event name=path")?;
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        out.push(Event::from_json(name, &text)?);
    }
    Ok(out)
}

fn cj(z: C) -> Value {
    json!([z.re, z.im])
}

// ---------------------------------------------------------------- integration

#[derive(Clone)]
struct Opts {
    map: secdec::NodeMap,
    k: usize,
    rho: f64,
    npts: usize,
    hnpts: usize,
    nmin: i32,
    nmax: i32,
    /// contour-deformation strength λ (route A)
    lam: f64,
    /// sector strategy: last instead of first minimal hitting set (route A)
    last_set: bool,
}

fn qs(props: &[Prop]) -> Vec<[f64; 4]> {
    props.iter().map(|p| p.q).collect()
}

fn scaleless(props: &[Prop]) -> bool {
    let (f, _) = symanzik_f(props, 1e-9);
    f.terms.iter().all(|(_, v)| *v == 0.0)
}

fn dressed_index(props: &[Prop]) -> usize {
    props.iter().position(|p| p.label.starts_with("Dressed")).expect("dressed line")
}

/// Route A on one piece at the given ε points.
fn route_a(piece: &Piece, eps: &[C], st: &Settings) -> Result<(Vec<C>, Value), String> {
    if scaleless(&piece.props) {
        return Ok((vec![C::new(0.0, 0.0); eps.len()], json!({"scaleless": true})));
    }
    let tab = engine::table(&piece.terms, &qs(&piece.props));
    let si = SectorIntegrator::new(piece.props.clone(), tab, st.last_set)?;
    let (v, d) = si.run(eps, st)?;
    Ok((v, serde_json::to_value(&d).unwrap()))
}

fn route_b_full(piece: &Piece, eps: &[C], npts: usize) -> Result<(Vec<C>, f64), String> {
    if scaleless(&piece.props) {
        return Ok((vec![C::new(0.0, 0.0); eps.len()], 0.0));
    }
    let tab = engine::table(&piece.terms, &qs(&piece.props));
    let hi = HyperIntegrator::new(piece.props.clone(), dressed_index(&piece.props), tab)?;
    Ok((hi.integrate(eps, npts)?, hi.dropped))
}

fn route_b(piece: &Piece, eps: &[C], npts: usize) -> Result<Vec<C>, String> {
    Ok(route_b_full(piece, eps, npts)?.0)
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Method {
    A,
    B,
}

/// Host Laurent series of a list of pieces.
fn host_series(pieces: &[Piece], m: Method, o: &Opts, st: &Settings) -> Result<(Series, Value, f64), String> {
    let t0 = Instant::now();
    let eps = circle(o.k, o.rho);
    let mut tot = vec![C::new(0.0, 0.0); eps.len()];
    let mut diags = vec![];
    for p in pieces {
        let v = match m {
            Method::A => {
                let (v, d) = route_a(p, &eps, st)?;
                diags.push(json!({"piece": p.note, "props": p.props.iter().map(|x| x.label.clone()).collect::<Vec<_>>(), "diag": d}));
                v
            }
            Method::B => {
                let (v, dropped) = route_b_full(p, &eps, o.hnpts)?;
                diags.push(json!({"piece": p.note, "props": p.props.iter().map(|x| x.label.clone()).collect::<Vec<_>>(),
                    "scaleless": scaleless(&p.props), "dropped_roundoff_coefficient_relative": dropped}));
                v
            }
        };
        for (t, x) in tot.iter_mut().zip(v) {
            *t += x;
        }
    }
    let c = laurent(&eps, &tot, o.nmin, o.nmax);
    Ok((Series { lo: o.nmin, c }, json!(diags), t0.elapsed().as_secs_f64()))
}

/// pref × b'(ε) × host, raw chart at μ² = 1.
fn dress(host: &Series) -> Series {
    let b = gg::series_of(gg::bubble_factor, -1, host.hi() + 2);
    let pref = C::new(0.0, 2.0 / (16.0 * std::f64::consts::PI.powi(2)));
    host.mul(&b, host.hi() - 1).scale(pref)
}

fn exp_series(l: f64, hi: i32) -> Series {
    let mut c = vec![];
    let mut t = 1.0;
    for n in 0..=hi.max(0) {
        if n > 0 {
            t *= l / n as f64;
        }
        c.push(C::new(t, 0.0));
    }
    Series { lo: 0, c }
}

fn charts(ev: &Event, raw: &Series) -> BTreeMap<String, Series> {
    let mut out = BTreeMap::new();
    for (scale, mu2) in [("mu2=1", 1.0), ("mu=mt", ev.mt * ev.mt)] {
        for (meas, g) in [("raw", 0.0), ("exp", 2.0 * GAMMA_E)] {
            let l = 2.0 * f64::ln(mu2) + g;
            out.insert(format!("{}|{}|{}", ev.name, scale, meas), raw.mul(&exp_series(l, raw.hi() - raw.lo), raw.hi()));
        }
    }
    out
}

fn rel_series(x: &str, lo: i32, hi: i32) -> (Series, Series) {
    let g = gg::series_of(|e| gg::relation(x, e).0, lo, hi);
    let l = gg::series_of(|e| gg::relation(x, e).1, lo, hi);
    (g, l)
}

fn ser_json(s: &Series, lo: i32, hi: i32) -> Value {
    json!({
        "orders": (lo..=hi).collect::<Vec<_>>(),
        "two_re": (lo..=hi).map(|n| s.get(n).re).collect::<Vec<_>>(),
        "two_im": (lo..=hi).map(|n| s.get(n).im).collect::<Vec<_>>(),
    })
}

fn max_abs(s: &Series, lo: i32, hi: i32) -> f64 {
    (lo..=hi).map(|n| s.get(n).norm()).fold(0.0, f64::max)
}

fn rel_dist(a: &Series, b: &Series, lo: i32, hi: i32) -> f64 {
    let m = max_abs(a, lo, hi).max(max_abs(b, lo, hi));
    if m == 0.0 {
        return 0.0;
    }
    (lo..=hi).map(|n| (a.get(n) - b.get(n)).norm()).fold(0.0, f64::max) / m
}

/// Everything needed for one host graph at one event.
struct Setup {
    ev: Event,
    host: Host,
    ex: Externals,
    rm: [[Mat; 2]; 2],
    g: [C; 2],
}

fn setup(route: &Route, ev: &Event) -> Result<Setup, String> {
    let host = Host::analyse(route, ev)?;
    let ex = Externals::new(ev)?;
    let g = gg::colour_weights(&host);
    let rm = gg::r_matrices(ev, &ex, g);
    Ok(Setup { ev: ev.clone(), host, ex, rm, g })
}

fn piece(s: &Setup, part: Part) -> Piece {
    gg::host_piece(&s.host, &s.ev, part, &s.rm, &s.ex, 1.0)
}

// ---------------------------------------------------------------- Born checks

fn sandwich_all(ev: &Event, ex: &Externals, e1: &V4, e2: &V4, s_sign: f64) -> Vec<[C; 2]> {
    let bm = gg::born_matrices(ev, e1, e2, s_sign);
    let mut out = vec![];
    for h3 in 0..2 {
        for h4 in 0..2 {
            out.push([gg::sandwich(&ex.ubar[h3], &bm[0], &ex.v[h4]), gg::sandwich(&ex.ubar[h3], &bm[1], &ex.v[h4])]);
        }
    }
    out
}

fn colour_gram() -> [[C; 2]; 2] {
    let t: Vec<[[C; 3]; 3]> = (0..8)
        .map(|a| std::array::from_fn(|i| std::array::from_fn(|j| {
            let z = pp_tth::amplitude::colour_generator(a, i, j);
            C::new(z.re, z.im)
        })))
        .collect();
    let mm = |a: &[[C; 3]; 3], b: &[[C; 3]; 3]| -> [[C; 3]; 3] { std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum())) };
    let mut g = [[C::new(0.0, 0.0); 2]; 2];
    for a in 0..8 {
        for b in 0..8 {
            let c = [mm(&t[a], &t[b]), mm(&t[b], &t[a])];
            for k in 0..2 {
                for l in 0..2 {
                    for i in 0..3 {
                        for j in 0..3 {
                            g[k][l] += c[k][i][j].conj() * c[l][i][j];
                        }
                    }
                }
            }
        }
    }
    g
}

/// Real transverse basis for a light-like p with light-like reference q.
fn ref_pols(p: &[f64; 4], q: &[f64; 4]) -> [V4; 2] {
    let pq = mdot(p, q);
    let mut cands: Vec<[f64; 4]> = vec![];
    for ax in 1..4 {
        let mut v = [0.0; 4];
        v[ax] = 1.0;
        let vq = mdot(&v, q);
        let vp = mdot(&v, p);
        cands.push(std::array::from_fn(|m| v[m] - vq / pq * p[m] - vp / pq * q[m]));
    }
    cands.sort_by(|a, b| mdot(a, a).partial_cmp(&mdot(b, b)).unwrap());
    let n1 = (-mdot(&cands[0], &cands[0])).sqrt();
    let u1: [f64; 4] = cands[0].map(|x| x / n1);
    // the candidate with the largest component orthogonal to u1 (two of the
    // three can be parallel, e.g. when the reference has no y component)
    let w = cands[1..]
        .iter()
        .map(|v2| {
            let c = mdot(v2, &u1);
            let w: [f64; 4] = std::array::from_fn(|m| v2[m] + c * u1[m]);
            w
        })
        .min_by(|a, b| mdot(a, a).partial_cmp(&mdot(b, b)).unwrap())
        .unwrap();
    let n2 = (-mdot(&w, &w)).sqrt();
    [rv(&u1), rv(&w.map(|x| x / n2))]
}

fn born_sq(ev: &Event, ex: &Externals, p1s: &[V4; 2], p2s: &[V4; 2], s_sign: f64, gram: &[[C; 2]; 2]) -> f64 {
    let mut s = 0.0;
    for e1 in p1s {
        for e2 in p2s {
            for b in sandwich_all(ev, ex, e1, e2, s_sign) {
                for k in 0..2 {
                    for l in 0..2 {
                        s += (b[k].conj() * b[l] * gram[k][l]).re;
                    }
                }
            }
        }
    }
    s
}

fn born_checks(ev: &Event) -> Result<Value, String> {
    let ex = Externals::new(ev)?;
    let [p1, p2, pt, _, _] = ev.p;
    // V-b1 polarisation sums
    let mut b1 = 0.0f64;
    let p12 = mdot(&p1, &p2);
    for (eps, _) in [(&ex.eps1, 0), (&ex.eps2, 1)] {
        for mu in 0..4 {
            for nu in 0..4 {
                let s: C = (0..2).map(|h| eps[h][mu] * eps[h][nu].conj()).sum();
                let g = if mu == nu { engine::METRIC[mu] } else { 0.0 };
                let w = -g + (p1[mu] * p2[nu] + p2[mu] * p1[nu]) / p12;
                b1 = b1.max((s - w).norm());
            }
        }
    }
    let scale_b = {
        let mut m = 0.0f64;
        for h1 in 0..2 {
            for h2 in 0..2 {
                for b in sandwich_all(ev, &ex, &ex.eps1[h1], &ex.eps2[h2], 1.0) {
                    m = m.max(b[0].norm()).max(b[1].norm());
                }
            }
        }
        m
    };
    // V-b2 Ward ε1 → p1 and ε2 → p2 (other gluon physical)
    let ward = |s_sign: f64| -> f64 {
        let mut m = 0.0f64;
        for h in 0..2 {
            for b in sandwich_all(ev, &ex, &rv(&p1), &ex.eps2[h], s_sign) {
                m = m.max(b[0].norm()).max(b[1].norm());
            }
            for b in sandwich_all(ev, &ex, &ex.eps1[h], &rv(&p2), s_sign) {
                m = m.max(b[0].norm()).max(b[1].norm());
            }
        }
        m / scale_b
    };
    let w_ok = ward(1.0);
    let w_neg = ward(-1.0);
    // V-b3 reference independence of Σ|B|²
    let gram = colour_gram();
    let ptn = (pt[1] * pt[1] + pt[2] * pt[2] + pt[3] * pt[3]).sqrt();
    let q = [ptn, pt[1], pt[2], pt[3]];
    let r1 = ref_pols(&p1, &q);
    let r2 = ref_pols(&p2, &q);
    let opp = |s: f64| born_sq(ev, &ex, &ex.eps1, &ex.eps2, s, &gram);
    let refq = |s: f64| born_sq(ev, &ex, &r1, &r2, s, &gram);
    let b3 = (opp(1.0) - refq(1.0)).abs() / opp(1.0).abs();
    let mixed = [
        born_sq(ev, &ex, &r1, &ex.eps2, 1.0, &gram),
        born_sq(ev, &ex, &ex.eps1, &r2, 1.0, &gram),
    ];
    let pol_checks: Vec<f64> = [&r1, &r2]
        .iter()
        .zip([&p1, &p2])
        .flat_map(|(r, p)| r.iter().map(move |e| engine::dot(e, &rv(p)).norm()))
        .chain([engine::dot(&r1[0], &r1[1]).norm(), engine::dot(&r2[0], &r2[1]).norm(), (engine::dot(&r1[0], &r1[0]).re + 1.0).abs()])
        .collect();
    let b3_neg = (opp(0.0) - refq(0.0)).abs() / opp(0.0).abs();
    // V-b4 against GgBorn
    let gb = GgBorn::at(ev.p, ev.mt, ev.mh)?;
    let mut ratios = vec![];
    let mut mine_all = vec![];
    let mut theirs_all = vec![];
    for (idx, h) in gb.helicities.iter().enumerate() {
        let (a, b, c, d) = (idx >> 3, (idx >> 2) & 1, (idx >> 1) & 1, idx & 1);
        let bm = gg::born_matrices(ev, &ex.eps1[a], &ex.eps2[b], 1.0);
        for k in 0..2 {
            let mine = gg::sandwich(&ex.ubar[c], &bm[k], &ex.v[d]);
            let theirs = C::new(h.amplitudes[k].re, h.amplitudes[k].im);
            mine_all.push(mine);
            theirs_all.push(theirs);
            if theirs.norm() > 1e-6 * scale_b {
                ratios.push(mine / theirs);
            }
        }
    }
    let r0 = ratios[0];
    let b4 = mine_all.iter().zip(&theirs_all).map(|(m, t)| (m - r0 * t).norm()).fold(0.0, f64::max) / scale_b;
    let mine_sq = born_sq(ev, &ex, &ex.eps1, &ex.eps2, 1.0, &gram);
    Ok(json!({
        "V-b1 polarisation sum = opposite-beam W (max |Σεε* − W|)": {"value": b1, "threshold": 1e-12, "pass": b1 < 1e-12},
        "V-b2 Born Ward identity ε_i → p_i (max |B| / max |B_phys|)": {"value": w_ok, "threshold": 1e-11, "pass": w_ok < 1e-11,
            "negative_control_three_gluon_sign_flipped": w_neg, "negative_control_fails_as_expected": w_neg > 1e-3},
        "V-b3 Σ|B|² opposite-beam vs p_t-direction reference (relative)": {"value": b3, "threshold": 1e-12, "pass": b3 < 1e-12,
            "negative_control_s_channel_dropped": b3_neg, "negative_control_fails_as_expected": b3_neg > 1e-3,
            "sums_opposite_beam_reference_both_beam1_only_beam2_only": [opp(1.0), refq(1.0), mixed[0], mixed[1]],
            "reference_pol_orthogonality_residuals": pol_checks},
        "V-b4 Born vs GgBorn (common factor, max deviation / max |B|)": {"value": b4, "threshold": 1e-12, "pass": b4 < 1e-12,
            "factor_mine_over_GgBorn": cj(r0), "colour_spin_sum_mine": mine_sq, "colour_spin_sum_GgBorn": gb.spin_colour_sum},
    }))
}

// ---------------------------------------------------------------- host checks

fn eval_piece_at(p: &Piece, k: &[f64; 4]) -> C {
    let num = engine::eval_at_k(&p.terms, k);
    let mut den = 1.0;
    for pr in &p.props {
        let q: [f64; 4] = std::array::from_fn(|m| k[m] + pr.q[m]);
        den *= (-mdot(&q, &q) + pr.m2).powi(pr.nu.0);
    }
    num / den
}

fn host_checks(s: &Setup, o: &Opts) -> Result<Value, String> {
    let mut out = serde_json::Map::new();
    let direct = piece(s, Part::LongDirect);
    let red = gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, false)?;
    let (worst, worst_neg) = vc0(&direct, &red, &gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, true)?);
    out.insert(
        "V-c0 Ward-reduced longitudinal = unreduced, integrand level, 6 random k (max relative)".into(),
        json!({"value": worst, "threshold": 1e-10, "pass": worst < 1e-10,
               "negative_control_remainder_dropped_min_relative": worst_neg, "negative_control_fails_as_expected": worst_neg > 1e-3}),
    );
    host_checks_integrated(s, o, direct, red, out)
}

/// V-c0: integrand-level identity (D = 4, integer dressed power 2) at 6 random loop momenta.
/// Returns (max relative deviation of the reduction, min relative deviation of the negative control).
fn vc0(direct: &Piece, red: &[Piece], red_neg: &[Piece]) -> (f64, f64) {
    let mut worst = 0.0f64;
    let mut worst_neg = f64::INFINITY;
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut rnd = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    };
    for _ in 0..6 {
        let k = [300.0 * rnd(), 200.0 * rnd(), 200.0 * rnd(), 200.0 * rnd()];
        let d = eval_piece_at(direct, &k);
        let r: C = red.iter().map(|p| eval_piece_at(p, &k)).sum();
        let rn: C = red_neg.iter().map(|p| eval_piece_at(p, &k)).sum();
        worst = worst.max((d - r).norm() / d.norm());
        worst_neg = worst_neg.min((d - rn).norm() / d.norm());
    }
    (worst, worst_neg)
}

fn host_checks_integrated(s: &Setup, o: &Opts, direct: Piece, red: Vec<Piece>, mut out: serde_json::Map<String, Value>) -> Result<Value, String> {
    // V-c1 integrated: direct (second-order subtraction) vs reduced, at ν_d = 2 + ε
    let st = Settings { map: o.map, npts: o.npts, ..Default::default() };
    let t0 = Instant::now();
    let (hd, dd, td) = host_series(&[direct.clone()], Method::A, o, &st)?;
    let (hr, _, tr) = host_series(&red, Method::A, o, &st)?;
    let dist = rel_dist(&hd, &hr, o.nmin, o.nmax - 1);
    out.insert(
        "V-c1 host longitudinal: direct (2nd-order subtraction) vs Ward-reduced, route A, ν_d = 2 + ε (max over orders / max |coeff|)".into(),
        json!({"value": dist, "threshold": 1e-7, "pass": dist < 1e-7, "orders": [o.nmin, o.nmax - 1],
               "direct": ser_json(&hd, o.nmin, o.nmax), "reduced": ser_json(&hr, o.nmin, o.nmax),
               "seconds_direct": td, "seconds_reduced": tr, "diagnostics_direct": dd}),
    );
    // V-c1 at integer dressed power ν_d = 2
    let to_int = |p: &Piece| -> Piece {
        let mut q = p.clone();
        for pr in q.props.iter_mut() {
            if pr.label.starts_with("Dressed") {
                pr.nu = (2, 0.0);
            }
        }
        q
    };
    let direct_i = to_int(&direct);
    let red_i: Vec<Piece> = red.iter().map(to_int).collect();
    let (hdi, _, _) = host_series(&[direct_i], Method::A, o, &st)?;
    let (hri, _, _) = host_series(&red_i, Method::A, o, &st)?;
    let dist_i = rel_dist(&hdi, &hri, o.nmin, o.nmax - 1);
    out.insert(
        "V-c1 integer power ν_d = 2: direct vs Ward-reduced, route A".into(),
        json!({"value": dist_i, "threshold": 1e-7, "pass": dist_i < 1e-7, "direct": ser_json(&hdi, o.nmin, o.nmax), "reduced": ser_json(&hri, o.nmin, o.nmax)}),
    );
    // V-d1: the subtraction order by order on the host longitudinal part.
    // Order n removes the endpoint t^(−2−2ε) for Re ε < (n − 1)/2; outside
    // that range a lower order is not integrable (its value drifts with npts).
    let mut d1 = serde_json::Map::new();
    let val = |e: C, cap: i32, np: usize| -> Result<C, String> {
        let st = if cap == 0 { Settings { map: o.map, max_order: 0, npts: np, ..Default::default() } } else { Settings { map: o.map, force_order: Some(cap), npts: np, ..Default::default() } };
        Ok(route_a(&direct, &[e], &st)?.0[0])
    };
    let reduced_at = |e: C, np: usize| -> Result<C, String> {
        let st = Settings { map: o.map, npts: np, ..Default::default() };
        let mut v = C::new(0.0, 0.0);
        for p in &red {
            v += route_a(p, &[e], &st)?.0[0];
        }
        Ok(v)
    };
    let (n1, n2) = (o.npts, 2 * o.npts);
    for (e, conv) in [(C::new(-0.7, 0.0), 0), (C::new(-0.3, 0.05), 1), (C::new(0.1, 0.05), 2)] {
        let mut row = serde_json::Map::new();
        let reference = reduced_at(e, n2)?;
        row.insert("ward_reduced_reference".into(), cj(reference));
        let mut ok = true;
        for cap in 0..=2 {
            let a1 = val(e, cap, n1)?;
            let a2 = val(e, cap, n2)?;
            let drift = (a1 - a2).norm() / a2.norm();
            let dev = (a2 - reference).norm() / reference.norm();
            let expect_conv = cap >= conv;
            if expect_conv {
                ok &= drift < 1e-7 && dev < 1e-7;
            } else if conv == 2 {
                // where only the second order is integrable, lower orders must be visibly wrong
                ok &= dev > 1e-3;
            }
            row.insert(format!("order_{cap}"), json!({"value_npts_n": cj(a1), "value_npts_2n": cj(a2), "drift_n_vs_2n": drift,
                "relative_to_reference": dev, "expected_integrable": expect_conv}));
        }
        let st_drop = Settings { map: o.map, drop_integrated: true, npts: n2, ..Default::default() };
        let dropped = route_a(&direct, &[e], &st_drop)?.0[0];
        let neg = (dropped - reference).norm() / reference.norm();
        row.insert("negative_control_integrated_terms_dropped_relative".into(), json!(neg));
        row.insert("pass".into(), json!(ok && (conv == 0 || neg > 1e-3)));
        d1.insert(format!("eps={}{:+}i", e.re, e.im), Value::Object(row));
    }
    let first_only = route_a(&direct, &[C::new(0.1, 0.05)], &Settings { map: o.map, max_order: 1, ..st.clone() });
    d1.insert("negative_control_first_order_only_refuses".into(), json!({"refused": first_only.is_err(), "message": first_only.err()}));
    out.insert("V-d1 subtraction order by order, host longitudinal (direct, ν_d = 2 + ε), reference = Ward-reduced (first order only)".into(), Value::Object(d1));
    // V-a/b at integer power: Part::Int (dressed line = ordinary gluon, power 1) route A vs route B
    let int = piece(s, Part::Int);
    let (ia, _, _) = host_series(&[int.clone()], Method::A, o, &st)?;
    let ib = host_series(&[int], Method::B, o, &st);
    let v = match &ib {
        Ok((b, _, _)) => {
            let dd = rel_dist(&ia, b, o.nmin, o.nmax - 1);
            json!({"value": dd, "threshold": 1e-7, "pass": dd < 1e-7, "route_a": ser_json(&ia, o.nmin, o.nmax), "route_b": ser_json(b, o.nmin, o.nmax)})
        }
        Err(e) => json!({"route_b_error": e, "route_a": ser_json(&ia, o.nmin, o.nmax)}),
    };
    out.insert("V-a2 one-loop host at integer power (ν_d = 1): route A vs route B".into(), v);
    out.insert("seconds".into(), json!(t0.elapsed().as_secs_f64()));
    Ok(Value::Object(out))
}

// ---------------------------------------------------------------- graph values

struct GraphOut {
    parts: BTreeMap<String, Series>,
    timing: BTreeMap<String, f64>,
    diags: Value,
}

/// Host parts of a light-quark graph: metric and longitudinal by the
/// requested method ("A-direct", "A-reduced", "B-reduced").
fn host_parts(s: &Setup, method: &str, o: &Opts, st: &Settings) -> Result<GraphOut, String> {
    let mut parts = BTreeMap::new();
    let mut timing = BTreeMap::new();
    let mut diags = serde_json::Map::new();
    // "AB-reduced": metric part on route A, Ward-reduced longitudinal part on route B
    let m = if method.starts_with('A') { Method::A } else { Method::B };
    let ml = if method == "AB-reduced" { Method::B } else { m };
    let t = Instant::now();
    let met = piece(s, Part::Metric);
    timing.insert("build_metric".into(), t.elapsed().as_secs_f64());
    let (hm, dm, tm) = host_series(&[met], m, o, st)?;
    timing.insert("metric".into(), tm);
    diags.insert("metric".into(), dm);
    let t = Instant::now();
    let long: Vec<Piece> = if method.ends_with("direct") {
        vec![piece(s, Part::LongDirect)]
    } else {
        gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, false)?
    };
    timing.insert("build_long".into(), t.elapsed().as_secs_f64());
    let (hl, dl, tl) = host_series(&long, ml, o, st)?;
    timing.insert("long".into(), tl);
    diags.insert("long".into(), dl);
    parts.insert("host_metric".into(), hm);
    parts.insert("host_long".into(), hl);
    Ok(GraphOut { parts, timing, diags: Value::Object(diags) })
}

/// Chart values of the light-quark graph and its n_l⁰ partners.
fn graph_values(s: &Setup, g: &GraphOut, rel: &[(String, String)], lo: i32, hi: i32) -> Value {
    let met = dress(&g.parts["host_metric"]);
    let lon = dress(&g.parts["host_long"]);
    let mut out = serde_json::Map::new();
    let mut entries: Vec<(String, Series, Series)> = vec![("light-quark loop".into(), met.clone(), lon.clone())];
    for (bubble, _) in rel {
        let (rg, rl) = rel_series(bubble, 0, hi - met.lo + 2);
        entries.push((bubble.clone(), met.mul(&rg, hi + 1), lon.mul(&rl, hi + 1)));
    }
    for (name, m, l) in entries {
        let tot = m.add(&l);
        let cm = charts(&s.ev, &m);
        let cl = charts(&s.ev, &l);
        let ct = charts(&s.ev, &tot);
        let mut per = serde_json::Map::new();
        for (k, v) in &ct {
            per.insert(k.clone(), json!({"graph": ser_json(v, lo, hi), "metric": ser_json(&cm[k], lo, hi), "longitudinal": ser_json(&cl[k], lo, hi)}));
        }
        out.insert(name, Value::Object(per));
    }
    Value::Object(out)
}

fn main() {
    let a = args();
    let map = match a.get("map").unwrap_or("quintic") {
        "quintic" => secdec::NodeMap::Quintic,
        m => secdec::NodeMap::Power(m.trim_start_matches("pow").parse().expect("--map quintic|powP")),
    };
    let o = Opts {
        map,
        k: a.num("k", 32),
        rho: a.num("rho", 0.12),
        npts: a.num("npts", 64),
        hnpts: a.num("hnpts", 96),
        nmin: a.num("nmin", -4),
        nmax: a.num("nmax", 2),
        lam: a.num("lam", 8.0),
        last_set: a.num("last-set", 0) == 1,
    };
    if a.cmd == "triangle" {
        // self-test: massless triangle against its closed form
        let nu0: f64 = a.num("nu0a", 1.0);
        let n0: i32 = a.num("nu0", 2);
        let ssign: f64 = a.num("ssign", -1.0);
        let mid: i32 = a.num("mid", 0);
        let pw = [(n0, nu0), (1, 0.0), (1, 0.0)];
        let pw = if mid == 1 { [pw[1], pw[0], pw[2]] } else { pw };
        let (props, s) = secdec::triangle_props(pw, ssign);
        let si = SectorIntegrator::new(props, secdec::unit_table(3), false).unwrap();
        for e in [C::new(-0.7, 0.05), C::new(-0.3, 0.1), C::new(0.05, 0.02), C::new(0.1386, 0.0574), C::new(-0.12, 0.0)] {
            let nuc = pw.map(|(n, a)| C::new(n as f64, 0.0) + a * e);
            let want = secdec::triangle_closed(nuc, s, e);
            for np in [32, 64, 128] {
                for (mname, map) in [("quintic", secdec::NodeMap::Quintic), ("pow4", secdec::NodeMap::Power(4.0)), ("pow6", secdec::NodeMap::Power(6.0))] {
                    let st = Settings { npts: np, map, ..Default::default() };
                    let v = si.run(&[e], &st).unwrap().0[0];
                    println!("eps {e:.4} npts {np} map {mname}: rel {:.3e}", (v - want).norm() / want.norm());
                }
            }
        }
        return;
    }
    let res = (|| -> Result<Value, String> {
        let routes = load_routes(a.get("routes").ok_or("--routes")?)?;
        let events = load_events(&a)?;
        let id = a.get("id").unwrap_or("0d9022a3b1ddf232f9a4721592416fcb");
        let route = Route::from_value(routes.get(id).ok_or("route id not found")?)?;
        let t_all = Instant::now();
        match a.cmd.as_str() {
            "checks" => {
                let mut out = serde_json::Map::new();
                for ev in &events {
                    let s = setup(&route, ev)?;
                    let mut e = serde_json::Map::new();
                    e.insert("born".into(), born_checks(ev)?);
                    e.insert("colour_weights_gAB_gBA".into(), json!([cj(s.g[0]), cj(s.g[1])]));
                    e.insert("host".into(), host_checks(&s, &o)?);
                    out.insert(ev.name.clone(), Value::Object(e));
                }
                out.insert("route".into(), json!({"id": route.id, "name": route.name}));
                out.insert("seconds".into(), json!(t_all.elapsed().as_secs_f64()));
                Ok(Value::Object(out))
            }
            "scan" => {
                // feasibility and cost of each n_l^1 host listed in --ids (one id per line)
                let ids = std::fs::read_to_string(a.get("ids").ok_or("--ids")?).map_err(|e| e.to_string())?;
                let ev = &events[0];
                let st = Settings { map: o.map, npts: o.npts, ..Default::default() };
                let mut out = vec![];
                for gid in ids.split_whitespace() {
                    let mut rec = serde_json::Map::new();
                    rec.insert("id".into(), json!(gid));
                    let Some(rv_) = routes.get(gid) else {
                        rec.insert("error".into(), json!("route id not found"));
                        out.push(Value::Object(rec));
                        continue;
                    };
                    let route = Route::from_value(rv_)?;
                    rec.insert("native_name".into(), json!(route.name));
                    let t = Instant::now();
                    let s = match setup(&route, ev) {
                        Ok(s) => s,
                        Err(e) => {
                            rec.insert("host_error".into(), json!(e));
                            out.push(Value::Object(rec));
                            continue;
                        }
                    };
                    rec.insert("setup_seconds".into(), json!(t.elapsed().as_secs_f64()));
                    rec.insert("host_props".into(), json!(s.host.lines.iter().map(|l| format!("{:?}{:?}", l.kind, l.edges)).collect::<Vec<_>>()));
                    rec.insert("three_gluon_vertices".into(), json!(s.host.g3.len()));
                    rec.insert("tree_gluons".into(), json!(s.host.tree_gluons.len()));
                    let mut attempt = |name: &str, pieces: Result<Vec<Piece>, String>, m: Method| {
                        let t = Instant::now();
                        let r = pieces.and_then(|ps| {
                            let mut s1 = 0usize;
                            let mut sectors = 0usize;
                            if m == Method::A {
                                for p in &ps {
                                    let (_, d) = route_a(p, &circle(1, o.rho), &st)?;
                                    s1 += d["s1_subtraction_sectors"].as_u64().unwrap_or(0) as usize;
                                    sectors += d["sectors"].as_u64().unwrap_or(0) as usize;
                                }
                            }
                            let (h, _, secs) = host_series(&ps, m, &o, &st)?;
                            Ok((h, secs, s1, sectors, ps.len()))
                        });
                        let v = match r {
                            Ok((h, secs, s1, sectors, np)) => json!({"ok": true, "seconds": secs, "build_and_run_seconds": t.elapsed().as_secs_f64(),
                                "pieces": np, "sectors": sectors, "sectors_with_s1_fallback": s1, "host_leading": (h.lo..=h.hi()).find(|&n| h.get(n).norm() > 1e-12 * max_abs(&h, h.lo, h.hi()))}),
                            Err(e) => json!({"ok": false, "error": e}),
                        };
                        rec.insert(name.to_string(), v);
                    };
                    attempt("metric_A", Ok(vec![piece(&s, Part::Metric)]), Method::A);
                    attempt("long_direct_A", Ok(vec![piece(&s, Part::LongDirect)]), Method::A);
                    attempt("long_reduced_A", gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, false), Method::A);
                    attempt("metric_B", Ok(vec![piece(&s, Part::Metric)]), Method::B);
                    attempt("long_reduced_B", gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, false), Method::B);
                    out.push(Value::Object(rec));
                }
                Ok(json!({"event": ev.name, "opts": {"k": o.k, "rho": o.rho, "npts": o.npts, "hnpts": o.hnpts}, "graphs": out}))
            }
            "identity" => {
                // per host in --ids: V-c0 (integrand identity of the Ward reduction) on every event, then
                // direct (second-order subtraction) vs reduced at fixed ε, route A, npts n and 2n (first event)
                let ids = std::fs::read_to_string(a.get("ids").ok_or("--ids")?).map_err(|e| e.to_string())?;
                let mut out = vec![];
                for gid in ids.split_whitespace() {
                    let mut rec = serde_json::Map::new();
                    rec.insert("id".into(), json!(gid));
                    let route = Route::from_value(routes.get(gid).ok_or("route id not found")?)?;
                    rec.insert("native_name".into(), json!(route.name));
                    for (iev, ev) in events.iter().enumerate() {
                        let mut r = serde_json::Map::new();
                        let s = match setup(&route, ev) {
                            Ok(s) => s,
                            Err(e) => {
                                r.insert("host_error".into(), json!(e));
                                rec.insert(ev.name.clone(), Value::Object(r));
                                continue;
                            }
                        };
                        let direct = piece(&s, Part::LongDirect);
                        let red = gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, false);
                        let red_neg = gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, true);
                        let (red, red_neg) = match (red, red_neg) {
                            (Ok(a), Ok(b)) => (a, b),
                            (Err(e), _) | (_, Err(e)) => {
                                r.insert("reduction_error".into(), json!(e));
                                rec.insert(ev.name.clone(), Value::Object(r));
                                continue;
                            }
                        };
                        let (w, wn) = vc0(&direct, &red, &red_neg);
                        r.insert("V-c0".into(), json!({"value": w, "pass": w < 1e-10, "negative_control": wn, "negative_control_fails_as_expected": wn > 1e-3}));
                        if iev == 0 {
                            let mut pts = serde_json::Map::new();
                            for e in [C::new(-0.3, 0.05), C::new(0.1, 0.05)] {
                                let mut row = serde_json::Map::new();
                                for np in [o.npts, 2 * o.npts] {
                                    let st = Settings { map: o.map, npts: np, ..Default::default() };
                                    let t = Instant::now();
                                    let dv = route_a(&direct, &[e], &st).map(|v| v.0[0]);
                                    let td = t.elapsed().as_secs_f64();
                                    let t = Instant::now();
                                    let mut rv_ = Ok(C::new(0.0, 0.0));
                                    for p in &red {
                                        rv_ = rv_.and_then(|acc| route_a(p, &[e], &st).map(|v| acc + v.0[0]));
                                    }
                                    let tr = t.elapsed().as_secs_f64();
                                    let rel = match (&dv, &rv_) {
                                        (Ok(d), Ok(r)) => json!((d - r).norm() / r.norm().max(d.norm())),
                                        _ => Value::Null,
                                    };
                                    row.insert(format!("npts_{np}"), json!({
                                        "direct": dv.as_ref().map(|v| cj(*v)).unwrap_or_else(|e| json!(e)),
                                        "reduced": rv_.as_ref().map(|v| cj(*v)).unwrap_or_else(|e| json!(e)),
                                        "direct_vs_reduced_relative": rel, "seconds_direct": td, "seconds_reduced": tr}));
                                }
                                pts.insert(format!("eps={}{:+}i", e.re, e.im), Value::Object(row));
                            }
                            r.insert("direct_vs_reduced_fixed_eps".into(), Value::Object(pts));
                        }
                        rec.insert(ev.name.clone(), Value::Object(r));
                    }
                    out.push(Value::Object(rec));
                }
                Ok(json!({"opts": {"npts": o.npts, "map": format!("{:?}", o.map)}, "hosts": out}))
            }
            "lib-request" => {
                // integer-power control: the metric part at ν_d = 1 (Part::Int) as a one-loop tensor
                // integral for an external library (NinjaRS + oneloopmaster masters, separate binary),
                // numerator = Σ c_{e,j}(D) Π (k^m)^{e_m} (k̃²)^j from engine::kpoly; route A value of the
                // same piece stored alongside for lib-combine
                let ids: Vec<String> = match a.get("ids") {
                    Some(f) => std::fs::read_to_string(f).map_err(|e| e.to_string())?.split_whitespace().map(String::from).collect(),
                    None => vec![id.to_string()],
                };
                let st = Settings { map: o.map, npts: o.npts, lam: o.lam, last_set: o.last_set, ..Default::default() };
                let mut ints = vec![];
                let mut meta = vec![];
                for gid in &ids {
                    let route = Route::from_value(routes.get(gid).ok_or("route id not found")?)?;
                    for ev in &events {
                        let s = setup(&route, ev)?;
                        let p = piece(&s, Part::Int);
                        let t = Instant::now();
                        let (kp, rem) = engine::kpoly(&p.terms);
                        let t_kpoly = t.elapsed().as_secs_f64();
                        let big = kp.values().flat_map(|v| v.iter()).map(|z| z.norm()).fold(0.0, f64::max);
                        let kp: Vec<_> = kp.into_iter().filter(|(_, v)| v.iter().any(|z| z.norm() > 1e-14 * big)).collect();
                        let rtot = kp.iter().map(|((e, j), _)| e.iter().map(|x| *x as usize).sum::<usize>() + 2 * j).max().unwrap_or(0);
                        let jmax = kp.iter().map(|((_, j), _)| *j).max().unwrap_or(0);
                        let key = format!("{gid}|{}", ev.name);
                        ints.push(json!({"id": key, "shifts": p.props.iter().map(|x| x.q).collect::<Vec<_>>(),
                            "m2": p.props.iter().map(|x| [x.m2, 0.0]).collect::<Vec<_>>(), "rank": rtot - 2 * jmax, "mu_powers": jmax, "mu2": 1.0}));
                        let (ha, _, ta) = host_series(&[p.clone()], Method::A, &o, &st)?;
                        let hb = host_series(&[p.clone()], Method::B, &o, &st).map(|x| ser_json(&x.0, -2, 0)).unwrap_or_else(|e| json!({"error": e}));
                        meta.push(json!({"id": key, "native_name": route.name, "event": ev.name, "n_props": p.props.len(),
                            "props": p.props.iter().map(|x| x.label.clone()).collect::<Vec<_>>(),
                            "kpoly_division_remainder_relative": rem, "kpoly_seconds": t_kpoly, "rank_total": rtot, "mu_powers": jmax,
                            "coefficients": kp.iter().map(|((e, j), v)| json!({"e": e, "j": j, "d_poly": v.iter().map(|z| [z.re, z.im]).collect::<Vec<_>>()})).collect::<Vec<_>>(),
                            "route_a": ser_json(&ha, -2, 0), "route_a_seconds": ta, "route_b": hb}));
                    }
                }
                Ok(json!({"integrals": ints, "meta": meta, "opts": {"k": o.k, "rho": o.rho, "npts": o.npts, "lam": o.lam}}))
            }
            "lib-combine" => {
                // lib-combine --request REQ.json --lib LIB.json: Σ c(D) (−1)^j T[e, μ^{2j}] (−1)^n r_Γ against route A
                let rd = |k: &str| -> Result<Value, String> {
                    let f = a.get(k).ok_or(format!("--{k}"))?;
                    serde_json::from_str(&std::fs::read_to_string(f).map_err(|e| e.to_string())?).map_err(|e| e.to_string())
                };
                let req = rd("request")?;
                let lib = rd("lib")?;
                let geg = 0.5772156649015329f64;
                let z2 = std::f64::consts::PI.powi(2) / 6.0;
                // r_Γ = Γ(1+ε)Γ(1−ε)²/Γ(1−2ε) = exp(−γε − ζ2 ε²/2) to ε²
                let rgam = [C::new(1.0, 0.0), C::new(-geg, 0.0), C::new(geg * geg / 2.0 - z2 / 2.0, 0.0)];
                let libmap: BTreeMap<String, &Value> = lib["integrals"].as_array().ok_or("lib integrals")?.iter().map(|x| (x["id"].as_str().unwrap_or("").to_string(), x)).collect();
                let mut out = vec![];
                for m in req["meta"].as_array().ok_or("meta")? {
                    let key = m["id"].as_str().unwrap();
                    let Some(l) = libmap.get(key) else {
                        out.push(json!({"id": key, "error": "missing in library output"}));
                        continue;
                    };
                    let mut comp: BTreeMap<(Vec<u64>, u64), ([C; 3], String)> = BTreeMap::new();
                    for c in l["components"].as_array().unwrap() {
                        let e: Vec<u64> = c["exponents"].as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect();
                        let lr: Vec<C> = c["laurent"].as_array().unwrap().iter().map(|z| C::new(z[0].as_f64().unwrap(), z[1].as_f64().unwrap())).collect();
                        // [finite, 1/ε, 1/ε²] → index by order −2, −1, 0
                        comp.insert((e, c["mu_power"].as_u64().unwrap()), ([lr[2], lr[1], lr[0]], c["status"].as_str().unwrap_or("").to_string()));
                    }
                    let n = m["n_props"].as_u64().unwrap() as i32;
                    let mut tot = [C::new(0.0, 0.0); 3];
                    let mut bad = vec![];
                    for c in m["coefficients"].as_array().unwrap() {
                        let e: Vec<u64> = c["e"].as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect();
                        let j = c["j"].as_u64().unwrap();
                        let dp: Vec<C> = c["d_poly"].as_array().unwrap().iter().map(|z| C::new(z[0].as_f64().unwrap(), z[1].as_f64().unwrap())).collect();
                        // c(D) with D = 4 − 2ε, to ε²
                        let mut ce = [C::new(0.0, 0.0); 3];
                        let mut pw = [C::new(1.0, 0.0), C::new(0.0, 0.0), C::new(0.0, 0.0)];
                        for x in &dp {
                            for i in 0..3 {
                                ce[i] += x * pw[i];
                            }
                            pw = [pw[0] * 4.0, pw[1] * 4.0 - pw[0] * 2.0, pw[2] * 4.0 - pw[1] * 2.0];
                        }
                        let Some((t, st)) = comp.get(&(e.clone(), j)) else {
                            bad.push(json!({"e": e, "j": j, "missing": true}));
                            continue;
                        };
                        if !st.contains("Ok") && !st.contains("Success") && !st.is_empty() {
                            bad.push(json!({"e": e, "j": j, "status": st}));
                        }
                        let sg = if j % 2 == 1 { -1.0 } else { 1.0 };
                        // (ce0 + ce1 ε + ce2 ε²)(t−2/ε² + t−1/ε + t0), orders −2..0
                        tot[0] += ce[0] * t[0] * sg;
                        tot[1] += (ce[0] * t[1] + ce[1] * t[0]) * sg;
                        tot[2] += (ce[0] * t[2] + ce[1] * t[1] + ce[2] * t[0]) * sg;
                    }
                    let ps = if n % 2 == 1 { -1.0 } else { 1.0 };
                    let lib_v = [tot[0] * ps * rgam[0], (tot[1] * rgam[0] + tot[0] * rgam[1]) * ps, (tot[2] * rgam[0] + tot[1] * rgam[1] + tot[0] * rgam[2]) * ps];
                    let get = |v: &Value| -> Vec<C> {
                        let re = v["two_re"].as_array().unwrap();
                        let im = v["two_im"].as_array().unwrap();
                        re.iter().zip(im).map(|(r, i)| C::new(r.as_f64().unwrap(), i.as_f64().unwrap())).collect()
                    };
                    let ra = get(&m["route_a"]);
                    let mx = ra.iter().chain(lib_v.iter()).map(|z| z.norm()).fold(0.0, f64::max);
                    let dev = ra.iter().zip(&lib_v).map(|(x, y)| (x - y).norm()).fold(0.0, f64::max) / mx;
                    let devb = m["route_b"].get("two_re").map(|_| {
                        let rb = get(&m["route_b"]);
                        rb.iter().zip(&lib_v).map(|(x, y)| (x - y).norm()).fold(0.0, f64::max) / mx
                    });
                    out.push(json!({"id": key, "native_name": m["native_name"], "event": m["event"],
                        "library_orders_m2_to_0": lib_v.iter().map(|z| [z.re, z.im]).collect::<Vec<_>>(),
                        "route_a_orders_m2_to_0": ra.iter().map(|z| [z.re, z.im]).collect::<Vec<_>>(),
                        "route_a_vs_library_max_over_orders_relative_to_max_coeff": dev,
                        "route_b_vs_library": devb, "component_problems": bad,
                        "library_seconds": l["seconds"]}));
                }
                Ok(json!({"normalisation": "library r_Γ^-1-normalised (OneLOop); value × r_Γ × (−1)^n_props; (k̃²)^j = (−μ²)^j; μ_R² = 1", "results": out}))
            }
            "pieces" => {
                let ev = &events[0];
                let s = setup(&route, ev)?;
                let red = gg::long_reduced_pieces(&s.host, &s.ev, &s.rm, &s.ex, false)?;
                let mut out = vec![];
                for p in &red {
                    let tab = engine::table(&p.terms, &qs(&p.props));
                    let mut tsum = vec![];
                    for (r, rows) in &tab {
                        for (m, cs) in rows {
                            let mx = cs.iter().map(|c| c.norm()).fold(0.0, f64::max);
                            tsum.push(json!({"r": r, "mono": m, "max_abs_coeff": mx}));
                        }
                    }
                    let sc = scaleless(&p.props);
                    let mut ex = vec![];
                    let mut vals = serde_json::Map::new();
                    if !sc {
                        let si = SectorIntegrator::new(p.props.clone(), tab.clone(), false)?;
                        for sct in &si.sectors {
                            for r in tab.keys() {
                                ex.push(json!({"primary": sct.primary, "t": sct.t, "r": r, "ab": si.exponents(sct, *r)}));
                            }
                        }
                        vals.insert("singular_eps".into(), json!(si.singular_eps()));
                        for e in [C::new(-0.3, 0.05), C::new(0.1, 0.05)] {
                            let a1 = si.run(&[e], &Settings { map: o.map, npts: o.npts, ..Default::default() })?.0[0];
                            let a2 = si.run(&[e], &Settings { map: o.map, npts: 2 * o.npts, ..Default::default() })?.0[0];
                            let b = route_b(p, &[e], o.hnpts).map(|v| cj(v[0])).unwrap_or_else(|e| json!(e));
                            vals.insert(format!("{e}"), json!({"A_n": cj(a1), "A_2n": cj(a2), "B": b}));
                        }
                    }
                    out.push(json!({"note": p.note, "props": p.props.iter().map(|x| (x.label.clone(), x.nu)).collect::<Vec<_>>(), "scaleless": sc, "table": tsum, "exponents": ex, "values": vals}));
                }
                Ok(json!(out))
            }
            "graph" => {
                let methods: Vec<String> = a.get("methods").unwrap_or("A-direct,A-reduced,B-reduced").split(',').map(String::from).collect();
                let rel: Vec<(String, String)> = a
                    .get("relation-ids")
                    .unwrap_or("")
                    .split(',')
                    .filter(|x| !x.is_empty())
                    .map(|x| {
                        let (b, i) = x.split_once('=').unwrap();
                        (format!("{} loop", b), i.to_string())
                    })
                    .collect();
                let (lo, hi) = (a.num("lo", -4), a.num("hi", 0));
                let st = Settings { map: o.map, npts: o.npts, lam: o.lam, last_set: o.last_set, ..Default::default() };
                let mut out = serde_json::Map::new();
                for ev in &events {
                    let t = Instant::now();
                    let s = setup(&route, ev)?;
                    let t_setup = t.elapsed().as_secs_f64();
                    let mut per = serde_json::Map::new();
                    let mut vals: BTreeMap<String, Value> = BTreeMap::new();
                    for m in &methods {
                        let t = Instant::now();
                        match host_parts(&s, m, &o, &st) {
                            Ok(g) => {
                                let v = graph_values(&s, &g, &rel, lo, hi);
                                per.insert(m.clone(), json!({"values": v, "timing_seconds": g.timing, "total_seconds": t.elapsed().as_secs_f64(),
                                    "host_series": {"metric": ser_json(&g.parts["host_metric"], o.nmin, o.nmax), "long": ser_json(&g.parts["host_long"], o.nmin, o.nmax)},
                                    "diagnostics": g.diags}));
                                vals.insert(m.clone(), v);
                            }
                            Err(e) => {
                                per.insert(m.clone(), json!({"error": e}));
                            }
                        }
                    }
                    // pairwise agreement of methods
                    let mut agree = serde_json::Map::new();
                    let names: Vec<&String> = vals.keys().collect();
                    for i in 0..names.len() {
                        for j in i + 1..names.len() {
                            let mut worst = 0.0f64;
                            for (bub, charts) in vals[names[i]].as_object().unwrap() {
                                for (ch, parts) in charts.as_object().unwrap() {
                                    for part in ["graph", "metric", "longitudinal"] {
                                        let x = &parts[part];
                                        let y = &vals[names[j]][bub][ch][part];
                                        let get = |v: &Value| -> Vec<C> {
                                            let re = v["two_re"].as_array().unwrap();
                                            let im = v["two_im"].as_array().unwrap();
                                            re.iter().zip(im).map(|(r, i)| C::new(r.as_f64().unwrap(), i.as_f64().unwrap())).collect()
                                        };
                                        let (xa, ya) = (get(x), get(y));
                                        let m = xa.iter().chain(ya.iter()).map(|z| z.norm()).fold(0.0, f64::max);
                                        let d = xa.iter().zip(&ya).map(|(p, q)| (p - q).norm()).fold(0.0, f64::max);
                                        if m > 0.0 {
                                            worst = worst.max(d / m);
                                        }
                                    }
                                }
                            }
                            agree.insert(format!("{} vs {}", names[i], names[j]), json!(worst));
                        }
                    }
                    out.insert(ev.name.clone(), json!({"setup_seconds": t_setup, "methods": per,
                        "agreement_max_over_bubbles_charts_parts_orders_relative_to_max_coeff": agree,
                        "colour_weights_gAB_gBA": [cj(s.g[0]), cj(s.g[1])]}));
                }
                out.insert("route".into(), json!({"id": route.id, "name": route.name}));
                out.insert("relation_ids".into(), json!(rel));
                out.insert("opts".into(), json!({"map": format!("{:?}", o.map), "k": o.k, "rho": o.rho, "npts": o.npts, "hnpts": o.hnpts, "nmin": o.nmin, "nmax": o.nmax, "lam": o.lam, "last_set": o.last_set}));
                out.insert("seconds".into(), json!(t_all.elapsed().as_secs_f64()));
                Ok(Value::Object(out))
            }
            other => Err(format!("unknown command {other}")),
        }
    })();
    let _ = I;
    match res {
        Ok(v) => {
            let text = serde_json::to_string_pretty(&v).unwrap();
            if let Some(p) = a.get("out") {
                std::fs::write(p, text).expect("write output");
            } else {
                println!("{text}");
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(1);
        }
    }
}
