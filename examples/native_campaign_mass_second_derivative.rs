//! Born second internal-mass derivative D²B = m² ∂²B/∂m² for q q̄, gg → t t̄ H,
//! and the bare one-loop *gauge* (n_l⁰ n_h⁰) q q̄ amplitude, as inputs to
//! `renormalization::two_loop`. The gauge mass-insertion replay consumes the
//! Born projections and independent closed-top controls for its two events.
//!
//! Convention (that of `renormalization::two_loop`): the internal top mass M
//! of every top propagator (denominator and numerator) is varied as
//! M = m(1+δ) at fixed external momenta, fixed external spinors and
//! polarizations (built at the on-shell m), fixed unit Htt vertex (Yukawa,
//! Z_y is separate) and fixed μ. Then
//!   B(δ) = B + δ·DB + ½δ²·D²B,  DB = m∂B/∂m,  D²B = m²∂²B/∂m²
//! (the true second derivative; the iterated D(DB) = D²B + DB is a control).
//!
//! Part 1, three routes for D²B:
//!   A  closed-form (q q̄ only): on-shell spinors reduce each Higgs emission to
//!      a(M)(m+M+k̸)γ^μ + b(M)γ^μ(m+M−k̸), differentiated analytically;
//!   B  truncated δ-series propagator algebra through δ² (the result);
//!   C  independent finite differences in M of the plain Feynman-rule tree.
//! HV: the 16 four-dimensional helicities (exact in ε). CDR: the ε-dependent
//! evanescent multiplicities, q q̄ through the exchanged-gluon index (ε¹),
//! gg with the axial-gauge evanescent polarizations of
//! `amplitude::gluon::evanescent` (ε¹, ε²), re-implemented here. The Born
//! and DB projections, HV and CDR, are compared with the library.
//!
//! Part 2 (q q̄): gauge M¹ = fixture bare A+5L − 5·L − M¹_h, with the archived
//! one-loop amplitudes of one_loop_squared/fixtures, the native per-flavour
//! light loop stored there, and the native closed-top M¹_h
//! (QqHeavyQuarkProjection with independent Feynman-parameter masters).
//! HV only: the fixtures hold four-dimensional helicity amplitudes.
//!
//! usage: native_campaign_mass_second_derivative OUT.json
#[allow(dead_code)]
#[path = "support/closed_top_integrals.rs"]
mod integrals;

use pp_tth::{
    amplitude::{
        C64, ExternalStates, GG_COLOUR_GRAM, GgBorn, QQBAR_COLOUR_GRAM, QqBorn, QqHeavyQuarkProjection,
        gg_colour_components, qqbar_colour_components,
    },
    families::Channel,
    kinematics::PhaseSpacePoint,
    renormalization::{
        TopCoupling, UvCounterterms, born_and_poles, closed_top_counterterm,
        two_loop::{BornProjections, Kind, Laurent, MONOMIALS, Monomial, NATIVE_LOOP, TwoLoopUvScheme, UvProjection},
    },
    transport::ClosedTopPoint,
};
use serde_json::{Value, json};
use std::{array, collections::BTreeMap, f64::consts::PI, fs, path::Path, time::Instant};
use symbolica::prelude::Rational;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type C = C64;
type Sp = [C; 4];
/// δ-series of a spinor: coefficients of δ⁰, δ¹, δ².
type SpS = [Sp; 3];
type S3 = [C; 3];

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const EXACT: i32 = 1 << 20;
const N_LIGHT: f64 = 5.;

fn c(re: f64) -> C {
    C::new(re, 0.)
}
fn zero() -> C {
    c(0.)
}
fn abs(z: C) -> f64 {
    z.norm_squared().sqrt()
}
fn cj(z: C) -> Value {
    json!([z.re, z.im])
}

// ------------------------------------------------------------ Dirac algebra
// Same chiral basis as the HEPKit wavefunctions used by the library.

fn gamma(mu: usize, x: &Sp) -> Sp {
    let i = C::new(0., 1.);
    match mu {
        0 => [x[2], x[3], x[0], x[1]],
        1 => [x[3], x[2], -x[1], -x[0]],
        2 => [-i * x[3], i * x[2], i * x[1], -i * x[0]],
        3 => [x[2], -x[3], -x[0], x[1]],
        _ => unreachable!(),
    }
}
fn slash(p: &[f64; 4], x: &Sp) -> Sp {
    let g: [Sp; 4] = array::from_fn(|mu| gamma(mu, x));
    array::from_fn(|j| g[0][j] * p[0] - g[1][j] * p[1] - g[2][j] * p[2] - g[3][j] * p[3])
}
fn slash_c(e: &[C; 4], x: &Sp) -> Sp {
    let g: [Sp; 4] = array::from_fn(|mu| gamma(mu, x));
    array::from_fn(|j| g[0][j] * e[0] - g[1][j] * e[1] - g[2][j] * e[2] - g[3][j] * e[3])
}
/// One evanescent axis: −iγ₅ (⊗ τ_a), anticommuting with γ^μ, squaring to −1.
fn extra(x: &Sp) -> Sp {
    let i = C::new(0., 1.);
    [x[0] * i, x[1] * i, -x[2] * i, -x[3] * i]
}
fn bil(row: &Sp, col: &Sp) -> C {
    (0..4).fold(zero(), |s, j| s + row[j] * col[j])
}
fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn contract(a: &[C; 4], b: &[C; 4]) -> C {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn real4(p: &[f64; 4]) -> [C; 4] {
    p.map(c)
}
fn sub(a: &[f64; 4], b: &[f64; 4]) -> [f64; 4] {
    array::from_fn(|i| a[i] - b[i])
}
fn series(x: &Sp) -> SpS {
    [*x, [zero(); 4], [zero(); 4]]
}
fn lin(f: impl Fn(&Sp) -> Sp, x: &SpS) -> SpS {
    [f(&x[0]), f(&x[1]), f(&x[2])]
}

/// Internal mass M = m0 + scale·δ.
#[derive(Clone, Copy)]
struct Mass {
    m0: f64,
    scale: f64,
}

/// (p̸ + M)/(p² − M²) applied to a δ-series, truncated at δ².
fn prop(p: &[f64; 4], m: Mass, x: &SpS) -> SpS {
    let g = 1. / (dot(p, p) - m.m0 * m.m0);
    let (a, b) = (2. * m.m0 * m.scale, m.scale * m.scale);
    let inv = [g, a * g * g, b * g * g + a * a * g * g * g];
    let num: [Sp; 3] = array::from_fn(|k| {
        let px = slash(p, &x[k]);
        array::from_fn(|i| px[i] + x[k][i] * m.m0 + if k > 0 { x[k - 1][i] * m.scale } else { zero() })
    });
    array::from_fn(|k| array::from_fn(|i| (0..=k).fold(zero(), |s, j| s + num[k - j][i] * inv[j])))
}
fn bil_s(row: &Sp, x: &SpS) -> S3 {
    array::from_fn(|k| bil(row, &x[k]))
}

/// ū(pt)[S(pt+k)Γ + ΓS(−ptb−k)]v for one vertex Γ (Higgs vertex = 1).
fn heavy_line(pt: &[f64; 4], ptb: &[f64; 4], k: &[f64; 4], ubar: &Sp, v: &Sp, m: Mass, vertex: impl Fn(&Sp) -> Sp) -> S3 {
    let rt = array::from_fn(|i| pt[i] + k[i]);
    let rb = array::from_fn(|i| -ptb[i] - k[i]);
    let vs = series(v);
    let a = bil_s(ubar, &prop(&rt, m, &lin(&vertex, &vs)));
    let b = bil_s(ubar, &lin(&vertex, &prop(&rb, m, &vs)));
    array::from_fn(|n| a[n] + b[n])
}
fn heavy_vector(p: &PhaseSpacePoint, ubar: &Sp, v: &Sp, m: Mass) -> [[C; 4]; 3] {
    let [_, _, pt, ptb, k] = p.momenta();
    let h: [S3; 4] = array::from_fn(|mu| heavy_line(pt, ptb, k, ubar, v, m, |x| gamma(mu, x)));
    array::from_fn(|n| array::from_fn(|mu| h[mu][n]))
}

// ------------------------------------------------------------ amplitudes

/// One helicity: colour components, each a δ-series.
#[derive(Clone)]
struct Row {
    hel: [i8; 4],
    amp: Vec<S3>,
}
/// One evanescent polarization state with its ε¹, ε² multiplicity weights.
#[derive(Clone)]
struct EvRow {
    amp: Vec<S3>,
    weights: [f64; 2],
}
struct Amplitudes {
    rows: Vec<Row>,
    evanescent: Vec<EvRow>,
}

fn hel_of(i: usize) -> i8 {
    if i == 0 { -1 } else { 1 }
}

fn qqbar(p: &PhaseSpacePoint, st: &ExternalStates, m: Mass) -> Amplitudes {
    let [p1, p2, pt, ptb, k] = p.momenta();
    let s = 2. * dot(p1, p2);
    let mut rows = Vec::new();
    let mut evanescent = Vec::new();
    for a in 0..2 {
        for b in 0..2 {
            let j: [C; 4] = array::from_fn(|mu| bil(&st.beam2[b], &gamma(mu, &st.beam1[a])));
            let je = bil(&st.beam2[b], &extra(&st.beam1[a]));
            for cc in 0..2 {
                for d in 0..2 {
                    let (u, v) = (&st.top_bar[cc], &st.antitop[d]);
                    let h = heavy_vector(p, u, v, m);
                    let amp = array::from_fn(|n| contract(&j, &h[n]) / s);
                    rows.push(Row { hel: [a, b, cc, d].map(hel_of), amp: vec![amp] });
                    // Exchanged gluon along one evanescent axis: g_aa = −1;
                    // multiplicity D−4 = −2ε.
                    let he = heavy_line(pt, ptb, k, u, v, m, extra);
                    evanescent.push(EvRow { amp: vec![array::from_fn(|n| -(je * he[n]) / s)], weights: [-2., 0.] });
                }
            }
        }
    }
    Amplitudes { rows, evanescent }
}

/// Route A (q q̄, HV): closed form at fixed on-shell spinors.
fn qqbar_closed_form(p: &PhaseSpacePoint, st: &ExternalStates) -> Vec<S3> {
    let [p1, p2, pt, ptb, k] = p.momenta();
    let s = 2. * dot(p1, p2);
    let m = p.top_mass();
    let k2 = dot(k, k);
    // a(M) = 1/(m²+2pt·k+k²−M²); f = a·(X0 + M X1) with X0 = (m+k̸), X1 = 1.
    let jet = |d: f64| {
        let a = 1. / (d - m * m);
        // value, m·∂_M, m²·∂²_M of a(M) at M=m
        (a, m * 2. * m * a * a, m * m * (2. * a * a + 8. * m * m * a * a * a))
    };
    let ta = jet(m * m + 2. * dot(pt, k) + k2);
    let tb = jet(m * m + 2. * dot(ptb, k) + k2);
    let mut out = Vec::new();
    for a in 0..2 {
        for b in 0..2 {
            let j: [C; 4] = array::from_fn(|mu| bil(&st.beam2[b], &gamma(mu, &st.beam1[a])));
            for cc in 0..2 {
                for d in 0..2 {
                    let (u, v) = (&st.top_bar[cc], &st.antitop[d]);
                    // left: ū(m + M + k̸)γ^μ v; right: ū γ^μ (m + M − k̸) v
                    let mut x0a = [zero(); 4];
                    let mut x0b = [zero(); 4];
                    let mut x1 = [zero(); 4];
                    for mu in 0..4 {
                        let gv = gamma(mu, v);
                        let kgv = slash(k, &gv);
                        x0a[mu] = bil(u, &gv) * m + bil(u, &kgv);
                        let kv = slash(k, v);
                        let g_kv = gamma(mu, &kv);
                        x0b[mu] = bil(u, &gv) * m - bil(u, &g_kv);
                        x1[mu] = bil(u, &gv);
                    }
                    let ja = contract(&j, &x0a) / s;
                    let jb = contract(&j, &x0b) / s;
                    let j1 = contract(&j, &x1) / s;
                    // F(M) = a(M)(X0a + M X1) + b(M)(X0b + M X1)
                    let f = |t: (f64, f64, f64), x0: C| -> S3 {
                        let v0 = x0 + j1 * m;
                        [v0 * t.0, v0 * t.1 + j1 * (m * t.0), v0 * t.2 + j1 * (2. * m * t.1)]
                    };
                    let (fa, fb) = (f(ta, ja), f(tb, jb));
                    // returned as (B, DB, D²B)
                    out.push([fa[0] + fb[0], fa[1] + fb[1], fa[2] + fb[2]]);
                }
            }
        }
    }
    out
}

fn axial(e: &[C; 4], p: &[f64; 4], other: &[f64; 4]) -> [C; 4] {
    let shift = contract(e, &real4(other)) / dot(p, other);
    array::from_fn(|i| e[i] - shift * p[i])
}

fn gg(p: &PhaseSpacePoint, st: &ExternalStates, m: Mass) -> Amplitudes {
    let [p1, p2, pt, ptb, k] = p.momenta();
    let s = 2. * dot(p1, p2);
    let inc = [*p1, *p2, k.map(|x| -x)];
    // ū V_a S(pt−inc_a) V_b S(inc_c−ptb) V_c v
    let line = |[a, b, cc]: [usize; 3], u: &Sp, v: &Sp, vx: &dyn Fn(usize, &Sp) -> Sp| -> S3 {
        let x = lin(|y| vx(cc, y), &series(v));
        let x = prop(&sub(&inc[cc], ptb), m, &x);
        let x = lin(|y| vx(b, y), &x);
        let x = prop(&sub(pt, &inc[a]), m, &x);
        bil_s(u, &lin(|y| vx(a, y), &x))
    };
    let diff = real4(&sub(p1, p2));
    let mut rows = Vec::new();
    for a in 0..2 {
        for b in 0..2 {
            for cc in 0..2 {
                for d in 0..2 {
                    let (e1, e2, u, v) = (&st.beam1[a], &st.beam2[b], &st.top_bar[cc], &st.antitop[d]);
                    let h = heavy_vector(p, u, v, m);
                    let pair = contract(e1, e2);
                    let e1p2 = contract(e1, &real4(p2));
                    let e2p1 = contract(e2, &real4(p1));
                    let three: [C; 4] = array::from_fn(|mu| (pair * (p1[mu] - p2[mu]) + e2[mu] * e1p2 * 2. - e1[mu] * e2p1 * 2.) / s);
                    let sch: S3 = array::from_fn(|n| contract(&three, &h[n]));
                    let vx = |i: usize, x: &Sp| match i {
                        0 => slash_c(e1, x),
                        1 => slash_c(e2, x),
                        _ => *x,
                    };
                    let mut amp = [sch, sch.map(|z| -z)];
                    for (order, [f, g]) in [[0, 1], [1, 0]].into_iter().enumerate() {
                        for vs in [[2, f, g], [f, 2, g], [f, g, 2]] {
                            let l = line(vs, u, v, &vx);
                            for n in 0..3 {
                                amp[order][n] += l[n];
                            }
                        }
                    }
                    rows.push(Row { hel: [a, b, cc, d].map(hel_of), amp: amp.to_vec() });
                }
            }
        }
    }
    // Evanescent states (axial physical vectors; unit extra axes).
    let beam: [[[C; 4]; 2]; 2] = [st.beam1.map(|e| axial(&e, p1, p2)), st.beam2.map(|e| axial(&e, p2, p1))];
    let mut evanescent = Vec::new();
    for u in &st.top_bar {
        for v in &st.antitop {
            let h = heavy_vector(p, u, v, m);
            let same: S3 = array::from_fn(|n| -contract(&h[n], &diff) / s);
            let mut add = |vectors: [Option<&[C; 4]>; 2], unequal: bool| {
                let equal = vectors.iter().all(Option::is_none) && !unequal;
                let cur = if equal { same } else { [zero(); 3] };
                let mut amp = [cur, cur.map(|z| -z)];
                let vx = |i: usize, x: &Sp| match i {
                    2 => *x,
                    _ => vectors[i].map_or_else(|| extra(x), |e| slash_c(e, x)),
                };
                for (order, [f, g]) in [[0, 1], [1, 0]].into_iter().enumerate() {
                    let sign = if unequal && order == 1 { -1. } else { 1. };
                    for vs in [[2, f, g], [f, 2, g], [f, g, 2]] {
                        let l = line(vs, u, v, &vx);
                        for n in 0..3 {
                            amp[order][n] += l[n] * sign;
                        }
                    }
                }
                evanescent.push(EvRow { amp: amp.to_vec(), weights: if unequal { [2., 4.] } else { [-2., 0.] } });
            };
            for i in 0..2 {
                add([None, Some(&beam[1][i])], false);
                add([Some(&beam[0][i]), None], false);
            }
            add([None, None], false);
            add([None, None], true);
        }
    }
    Amplitudes { rows, evanescent }
}

fn amplitudes(ch: Channel, p: &PhaseSpacePoint, st: &ExternalStates, m: Mass) -> Amplitudes {
    match ch {
        Channel::Qqbar => qqbar(p, st, m),
        Channel::Gg => gg(p, st, m),
    }
}

// ------------------------------------------------------------ projections

/// 2⟨a|b⟩ summed over colours (Born-type colour vectors).
fn pair(ch: Channel, a: &[C], b: &[C]) -> C {
    let g = |i: usize, j: usize| match ch {
        Channel::Qqbar => QQBAR_COLOUR_GRAM[i][j],
        Channel::Gg => GG_COLOUR_GRAM[i][j],
    };
    let mut v = zero();
    for i in 0..a.len() {
        for j in 0..b.len() {
            v += a[i].conj() * b[j] * g(i, j);
        }
    }
    v * 2.
}

/// Projections onto the Born of the δ-order `n` (0: B, 1: DB, 2: D²B/2):
/// HV value and the CDR ε¹, ε² coefficients.
fn project(ch: Channel, bra: &Amplitudes, ket: &Amplitudes, n: usize) -> [C; 3] {
    let mut out = [zero(); 3];
    for (x, y) in bra.rows.iter().zip(&ket.rows) {
        let a: Vec<C> = x.amp.iter().map(|s| s[0]).collect();
        let b: Vec<C> = y.amp.iter().map(|s| s[n]).collect();
        out[0] += pair(ch, &a, &b);
    }
    for (x, y) in bra.evanescent.iter().zip(&ket.evanescent) {
        let a: Vec<C> = x.amp.iter().map(|s| s[0]).collect();
        let b: Vec<C> = y.amp.iter().map(|s| s[n]).collect();
        let v = pair(ch, &a, &b);
        out[1] += v * x.weights[0];
        out[2] += v * x.weights[1];
    }
    out
}

/// D-order k (0: B, 1: DB, 2: D²B) from the δ coefficient.
fn dfac(k: usize) -> f64 {
    [1., 1., 2.][k]
}

fn exact_laurent(v: &[C]) -> Laurent {
    Laurent { last: EXACT, ..Laurent::new(0, v.to_vec()) }
}

fn lj(l: &Laurent, from: i32, to: i32) -> Value {
    Value::Array((from..=to).map(|p| l.at(p).map_or(Value::Null, cj)).collect())
}

fn rel(a: C, b: C, scale: f64) -> f64 {
    abs(a - b) / scale.max(1e-300)
}

// ------------------------------------------------------------ events

struct Event {
    name: &'static str,
    point: PhaseSpacePoint,
    mu2: f64,
    fixture: Option<Value>,
}

fn unit_event() -> [[f64; 4]; 5] {
    // amplitude::born::tests::event: non-coplanar, m=1, mh=0.75.
    let on_shell = |m: f64, x: f64, y: f64, z: f64| [m.hypot(x).hypot(y).hypot(z), x, y, z];
    let top = on_shell(1.0, 0.7, 0.3, 0.4);
    let antitop = on_shell(1.0, -0.35, 0.60, -0.18);
    let higgs = on_shell(0.75, -top[1] - antitop[1], -top[2] - antitop[2], -top[3] - antitop[3]);
    let e = 0.5 * (top[0] + antitop[0] + higgs[0]);
    [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], top, antitop, higgs]
}

fn events() -> Result<Vec<Event>> {
    let mut out = Vec::new();
    for (name, file) in [("archived_500gev", "squared_amplitudes_500gev_positive.json"), ("authors_1tev", "squared_amplitudes_1tev.json")] {
        let path = Path::new(ROOT).join("one_loop_squared/fixtures").join(file);
        let doc: Value = serde_json::from_str(&fs::read_to_string(&path)?)?;
        let k = &doc["kinematics"];
        let momenta: [[f64; 4]; 5] = serde_json::from_value(k["momenta"].clone())?;
        let point = PhaseSpacePoint::new(momenta, k["top_mass"].as_f64().ok_or("mt")?, k["higgs_mass"].as_f64().ok_or("mh")?).map_err(|e| e.to_string())?;
        out.push(Event { name, point, mu2: k["mu_squared"].as_f64().ok_or("mu2")?, fixture: Some(doc) });
    }
    out.push(Event { name: "unit_reference", point: PhaseSpacePoint::new(unit_event(), 1., 0.75).map_err(|e| e.to_string())?, mu2: 1., fixture: None });
    Ok(out)
}

fn boosted(p: &PhaseSpacePoint, beta: f64) -> Result<PhaseSpacePoint> {
    let g = 1. / (1. - beta * beta).sqrt();
    let m = p.momenta().map(|[e, x, y, z]| [g * (e + beta * x), g * (x + beta * e), y, z]);
    Ok(PhaseSpacePoint::new(m, p.top_mass(), p.higgs_mass()).map_err(|e| e.to_string())?)
}
fn dilated(p: &PhaseSpacePoint, l: f64) -> Result<PhaseSpacePoint> {
    Ok(PhaseSpacePoint::new(p.momenta().map(|q| q.map(|v| v * l)), p.top_mass() * l, p.higgs_mass() * l).map_err(|e| e.to_string())?)
}

// ------------------------------------------------------------ part 1

fn second_derivative(ch: Channel, ev: &Event) -> Result<(Value, [C; 3], [C; 3], [C; 3])> {
    let p = &ev.point;
    let m = p.top_mass();
    let mass = Mass { m0: m, scale: m };
    let st = ExternalStates::from_point(ch, p)?;
    let t0 = Instant::now();
    let central = amplitudes(ch, p, &st, mass);
    let series_s = t0.elapsed().as_secs_f64();
    // Projections of B, DB, D²B (HV, CDR ε¹, ε²).
    let proj: [[C; 3]; 3] = array::from_fn(|k| project(ch, &central, &central, k).map(|z| z * dfac(k)));
    let scale = abs(proj[0][0]);

    // Library comparison: per helicity and projections.
    let t0 = Instant::now();
    let mut per_hel = [0_f64; 2];
    let lib = match ch {
        Channel::Qqbar => {
            let b = QqBorn::from_point(p)?;
            let amax = b.helicities.iter().map(|h| abs(h.amplitude)).fold(0., f64::max);
            for (r, h) in central.rows.iter().zip(&b.helicities) {
                if r.hel != h.helicities {
                    return Err("helicity order".into());
                }
                per_hel[0] = per_hel[0].max(rel(r.amp[0][0], h.amplitude, amax));
                per_hel[1] = per_hel[1].max(rel(r.amp[0][1], h.internal_mass_insertion, amax));
            }
            BornProjections::qqbar(&b)
        }
        Channel::Gg => {
            let b = GgBorn::from_point(p)?;
            let amax = b.helicities.iter().map(|h| abs(h.amplitudes[0]).max(abs(h.amplitudes[1]))).fold(0., f64::max);
            for (r, h) in central.rows.iter().zip(&b.helicities) {
                if r.hel != h.helicities {
                    return Err("helicity order".into());
                }
                for j in 0..2 {
                    per_hel[0] = per_hel[0].max(rel(r.amp[j][0], h.amplitudes[j], amax));
                    per_hel[1] = per_hel[1].max(rel(r.amp[j][1], h.internal_mass_insertion[j], amax));
                }
            }
            BornProjections::gg(&b)?
        }
    };
    let top = if ch == Channel::Gg { 2 } else { 1 };
    let mut lib_dev = BTreeMap::new();
    for (name, mine, theirs) in [("bb", proj[0], (&lib.hv_bb, &lib.cdr_bb)), ("b_db", proj[1], (&lib.hv_b_db, &lib.cdr_b_db))] {
        let hv = rel(mine[0], theirs.0.at(0).ok_or("hv")?, scale);
        let cdr: Vec<f64> = (0..=top).map(|q| rel(mine[q], theirs.1.at(q as i32).unwrap_or(zero()), scale)).collect();
        lib_dev.insert(name, json!({"hv": hv, "cdr_eps0_to_top": cdr}));
    }
    let library_s = t0.elapsed().as_secs_f64();

    // Route A (q q̄): closed form.
    let route_a = if ch == Channel::Qqbar {
        let cf = qqbar_closed_form(p, &st);
        let amax = cf.iter().map(|v| abs(v[0])).fold(0., f64::max);
        let mut dev = [0_f64; 3];
        for (r, v) in central.rows.iter().zip(&cf) {
            for k in 0..3 {
                dev[k] = dev[k].max(rel(r.amp[0][k] * dfac(k), v[k], amax));
            }
        }
        let hv = cf.iter().zip(&central.rows).fold(zero(), |s, (v, r)| s + r.amp[0][0].conj() * v[2] * 4.);
        json!({"max_abs_dev_over_max_born_amplitude": {"B": dev[0], "DB": dev[1], "D2B": dev[2]},
               "hv_projection_D2B": cj(hv), "hv_projection_rel_dev": rel(hv, proj[2][0], scale)})
    } else {
        json!("closed form implemented for q qbar only")
    };

    // Route C: finite differences of the plain tree in M at fixed states.
    let t0 = Instant::now();
    let fd = |h: f64| -> (Vec<Amplitudes>, f64) {
        let pts: Vec<Amplitudes> = [-2., -1., 0., 1., 2.]
            .iter()
            .map(|j| amplitudes(ch, p, &st, Mass { m0: m * (1. + j * h), scale: 0. }))
            .collect();
        (pts, h)
    };
    let stencils = |(pts, h): &(Vec<Amplitudes>, f64)| -> ([C; 3], [C; 3], f64, f64) {
        let pr: Vec<[C; 3]> = pts.iter().map(|a| project(ch, &central, a, 0)).collect();
        let d1: [C; 3] = array::from_fn(|q| (pr[0][q] - pr[4][q] + (pr[3][q] - pr[1][q]) * 8.) / (12. * h));
        let d2: [C; 3] = array::from_fn(|q| {
            (-pr[0][q] - pr[4][q] + (pr[1][q] + pr[3][q]) * 16. - pr[2][q] * 30.) / (12. * h * h)
        });
        // per helicity/colour D²B
        let mut hel = 0_f64;
        let mut amax = 0_f64;
        for (i, r) in central.rows.iter().enumerate() {
            for j in 0..r.amp.len() {
                let f = |t: usize| pts[t].rows[i].amp[j][0];
                let d2 = (-f(0) - f(4) + (f(1) + f(3)) * 16. - f(2) * 30.) / (12. * h * h);
                hel = hel.max(abs(d2 - r.amp[j][2] * 2.));
                amax = amax.max(abs(r.amp[j][0]));
            }
        }
        (d1, d2, hel / amax, amax)
    };
    let (coarse, fine) = (stencils(&fd(4e-3)), stencils(&fd(2e-3)));
    let fd_s = t0.elapsed().as_secs_f64();
    let fd_json = json!({
        "steps_relative_mass": [4e-3, 2e-3], "stencil": "5-point central",
        "D2B_projection_fine": fine.1.map(cj), "D2B_projection_coarse": coarse.1.map(cj),
        "DB_projection_fine": fine.0.map(cj),
        "max_rel_dev_D2B_projection_vs_series_fine": (0..=top).map(|q| rel(fine.1[q], proj[2][q], scale)).collect::<Vec<_>>(),
        "max_rel_dev_DB_projection_vs_series_fine": (0..=top).map(|q| rel(fine.0[q], proj[1][q], scale)).collect::<Vec<_>>(),
        "coarse_vs_fine_D2B_rel": (0..=top).map(|q| rel(fine.1[q], coarse.1[q], scale)).collect::<Vec<_>>(),
        "per_helicity_max_abs_dev_D2B_over_max_born_amplitude": {"coarse": coarse.2, "fine": fine.2},
    });

    // Controls.
    let t0 = Instant::now();
    let iterated: [C; 3] = array::from_fn(|q| proj[2][q] + proj[1][q]);
    let yukawa: [C; 3] = array::from_fn(|q| proj[2][q] + proj[1][q] * 2.);
    // Phase: rephase every external wavefunction.
    let mut ph = st.clone();
    let phases = [0.3_f64, 1.1, -0.7, 2.4, -1.9, 0.5, 2.9, -2.2];
    let rot = |z: C, t: f64| z * C::new(t.cos(), t.sin());
    for i in 0..2 {
        ph.beam1[i] = ph.beam1[i].map(|z| rot(z, phases[i]));
        ph.beam2[i] = ph.beam2[i].map(|z| rot(z, phases[2 + i]));
        ph.top_bar[i] = ph.top_bar[i].map(|z| rot(z, phases[4 + i]));
        ph.antitop[i] = ph.antitop[i].map(|z| rot(z, phases[6 + i]));
    }
    let rephased = amplitudes(ch, p, &ph, mass);
    let ph_proj = project(ch, &rephased, &rephased, 2).map(|z| z * 2.);
    let mut ph_ratio = 0_f64;
    for (a, b) in central.rows.iter().zip(&rephased.rows) {
        for j in 0..a.amp.len() {
            if abs(a.amp[j][0]) > 1e-8 * scale.sqrt() {
                ph_ratio = ph_ratio.max(abs(a.amp[j][2] / a.amp[j][0] - b.amp[j][2] / b.amp[j][0]) / (abs(a.amp[j][2] / a.amp[j][0]) + 1.));
            }
        }
    }
    // Colour: explicit SU(3) sum against the Gram projection (HV).
    let mut explicit = zero();
    for r in &central.rows {
        match ch {
            Channel::Qqbar => {
                for i in 0..3 {
                    for j in 0..3 {
                        for k in 0..3 {
                            for l in 0..3 {
                                let cc = qqbar_colour_components([i, j, k, l])?;
                                let a = cc[0] * r.amp[0][0];
                                let b = cc[0] * r.amp[0][2] * 2.;
                                explicit += a.conj() * b * 2.;
                            }
                        }
                    }
                }
            }
            Channel::Gg => {
                for a8 in 0..8 {
                    for b8 in 0..8 {
                        for k in 0..3 {
                            for l in 0..3 {
                                let cc = gg_colour_components([a8, b8, k, l])?;
                                let a = cc[0] * r.amp[0][0] + cc[1] * r.amp[1][0];
                                let b = (cc[0] * r.amp[0][2] + cc[1] * r.amp[1][2]) * 2.;
                                explicit += a.conj() * b * 2.;
                            }
                        }
                    }
                }
            }
        }
    }
    // Wrong colour control: gg with the Gram off-diagonal dropped.
    let wrong_colour = if ch == Channel::Gg {
        let mut v = zero();
        for r in &central.rows {
            for j in 0..2 {
                v += r.amp[j][0].conj() * r.amp[j][2] * 2. * GG_COLOUR_GRAM[0][0] * 2.;
            }
        }
        json!({"diagonal_gram_only_hv": cj(v), "rel_dev": rel(v, proj[2][0], scale)})
    } else {
        Value::Null
    };
    // Lorentz boost and dilatation.
    let bp = boosted(p, 0.37)?;
    let ba = amplitudes(ch, &bp, &ExternalStates::from_point(ch, &bp)?, Mass { m0: m, scale: m });
    let boost = project(ch, &ba, &ba, 2).map(|z| z * 2.);
    let boost_low: [[C; 3]; 2] = array::from_fn(|k| project(ch, &ba, &ba, k));
    // Gauge dependence: Ward residual with e1 → p1 (four-dimensional states),
    // and the library's own 2⟨B|DB⟩ in the boosted frame.
    let gauge = if ch == Channel::Gg {
        let mut w = st.clone();
        w.beam1 = [real4(&p.momenta()[0]); 2];
        let wa = amplitudes(ch, p, &w, mass);
        let amax = central.rows.iter().map(|r| abs(r.amp[0][0]).max(abs(r.amp[1][0]))).fold(0., f64::max);
        let ward: Vec<f64> = (0..3)
            .map(|k| wa.rows.iter().flat_map(|r| r.amp.iter().map(move |a| abs(a[k]) * dfac(k))).fold(0., f64::max) / (amax * p.momenta()[0][0]))
            .collect();
        let lib_b = BornProjections::gg(&GgBorn::from_point(&bp)?)?;
        json!({
            "ward_residual_e1_to_p1_max_abs_over_(max_born_amplitude*E1)": {"B": ward[0], "DB": ward[1], "D2B": ward[2]},
            "boost_rel_dev_hv": {"B": rel(boost_low[0][0], proj[0][0], scale), "DB": rel(boost_low[1][0], proj[1][0], scale),
                "D2B": rel(boost[0], proj[2][0], scale),
                "library_DB": rel(lib_b.hv_b_db.at(0).unwrap_or(zero()), proj[1][0], scale)},
            "boost_rel_dev_cdr_eps1_eps2": {"DB": [rel(boost_low[1][1], proj[1][1], scale), rel(boost_low[1][2], proj[1][2], scale)]},
            "note": "DB and D2B vary the internal mass at fixed on-shell spinors and break the gluon Ward identity; their HV projections depend on the polarization gauge (here the HEPKit helicity vectors of this frame, as in BornProjections::gg). Only the sum of all mass-counterterm insertions with the bare amplitudes is gauge invariant; use these inputs only with the same polarization vectors.",
        })
    } else {
        Value::Null
    };
    let lam = 7.;
    let dp = dilated(p, lam)?;
    let da = amplitudes(ch, &dp, &ExternalStates::from_point(ch, &dp)?, Mass { m0: m * lam, scale: m * lam });
    let ratio = |a: &Amplitudes| project(ch, a, a, 2)[0] * 2. / project(ch, a, a, 0)[0];
    // Bose symmetry (gg): swap beams.
    let bose = if ch == Channel::Gg {
        let mut sw = *p.momenta();
        sw.swap(0, 1);
        let sp = PhaseSpacePoint::new(sw, m, p.higgs_mass()).map_err(|e| e.to_string())?;
        let sa = amplitudes(ch, &sp, &ExternalStates::from_point(ch, &sp)?, mass);
        let mut dev = 0_f64;
        let amax = central.rows.iter().map(|r| abs(r.amp[0][2]).max(abs(r.amp[1][2]))).fold(0., f64::max);
        for (index, r) in central.rows.iter().enumerate() {
            let ex = (index & 3) | ((index & 4) << 1) | ((index & 8) >> 1);
            for j in 0..2 {
                dev = dev.max(abs(r.amp[j][2] - sa.rows[ex].amp[1 - j][2]) / amax);
            }
        }
        json!(dev)
    } else {
        Value::Null
    };
    let controls_s = t0.elapsed().as_secs_f64();

    // UV term ½(δ¹)² D²B in the gauge monomial, HV and CDR.
    let scheme = TwoLoopUvScheme::new(ch, m, ev.mu2)?;
    let hv = exact_laurent(&[proj[2][0]]);
    let cdr = exact_laurent(&proj[2][..=top]);
    let term = |l: &Laurent| -> Result<Value> {
        let out = scheme.addition(&UvProjection { born_second_mass: Some(l.clone()), ..Default::default() }, NATIVE_LOOP);
        let g = out.iter().find(|x| x.monomial == Monomial::Gauge).ok_or("gauge")?;
        let v = g.term(Kind::BornSecondMassDerivative).value.clone().ok_or("missing")?;
        Ok(lj(&v, -2, 0))
    };
    let born_scale = abs(proj[0][0]);
    let report = json!({
        "channel": format!("{ch:?}").to_lowercase(),
        "normalization": "2<B|X> summed over colours and the 16 helicities, unaveraged, native units (g_s=1, unit Htt), GeV^-2; B,DB,D2B at fixed external states",
        "projections": {
            "B": {"hv": cj(proj[0][0]), "cdr_eps0_to_top": proj[0][..=top].iter().map(|z| cj(*z)).collect::<Vec<_>>()},
            "DB": {"hv": cj(proj[1][0]), "cdr_eps0_to_top": proj[1][..=top].iter().map(|z| cj(*z)).collect::<Vec<_>>()},
            "D2B": {"hv": cj(proj[2][0]), "cdr_eps0_to_top": proj[2][..=top].iter().map(|z| cj(*z)).collect::<Vec<_>>(),
                    "cdr_exact_in_eps": "polynomial: higher eps orders vanish identically (multiplicities -2eps, 2eps+4eps^2)"},
            "D2B_over_B_hv": cj(proj[2][0] / proj[0][0]),
        },
        "uv_term_half_delta1_squared_D2B_gauge_monomial_native_loop_factor": {"hv": term(&hv)?, "cdr": term(&cdr)?, "orders": [-2, -1, 0]},
        "library_comparison": {
            "per_helicity_max_abs_dev_over_max_born_amplitude": {"B": per_hel[0], "DB": per_hel[1]},
            "projection_rel_dev_vs_BornProjections": lib_dev,
        },
        "route_a_closed_form": route_a,
        "route_c_finite_differences": fd_json,
        "controls": {
            "iterated_D_of_DB_equals_D2B_plus_DB": {"hv": cj(iterated[0]), "rel_dev_from_D2B": rel(iterated[0], proj[2][0], abs(proj[2][0]))},
            "yukawa_also_differentiated_D2B_plus_2DB": {"hv": cj(yukawa[0]), "rel_dev_from_D2B": rel(yukawa[0], proj[2][0], abs(proj[2][0]))},
            "rephased_external_states": {"projection_rel_dev": (0..=top).map(|q| rel(ph_proj[q], proj[2][q], scale)).collect::<Vec<_>>(),
                "per_helicity_D2B_over_B_max_rel_dev": ph_ratio},
            "explicit_su3_colour_sum_hv": {"value": cj(explicit), "rel_dev": rel(explicit, proj[2][0], scale)},
            "wrong_colour_gram": wrong_colour,
            "boost_beta_0p37": {"projection_rel_dev": (0..=top).map(|q| rel(boost[q], proj[2][q], scale)).collect::<Vec<_>>()},
            "dilatation_x7_D2B_over_B_hv_rel_dev": abs(ratio(&central) - ratio(&da)) / abs(ratio(&central)),
            "bose_beam_swap_D2B_max_dev": bose,
            "gauge_dependence": gauge,
        },
        "seconds": {"series_route_B": series_s, "library_comparison": library_s, "finite_differences": fd_s, "controls": controls_s},
        "born_scale_hv": born_scale,
    });
    Ok((report, proj[0], proj[1], proj[2]))
}

// ------------------------------------------------------------ D M¹_h (q q̄)

fn closed_top_masters(inv: [f64; 3]) -> Result<pp_tth::amplitude::ClosedTopScalars> {
    let point = ClosedTopPoint { s: Rational::try_from(inv[0])?, u: Rational::try_from(inv[1])?, h: Rational::try_from(inv[2])? };
    Ok(integrals::adaptive_closed_top_spectra(&point, inv)?)
}

/// W_k(λ) = λ^{d_k} w_k(inv/λ², μ²/(λm)²), d = (0, +1, −1): the closed-top
/// weights with internal mass λm at fixed physical currents J_k (Born,
/// triangle metric and momentum currents, whose 1/m and m-unit dot products
/// stay at the physical m). Native units, ε⁻²..ε².
fn heavy_weights(born: &QqBorn, mu2: f64, l: f64) -> Result<Vec<[C; 3]>> {
    let inv = born.closed_top_invariants.map(|x| x / (l * l));
    let mut b = born.clone();
    b.closed_top_invariants = inv;
    b.top_mass = 1.;
    let mu2t = mu2 / (born.top_mass * born.top_mass) / (l * l);
    let e = QqHeavyQuarkProjection::prepare(inv)?.evaluate(&b, &closed_top_masters(inv)?, mu2t, TopCoupling::Decoupled)?;
    Ok(e.bare_weights.iter().map(|w| [w[0], w[1] * l, w[2] / l]).collect())
}

/// D M¹_h = Σ_k (D W_k) J_k + W₀ D B, projected 2⟨B|·⟩ (HV), by finite
/// variation of the internal mass in the closed loop (5-point, Richardson).
fn heavy_mass_insertion(born: &QqBorn, mu2: f64, central: &[[C; 3]]) -> Result<(Vec<C>, Value)> {
    let t0 = Instant::now();
    let inv = born.closed_top_invariants;
    let threshold = inv.iter().filter(|x| **x > 4.).map(|x| (x / 4.).sqrt() - 1.).fold(f64::INFINITY, f64::min);
    let h = (threshold / 20.).min(1e-2);
    let w1 = heavy_weights(born, mu2, 1.)?;
    let mut unit_vs_physical = 0_f64;
    for (a, b) in w1.iter().zip(central) {
        for k in 0..3 {
            unit_vs_physical = unit_vs_physical.max(abs(a[k] - b[k]) / abs(b[k]).max(1e-300));
        }
    }
    let mut at = BTreeMap::new();
    for hh in [h, h / 2.] {
        for sgn in [-2., -1., 1., 2.] {
            at.insert(((sgn * hh) * 1e12).round() as i64, heavy_weights(born, mu2, 1. + sgn * hh)?);
        }
    }
    let get = |x: f64, n: usize, k: usize| at[&((x * 1e12).round() as i64)][n][k];
    let d = |hh: f64, n: usize, k: usize| (get(-2. * hh, n, k) - get(2. * hh, n, k) + (get(hh, n, k) - get(-hh, n, k)) * 8.) / (12. * hh);
    let mut trunc = vec![0_f64; 5];
    let dw: Vec<[C; 3]> = (0..5)
        .map(|n| {
            array::from_fn(|k| {
                let (a, b) = (d(h, n, k), d(h / 2., n, k));
                trunc[n] = trunc[n].max(abs(b - a));
                (b * 16. - a) / 15.
            })
        })
        .collect();
    // HV current projections 2⟨B|J_k⟩ and 2⟨B|DB⟩.
    let mut pj = [zero(); 3];
    let mut pdb = zero();
    for b in &born.helicities {
        let w = b.amplitude.conj() * 4.;
        pj[0] += w * b.amplitude;
        pj[1] += w * b.heavy_triangle_currents[0];
        pj[2] += w * b.heavy_triangle_currents[1];
        pdb += w * b.internal_mass_insertion;
    }
    let mut err = vec![0_f64; 5];
    let mut loop_part = vec![zero(); 5];
    let mut open_line = vec![zero(); 5];
    let total: Vec<C> = (0..5)
        .map(|n| {
            loop_part[n] = (0..3).fold(zero(), |s, k| s + dw[n][k] * pj[k]);
            open_line[n] = central[n][0] * pdb;
            err[n] = trunc[n] * (abs(pj[0]) + abs(pj[1]) + abs(pj[2]));
            loop_part[n] + open_line[n]
        })
        .collect();
    // Controls: the UV pole is mass independent (D W ε⁻¹ = 0); μ/m held fixed
    // (total scaling) instead of μ fixed gives D M¹_h + 2ε M¹_h.
    let pole_dw = dw[1].iter().map(|z| abs(*z)).fold(0., f64::max) / central[1].iter().map(|z| abs(*z)).fold(0., f64::max);
    let m1: Vec<C> = (0..5).map(|n| (0..3).fold(zero(), |s, k| s + central[n][k] * pj[k])).collect();
    Ok((
        total.clone(),
        json!({
            "method": "finite variation of the closed-loop internal mass lambda*m (fresh Feynman-parameter masters at inv/lambda^2, mu^2/(lambda m)^2), weights scaled by lambda^(0,1,-1); open-line W0 <B|DB> added; currents J_k fixed",
            "lambda_steps": [h, h / 2.], "lambda_distance_to_threshold": threshold,
            "unit_mass_weights_vs_physical_max_rel": unit_vs_physical,
            "D_M1h_hv_eps-2_to_2": total.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
            "loop_part": loop_part.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
            "open_line_part": open_line.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
            "stencil_truncation_abs": err,
            "M1h_hv_eps-2_to_2": m1.iter().map(|z| cj(*z)).collect::<Vec<_>>(),
            "control_DW_at_eps^-1_over_W_eps^-1": pole_dw,
            "control_mu_over_m_fixed_shift_2eps_M1h": (0..5).map(|n| cj(if n > 0 { m1[n - 1] * 2. } else { zero() })).collect::<Vec<_>>(),
            "seconds": t0.elapsed().as_secs_f64(),
        }),
    ))
}

// ------------------------------------------------------------ part 2 (q q̄ gauge M¹)

fn cvec(v: &Value) -> Result<C> {
    Ok(C::new(v[0].as_f64().ok_or("re")?, v[1].as_f64().ok_or("im")?))
}

fn gauge_one_loop(ev: &Event, d2b_hv: C, out_bb: [C; 3], out_bdb: [C; 3]) -> Result<Value> {
    let doc = ev.fixture.as_ref().ok_or("fixture")?;
    let ch = &doc["channels"]["qqbar"];
    let powers: Vec<i32> = serde_json::from_value(ch["epsilon_powers"].clone())?;
    let lpowers: Vec<i32> = serde_json::from_value(ch["light"]["epsilon_powers"].clone())?;
    let complete = ch["complete_through_epsilon_power"].as_i64().ok_or("complete")? as i32;
    let p = &ev.point;
    let mt = p.top_mass();
    let born = QqBorn::from_point(p)?;
    let bdb_lib = BornProjections::qqbar(&born);
    let t0 = Instant::now();
    let inv = born.closed_top_invariants;
    let masters = closed_top_masters(inv)?;
    let masters_s = t0.elapsed().as_secs_f64();
    let t0 = Instant::now();
    let heavy = QqHeavyQuarkProjection::prepare(inv)?.evaluate(&born, &masters, ev.mu2, TopCoupling::Decoupled)?;
    let heavy_s = t0.elapsed().as_secs_f64();
    let (dm1h, dm1h_report) = heavy_mass_insertion(&born, ev.mu2, &heavy.bare_weights)?;
    let n = powers.len();
    let bmax = born.helicities.iter().map(|h| abs(h.amplitude)).fold(0., f64::max);
    let uv0 = UvCounterterms::new(Channel::Qqbar, mt, ev.mu2, 0, TopCoupling::Decoupled)?;
    let ct_h = closed_top_counterterm(Channel::Qqbar, mt, ev.mu2, TopCoupling::Decoupled)?;
    let lt = 4. / 3. * 0.5 / (16. * PI * PI); // light UV pole per flavour
    let mut born_phase = 0_f64;
    let mut light_ct = 0_f64;
    let mut gauge_ct = 0_f64;
    let mut singlet_max = 0_f64;
    // Projections 2⟨B|·⟩ per ε order.
    let mut proj: BTreeMap<&str, Vec<C>> = BTreeMap::new();
    for k in ["gauge_bare", "gauge_ren", "heavy_bare", "heavy_ren", "light_bare", "fixture_bare_total", "A_bare"] {
        proj.insert(k, vec![zero(); n]);
    }
    let mut err_gauge = vec![0_f64; n];
    let mut err_full = vec![0_f64; n];
    let mut err_light5 = vec![0_f64; n];
    let mut err_heavy = vec![0_f64; n];
    let lerr: Vec<Option<f64>> = serde_json::from_value(ch["light"]["reported_abs_error"].clone())?;
    for h in ch["helicities"].as_array().ok_or("helicities")? {
        let hel: [i8; 4] = serde_json::from_value(h["helicities"].clone())?;
        let i = born.helicities.iter().position(|b| b.helicities == hel).ok_or("helicity")?;
        let b = &born.helicities[i];
        let hv = &heavy.helicities[i];
        born_phase = born_phase.max(abs(cvec(&h["born"][0])? - b.amplitude) / bmax);
        let w = b.amplitude.conj() * 4.;
        for (q, &pw) in powers.iter().enumerate() {
            let li = lpowers.iter().position(|x| *x == pw).ok_or("light power")?;
            let full = cvec(&h["bare"][q][0])?;
            let fren = cvec(&h["renormalized"][q][0])?;
            let lb = cvec(&h["light_bare"][li][0])?;
            let lr = cvec(&h["light_renormalized"][li][0])?;
            let hi = (pw + 2) as usize;
            let (hb, hr) = (hv.bare_amplitude[hi], hv.renormalized_amplitude[hi]);
            let gb = full - lb * N_LIGHT - hb;
            let gr = fren - lr * N_LIGHT - hr;
            singlet_max = singlet_max.max(abs(cvec(&h["bare"][q][1])?));
            // Audits: L_ren − L_bare = (4/3)T_F/ε ℓ B; gauge counterterm.
            let lwant = if pw == -1 { b.amplitude * lt } else { zero() };
            light_ct = light_ct.max(abs(lr - lb - lwant) / bmax);
            let gwant = b.amplitude * (uv0.born[hi] - ct_h[hi]) + b.internal_mass_insertion * uv0.mass_insertion[hi];
            gauge_ct = gauge_ct.max(abs(gr - gb - gwant) / bmax);
            for (k, v) in [("gauge_bare", gb), ("gauge_ren", gr), ("heavy_bare", hb), ("heavy_ren", hr), ("light_bare", lb), ("fixture_bare_total", full), ("A_bare", full - lb * N_LIGHT)] {
                proj.get_mut(k).ok_or("k")?[q] += w * v;
            }
            let e_fix = h["colour_master_abs_error"][q][0].as_f64().ok_or("missing full scalar error")?
                + h["colour_projection_roundoff_estimate"][q][0].as_f64().ok_or("missing full projection estimate")?
                + h["colour_numerator_roundoff_sensitivity"][q][0].as_f64().ok_or("missing full numerator sensitivity")?;
            let e_light = lerr.get(li).copied().flatten().ok_or("missing light master error")? * abs(b.amplitude) * N_LIGHT;
            err_gauge[q] += abs(w) * (e_fix + e_light + hv.master_amplitude_abs_error[hi]);
            err_full[q] += abs(w) * e_fix;
            err_light5[q] += abs(w) * e_light;
            err_heavy[q] += abs(w) * hv.master_amplitude_abs_error[hi];
        }
    }
    // IR poles of the renormalized n_l=0 amplitude (and n_l=5: no n_l in q q̄ poles).
    let poles0 = born_and_poles(Channel::Qqbar, p, ev.mu2, 0)?;
    let poles5 = born_and_poles(Channel::Qqbar, p, ev.mu2, 5)?;
    let ir0: [C; 2] = array::from_fn(|k| poles0.helicities.iter().fold(zero(), |s, h| s + h.interference.ir_poles[k]));
    let ir5: [C; 2] = array::from_fn(|k| poles5.helicities.iter().fold(zero(), |s, h| s + h.interference.ir_poles[k]));
    let gr = &proj["gauge_ren"];
    let bb = abs(out_bb[0]);
    let ir_dev: Vec<f64> = (0..2).map(|k| abs(gr[k] - ir0[k]) / (abs(ir0[k]) + 1e-300)).collect();
    let ir_err: Vec<f64> = (0..2).map(|k| err_gauge[k] / (abs(ir0[k]) + 1e-300)).collect();
    // UV assembly in HV with the inputs now known.
    let scheme = TwoLoopUvScheme::new(Channel::Qqbar, mt, ev.mu2)?;
    let last = complete.min(*powers.last().ok_or("powers")?);
    let mk = |v: &Vec<C>| Laurent::new(-2, v[..(last + 3) as usize].to_vec());
    let light_proj = Laurent::new(-2, proj["light_bare"].clone());
    let mut uv = UvProjection {
        born: Some(exact_laurent(&[out_bb[0]])),
        born_mass: Some(exact_laurent(&[out_bdb[0]])),
        born_second_mass: Some(exact_laurent(&[d2b_hv])),
        one_loop: [Some(mk(&proj["gauge_bare"])), Some(light_proj), Some(Laurent::new(-2, proj["heavy_bare"].clone()))],
        one_loop_mass: [None, None, None],
    };
    let assemble = |u: &UvProjection| -> Value {
        let out = scheme.addition(u, NATIVE_LOOP);
        Value::Array(
            MONOMIALS
                .iter()
                .filter(|m| matches!(m, Monomial::Gauge | Monomial::Heavy))
                .map(|&m| {
                    let a = out.iter().find(|x| x.monomial == m).expect("monomial");
                    json!({"monomial": a.label,
                        "terms": a.terms.iter().map(|t| json!({"kind": t.kind, "absent": t.absent,
                            "value_eps-4_to_0": t.value.as_ref().map(|v| lj(v, -4, 0)), "missing": t.missing})).collect::<Vec<_>>(),
                        "total": a.total.as_ref().map(|v| lj(v, -4, 0)), "missing": a.missing})
                })
                .collect(),
        )
    };
    let without_dm1h = assemble(&uv);
    uv.one_loop_mass[2] = Some(Laurent::new(-2, dm1h.clone()));
    let with = assemble(&uv);
    // Bound Σ_q |response| of the n_h and gauge totals to the gauge M¹ errors
    // (per ε order, independent), to the D M¹_h stencil truncation, and to M¹_h
    // (closed-top masters at 3e-12 relative are neglected).
    let bound = |slot: &dyn Fn(&mut UvProjection, Laurent), errs: &[f64], m: Monomial, kind: Kind| -> Vec<f64> {
        let mut out = vec![0_f64; 5];
        for (q, e) in errs.iter().enumerate() {
            let mut u = UvProjection::zeros();
            let mut v = vec![zero(); errs.len()];
            v[q] = c(*e);
            slot(&mut u, Laurent::new(-2, v));
            let r = scheme.addition(&u, NATIVE_LOOP);
            if let Some(t) = r.iter().find(|x| x.monomial == m).and_then(|x| x.term(kind).value.clone()) {
                for p in -4..=0 {
                    out[(p + 4) as usize] += t.at(p).map_or(f64::NAN, abs);
                }
            }
        }
        out
    };
    let ge: Vec<f64> = err_gauge[..(last + 3) as usize].to_vec();
    let dm_err: Vec<f64> = dm1h_report["stencil_truncation_abs"].as_array().ok_or("err")?.iter().map(|v| v.as_f64().unwrap_or(f64::NAN)).collect();
    let errors = json!({
        "n_h_one_loop_coupling_and_field_from_gauge_M1_error": bound(&|u, l| u.one_loop[0] = Some(l), &ge, Monomial::Heavy, Kind::OneLoopCouplingAndField),
        "gauge_one_loop_coupling_and_field_from_gauge_M1_error": bound(&|u, l| u.one_loop[0] = Some(l), &ge, Monomial::Gauge, Kind::OneLoopCouplingAndField),
        "n_h_one_loop_mass_insertion_from_D_M1h_truncation": bound(&|u, l| u.one_loop_mass[2] = Some(l), &dm_err, Monomial::Heavy, Kind::OneLoopMassInsertion),
        "orders": [-4, -3, -2, -1, 0],
        "note": "sum of |response| over orders, worst case; not a certified bound (inputs carry modelled errors)",
    });
    // Wrong-flavour control: feed A = bare − 5L (gauge + heavy) as the gauge input.
    let nh_cf = |u: &UvProjection| -> Option<Laurent> {
        scheme
            .addition(u, NATIVE_LOOP)
            .into_iter()
            .find(|x| x.monomial == Monomial::Heavy)
            .and_then(|x| x.term(Kind::OneLoopCouplingAndField).value.clone())
    };
    let good = nh_cf(&uv);
    uv.one_loop[0] = Some(mk(&proj["A_bare"]));
    let control = match (nh_cf(&uv), good) {
        (Some(x), Some(y)) => json!({"n_h_coupling_field_term_with_A_instead_of_gauge_minus_correct": lj(&x.add(&y.scale_real(-1.)), -4, 0),
            "correct": lj(&y, -4, 0)}),
        _ => Value::Null,
    };
    Ok(json!({
        "event": ev.name, "mu_squared": ev.mu2, "epsilon_powers": powers, "fixture_complete_through": complete,
        "definition": "gauge M1 = fixture bare (A + 5 L) - 5 light_bare - native closed-top M1_h (n_h=1, bare); HV four-dimensional helicities",
        "projections_2<B|.>_hv": proj.iter().map(|(k, v)| (k.to_string(), json!(v.iter().map(|z| cj(*z)).collect::<Vec<_>>()))).collect::<BTreeMap<_, _>>(),
        "gauge_bare_modelled_abs_error": err_gauge,
        "reference_errors": {"powers": powers, "full": err_full, "light5": err_light5,
            "heavy_parameter_quadrature": err_heavy, "heavy_scalar_powers": [-2,-1,0,1,2],
            "heavy_scalar_abs_error_by_order": masters.absolute_errors,
            "heavy_quadrature": "binary64, nested Gauss-Legendre 96 then 192,384,768,1536 until every scalar satisfies |fine-coarse| < 3e-12*(1+|fine|); master errors propagated to each helicity with the current weights",
            "heavy_precision_scope": "fixed binary64 reduction weights and external Born waves; scalar errors cover the nested integration comparison"},

        "audits": {
            "fixture_born_vs_native_QqBorn_max_abs_over_max": born_phase,
            "fixture_singlet_component_max_abs": singlet_max,
            "light_ren_minus_bare_vs_(4/3)T_F/eps_B_max_abs_over_max_born": light_ct,
            "gauge_ren_minus_bare_vs_UvCounterterms(n_l=0)-closed_top_max_abs_over_max_born": gauge_ct,
            "gauge_ren_ir_poles_vs_born_and_poles(n_l=0)_rel": ir_dev,
            "gauge_ren_ir_pole_modelled_error_rel": ir_err,
            "born_and_poles_n_l=0_vs_n_l=5_ir_rel": (0..2).map(|k| abs(ir0[k] - ir5[k]) / abs(ir0[k])).collect::<Vec<_>>(),
            "hv_born_db_vs_library": abs(out_bdb[0] - bdb_lib.hv_b_db.at(0).unwrap_or(zero())) / bb,
        },
        "uv_assembly_hv_native_loop_factor": with,
        "uv_assembly_hv_without_D_M1h": without_dm1h,
        "uv_assembly_error_responses": errors,
        "heavy_mass_insertion": dm1h_report,
        "wrong_flavour_control": control,
        "seconds": {"closed_top_masters": masters_s, "closed_top_projection": heavy_s},
    }))
}

fn main() -> Result<()> {
    let out = std::env::args().nth(1).ok_or("usage: native_campaign_mass_second_derivative OUT.json")?;
    let total = Instant::now();
    let mut report = BTreeMap::new();
    for ev in events()? {
        let mut e = BTreeMap::new();
        let mut keep = None;
        for ch in [Channel::Qqbar, Channel::Gg] {
            let t = Instant::now();
            let (r, bb, bdb, d2b) = second_derivative(ch, &ev)?;
            eprintln!("{} {:?}: D2B hv {:?} ({:.3}s)", ev.name, ch, d2b[0], t.elapsed().as_secs_f64());
            e.insert(format!("{ch:?}").to_lowercase(), r);
            if ch == Channel::Qqbar {
                keep = Some((bb, bdb, d2b));
            }
        }
        if ev.fixture.is_some() {
            let (bb, bdb, d2b) = keep.ok_or("qq")?;
            let t = Instant::now();
            let g = gauge_one_loop(&ev, d2b[0], bb, bdb)?;
            eprintln!("{} gauge M1 ({:.3}s)", ev.name, t.elapsed().as_secs_f64());
            e.insert("qqbar_gauge_one_loop".into(), g);
        }
        e.insert("top_mass".into(), json!(ev.point.top_mass()));
        e.insert("mu_squared".into(), json!(ev.mu2));
        e.insert("momenta".into(), json!(ev.point.momenta()));
        report.insert(ev.name.to_string(), json!(e));
    }
    report.insert("total_seconds".into(), json!(total.elapsed().as_secs_f64()));
    fs::write(&out, serde_json::to_string_pretty(&json!(report))?)?;
    Ok(())
}
