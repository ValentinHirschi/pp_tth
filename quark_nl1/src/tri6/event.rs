//! One event -> Laurent coefficients eps^-4 .. eps^0 with errors. Two runs with different paths, rules, reductions, eps values and rounding give the error;
//! if the result does not reach the requested accuracy in f64, both runs are repeated in double-double.
use crate::tri6::{closed::*, fast::*, four::*, fpx::*, graphs::*, numer::*, ordinary::*, real::*, red::NG, rules::*};
use std::time::Instant;
#[derive(Clone, Debug)]
pub struct Set { pub tol: f64, pub force: u8, pub a: [Opt; 2], pub b: [Opt; 2], /** ordinary integrals with 320 bits and other paths */ pub fine: bool }
fn opt(x: &str) -> Opt { let mut o = Opt::default(); for k in x.split_whitespace() { o.set(k); } o }
impl Default for Set { fn default() -> Self { Set { tol: 1e-9, force: 0, fine: false,
    a: [opt("ngl=10 ngy=11 n2=22"), opt("")],
    b: [opt("jit=1 alt=1 tilt=0.3 ngl=9 ngy=10 n2=20 frac=0.4 far=4.5 y0=0.017 mid=0.05,0.17,0.47,0.77,0.93"), opt("jit=1 alt=1 tilt=0.3 ngl=11 ngy=12 n2=24 frac=0.4 far=4.5 y0=0.017 mid=0.05,0.17,0.47,0.77,0.93")] } } }
/// index 0..2 graphs M, T, A (sum of both orientations), 3 their sum; orders eps^-2, eps^-1, eps^0: [re, im, error re, error im]
pub type Val = [[[f64; 4]; 3]; 4];
pub struct Out { pub v: Val, pub hp: [[C<6>; 3]; 4], pub level: u8, pub good: bool, pub notes: Vec<String>, pub rel: f64, pub pole: f64, pub tail: f64, pub first: Option<f64>, pub times: Vec<(&'static str, f64)>, pub nodes: usize, /** nodes and paths of the two runs */ pub runs: [String; 2], /** the two runs are not independent: a fault of the program, no other number type can repair it */ pub same: Option<String> }
struct One { /** quadrature nodes, path, ordinary integrals */ name: [String; 3], /** the part of e^0 that comes from the quadrature */ rem: [C<6>; NG], v: [[C<6>; 3]; NG], fl: [[f64; 3]; NG], pole: [f64; NG], tail: f64, nodes: usize }
fn one<R: Real>(geo: &Geo<8>, nums: &[Num], pt: &Parts, k: &Kexp, o: &Opt) -> One {
    evaluate_node_set::<R>(geo,nums,pt,k,o,1e-15)
}
fn evaluate_node_set<R: Real>(geo:&Geo<8>, nums:&[Num], pt:&Parts, k:&Kexp, o:&Opt, closed_round:f64)->One {
    let cl = pt.eval(k); let fa = Fast::<R>::make(geo, nums, k, &pt.lam, o.clone()); let (r, d) = fa.run(); let u = 4.0 * 10f64.powf(-R::DIGITS); let name = [o.nodes(), o.path(), k.name.clone()]; let rem: [C<6>; NG] = std::array::from_fn(|f| r[f].to_hp()); let mut v = cl.lau; let mut fl = [[0.0; 3]; NG]; let mut pole = [0.0; NG]; let ab = |x: &C<6>| { let (a, b) = x.to_f64(); a.hypot(b) };
    for f in 0..NG { v[f][2] += r[f].to_hp(); let mut p = (0.0, 0.0); let mut s = 0.0; for ((_, _, w), (_, i)) in fa.ru.y.iter().zip(&d) { let w = w.to_f64(); p.0 += w * i.po[f].0; p.1 += w * i.po[f].1; s += w.abs() * i.size[f]; } pole[f] = f64::hypot(p.0, p.1);
        for q in 0..3 { fl[f][q] = closed_round * (ab(&cl.a[f][q]) + ab(&cl.u[f][q])); } fl[f][2] += u * s; }
    One { name, rem, v, fl, pole, tail: d.iter().map(|x| x.1.tail).fold(0.0, f64::max), nodes: d.iter().map(|x| x.1.nodes).sum() }
}
/// The error is the difference of the two runs, so it means something only if they are different: other nodes, another path, other ordinary integrals, and not the
/// same digits. Two honest runs in f64 may agree in one number by accident, not in all six
fn same_run(a: &One, b: &One) -> Option<String> {
    let mut m = vec![]; for (i, n) in ["quadrature nodes", "path", "ordinary integrals"].iter().enumerate() { if a.name[i] == b.name[i] { m.push(format!("same {n}")); } }
    let eq = |x: &C<6>, y: &C<6>| (x.re - y.re).is_zero() && (x.im - y.im).is_zero(); if (0..NG).all(|f| eq(&a.rem[f], &b.rem[f])) { m.push("equal digits of the quadrature in all graphs".into()); } if (0..NG).all(|f| eq(&a.v[f][2], &b.v[f][2])) { m.push("equal digits at e^0 in all graphs".into()); }
    if m.is_empty() { None } else { Some(format!("the two runs that make the error are not independent: {}", m.join(", "))) }
}
fn names(a: &One, b: &One) -> [String; 2] { [a.name.join(" ; "), b.name.join(" ; ")] }
/// values and errors of two runs
fn judge(a: &One, b: &One, nn: &Hp, ns: f64, tol: f64) -> (Val, [[C<6>; 3]; 4], f64, f64, f64, Vec<String>) {
    assess(a,b,nn,ns,tol,1e-16,1e-9)
}
fn assess(a:&One,b:&One,nn:&Hp,ns:f64,tol:f64,round:f64,tail_tol:f64)->(Val, [[C<6>; 3]; 4], f64, f64, f64, Vec<String>) {
    let mut v: Val = [[[0.0; 4]; 3]; 4]; let mut hp = [[C::<6>::ZERO; 3]; 4]; let mut big = [0f64; 3];
        // error = 10 x difference (larger of the two components); a graph takes at least 0.3 of the largest difference among the graphs, because two runs can agree by accident
        for q in 0..3 { let get = |o: &One, f: usize| if f < 3 { o.v[f][q] } else { o.v[0][q] + o.v[1][q] + o.v[2][q] }; let d: Vec<f64> = (0..4).map(|f| { let d = (get(a, f) - get(b, f)).scale(nn).to_f64(); d.0.abs().max(d.1.abs()) }).collect(); let sd = d[0].max(d[1]).max(d[2]); let mut se = 0f64;
            for f in 0..4 { let x = get(a, f).scale(nn); let w = x.to_f64(); hp[f][q] = x; let e = if f < 3 { let mut e = ns * (a.fl[f][q] + b.fl[f][q]); if q == 2 { e += 10.0 * ns * (a.pole[f] + b.pole[f]); } se += e; 10.0 * d[f].max(0.3 * sd) + e } else { 10.0 * d[3].max(sd) + se }; let e = if d.iter().any(|x| x.is_nan()) { f64::NAN } else { e }; v[f][q] = [w.0, w.1, e, e]; if f == 3 { big[q] = w.0.hypot(w.1); } } }
        for g in v.iter_mut() { for q in 0..3 { for i in 2..4 { g[q][i] += round * big[q]; } } }
        // a coefficient that vanishes by itself (imaginary part of eps^-2, eps^-2 of M) is judged by the size of the group
        let rel = (0..3).map(|q| v[3][q][2] / big[q]).fold(0.0, |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b) }); let pole = (0..NG).map(|f| (a.pole[f] + b.pole[f]) * ns / big[2]).fold(0.0, |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b) }); let tail = a.tail.max(b.tail); let mut notes = vec![];
        if !(rel <= tol) { notes.push(format!("error estimate {:.1e} of the group modulus is above the requested {:.1e}", rel, tol)); } if !(pole <= tol) { notes.push(format!("left-over 1/eps pole {:.1e}", pole)); } if !(tail <= tail_tol) { notes.push(format!("divergent powers of the tail cancel only to {:.1e}", tail)); }
    (v, hp, rel, pole, tail, notes)
}
pub fn compute(ev: &Event, set: &Set) -> Out {
    let t0 = Instant::now(); let mut times = vec![]; let mut last = 0.0; let mut lap = |n: &'static str, times: &mut Vec<(&'static str, f64)>| { let t = t0.elapsed().as_secs_f64(); times.push((n, t - last)); last = t; };
    let (kin, _) = use_event(ev); let tp = tops(&kin); let nums: Vec<Num> = tp.iter().map(|t| numerators(ev, &kin, t, &Light::E4)).collect(); let geo = geometry::<8>(ev); lap("numerators", &mut times);
    let pt = parts(ev, &nums, &tp); lap("closed parts", &mut times); let nn = norm(ev, Ctx::<6>::get()).mul_u64(3); let ns = nn.to_f64(); let mut first = None; let mut nodes = 0;
    for level in set.force..2 {
        let l = level as usize; let (ka, kb) = if level == 0 { (kexp_fr::<3>(&geo, 0.0, 50, 0.35, 100_000, 6), kexp_fr::<3>(&geo, 0.3, 48, 0.33, 170_000, 6)) } else if set.fine { (kexp_fr::<5>(&geo, 0.15, 100, 0.35, 10_000_000, 6), kexp_fr::<5>(&geo, 0.4, 96, 0.33, 17_000_000, 6)) } else { (kexp_fr::<4>(&geo, 0.0, 80, 0.35, 1_000_000, 6), kexp_fr::<4>(&geo, 0.3, 76, 0.33, 1_700_000, 6)) }; lap("ordinary integrals", &mut times);
        let (a, b) = if level == 0 { (one::<f64>(&geo, &nums, &pt, &ka, &set.a[l]), one::<f64>(&geo, &nums, &pt, &kb, &set.b[l])) } else { (one::<Dd>(&geo, &nums, &pt, &ka, &set.a[l]), one::<Dd>(&geo, &nums, &pt, &kb, &set.b[l])) }; lap(if level == 0 { "two runs f64" } else { "two runs double-double" }, &mut times); nodes += a.nodes + b.nodes;
        let (v, hp, rel, pole, tail, mut notes) = judge(&a, &b, &nn, ns, set.tol); let same = same_run(&a, &b); notes.extend(same.clone());
        let good = notes.is_empty(); if good || level == 1 || same.is_some() { return Out { v, hp, level, good, notes, rel, pole, tail, first, times, nodes, runs: names(&a, &b), same }; } first = Some(rel);
    }
    unreachable!()
}

/// None for a physical event q qbar -> t tbar H, otherwise the reason
pub fn unphysical(ev: &Event) -> Option<String> { let r = |x: &crate::tri6::exact::Q| Hp::from_rat(x); let mh: f64 = r(&higgs()).to_f64().sqrt(); if r(&ev.s).to_f64() <= (2.0 + mh).powi(2) { return Some("s is below the production threshold".into()); }
    let e = |i: usize| { let g = &ev.gram[2 + i]; (r(&g[0]) + r(&g[1])).to_f64() }; if e(0) <= 0.0 || e(1) <= 0.0 { return Some("a top has negative energy".into()); } let h = (r(&ev.gram[0][1]) - r(&ev.gram[2][0]) - r(&ev.gram[2][1]) - r(&ev.gram[3][0]) - r(&ev.gram[3][1]) + r(&ev.gram[0][1])).to_f64(); if h <= 0.0 { return Some("the Higgs has negative energy".into()); }
    let m: Vec<Vec<Hp>> = ev.gram.iter().map(|x| x.iter().map(r).collect()).collect(); if crate::tri6::lin::det_only(&m).to_f64() >= 0.0 { return Some("the Gram determinant has the wrong sign".into()); } None }
/// nodes and paths of the two 192-bit runs without a requested number of digits
pub const NODES_192: (&str, &str) = ("ngl=14 ngy=16 n2=34 ny=9 nt=52 ninf=72", "jit=1 alt=1 tilt=0.3 ngl=13 ngy=15 n2=31 ny=9 nt=50 ninf=68 frac=0.4 far=4.5 y0=0.017 mid=0.05,0.17,0.47,0.77,0.93");
/// the same with about twice the nodes, for the neighbourhood of edges where the coefficients have poles in small Gram determinants that cancel in the sum
pub const NODES_192_MORE: (&str, &str) = ("ngl=20 ngy=30 n2=60 ny=12 nt=70 ninf=95", "jit=1 alt=1 tilt=0.3 ngl=19 ngy=28 n2=56 ny=12 nt=68 ninf=90 frac=0.4 far=4.5 y0=0.017 mid=0.05,0.17,0.47,0.77,0.93");
/// nodes and paths of a third, finer family for 256 bits and more
pub const NODES_256: (&str, &str) = ("tilt=0.2 ngl=18 ngy=25 n2=48 ny=11 frac=0.36 nt=66 ninf=90 far=5.5 y0=0.013 mid=0.04,0.15,0.42,0.72,0.91", "jit=1 alt=1 tilt=0.35 ngl=17 ngy=23 n2=45 ny=11 nt=63 ninf=86 frac=0.39 far=4.7 y0=0.016 mid=0.052,0.175,0.46,0.76,0.925");
/// 192 bits with the first set of nodes, and with the second one if the tolerance is not reached
pub fn compute_192_chain(ev: &Event, tol: f64) -> Out { let (a, b) = (NODES_192, NODES_192_MORE); let x = compute_192(ev, tol, a); if x.good || x.same.is_some() { return x; } let r = x.rel; let mut y = compute_192(ev, tol, b); y.first = Some(r); y }
/// last stage: both runs with 192-bit numbers. Used only when double-double does not reach the tolerance
pub fn compute_192(ev: &Event, tol: f64, s: (&str, &str)) -> Out { runs::<3>(ev, tol, s, (0.0, 0.3)) }
/// two runs with W words of 64 bits; `ph`: the paths of the ordinary integrals
fn runs<const W: usize>(ev: &Event, tol: f64, (sa, sb): (&str, &str), ph: (f64, f64)) -> Out {
    let t0 = Instant::now(); let (kin, _) = use_event(ev); let tp = tops(&kin); let nums: Vec<Num> = tp.iter().map(|t| numerators(ev, &kin, t, &Light::E4)).collect(); let geo = geometry::<8>(ev); let pt = parts(ev, &nums, &tp); let nn = norm(ev, Ctx::<6>::get()).mul_u64(3); let ns = nn.to_f64(); let (sa, sb) = (opt(sa), opt(sb));
    let (ka, kb) = (kexp_fr::<6>(&geo, ph.0, 120, 0.35, 100_000_000, 6), kexp_fr::<6>(&geo, ph.1, 115, 0.33, 170_000_000, 6)); let (a, b) = (one::<Fp<W>>(&geo, &nums, &pt, &ka, &sa), one::<Fp<W>>(&geo, &nums, &pt, &kb, &sb));
    let (v, hp, rel, pole, tail, mut notes) = judge(&a, &b, &nn, ns, tol); let same = same_run(&a, &b); notes.extend(same.clone()); Out { runs: names(&a, &b), same, v, hp, level: W as u8 - 1, good: notes.is_empty(), notes, rel, pole, tail, first: None, times: vec![(if W == 3 { "two runs 192 bit" } else { "two runs 256 bit" }, t0.elapsed().as_secs_f64())], nodes: a.nodes + b.nodes }
}

#[path="digits.rs"]
pub mod digits;
