//! The fast setting: 128-bit numbers, one shared set of one-loop integrals, six nodes in e for the dressed graphs. Errors come from a second path,
//! which for the dressed graphs also gets inputs with another last bit.
pub mod numerators;
pub mod pool;
use crate::exred::assemble::{add_coeffs, global, light};
use crate::exred::exact::{Coeffs, Poly, Q};
use crate::exred::graphs::{boxed, graphs, numerator, parse_event, use_event, Light, Tr, FAMN};
use crate::exred::group::{families, s_lead, s_series, tops, value};
use crate::exred::result::{exact_part, graphs_values, read_table, sums};
use crate::parts::{is_zero, no_rest, Row, Rows, Times};
use pool::Pool;
use std::collections::BTreeMap;

/// text of `digits` digits whose error covers its own rounding
const DG: usize = 25;
fn xf<const N: usize>(a: &crate::lower::fl::Fl<N>) -> crate::exred::fl::Fl<N> { crate::exred::fl::Fl { m: a.m, e: a.e, neg: a.neg } }
fn xc<const N: usize>(a: &crate::lower::fl::Cx<N>) -> crate::exred::fl::Cx<N> { crate::exred::fl::Cx { re: xf(&a.re), im: xf(&a.im) } }
const M: usize = 6;
/// exact part of all undressed groups and of the lower orders
pub struct Und { pub kin: crate::exred::exact::Kin, pub e: crate::exred::result::Exact, pub sum11: Coeffs, pub low: crate::lower::lower::Exact, pub pool: Pool, m_light: Vec<(u8, usize)>, m_low: Vec<Vec<(u8, usize)>> }
fn prepare_und(line:&str,tm:&mut Times,exact:bool)->Und {
    let mut t = tm.now(); let (k, p) = use_event(&parse_event(line)); let e = exact_part(&k, &p); tm.lap("q36+mixed8 exact", &mut t);
    let gs = graphs(&k); let mut tr = Tr::new(true); let nu: Vec<_> = gs.iter().map(|g| numerator(&mut tr, g, &Light::E4, &k)).collect();
    let mut fams = families(&k, &p); let mut sum = Coeffs::new();
    for fi in 0..3 { let mut n = Poly::default(); for (g, x) in gs.iter().zip(&nu) { if g.fam == fi { n.add(&boxed(g, x, &k).to_poly().scale(&g.colour)); } } add_coeffs(&mut sum, &global(FAMN[fi], &fams[fi].reduce(&n))); } tm.lap("q11 exact", &mut t);
    use crate::lower::{event::Ev, lower::NPROP, red::{vdot, vlin}}; use crate::lower_float::graphs::Gen;
    let ev = Ev::parse(line);
    let ex = Lines::new(&ev); let (born, dborn, terms) = if exact {
        let low = crate::lower::lower::exact(&ev, &|_| {});
        tm.lap("lower exact reduction", &mut t);
        (low.born, low.dborn, low.terms)
    } else {
    let mut g = Gen::new(&crate::lower_float::event::Ev::new(&ev)); for i in 0..6 {assert!(ex.0[i].iter().zip(&g.fams[i].l).all(|(a, b)| a.name == b.name));} let (born, dborn) = g.born(); let (born, dborn) = (born.rat(), dborn.rat()); tm.lap("lower preparation", &mut t); let ts = g.all(); tm.lap("lower traces", &mut t);
    let terms = ts.iter().map(|x| (x.name.clone(), x.class, x.fam, crate::lower_float::co(&g.fams[x.fam].cancel(x.top, &x.num)))).collect(); tm.lap("lower reduction", &mut t);
        (born, dborn, terms)
    };
    let mut pool = Pool::default(); let two = |x: u8| (0..8usize).filter(move |i| x >> i & 1 == 1).collect::<Vec<_>>();
    let tops = tops(); let m_light = (1u8..64).filter(|m| tops.iter().any(|t| m & t == *m)).map(|m| (m, pool.find(&crate::exred::flow::smat(&k, &two(m))))).collect();
    let m_low = (0..6).map(|i| { let l = &ex.0[i][..NPROP[i]];  (1u8..1 << NPROP[i]).map(|m| { let ix = two(m); let s: Vec<Vec<Q>> = ix.iter().map(|&i| ix.iter().map(|&j| { let d = vlin(&l[i].r, 1, &l[j].r, -1); &(&l[i].m2 + &l[j].m2) - &vdot(&ev.sq, &d, &d) }).collect()).collect(); (m, pool.find(&s)) }).collect() }).collect();
    let low = crate::lower::lower::Exact { ev, born, dborn, terms, topo: vec![] }; tm.lap("list of integrals", &mut t);
    Und { kin: k, e, sum11: sum, low, pool, m_light, m_low }
}
type Vals<const N: usize> = (Vec<(&'static str, [crate::exred::fl::Cx<N>; 5])>, crate::lower::lower::Out<N>, [[crate::lower::fl::Cx<N>; 2]; 2]);
fn values<const N: usize>(u: &Und, j: &[crate::lower::fl::Ser<N, M>], cx: &crate::exred::fl::Ctx<N>, cl: &crate::lower::fl::Ctx<N>, tab: &[(String, Q, BTreeMap<crate::exred::twoloop::Ix, crate::exred::recon::Rf>)]) -> Vals<N> {
    let mut jl: BTreeMap<u8, crate::exred::flow::S8<N>> = BTreeMap::new(); for (m, i) in &u.m_light { let mut s = crate::exred::flow::S8::ZERO; for o in 0..M - 1 { s.c[o] = xc(&j[*i].c[o]); } jl.insert(*m, s); }
    let v = sums(&graphs_values(cx, &u.e, &jl, tab)); assert!(v[1].0 == "q36:NL1" && v[2].0 == "mixed8:ROSTER"); let (x, _) = s_series(&u.sum11, &jl); let li = light(cx, crate::exred::exact::q_to_fl::<N>(&u.kin.s)); let y = value(cx, &u.kin.s, &li, &x); let z = crate::exred::fl::Cx::ZERO; let lead = value(cx, &u.kin.s, &li, &[s_lead(&u.sum11, &jl), z, z])[0];
    let ma: crate::lower::lower::Mas<N> = u.m_low.iter().map(|f| f.iter().map(|(m, i)| { let mut s = crate::lower::flow::S9::ZERO; for o in 0..M - 1 { s.c[o] = j[*i].c[o]; } (*m, s) }).collect()).collect();
    let o = crate::lower::lower::assemble(cl, &u.low, &ma, Default::default()); let mut d = [[crate::lower::fl::Cx::ZERO; 2]; 2]; // graphs d: [e^-1, e^0] ; [without, with] the Higgs on an outer leg does not matter here
    for (_, c, fi, co) in &u.low.terms { if *c == 'd' { let x = crate::lower::lower::combine(co, &ma[*fi]); d[0][0] += x.at(-1); d[0][1] += x.at(0); } }
    (vec![("q36", v[1].1), ("mixed8", v[2].1), ("q11", [z, lead, y[0], y[1], y[2]])], o, d)
}
/// The error is ten times the difference of the two paths, and at least three times that of the other component at the same order (as for triangle6: 0.3 of the
/// largest difference). Two paths can agree in one number by accident: the terms of a group
/// can cancel by ten digits, and then the true deviation can be more than ten times the difference of the two paths.
const TEN: i64 = 10; const THREE: i64 = 3;
/// q36, mixed8, q11, lower orders and closed poles of triangle6
pub fn undressed<const N: usize>(line: &str, tm: &mut Times) -> Rows {
    undressed_rows::<N>(line,tm,DG,false)
}

/// Exact traces and shared pool. Widths instantiated here for release optimisation.
pub fn requested_undressed(line:&str,tm:&mut Times,words:usize,digits:usize)->Rows {
    match words {
        2 => undressed_rows::<2>(line,tm,digits,true),
        3 => undressed_rows::<3>(line,tm,digits,true),
        4 => undressed_rows::<4>(line,tm,digits,true),
        6 => undressed_rows::<6>(line,tm,digits,true),
        8 => undressed_rows::<8>(line,tm,digits,true),
        _ => unreachable!()
    }
}
fn undressed_rows<const N:usize>(line:&str,tm:&mut Times,digits:usize,exact:bool)->Rows {
    use crate::lower::fl::{Ctx, Cx, Fl}; use crate::lower::exact::{q, qi, q_to_fl};
    let u = prepare_und(line, tm,exact); let mut t = tm.now(); let cx = crate::exred::fl::Ctx::<N>::new(); let cl = Ctx::<N>::new(); let tab = read_table(); tm.lap("undressed constants", &mut t);
    let shake = |s: u64| { crate::exred::exact::jitter(s); crate::lower::exact::jitter(s >> 1); }; shake(0); // the second path gets inputs with another last bit
    let ja = pool::run::<N, M>(&cl, &u.pool.t, false); tm.lap("undressed integrals", &mut t); let a = values(&u, &ja, &cx, &cl, &tab); shake(0x9E3779B97F4A7C15); let jb = pool::run::<N, M>(&cl, &u.pool.t, true); tm.lap("undressed integrals (other path)", &mut t);
    let b = values(&u, &jb, &cx, &cl, &tab); shake(0); let mut o = Rows::new(); let rnd = -(56 * N as i64);
    for ((n, x), (_, y)) in a.0.iter().zip(&b.0) {
        let mag = x.iter().map(|z| z.mag()).max().unwrap(); let floor = crate::exred::fl::Fl::<N>::one().shl(mag + rnd); let mut v = vec![]; let mut rest = vec![no_rest(); 5];
        for i in 0..5 { let di = [(x[i].re - y[i].re).abs(), (x[i].im - y[i].im).abs()]; let mut f = |u: crate::exred::fl::Fl<N>, part: usize| -> (String, String) { let (p, q) = (di[part].mul_i(TEN), di[1 - part].mul_i(THREE)); let er = (if p.lt(&q) { q } else { p }) + floor + u.abs() * crate::exred::fl::Fl::pow10(1 - digits as i64);
                if is_zero(n, i as i32 - 4, part) { rest[i][part] = u.sci(if exact {digits} else {6}); rest[i][part + 2] = er.sci(if exact {10} else {3}); return ("0".into(), "0".into()); } (u.sci(digits), er.sci(if exact {10} else {3})) };
            let ((r, er), (m, em)) = (f(x[i].re, 0), f(x[i].im, 1)); v.push([r, m, er, em]); }
        o.insert(n.to_string(), v); o.insert(format!("rest {n}"), rest);
    }
    // lower orders
    let mut hrest = vec![no_rest(); 4]; let mut grest = hrest.clone(); let ev = &u.low.ev; let mt2: Fl<N> = { let m = crate::masses::mt_inv(); q_to_fl(&(&q(m.0, m.1) * &q(m.0, m.1))) }; let lf = (cl.pi * cl.pi).shl(4).recip();
    let row = |x: Cx<N>, y: Cx<N>, extra: Fl<N>, big: Fl<N>| -> Row { let (dr, di) = ((x.re - y.re).abs(), (x.im - y.im).abs()); let er = |a: Fl<N>, d: Fl<N>, other: Fl<N>| { let (p, q) = (d.mul_i(TEN), other.mul_i(THREE)); (if p.lt(&q) { q } else { p }) + big.shl(rnd) + extra + a.abs() * Fl::pow10(1 - digits as i64) }; [x.re.sci(digits), x.im.sci(digits), er(x.re, dr, di).sci(if exact {10} else {3}), er(x.im, di, dr).sci(if exact {10} else {3})] };
    for (k, n, lo, hi, f) in [("born_2BB", "N", 0, 0, mt2), ("born_2BDB", "N'", 0, 0, mt2), ("G", "G", -2, 1, mt2 * lf), ("H", "H", -2, 1, mt2 * lf)] {
        let (x, y) = (&a.1.v[k], &b.1.v[k]); let big = (lo..=hi).map(|i| x.at(i).abs()).fold(Fl::ZERO, |m, z| if m.lt(&z) { z } else { m }) * f;
        o.insert(n.into(), (lo..=hi).map(|i| { let mut r = row(x.at(i).scale(f), y.at(i).scale(f), Fl::ZERO, big); if lo == 0 { assert!(x.at(i).im.is_zero()); r[1] = "0".into(); r[3] = "0".into(); }
            if n == "H" && i == -2 { hrest[0] = r; r = std::array::from_fn(|_| "0".into()); } if n == "G" && i == -2 { for c in [1, 3] { grest[0][c] = std::mem::take(&mut r[c]); r[c] = "0".into(); } } /* zero by proof */ r }).collect()); }
    o.insert("rest H".into(), hrest); o.insert("rest G".into(), grest);
    // closed poles of triangle6, see `lower`
    let sides: Vec<Q> = u.e.born.iter().map(|b| &(b * &qi(4)) / &(&ev.s * &ev.s)).collect(); let whole = q_to_fl::<N>(&(&sides[0] + &sides[1])); assert!(((whole - a.1.v["born_2BB"].at(0).re) / whole).abs().lt(&Fl::one().shl(rnd + 8)), "the two calculations of the tree differ");
    let ac = q_to_fl::<N>(&q(2, 3)) * lf; let w = mt2 * lf * ac; let sb = whole * q_to_fl::<N>(&q(3, 4)) * w;
    let f = |d: &[[Cx<N>; 2]; 2]| (d[0][0].scale(w).shl(-1), d[0][1].scale(w) + Cx::real(sb)); let ((x2, x1), (y2, y1)) = (f(&a.2), f(&b.2)); let zero: Row = std::array::from_fn(|_| "0".into()); let big = x1.abs();
    o.insert("TRI6".into(), vec![zero.clone(), zero, row(x2, y2, Fl::ZERO, big), row(x1, y1, Fl::ZERO, big)]); tm.lap("undressed assembly", &mut t); o
}

/// setting of the dressed part: nodes +-h, +-2h, .. of e^3 F(e), which is regular, because no graph has a pole above e^-3
#[derive(Clone, Copy, Debug)]
pub struct Set { pub log2h: u32, pub nodes: usize, /** the series are cut at 2^-bits */ pub bits: f64, /** the second path also gets inputs with another last bit */ pub jitter: bool }
/// Rounding that both paths have in common, because the coefficients of the expansion at large eta are the same for both: the reducible pairs of massless lines
/// divide a difference by e, so log2(1/h) bits are lost. Measured: 7 to 8 bits below log2(1/h). Taken here: 4 bits above.
const NOISE: f64 = 4.0;
pub fn dressed_fast<const N: usize>(line: &str, st: &Set, tm: &mut Times) -> Result<Rows, String> {
    use crate::dressed::{amf::*, api::*, engine::*, fpx::{Ctx, Fp, C}, freeze::members, numer::q};
    let kin = crate::dressed::event::event(&format!("{line}\n"))?; let mut t = tm.now(); let ctx = Ctx::<N>::new(); assert!(st.nodes % 2 == 0 && st.nodes >= 4);
    let es = EpsSet { h: Q::from((1i64, 1i64 << st.log2h)), n: st.nodes }.nodes(); let h = (-(st.log2h as f64)).exp2();
    // the gamma functions are common to both paths: computed with 256 bits and then cut
    let c4 = Ctx::<4>::new(); let consts: Vec<(Fp<N>, [Fp<N>; 4])> = es.iter().map(|e| { let pre = prefactor(&c4, &kin.inv[0], e, 1); let hd = &q(2) - e; let am = e - &q(1); // d/2 and alpha - 2
        let mut g = [c4.gamma(&Fp::from_rat(&(&am - &hd))).div(&c4.gamma(&Fp::from_rat(&am))); 4]; for k in 0..3 { let a = &am + &q(k as i64); g[k + 1] = g[k] * Fp::from_rat(&(&(&a - &hd) / &a)); } (crate::real::cut(&crate::real::R(pre)), g.map(|x| crate::real::cut(&crate::real::R(x)))) }).collect(); tm.lap("dressed constants", &mut t);
    let mut rests: BTreeMap<&str, (C<N>, [f64; 2])> = ROLES.iter().map(|r| (*r, (C::ZERO, [0.0; 2]))).collect();
    let mut sums: BTreeMap<&str, (Vec<C<N>>, Vec<[f64; 2]>)> = ROLES.iter().map(|r| (*r, (vec![C::ZERO; 4], vec![[0f64; 2]; 4]))).collect(); let grow = 5.0 + 2.0 * kin.inv[0].to_f64().ln();
    let kf = crate::dressed_float::kin(&kin); let mut mk = numerators::Make::new(&kin, &kf);
    for names in FAMILIES {
        let mut fam = None; let ps: Vec<numerators::P> = names.iter().map(|g| { let p = mk.graph(g, &mut fam); tm.lap(if g.starts_with("TS") { "numerators topside" } else if g.starts_with('F') { "numerators topline" } else { "numerators two-gluon" }, &mut t); p }).collect(); let (fam, fame, ..) = fam.ok_or("family")?;
        let sys = System::new(&fame, &ps.iter().map(|p| p.s0).collect::<Vec<_>>()); tm.lap("dressed systems", &mut t);
        let mut vals: Vec<Vec<C<N>>> = vec![]; let mut other = vec![]; let mut size = vec![0f64; ps.len()]; // sum of the absolute terms of e^3 F: the reduction cancels near a vanishing Gram determinant
        for (ie, eps) in es.iter().enumerate() {
            let d = &q(4) - &(&q(2) * eps); let df = crate::real::R::from(&d); let co: Vec<_> = ps.iter().map(|p| (fam.reduce(&numerators::at_d(&p.metric, &df), &df, p.s0), fam.reduce(&numerators::at_d(&p.ward, &df), &df, p.s_long))).collect(); tm.lap("dressed reduction", &mut t);
            let mut fl = Flow::new(&ctx, &sys, &d, &(&q(1) + eps)); fl.t = consts[ie].1; fl.bits = st.bits; let mut out = vec![fl.run(&PathOpt::default())]; if ie == 0 { if st.jitter { fl.jitter(); } out.push(fl.run(&PathOpt { start: 2.7, ratio: 0.55, phi: 0.3, end: 0.42, detour: None })); } tm.lap("dressed integrals", &mut t);
            for (io, v) in out.iter().enumerate() { let r: Vec<C<N>> = ps.iter().zip(&co).enumerate().map(|(ip, (p, (cm, cw)))| { let mut r = C::<N>::ZERO; let mut tot = 0f64; let mut add = |x: C<N>| { tot += x.norm2().to_f64().sqrt(); r += x; }; for ((s, m), x) in cm { assert!(*m <= 0 && (-*m as usize) < LEV - 1, "shift outside the computed levels"); add(v.lev[(-m) as usize][sys.index[*s as usize]][0].scale(&crate::real::cut(x))); } for ((s, m), x) in cw { let i = sys.index[*s as usize]; let w = if *m == 0 { v.up[i] } else { v.lev[(-m - 1) as usize][i][0] }; add(w.scale(&crate::real::cut(x))); }
                    let f = if p.sign == 1 { consts[ie].0 } else { -consts[ie].0 }; size[ip] = size[ip].max(tot * f.to_f64().abs() * (es[ie].to_f64().abs()).powi(3)); r.scale(&f) }).collect(); if io == 0 { vals.push(r); } else { other = r; } }
            tm.lap("dressed sums", &mut t);
        }
        for (g, p) in ps.iter().enumerate() {
            let v: Vec<C<N>> = vals.iter().zip(&es).map(|(x, e)| x[g].scale(&Fp::from_rat(e).recip())).collect(); let c = laurent(&es, &v, 4); let df = vals[0][g] - other[g]; // laurent multiplies by e^4
            let n = |i: usize| c[i].norm2().sqrt().to_f64(); let big = (0..4).map(n).fold(0.0, f64::max); let gr = if n(2) > 1e-6 * big { (n(3) / n(2)).max(grow) } else { grow }; let k = st.nodes as i32; let cut = 100.0 * h.powi(k - 2) * big * gr.powi(k - 2);
            let role = ROLES.iter().find(|r| members(r).contains(&names[g])).ok_or("role")?; let (s, e) = sums.get_mut(role).unwrap(); let (cf, ca): (Fp<N>, f64) = (crate::real::cut(&p.colour), p.colour.to_f64().abs()); let rn = (NOISE + st.log2h as f64 - 64.0 * N as f64).exp2() * big.max(size[g]); // rounding of the values, carried through the interpolation
            // rest at e^-4, not used in any number: the value at e = 0 of the polynomial through e^4 F. Error: second path, next term of the expansion, rounding
            { let z = laurent(&es, &vals.iter().map(|x| x[g]).collect::<Vec<_>>(), 1)[0]; let r = rests.get_mut(role).unwrap(); r.0 += z.scale(&cf); for (i, x) in [df.re, df.im].iter().enumerate() { r.1[i] += ca * (30.0 * x.to_f64().abs() * h.powi(4) + cut * h * gr + 8.0 * rn * h); } }
            for j in 0..4 { s[j] += c[j].scale(&cf); let up = h.powi(3 - j as i32); for (i, x) in [df.re, df.im].iter().enumerate() { e[j][i] += ca * (30.0 * x.to_f64().abs() * up + cut + rn * h.powi(-(j as i32))); } }
        }
        tm.lap("dressed sums", &mut t);
    }
    let g2 = 2.0 * ctx.euler.to_f64(); let mut o = Rows::new();
    for r in ROLES { let (s, e) = &sums[r]; let a = contract_chart(&ctx, s); let mut rows: Vec<Row> = vec![];
        for i in 0..4 { let (mut x, mut w) = ([0.0; 2], mt2().inv().to_f64()); for j in 0..=i { for k in 0..2 { x[k] += w * e[i - j][k]; } w *= g2 / (j + 1) as f64; } rows.push([a[i].re.to_sci(18), a[i].im.to_sci(18), format!("{:.1e}", x[0] + 1e-17 * a[i].re.to_f64().abs()), format!("{:.1e}", x[1] + 1e-17 * a[i].im.to_f64().abs())]); }
        { let (z, e) = &rests[r]; let w: Fp<N> = Fp::from_rat(&mt2().inv()); let k = mt2().inv().to_f64(); let mut v = vec![no_rest(); 5]; v[0] = [(z.re * w).to_sci(6), (z.im * w).to_sci(6), format!("{:.2e}", e[0] * k), format!("{:.2e}", e[1] * k)]; o.insert(format!("rest {r}"), v); }
        let noise = rows[0][2].clone(); rows.insert(0, if r == "crossline8" { std::array::from_fn(|_| "0".into()) } else { ["0".into(), "0".into(), noise.clone(), noise] }); o.insert(r.into(), rows); }
    tm.lap("dressed sums", &mut t); Ok(o)
}

pub fn normal_undressed(line: &str, tm: &mut Times) -> Rows { undressed::<2>(line, tm) }
pub fn normal_dressed(line: &str, st: &Set, tm: &mut Times) -> Result<Rows, String> { dressed_fast::<2>(line, st, tm) }
/// the lines of the six families of the lower orders (as in crate::lower::graphs::Gen::new) with exact momenta, for the matrices of invariants
struct Lines(Vec<Vec<crate::lower::red::Ln>>);
impl Lines { fn new(ev: &crate::lower::event::Ev) -> Lines {
    use crate::lower::{exact::qi, red::{vlin, Ln, V}}; let [p1, p2, p3, p4, p5] = ev.p.clone(); let z: V = std::array::from_fn(|_| Q::zero()); let qq = vlin(&p1, 1, &p2, 1); let p35 = vlin(&p3, 1, &p5, 1); let p45 = vlin(&p4, 1, &p5, 1); let neg = |v: &V| vlin(v, -1, &z, 0); let ln = |n: char, r: &V, m: i64| Ln { name: n, r: r.clone(), m2: qi(m) };
    let (g, q1, s) = (ln('G', &z, 0), ln('Q', &p1, 0), ln('S', &qq, 0)); let (a, b) = (ln('A', &p3, 1), ln('B', &p35, 1)); let (c, d) = (ln('C', &neg(&p4), 1), ln('D', &neg(&p45), 1));
    Lines(vec![vec![g.clone(), q1.clone(), s.clone(), a.clone(), b.clone()], vec![g.clone(), q1.clone(), s.clone(), ln('C', &p4, 1), ln('E', &p45, 1)], vec![g.clone(), a.clone(), b, c.clone(), q1.clone()], vec![g.clone(), a.clone(), d, c.clone(), q1.clone()],
        vec![g, q1.clone(), ln('R', &neg(&p2), 0), a.clone(), c], vec![ln('K', &z, 1), ln('L', &qq, 1), ln('P', &p5, 1), q1, a]])
} }
