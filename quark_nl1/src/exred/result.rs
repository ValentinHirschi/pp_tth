//! From the exact functions to the group values.
use crate::exred::assemble::*; use crate::exred::exact::*; use crate::exred::fl::*; use crate::exred::flow::*; use crate::exred::graphs::*; use crate::exred::mixed::*; use crate::exred::recon::*; use crate::exred::twoloop::Ix; use std::collections::BTreeMap;
pub const TABLE: &str = include_str!("../../data/q36_table.txt");
/// colour weight and coefficient functions per unit
pub fn read_table() -> Vec<(String, Q, BTreeMap<Ix, Rf>)> { let mut o: Vec<(String, Q, BTreeMap<Ix, Rf>)> = vec![]; assert!(TABLE.trim_end().ends_with("end"));
    for l in TABLE.lines() { let f: Vec<&str> = l.split_whitespace().collect(); if f.len() < 5 { continue; } let ps = |s: &str| s.split(',').map(parse_q).collect::<Vec<Q>>(); let k: Vec<i8> = f[2].split(',').map(|x| x.parse().unwrap()).collect();
        if o.last().map(|x| x.0 != f[0]).unwrap_or(true) { o.push((f[0].into(), parse_q(f[1]), BTreeMap::new())); } o.last_mut().unwrap().2.insert(k.try_into().unwrap(), Rf { n: ps(f[3]), d: ps(f[4]) }); } o }
/// the 18 light-side units: X(e) at s = -1 with colour, in units of 1/(16 pi^2)^2 ; bool: quadratic in n_l
pub fn q36_units<const N: usize>(cx: &Ctx<N>, tab: &[(String, Q, BTreeMap<Ix, Rf>)]) -> Vec<(&'static str, La<N>, bool)> {
    let x: BTreeMap<&str, La<N>> = tab.iter().map(|(n, c, t)| (n.as_str(), combine_la(cx, t).scale(q_to_fl(c)))).collect(); let b = bub(cx); let ib = La { lo: 1, s: Ser::one().div(&b.s) }; // one-loop units carry a spectator bubble
    let o = |n: &str| x[n].mul(&ib); let l = o("1light"); let mut v = vec![];
    for (n, a) in [("CHgl.a", "1gluon"), ("CHgl.b", "1gluon"), ("CHgh.a", "1ghost"), ("CHgh.b", "1ghost")] { v.push((n, l.mul(&o(a)), false)); } v.push(("CHll", l.mul(&l), true));
    for n in ["SEs1", "SEs2", "SEv", "SEt1", "SEt2", "SEg"] { v.push((n, x[n], false)); } v.push(("VBa", l.mul(&o("1va")), false)); v.push(("VBn", l.mul(&o("1vn")), false));
    for n in ["VIa", "VIn1", "VIn2", "VT1", "VT2"] { v.push((n, x[n], false)); } assert!(v.len() == 18); v }
pub type Five<const N: usize> = [Cx<N>; 5]; // e^-4..e^0
#[derive(Clone)] pub struct Exact { pub k_ab: [Q; 2], pub born: [Q; 2], pub tri: [Tri2; 2], pub top: Coeffs, pub s: Q, pub t: Q }
#[derive(Clone)] pub struct Tri2 { pub a: Coeffs, pub b: Coeffs }
/// every rational number of the event
pub fn exact_part(k: &Kin, p: &[V4; 4]) -> Exact { let mut fam = family("F3", k, p); let g = gram_qp();
    let tri = std::array::from_fn(|o| { let n = triangle(k, o); let c: [Coeffs; 5] = std::array::from_fn(|i| reduce(&mut fam, k, &n[i], "G")); let f = form_factors(k, &c, g.clone()); Tri2 { a: f.a, b: f.b } });
    let nb = bubble(k); let cb: [Coeffs; 5] = std::array::from_fn(|i| if i < 2 { reduce(&mut fam, k, &nb[i], "GA") } else { Coeffs::new() }); let top = bubble_a(k, &cb);
    let mut tr = Tr::new(true); let z: [Q; 6] = std::array::from_fn(|_| Q::zero()); let born = born_parts(&mut tr, &Light::E4, k).map(|n| n.eval(4, &z));
    Exact { k_ab: born_contractions(k, &Light::E4), born, tri, top, s: k.s.clone(), t: k.t.clone() } }
/// Laurent series of a master combination, orders e^-2..e^2 padded; only orders <= e^1 may be used (checked by the caller through `hi`)
fn series<const N: usize>(c: &Coeffs, j: &BTreeMap<u8, S8<N>>) -> La<N> { let v = combine(&to_float::<N>(c), j, 9).0; let mut s = Ser::ZERO; for i in 0..5 { s.c[i] = v[i]; } La { lo: -2, s } }
fn five<const N: usize>(x: &La<N>) -> Five<N> { std::array::from_fn(|i| x.get(i as i32 - 4)) }
/// all graphs: (group, name, side, values)
pub fn graphs_values<const N: usize>(cx: &Ctx<N>, e: &Exact, j: &BTreeMap<u8, S8<N>>, tab: &[(String, Q, BTreeMap<Ix, Rf>)]) -> Vec<(&'static str, String, bool, Five<N>)> {
    let sp = (cx.pi * cx.pi).mul_i(16); let mt = crate::masses::mt(); let mt = q(mt.0, mt.1); let i2 = (sp * sp).recip(); let s2 = &e.s * &e.s; let mt2 = &mt * &mt; let mut o = vec![];
    // sum M0^* M0,side = 2/s^2 * born part ; value = 2 X sum / mt^2
    let side: [Fl<N>; 2] = std::array::from_fn(|i| q_to_fl::<N>(&(&(&e.born[i] * &qi(4)) / &(&s2 * &mt2))) * i2); let names = ["H-top", "H-antitop"]; let ps = phase(cx, q_to_fl::<N>(&e.s), 2);
    for (n, x, quad) in q36_units(cx, tab) { let y = x.mul(&ps); for i in 0..2 { o.push(("q36", format!("{}:{}", n, names[i]), quad, five(&y.scale(side[i])))); } }
    // light insertion X_L(P^2) = -T_F L ; top insertion X_T = -T_F a/s
    let mh = -Fl::<N>::one().shl(-1); let ll = |x: &Q| { let l = light(cx, q_to_fl::<N>(x)); let mut s = Ser::ZERO; for i in 0..6 { s.c[i] = l.c[i]; } La { lo: -1, s: s.scale(mh) } }; let (ls, lt) = (ll(&e.s), ll(&e.t));
    let xt = series(&e.top, j).scale(mh * q_to_fl::<N>(&e.s.inv())); let ch = ls.mul(&xt); for w in ["light-top", "top-light"] { for i in 0..2 { o.push(("mixed8", format!("chain-{}:{}", w, names[i]), false, five(&ch.scale(side[i])))); } }
    // triangles: 2 X_L (1/s^2) 2 S_tri/mt^2 , S_tri = -(T_F/t)(A K_A + B K_B)
    let f = q_to_fl::<N>(&(&qi(-2) / &(&(&s2 * &mt2) * &e.t))) * i2;
    for (lb, nm) in [(&ls, "s"), (&lt, "t")] { for w in 0..2 { let t = series(&lin(&[(&e.tri[w].a, e.k_ab[0].clone()), (&e.tri[w].b, e.k_ab[1].clone())]), j); o.push(("mixed8", format!("triangle{}:light-on-{}", w + 1, nm), false, five(&lb.mul(&t).scale(f)))); } }
    assert!(o.iter().filter(|x| x.0 == "q36").count() == 36 && o.iter().filter(|x| x.0 == "mixed8").count() == 8); o }
/// sums: roster (36), n_l^1 (34), mixed8 (8)
pub fn sums<const N: usize>(g: &[(&'static str, String, bool, Five<N>)]) -> [(&'static str, Five<N>); 3] { let s = |f: &dyn Fn(&(&'static str, String, bool, Five<N>)) -> bool| { let mut r = [Cx::ZERO; 5]; for x in g { if f(x) { for i in 0..5 { r[i] += x.3[i]; } } } r }; [("q36:ROSTER", s(&|x| x.0 == "q36")), ("q36:NL1", s(&|x| x.0 == "q36" && !x.2)), ("mixed8:ROSTER", s(&|x| x.0 == "mixed8"))] }
