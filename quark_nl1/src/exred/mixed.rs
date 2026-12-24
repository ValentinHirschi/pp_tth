//! mixed8: top bubble on the s gluon, top triangle g*(q) -> H g*(P), exact one-loop reduction. Lines A=k+p3 B=k+q-p4 C=k-p4, all mass 1:
//! B-C = q, A-C = P = p3+p4, B-A = p5.
use crate::exred::assemble::*; use crate::exred::exact::*; use crate::exred::graphs::*;
pub type Tens = [Np; 5]; // contractions of N^{mu nu}: g, q q, q P, P q, P P (first index mu)
pub fn line(k: &Kin, c: char, sg: i64) -> F { let l = &k.lines[&c]; let s = qi(sg); F::S(Ve { c: sg, r: std::array::from_fn(|i| &l.r[i] * &s), par: false }, 1) }
pub fn vq() -> Ve { ve(0, [1, 1, 0, 0]) } pub fn vp() -> Ve { ve(0, [0, 0, 1, 1]) }
/// contractions of a trace with open Mu and Nu ; g by the summed index A
pub fn contractions(f: &dyn Fn(F, F) -> Vec<F>) -> Tens { let mut tr = Tr::new(false); let s = |v: Ve| F::S(v, 0); let mut c = |a: F, b: F| tr.chain(&f(a, b), &None, &None);
    [c(F::A, F::A), c(s(vq()), s(vq())), c(s(vq()), s(vp())), c(s(vp()), s(vq())), c(s(vp()), s(vp()))] }
/// orientation 0: Tr[g^nu (A+1)(B+1) g^mu (C+1)] ; 1: Tr[g^mu (-B+1)(-A+1) g^nu (-C+1)]
pub fn triangle(k: &Kin, o: usize) -> Tens { contractions(&|m, n| if o == 0 { vec![n, line(k, 'A', 1), line(k, 'B', 1), m, line(k, 'C', 1)] } else { vec![m, line(k, 'B', -1), line(k, 'A', -1), n, line(k, 'C', -1)] }) }
pub fn bubble(k: &Kin) -> Tens { contractions(&|m, n| vec![m, line(k, 'B', 1), n, line(k, 'C', 1)]) }
/// scalar coefficients; `cancel` lists the lines of the box G,A,B,C that are absent
pub fn reduce(fam: &mut Family, k: &Kin, n: &Np, cancel: &str) -> Coeffs { let mut n = n.clone(); for c in cancel.chars() { n = n.mulr(&inv_prop(k, c)); } let c = fam.reduce(&n.to_poly()); let mut o = Coeffs::new(); for (m, e) in global("F3", &c) { let m = if m.count_ones() == 1 { crate::exred::flow::mask_of("A") } else { m }; o.entry(m).or_insert_with(Es::zero).add(&e); } o.retain(|_, e| !e.is_zero()); o }
pub fn lin(v: &[(&Coeffs, Q)]) -> Coeffs { let mut o = Coeffs::new(); for (c, f) in v { for (m, e) in *c { o.entry(*m).or_insert_with(Es::zero).add(&e.scale(f)); } } o.retain(|_, e| !e.is_zero()); o }
/// A and B of N = A g + B P^mu q^nu + ..., and the two contractions with q_mu (transversality) and with P_nu; each a list qq,qP,Pq,PP
pub struct Tri { pub a: Coeffs, pub b: Coeffs, pub m: [Coeffs; 4] }
pub fn form_factors(k: &Kin, c: &[Coeffs; 5], g: [[Q; 2]; 2]) -> Tri { let _ = k; // g: Gram matrix of (q,P)
    let gi = inverse(&vec![vec![g[0][0].clone(), g[0][1].clone()], vec![g[1][0].clone(), g[1][1].clone()]]); let mi = qi(-1);
    // A = (g.N - tr(G^-1 M))/(d-2), d-2 = 2-2e
    let mut a = lin(&[(&c[0], qi(1)), (&c[1], &gi[0][0] * &mi), (&c[2], &gi[0][1] * &mi), (&c[3], &gi[1][0] * &mi), (&c[4], &gi[1][1] * &mi)]); for e in a.values_mut() { *e = e.divlin(&qi(2), &qi(-2)); }
    // n = G^-1 M G^-1 - A G^-1, component (P,q)
    let w = |x: usize, y: usize| &gi[1][x] * &gi[y][0]; let b = lin(&[(&c[1], w(0, 0)), (&c[2], w(0, 1)), (&c[3], w(1, 0)), (&c[4], w(1, 1)), (&a, &gi[1][0] * &mi)]);
    Tri { a, b, m: std::array::from_fn(|i| c[i + 1].clone()) } }
pub fn gram_qp() -> [[Q; 2]; 2] { let (a, b) = (vq().r, vp().r); [[dot(&a, &a), dot(&a, &b)], [dot(&b, &a), dot(&b, &b)]] }
/// K_A, K_B: light tensor and Born trace with g^nu resp. P^mu qslash
pub fn born_contractions(k: &Kin, light: &Light) -> [Q; 2] { let mut tr = Tr::new(matches!(light, Light::E4)); let at4 = |n: Np| { assert!(matches!(light, Light::Ed) || n.degree() == 0); n.eval(4, &std::array::from_fn(|_| Q::zero())) };
    [at4(trace_terms(&mut tr, &[Term { c: 1, f: vec![F::Nu], nu_vec: None }], light, k)), at4(trace_terms(&mut tr, &[Term { c: 1, f: vec![F::S(vq(), 0)], nu_vec: Some(vp()) }], light, k))] }
/// a = (g.N - q.N.q/s)/(d-1) of the top bubble ; X_T = -(T_F/16pi^2) a/s
pub fn bubble_a(k: &Kin, c: &[Coeffs; 5]) -> Coeffs { let mut a = lin(&[(&c[0], qi(1)), (&c[1], &k.s.inv() * &qi(-1))]); for e in a.values_mut() { *e = e.divlin(&qi(3), &qi(-2)); } a }
