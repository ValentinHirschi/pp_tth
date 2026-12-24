//! Numerators of the light-triangle graphs: exact traces, polynomials in b, c=(1-b)y, D, k^2, k.p1..k.p4.
use crate::tri6::exact::*;
use crate::tri6::graphs::*;
use std::collections::BTreeMap;

#[derive(Clone, Copy, PartialEq, Debug)]
enum Sy { Nu, Al, Be, X(usize) }
/// all pairings of the list with the sign of the trace theorem
fn pairings(l: &[usize]) -> Vec<(i64, Vec<(usize, usize)>)> {
    if l.is_empty() { return vec![(1, vec![])]; }
    let mut out = vec![];
    for j in 1..l.len() {
        let rest: Vec<usize> = l[1..].iter().enumerate().filter(|(i, _)| i + 1 != j).map(|x| *x.1).collect();
        for (s, mut p) in pairings(&rest) { p.push((l[0], l[j])); out.push((if j % 2 == 1 { s } else { -s }, p)); }
    }
    out
}
#[derive(Clone)]
pub struct Top { pub name: &'static str, pub pre: Vec<F>, pub mid: Vec<F>, pub post: Vec<F>, pub outer: Q, pub lines: u8 }
/// lines mask: bit0 G1, bit1 G2, bit2 A, bit3 B. outer contains (-1)^lines from D -> P
pub fn tops(k: &Kin) -> Vec<Top> {
    let a = F::S(ve(-1, [0, 0, 1, 0]), 1); let b = F::S(ve(-1, [1, 1, 0, -1]), 1);
    let pp = F::S(ve(0, [1, 1, 0, -1]), 1); let rr = F::S(ve(0, [-1, -1, 1, 0]), 1);
    vec![Top { name: "M", pre: vec![], mid: vec![a.clone(), b.clone()], post: vec![], outer: qi(1), lines: 15 },
         Top { name: "T", pre: vec![pp], mid: vec![b], post: vec![], outer: -k.p.inv(), lines: 11 },
         Top { name: "A", pre: vec![], mid: vec![a], post: vec![rr], outer: -k.r.inv(), lines: 7 }]
}
/// light trace over the symbols (4 x pairings) contracted with the top trace
fn contract(tr: &mut Tr, t: &Top, syms: &[Sy], xs: &[Ve], light: &Light, k: &Kin) -> Np {
    let mut o = Np::default(); let idx: Vec<usize> = (0..syms.len()).collect();
    for (sg, ps) in pairings(&idx) {
        let mut sa = None; let mut sb = None; let mut nv = None; let mut scal = Rp::cst(qi(4 * sg));
        for (i, j) in ps { let (x, y) = (syms[i], syms[j]);
            match (x, y) {
                (Sy::X(u), Sy::X(v)) => scal = scal.mul(&dotp(&xs[u], &xs[v])),
                (Sy::Al, Sy::Be) | (Sy::Be, Sy::Al) => { sa = Some(F::A); sb = Some(F::A); }
                (Sy::Nu, Sy::Al) | (Sy::Al, Sy::Nu) => sa = Some(F::Nu),
                (Sy::Nu, Sy::Be) | (Sy::Be, Sy::Nu) => sb = Some(F::Nu),
                (Sy::X(u), Sy::Al) | (Sy::Al, Sy::X(u)) => sa = Some(F::S(xs[u].clone(), 0)),
                (Sy::X(u), Sy::Be) | (Sy::Be, Sy::X(u)) => sb = Some(F::S(xs[u].clone(), 0)),
                (Sy::X(u), Sy::Nu) | (Sy::Nu, Sy::X(u)) => nv = Some(xs[u].clone()),
                _ => unreachable!(),
            } }
        if scal.0.is_empty() { continue; }
        let mut f = t.pre.clone(); f.push(sa.unwrap()); f.extend(t.mid.clone()); f.push(sb.unwrap()); f.extend(t.post.clone());
        let r = trace_terms(tr, &[Term { c: 1, f, nu_vec: nv }], light, k);
        o.acc(&r.mulr(&scal), &qi(1));
    }
    o
}
/// key: (part, power of b, power of c, power of D, [k2, kp1..kp4])
pub type Num = BTreeMap<(u8, u8, u8, u8, [u8; 5]), Q>;
fn bcmul(a: &BTreeMap<(u8, u8), Q>, b: &[((u8, u8), i64)]) -> BTreeMap<(u8, u8), Q> {
    let mut r: BTreeMap<(u8, u8), Q> = BTreeMap::new();
    for (x, c) in a { for (y, d) in b { *r.entry((x.0 + y.0, x.1 + y.1)).or_insert_with(Q::zero) += &(c * &qi(*d)); } } r
}
/// coefficients of the three momenta l, l+k, l+Q at l = -(b k + c Q)
fn mom(i: usize, onq: bool) -> Vec<((u8, u8), i64)> {
    match (i, onq) { (0, false) | (2, false) => vec![((1, 0), -1)], (1, false) => vec![((0, 0), 1), ((1, 0), -1)],
        (0, true) | (1, true) => vec![((0, 1), -1)], (2, true) => vec![((0, 0), 1), ((0, 1), -1)], _ => unreachable!() }
}
pub fn numerators(ev: &Event, kin: &Kin, t: &Top, light: &Light) -> Num {
    let mut tr = Tr::new(true); let xs = [ve(1, [0; 4]), ve(0, [1, 1, 0, 0])];
    let mut acc: BTreeMap<(u8, u8, u8), Np> = BTreeMap::new();
    let one: BTreeMap<(u8, u8), Q> = [((0u8, 0u8), qi(1))].into_iter().collect();
    for m in 0..8usize {
        let x = [m & 1, m >> 1 & 1, m >> 2 & 1]; let mut co = one.clone(); for i in 0..3 { co = bcmul(&co, &mom(i, x[i] == 1)); }
        let n = contract(&mut tr, t, &[Sy::Nu, Sy::X(x[0]), Sy::Al, Sy::X(x[1]), Sy::Be, Sy::X(x[2])], &xs, light, kin);
        for (bc, c) in &co { acc.entry((0, bc.0, bc.1)).or_default().acc(&n, c); }
    }
    for i in 0..3usize { for x in 0..2usize { // the momentum left over is number i; the other two are contracted: factor (2-D)
        let v = Sy::X(x); let sy = match i { 2 => [Sy::Nu, Sy::Al, Sy::Be, v], 0 => [Sy::Nu, v, Sy::Al, Sy::Be], _ => [Sy::Nu, Sy::Al, v, Sy::Be] };
        let n = contract(&mut tr, t, &sy, &xs, light, kin); let mut w = n.scale(&qi(2)); w.acc(&n.times_d(), &qi(-1));
        for (bc, c) in bcmul(&one, &mom(i, x == 1)) { acc.entry((1, bc.0, bc.1)).or_default().acc(&w, &c); }
    } }
    finish(ev, &t.outer, acc)
}
fn finish(ev: &Event, outer: &Q, acc: BTreeMap<(u8, u8, u8), Np>) -> Num {
    // kt2 = k^2 - sum g^-1_ij k.pi k.pj
    let g: Vec<Vec<Q>> = ev.gram.iter().map(|r| r.to_vec()).collect(); let gi = inverse(&g);
    let mut kt = Rp::var(0); for i in 0..4 { for j in 0..4 { let mut m = [0u8; NV]; m[2 + i] += 1; m[2 + j] += 1; kt.add_term(m, &(&gi[i][j] * &qi(-1))); } }
    let mut out = Num::new();
    for ((part, b, c), n) in acc { for (dp, r) in n.0.iter().enumerate() { for (m, q) in &r.0 {
        let mut mm = *m; mm[1] = 0; let mut one = Rp::default(); one.add_term(mm, q); let e = one.mul(&kt.pow(m[1]));
        for (x, q) in e.0 { let key = (part, b, c, dp as u8, [x[0], x[2], x[3], x[4], x[5]]); let q = &q * outer; let z = out.entry(key).or_insert_with(Q::zero); *z += &q; }
    } } }
    out.retain(|_, v| !v.is_zero()); out
}
