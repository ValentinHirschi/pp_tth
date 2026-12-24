//! Numerators of the four-dimensional remainder -> coefficients of int (K^2)^m /(prod_S P_i P_X), K = k - y Q, order eps^0 and eps^1 from the average in d dimensions.
use crate::tri6::four::Base;
use crate::tri6::numer::Num;
use crate::tri6::ordinary::*;
use crate::tri6::real::*;
pub const NG: usize = 3; // M, T, A
pub const NB: usize = 4; // powers of b
pub const CH: usize = NG * NB;
pub const MM: usize = 5;
type M5 = [u8; 5];
/// exact numerators at D = 4 as working numbers: part, b, c, monomial, coefficient, graph
pub type Fnum<R> = Vec<(u8, u8, u8, usize, R, u8)>;
/// monomials in five variables up to total degree DEG, with multiplication by one variable
pub struct Mon { pub list: Vec<M5>, pub up: Vec<[usize; 5]>, idx: Vec<u16>, pub deg: Vec<u8> }
pub const DEG: u8 = 4;
#[inline] fn code(m: &M5) -> usize { m.iter().fold(0, |a, x| a * 8 + *x as usize) }
impl Mon {
    pub fn new() -> Self { let mut list = vec![]; for t in 0..=DEG { for a in 0..=t { for b in 0..=t - a { for c in 0..=t - a - b { for d in 0..=t - a - b - c { list.push([a, b, c, d, t - a - b - c - d]); } } } } }
        let mut idx = vec![u16::MAX; 32768]; for (i, m) in list.iter().enumerate() { idx[code(m)] = i as u16; } let up = list.iter().map(|m| std::array::from_fn(|i| { let mut k = *m; k[i] += 1; let e = idx[code(&k)]; if e == u16::MAX { usize::MAX } else { e as usize } })).collect(); let deg = list.iter().map(|m| m.iter().sum()).collect(); Mon { list, up, idx, deg } }
    #[inline] pub fn id(&self, m: &M5) -> usize { self.idx[code(m)] as usize }
}
pub fn fnum<R: Real>(mo: &Mon, nums: &[Num], jit: bool) -> Fnum<R> { let mut o = vec![]; for (g, n) in nums.iter().enumerate() { let mut m = std::collections::BTreeMap::new(); for ((p, b, c, dp, e), q) in n { *m.entry((*p, *b, *c, *e)).or_insert(Hp::ZERO) += Hp::from_rat(q).mul_u64(4u64.pow(*dp as u32)); }
    for ((p, b, c, e), q) in m { o.push((p, b, c, mo.id(&e), R::hpj(&q, jit), g as u8)); } } o }
type V<R> = [R; CH];
/// sparse polynomial: coefficient vectors by monomial
struct Pc<R> { v: Vec<V<R>>, on: Vec<bool> }
impl<R: Real> Pc<R> { fn new(n: usize) -> Self { Pc { v: vec![[R::zero(); CH]; n], on: vec![false; n] } }
    #[inline] fn add(&mut self, m: usize, c: &V<R>, f: R) { self.on[m] = true; let e = &mut self.v[m]; for i in 0..CH { e[i] += c[i] * f; } }
    fn any(&self) -> bool { self.on.iter().any(|x| *x) } }
/// substitute every variable by a linear form (coefficients of the new variables 0..4, constant); [lo, hi) are the occupied channels
fn subst<R: Real, const K: usize>(mo: &Mon, ps: [&Pc<R>; K], lin: &[([R; 5], R); 5], lo: usize, hi: usize) -> [Pc<R>; K] {
    let n = mo.list.len(); let mut memo: Vec<Vec<(usize, R)>> = vec![vec![]; n]; memo[0].push((0, R::one())); let mut need = vec![false; n]; for p in &ps { for k in 0..n { need[k] |= p.on[k]; } } let mut par = vec![(0usize, 0usize); n];
    // the list is ordered by degree: mark the factors from the top, build from the bottom
    for k in (1..n).rev() { if !need[k] { continue; } let mut f = mo.list[k]; let i = (0..5).rev().find(|&i| f[i] > 0).unwrap(); f[i] -= 1; let q = mo.id(&f); need[q] = true; par[k] = (q, i); }
    let mut acc = vec![R::zero(); n]; let mut on = vec![false; n]; let mut tl: Vec<usize> = Vec::with_capacity(n);
    for k in 1..n { if !need[k] { continue; } let (q, i) = par[k]; tl.clear(); let l = &lin[i];
        for (j, c) in &memo[q] { for v in 0..6 { let (x, e) = if v < 5 { (l.0[v], mo.up[*j][v]) } else { (l.1, *j) }; if x.is_zero() { continue; } if !on[e] { on[e] = true; tl.push(e); acc[e] = *c * x; } else { acc[e] += *c * x; } } }
        let v = tl.iter().map(|&e| { on[e] = false; (e, acc[e]) }).collect(); memo[k] = v; }
    ps.map(|p| { let mut o = Pc::new(n); for k in 0..n { if !p.on[k] { continue; } let c = &p.v[k]; for (j, x) in &memo[k] { o.on[*j] = true; let e = &mut o.v[*j][lo..hi]; for (a, b) in e.iter_mut().zip(&c[lo..hi]) { *a += *b * *x; } } } o })
}
/// result: for every S and m the coefficients of eps^0 and eps^1
pub type Red<R> = Vec<(usize, usize, V<R>, V<R>)>;
pub struct RGeo<R> { pub gram: [[R; 4]; 4], pub r: [[R; 4]; 4], pub qp: [R; 4], pub m2: [R; 4] }
pub fn rgeo<R: Real>(g: &Geo<8>, jit: bool) -> RGeo<R> { let c = |x: &crate::tri6::fpx::Fp<8>| R::hpj(&crate::tri6::fpx::conv(x), jit); RGeo { gram: std::array::from_fn(|i| std::array::from_fn(|j| c(&g.gram[i][j]))), r: std::array::from_fn(|i| std::array::from_fn(|j| R::hp(&Hp::from_rat(&g.r[i][j])))), qp: std::array::from_fn(|i| c(&g.qp[i])), m2: std::array::from_fn(|i| R::f(g.m2[i] as f64)) } }
fn inverse<R: Real, const D: usize>(a: &[[R; D]; D], n: usize) -> [[R; D]; D] { let mut m = *a; let mut o = [[R::zero(); D]; D]; for i in 0..n { o[i][i] = R::one(); }
    for c in 0..n { let p = (c..n).max_by(|&x, &y| m[x][c].to_f64().abs().partial_cmp(&m[y][c].to_f64().abs()).unwrap()).unwrap(); m.swap(c, p); o.swap(c, p); let iv = m[c][c].recip(); for k in 0..n { m[c][k] = m[c][k] * iv; o[c][k] = o[c][k] * iv; }
        for r in 0..n { if r == c { continue; } let f = m[r][c]; if f.is_zero() { continue; } for k in 0..n { let t = m[c][k] * f; m[r][k] -= t; let t = o[c][k] * f; o[r][k] -= t; } } } o }
pub fn reduce<R: Real>(mo: &Mon, bs: &Base<R>, g: &RGeo<R>, nums: &Fnum<R>, y: R, yb: R, alt: bool) -> Red<R> {
    let nm = mo.list.len(); let one = R::one(); let zero = R::zero(); let m0 = -(y * yb * bs.s); let _ = m0;
    let bin = |n: u8, k: u8| -> f64 { (1..=k as i64).fold(1, |a, i| a * (n as i64 - i + 1) / i) as f64 };
    let mut st: Vec<Option<(Pc<R>, Pc<R>)>> = (0..16).map(|_| None).collect(); let mut yp = vec![one]; for _ in 0..6 { let t = *yp.last().unwrap() * y; yp.push(t); }
    // k = K + y Q
    let mut lin: [([R; 5], R); 5] = [([zero; 5], zero); 5]; lin[0].0[0] = one; lin[0].0[1] = y.mf(2.0); lin[0].0[2] = y.mf(2.0); lin[0].1 = y * y * bs.s; for i in 0..4 { lin[1 + i].0[1 + i] = one; lin[1 + i].1 = y * g.qp[i]; }
    for f in 0..NG { let start = [15usize, 11, 7][f]; let mut p = Pc::new(nm); let mut pk = Pc::new(nm);
        for (part, b, c, e, q, gr) in nums { if *gr as usize != f { continue; } let v = *q * yp[*c as usize]; let mut a = [zero; CH];
            if *part == 0 { for j in 0..=*c { a[NB * f + (*b + j) as usize] += v.mf(if j % 2 == 0 { -1.0 } else { 1.0 } * bin(*c, j)); } p.add(*e, &a, one); }
            else { let mut pw = |n: u8, w: R| for j in 0..=n { a[NB * f + j as usize] += w.mf(if j % 2 == 0 { 1.0 } else { -1.0 } * bin(n, j)); }; let h = v.mf(0.5); if *b == 0 { let n = 2 + *c; pw(n, h * R::f(n as f64).recip()); } else { pw(2, h.mf(0.5)); pw(3, -(h * R::f(3.0).recip())); } pk.add(*e, &a, one); } }
        let [mut q, r] = subst(mo, [&p, &pk], &lin, NB * f, NB * f + NB); for k in 0..nm { if r.on[k] { q.add(mo.up[k][0], &r.v[k], one); } } st[start] = Some((q, Pc::new(nm))); }
    let dot = |a: &[R; 4], b: &[R; 4]| { let mut s = zero; for i in 0..4 { for j in 0..4 { s += a[i] * b[j] * g.gram[i][j]; } } s };
    let rho: [[R; 4]; 4] = std::array::from_fn(|i| std::array::from_fn(|a| if i == 1 { if a < 2 { -yb } else { zero } } else { g.r[i][a] + if a < 2 { y } else { zero } }));
    let mut out: Red<R> = vec![]; let mut ord = bs.ord.clone(); ord.reverse();
    for mask in ord { let Some((p, p1)) = st[mask].take() else { continue }; if !p.any() && !p1.any() { continue; }
        let mut idx = bits(mask); if mask & 3 == 3 { let drop = if y.to_f64() < if alt { 0.3 } else { 0.5 } { 0 } else { 1 }; idx.retain(|&i| i != drop); } let r = idx.len();
        let mut basis = [[zero; 4]; 4]; for i in 0..r { basis[i] = rho[idx[i]]; } let mut gs = [[zero; 4]; 4]; for i in 0..r { for j in 0..r { gs[i][j] = dot(&basis[i], &basis[j]); } } let gsi = inverse(&gs, r); let mut n2 = [zero; 4];
        for nb in r..4 { let mut best: Option<([R; 4], R)> = None; for a in 0..4 { let mut v = [zero; 4]; v[a] = one; let pr: Vec<R> = (0..r).map(|i| dot(&v, &basis[i])).collect(); let mut w = v;
                for i in 0..r { let mut c = zero; for j in 0..r { c += gsi[i][j] * pr[j]; } for k in 0..4 { w[k] -= c * basis[i][k]; } } for i in r..nb { let c = dot(&v, &basis[i]) * n2[i].recip(); for k in 0..4 { w[k] -= c * basis[i][k]; } }
                let n = dot(&w, &w); if best.as_ref().map_or(true, |b| b.1.to_f64().abs() < n.to_f64().abs()) { best = Some((w, n)); } } let (w, n) = best.unwrap(); basis[nb] = w; n2[nb] = n; }
        let bi = inverse(&basis, 4); let mut l1: [([R; 5], R); 5] = [([zero; 5], zero); 5]; l1[0].0[0] = one; for a in 0..4 { for i in 0..4 { l1[1 + a].0[1 + i] = bi[a][i]; } }
        let [q, q1] = subst(mo, [&p, &p1], &l1, 0, CH);
        // average over the transverse space; K_perp^2 = K^2 - u gsi u
        let mut f = Pc::new(nm); let mut f1 = Pc::new(nm); let mut kp: Vec<Vec<(usize, R)>> = vec![vec![(0, one)]];
        for k in 0..nm { if !q.on[k] && !q1.on[k] { continue; } let m = mo.list[k]; if m[1 + r..].iter().any(|x| x % 2 == 1) { continue; } let h = (m[1 + r..].iter().sum::<u8>() / 2) as usize; let mut w = one; let mut e1 = 0.0f64; let dr = 4.0 - r as f64; let mut den = 1.0;
            for i in r..4 { for l in 0..m[1 + i] / 2 { w = w * n2[i].mf(2.0 * l as f64 + 1.0); } } let mut e1r = zero; for l in 0..h { let x = dr + 2.0 * l as f64; den *= x; e1 += 2.0 / x; e1r += R::f(2.0) * R::f(x).recip(); } let _ = e1; let w = w * R::f(den).recip();
            while kp.len() <= h { let mut o: std::collections::BTreeMap<usize, R> = Default::default(); for (a, x) in kp.last().unwrap() { *o.entry(mo.up[*a][0]).or_insert(zero) += *x; for i in 0..r { for j in 0..r { let t = mo.up[mo.up[*a][1 + i]][1 + j]; *o.entry(t).or_insert(zero) -= *x * gsi[i][j]; } } } kp.push(o.into_iter().collect()); }
            let mut base = m; for i in r..4 { base[1 + i] = 0; } let bm = base; for (a, x) in &kp[h] { let am = mo.list[*a]; let t = mo.id(&std::array::from_fn(|i| bm[i] + am[i])); let c = w * *x; if q.on[k] { f.add(t, &q.v[k], c); if h > 0 { f1.add(t, &q.v[k], c * e1r); } } if q1.on[k] { f1.add(t, &q1.v[k], c); } } }
        // u_i = (c_i - K^2 - P_i)/2, one variable after the other; the terms with P_i go to S - i
        for i in 0..r { let cst = g.m2[idx[i]] - gs[i][i]; let to = mask & !(1 << idx[i]); let mut l2: [([R; 5], R); 5] = [([zero; 5], zero); 5]; l2[0].0[0] = one; for j in 0..r { l2[1 + j].0[1..5].copy_from_slice(&rho[idx[j]]); }
            let step = |f: &mut Pc<R>, any: &mut bool| -> Pc<R> { let mut rem = Pc::new(nm); let mx = (0..nm).filter(|&k| f.on[k]).map(|k| mo.list[k][1 + i]).max().unwrap_or(0);
                for d in (1..=mx).rev() { for k in 0..nm { if !f.on[k] || mo.list[k][1 + i] != d { continue; } let mut m = mo.list[k]; m[1 + i] -= 1; let lo = mo.id(&m); let c = f.v[k]; f.on[k] = false; f.v[k] = [zero; CH]; f.add(lo, &c, cst.mf(0.5)); f.add(mo.up[lo][0], &c, R::f(-0.5)); rem.add(lo, &c, R::f(-0.5)); *any = true; } } rem };
            let mut any = false; let a = step(&mut f, &mut any); let b = step(&mut f1, &mut any); let e = st[to].get_or_insert_with(|| (Pc::new(nm), Pc::new(nm))); if any { let [a, b] = subst(mo, [&a, &b], &l2, 0, CH); for k in 0..nm { if a.on[k] { e.0.add(k, &a.v[k], one); } if b.on[k] { e.1.add(k, &b.v[k], one); } } } }
        for m in 0..=DEG as usize { let k = mo.id(&[m as u8, 0, 0, 0, 0]); if f.on[k] || f1.on[k] { out.push((mask, m, f.v[k], f1.v[k])); } } }
    out
}
