//! One-loop integrals a_S = I_S(1) with the extra line X (power one, mass squared M) at eps -> 0, for all S in {1,2,A,B}.
//! Only d = 4-2 eps regulates; a_S = pa/eps + a0, c_S (dimension d-2) = pc/eps + c0. Linear system in M, series in 1/M with one logarithm.
use crate::tri6::fpx::{conv, convc, Ctx, Fp, C};
use crate::tri6::lin::adj_det;
use crate::tri6::ordinary::{bits, order, Geo};
use crate::tri6::real::*;

/// constants of the event for one subset
#[derive(Clone)]
pub struct Sub<R> { pub b: Vec<usize>, pub adj: Vec<Vec<R>>, pub u: Vec<R>, pub sig: R, pub ds: R, pub g: Vec<Vec<Vec<R>>>, pub k: [Cx<R>; 2], pub kd: [Cx<R>; 2] }
/// expansions of the ordinary integrals: index = power of eps + 1
pub struct Kexp { pub d4: Vec<Vec<C<6>>>, pub d2: Vec<Vec<C<6>>>, /** bits, path and steps with which the ordinary integrals were computed */ pub name: String }
pub struct Base<R> { pub sub: Vec<Sub<R>>, pub ord: Vec<usize>, pub r2: [R; 4], pub rq: [R; 4], pub m2: [f64; 4], pub s: R }
pub fn base<R: Real>(g: &Geo<8>, k: &Kexp, jit: bool) -> Base<R> {
    let c = |x: &Fp<8>| R::hpj(&conv(x), jit);
    let sub = (0..16).map(|m| { let b = bits(m); let n = b.len(); let y: Vec<Vec<Fp<8>>> = b.iter().map(|&i| b.iter().map(|&j| g.y[i][j]).collect()).collect(); let (adj, ds) = adj_det(&y);
        let u: Vec<Fp<8>> = adj.iter().map(|r| r.iter().fold(Fp::ZERO, |x, y| x + *y)).collect(); let sig = u.iter().fold(Fp::ZERO, |x, y| x + *y); let sig = if n == 0 { Fp::ZERO } else { sig };
        // second minors: g[c][i][j] = sum_l (adj_ci adj_jl - adj_cl adj_ji)/ds
        let mut gg = vec![vec![vec![Fp::<8>::ZERO; n]; n]; n];
        for c in 0..n { for i in 0..n { for j in 0..n { for l in 0..n { if c == j || i == l { continue; } let rows: Vec<usize> = (0..n).filter(|&r| r != i && r != l).collect(); let cols: Vec<usize> = (0..n).filter(|&r| r != c && r != j).collect();
            let mm: Vec<Vec<Fp<8>>> = rows.iter().map(|&r| cols.iter().map(|&q| y[r][q]).collect()).collect(); let mut d = crate::tri6::lin::det_only(&mm); if (c + i + j + l) % 2 == 1 { d = -d; } if (c > j) != (i > l) { d = -d; } gg[c][i][j] += d; } } } }
        let kk = |v: &Vec<Vec<C<6>>>| [Cx::hpj(&v[m][0], jit), Cx::hpj(&v[m][1], jit)];
        Sub { b, adj: adj.iter().map(|r| r.iter().map(c).collect()).collect(), u: u.iter().map(c).collect(), sig: c(&sig), ds: c(&ds), g: gg.iter().map(|a| a.iter().map(|b| b.iter().map(c).collect()).collect()).collect(), k: kk(&k.d4), kd: kk(&k.d2) } }).collect();
    Base { sub, ord: order(), r2: std::array::from_fn(|i| c(&g.r2[i])), rq: std::array::from_fn(|i| c(&g.rq[i])), m2: std::array::from_fn(|i| g.m2[i] as f64), s: c(&g.s) }
}
/// polynomials in M at fixed y
#[derive(Clone)]
pub struct Rel<R> { pub det: [R; 3], pub bt: [R; 3], pub zx: [R; 2], pub z: Vec<[R; 3]>, pub ax: Vec<[R; 2]> }
pub struct Sy<R> { pub rel: Vec<Rel<R>>, pub roots: Vec<(f64, f64)>, pub y: R, pub m0: R, pub yb: R }
/// yb = 1 - y given separately
pub fn system<R: Real>(bs: &Base<R>, y: R, yb: R) -> Sy<R> {
    let w: [R; 4] = std::array::from_fn(|i| R::f(bs.m2[i]) - if i == 0 { y * y * bs.s } else if i == 1 { yb * yb * bs.s } else { bs.r2[i] + (y * bs.rq[i]).mf(2.0) + y * y * bs.s });
    let mut roots = vec![(0.0, 0.0)];
    let rel = bs.sub.iter().enumerate().map(|(m, s)| { let n = s.b.len(); let wl: Vec<R> = s.b.iter().map(|&i| w[i]).collect(); let dt = |a: &[R]| a.iter().zip(&wl).fold(R::zero(), |x, (p, q)| x + *p * *q);
        let aw: Vec<R> = s.adj.iter().map(|r| dt(r)).collect(); let uw = dt(&s.u); let h = s.ds - uw; let det = [-dt(&aw), h.mf(2.0), -s.sig]; let zx = [h, -s.sig];
        let ax: Vec<[R; 2]> = (0..n).map(|c| [-aw[c], -s.u[c]]).collect();
        let z: Vec<[R; 3]> = (0..n).map(|c| { let g = &s.g[c]; let mut q = [ax[c][0], ax[c][1] + s.u[c].mf(2.0), R::zero()]; for i in 0..n { for j in 0..n { let x = g[i][j]; q[0] += x * wl[i] * wl[j]; q[1] += x * (wl[i] + wl[j]); q[2] += x; } } q }).collect();
        let bt = if m & 3 == 3 { [R::zero(); 3] } else { std::array::from_fn(|i| z.iter().fold(if i < 2 { zx[i] } else { R::zero() }, |x, q| x + q[i])) };
        if m != 0 && m & 3 != 3 { let (c0, c1, c2) = (det[0].to_f64(), det[1].to_f64(), det[2].to_f64()); let di = (det[1] * det[1] - (det[0] * det[2]).mf(4.0)).to_f64(); let di = if di.abs() < 1e-13f64.max(100.0 * 10f64.powf(-R::DIGITS)) * (c1 * c1 + (c0 * c2).abs()) { 0.0 } else { di };
            if di >= 0.0 { let q = -0.5 * (c1 + c1.signum() * di.sqrt()); roots.push((q / c2, 0.0)); if q != 0.0 { roots.push((c0 / q, 0.0)); } } else { roots.push((-c1 / (2.0 * c2), (-di).sqrt() / (2.0 * c2))); roots.push((-c1 / (2.0 * c2), -(-di).sqrt() / (2.0 * c2))); } }
        Rel { det, bt, zx, z, ax } }).collect();
    Sy { rel, roots, y, m0: -(y * yb * bs.s), yb }
}
#[inline] fn f0(m: usize) -> f64 { m.count_ones() as f64 - 2.0 }
/// pole part of a_S as polynomial in M
#[inline] pub fn pa<R: Real>(m: usize) -> [R; 2] { match m.count_ones() { 0 => [R::zero(), -R::one()], 1 => [R::one(), R::zero()], _ => [R::zero(); 2] } }

/// soft moments T_{S,j} = int (K^2)^j / prod_S P_i, Laurent orders -1, 0
pub fn moments<R: Real>(bs: &Base<R>, s: &Sy<R>, jm: usize) -> Vec<Vec<[Cx<R>; 2]>> {
    let z = [Cx::<R>::zero(); 2]; let mut t = vec![vec![z; jm + 1]; 16]; let mut c = vec![vec![z; jm + 1]; 16];
    for &m in &bs.ord[1..] { let b = &bs.sub[m]; let r = &s.rel[m]; let f = f0(m); let isg = (-b.sig).recip();
        for j in 0..=jm { let n = j + 1; if j == 0 { t[m][0] = b.k; c[m][0] = b.kd; continue; }
            let a1 = t[m][j - 1]; let a2 = if j > 1 { t[m][j - 2] } else { z };
            let mut rh = [Cx::zero(); 2]; for o in 0..2 { let mut v = a1[o].sc(r.det[1].mf((n - 1) as f64) - r.zx[0].mf(f)) + a2[o].sc(r.det[0].mf(n as f64 - 2.0)); if o == 1 { v -= a1[0].sc(r.zx[0].mf(2.0)); }
                for (k, &l) in b.b.iter().enumerate() { let q = m & !(1 << l); v -= c[q][j][o].sc(r.ax[k][1]) + c[q][j - 1][o].sc(r.ax[k][0]); } rh[o] = v.sc(isg); }
            if m == 15 && n == 2 { let (t2, t1, t0) = (t[14][0], t[13][0], t[15][0]); for o in 0..2 { t[m][j][o] = t0[o].sc(s.m0) - t2[o].sc(s.yb) - t1[o].sc(s.y); } }
            else { let g = f - n as f64; let p = rh[0].sc(R::f(g).recip()); t[m][j] = [p, (rh[1] - p.mf(2.0)).sc(R::f(g).recip())]; }
            // d-2
            let a0 = t[m][j]; let mut q = z; for o in 0..2 { let ba = |o: usize| a0[o].sc(r.bt[2]) + a1[o].sc(r.bt[1]) + a2[o].sc(r.bt[0]); let mut v = ba(o).mf(f); if o == 1 { v += ba(0).mf(2.0); } if n == 2 { v += b.kd[o].sc(r.zx[0]); }
                v -= c[m][j - 1][o].sc(r.det[1]); if j > 1 { v -= c[m][j - 2][o].sc(r.det[0]); }
                for (k, &l) in b.b.iter().enumerate() { let e = m & !(1 << l); v += c[e][j][o].sc(r.z[k][2]) + c[e][j - 1][o].sc(r.z[k][1]); if j > 1 { v += c[e][j - 2][o].sc(r.z[k][0]); } } q[o] = v.sc(isg); }
            c[m][j] = q; } }
    t
}
/// sets without the pair {1,2}; a set with the pair follows from a_S = (K_S - (1-y) a_{S-1} - y a_{S-2})/(M - M0), lines 1, 2, X being collinear
pub const NS: [usize; 12] = [0, 1, 2, 4, 8, 5, 6, 9, 10, 12, 13, 14];
pub const NN: usize = 12;
const fn pos() -> [usize; 16] { let mut p = [99; 16]; let mut i = 0; while i < NN { p[NS[i]] = i; i += 1; } p }
pub const PS: [usize; 16] = pos();
pub type St<R> = [Cx<R>; NN];
/// series at infinity in mu = M/R: a0_S = sum_{n>=-1} mu^{-n} (u_n + v_n ln mu), index n+1
pub struct Inf<R> { pub r: f64, pub a: Vec<Vec<[Cx<R>; 2]>> }
pub fn infinity<R: Real>(bs: &Base<R>, s: &Sy<R>, mom: &[Vec<[Cx<R>; 2]>], rs: f64, lr: R, nn: usize) -> Inf<R> {
    let z = Cx::<R>::zero(); let (r1, r2) = (R::f(rs), R::f(rs) * R::f(rs)); let one = R::one();
    let mut a = vec![vec![[z; 2]; nn + 2]; 16]; let mut c = vec![vec![[z; 2]; nn + 2]; 16];
    a[0][0] = [Cx::real(-(r1 * (one - lr))), Cx::real(r1)]; c[0][1] = [Cx::real(-lr), Cx::real(-one)];
    for &m in &NS[1..] { let b = &bs.sub[m]; let r = &s.rel[m]; let f = f0(m); let nf = m.count_ones() as i64 - 2; let d = [r.det[0], r.det[1] * r1, r.det[2] * r2]; let id2 = d[2].recip(); let zx = [r.zx[0], r.zx[1] * r1]; let bt = [r.bt[0], r.bt[1] * r1, r.bt[2] * r2];
        let ax: Vec<[R; 2]> = r.ax.iter().map(|x| [x[0], x[1] * r1]).collect(); let zc: Vec<[R; 3]> = r.z.iter().map(|x| [x[0], x[1] * r1, x[2] * r2]).collect(); let p0 = pa::<R>(m)[0]; let sb: Vec<usize> = b.b.iter().map(|l| m & !(1 << l)).collect();
        for n in 0..=nn as i64 { let i = (n + 1) as usize;
            // a: coefficient of mu^{1-n}
            let mut u = z; let mut v = z; let g = |k: i64| -> [Cx<R>; 2] { if k >= -1 { a[m][(k + 1) as usize] } else { [z; 2] } };
            for (q, k) in [(d[1], n - 1), (d[0], n - 2)] { let x = g(k); u += (x[0].mf(k as f64) - x[1]).sc(q); v += x[1].mf(k as f64).sc(q); }
            let x = g(n - 1); let q = zx[0].mf(-f) * r1; u += x[0].sc(q); v += x[1].sc(q);
            if n == 0 { u -= Cx::real(zx[1] * r1 * p0.mf(2.0)); } if n == 1 { u -= Cx::real(zx[0] * r1 * p0.mf(2.0)); u -= b.kd[1].sc(b.ds * r1); }
            for (k, &q) in sb.iter().enumerate() { let (x, y) = (c[q][i], c[q][i - 1]); u -= (x[0].sc(ax[k][1]) + y[0].sc(ax[k][0])).sc(r1); v -= (x[1].sc(ax[k][1]) + y[1].sc(ax[k][0])).sc(r1); }
            let (u, v) = (u.sc(id2), v.sc(id2)); let e = nf - n;
            a[m][i] = if e != 0 { let ie = R::f(e as f64).recip(); let vn = v.sc(ie); [(u - vn).sc(ie), vn] } else { [if nf == 1 { mom[m][0][1].sc(r1.recip()) } else { z }, u] };
            if m.count_ones() == 3 { continue; }
            // c: coefficient of mu^{2-n}
            let ga = |k: i64| -> [Cx<R>; 2] { if k >= -1 { a[m][(k + 1) as usize] } else { [z; 2] } }; let mut w = [z; 2];
            for (o, k) in [(2, n), (1, n - 1), (0, n - 2)] { let x = ga(k); for h in 0..2 { w[h] += x[h].sc(bt[o]).mf(f); } if k == 0 { w[0] += Cx::real(bt[o] * p0).mf(2.0); }
                if k >= 0 { let j = (k + 1) as usize; if o < 2 { let q = c[m][j]; for h in 0..2 { w[h] -= q[h].sc(d[o]); } } for (l, &e) in sb.iter().enumerate() { let q = c[e][j]; for h in 0..2 { w[h] += q[h].sc(zc[l][o]); } } } }
            if n == 1 { w[0] += b.kd[1].sc(zx[1]); } if n == 2 { w[0] += b.kd[1].sc(zx[0]); }
            c[m][i] = [w[0].sc(id2), w[1].sc(id2)]; } }
    let ir = r1.recip(); let m0 = s.m0 * ir;
    for m in [3usize, 7, 11, 15] { let k = bs.sub[m].k[1]; for n in 0..=nn { let i = n + 1; let (x, y) = (a[m & !1][i - 1], a[m & !2][i - 1]); let p = a[m][i - 1]; let mut q: [Cx<R>; 2] = std::array::from_fn(|h| p[h].sc(m0) - (x[h].sc(s.yb) + y[h].sc(s.y)).sc(ir)); if n == 1 { q[0] += k.sc(ir); } a[m][i] = q; } }
    Inf { r: rs, a }
}
impl<R: Real> Inf<R> { pub fn eval(&self, mu: Cx<R>, l: Cx<R>) -> St<R> { let u = mu.recip(); std::array::from_fn(|k| { let mut v = Cx::zero(); let mut w = Cx::zero(); for x in self.a[NS[k]].iter().rev() { v = v * u + x[0]; w = w * u + x[1]; } (v + w * l) * mu }) } }
/// all sixteen functions; im = 1/(M - M0)
pub fn full<R: Real>(bs: &Base<R>, s: &Sy<R>, st: &St<R>, im: Cx<R>) -> [Cx<R>; 16] { std::array::from_fn(|k| if k & 3 == 3 { (bs.sub[k].k[1] - st[PS[k & !1]].sc(s.yb) - st[PS[k & !2]].sc(s.y)) * im } else { st[PS[k]] }) }
pub fn radius<R>(s: &Sy<R>, m: (f64, f64)) -> f64 { s.roots.iter().map(|r| (m.0 - r.0).hypot(m.1 - r.1)).fold(1e300, f64::min) }
pub struct Tay<R> { pub m: Cx<R>, pub nt: usize, pub t: Vec<St<R>> }
/// Taylor expansion of a0 in (M-m)/rho
pub fn taylor<R: Real>(bs: &Base<R>, s: &Sy<R>, inv: &[R], m: Cx<R>, st: &St<R>, nt: usize, rho: R) -> Tay<R> {
    let z = Cx::<R>::zero(); let mut t = vec![[z; NN]; nt + 1]; let mut c = vec![[z; 10]; nt + 1]; t[0] = *st; let m2 = m * m;
    for (i, &k) in NS.iter().enumerate() { let b = &bs.sub[k]; let r = &s.rel[k]; let f = f0(k); let ns = b.b.len(); let top = ns == 3;
        let s3 = |p: &[R; 3]| -> [Cx<R>; 3] { [Cx::real(p[0]) + m.sc(p[1]) + m2.sc(p[2]), (Cx::real(p[1]) + m.sc(p[2]).mf(2.0)).sc(rho), Cx::real(p[2] * rho * rho)] }; let s2 = |p: &[R; 2]| -> [Cx<R>; 2] { [Cx::real(p[0]) + m.sc(p[1]), Cx::real(p[1] * rho)] };
        let (r0, z0) = if k == 0 { ([R::zero(), R::f(2.0), R::zero()], [R::one(), R::zero()]) } else { (r.det, r.zx) }; let det = s3(&r0); let id = det[0].recip(); let d1 = -(det[1] * id); let d2 = -(det[2] * id);
        let btr = if k == 0 { [R::one(), R::zero(), R::zero()] } else { r.bt }; let bt = s3(&btr).map(|x| x * id); let zx = s2(&z0).map(|x| x * id); let p = s2(&pa::<R>(k)); let kd1 = b.kd[1];
        let mut zc = [[z; 3]; 3]; let mut ax = [[z; 2]; 3]; let mut sb = [0usize; 3]; for l in 0..ns { zc[l] = s3(&r.z[l]).map(|x| x * id); ax[l] = s2(&r.ax[l]).map(|x| -(x * id).sc(rho)); sb[l] = PS[k & !(1 << b.b[l])]; }
        // terms with the pole part of a and with the ordinary integrals: low orders only
        let mut sc = [z; 5]; let mut sa = [z; 4]; if ns < 2 { for j in 0..2 { for q in 0..3 { sc[j + q] += (p[j] * bt[q]).mf(2.0); } for q in 0..2 { sa[j + q] -= (p[j] * zx[q]).sc(rho).mf(2.0); } } } for q in 0..2 { sc[q] += zx[q] * kd1; } sa[0] -= (kd1 * id).sc(b.ds * rho);
        let zxf = zx.map(|x| x.mf(-f).sc(rho)); let btf = bt.map(|x| x.mf(f));
        for n in 0..=nt {
            if !top { let mut v = if n < 5 { sc[n] } else { z }; if ns != 2 { for j in 0..3.min(n + 1) { v += btf[j] * t[n - j][i]; } }
                for l in 0..ns { let e = sb[l]; for j in 0..3.min(n + 1) { v += zc[l][j] * c[n - j][e]; } } if n > 0 { v += d1 * c[n - 1][i]; } if n > 1 { v += d2 * c[n - 2][i]; } c[n][i] = v; }
            if n == nt { break; }
            let mut a = if n < 4 { sa[n] } else { z }; if ns != 2 { a += zxf[0] * t[n][i]; if n > 0 { a += zxf[1] * t[n - 1][i]; } }
            for l in 0..ns { let e = sb[l]; a += ax[l][0] * c[n][e]; if n > 0 { a += ax[l][1] * c[n - 1][e]; } }
            if n > 0 { a += d1 * t[n][i].mf(n as f64); } if n > 1 { a += d2 * t[n - 1][i].mf((n - 1) as f64); }
            t[n + 1][i] = a.sc(inv[n + 1]); } }
    Tay { m, nt, t }
}
impl<R: Real> Tay<R> { pub fn eval(&self, m: Cx<R>, irho: R) -> St<R> { let u = (m - self.m).sc(irho); let mut v = self.t[self.nt]; for n in (0..self.nt).rev() { let c = &self.t[n]; for k in 0..NN { v[k] = v[k] * u + c[k]; } } v } }
/// the same from the series method: N words, nt terms, step h = 1/ih, nodes +-1, +-3, .. (nn of them)
pub fn kexp_fr<const N: usize>(g8: &Geo<8>, phase: f64, nt: usize, frac: f64, ih: i64, nn: i64) -> Kexp {
    fitted::<N>(g8,phase,nt,frac,ih,nn,None)
}
pub(crate) fn fitted<const N: usize>(g8: &Geo<8>, phase: f64, nt: usize, frac: f64, ih: i64, nn: i64, requested: Option<usize>) -> Kexp {
    let mt = |a: &Vec<Vec<Fp<8>>>| -> Vec<Vec<Fp<N>>> { a.iter().map(|r| r.iter().map(conv).collect()).collect() }; let g: Geo<N> = Geo { y: mt(&g8.y), gram: mt(&g8.gram), ginv: mt(&g8.ginv), r2: g8.r2.map(|x| conv(&x)), rq: g8.rq.map(|x| conv(&x)), qp: g8.qp.map(|x| conv(&x)), s: conv(&g8.s), m2: g8.m2, r: g8.r.clone() };
    let cx = Ctx::<N>::get(); let nodes: Vec<i64> = (0..nn).map(|i| 2 * i - nn + 1).collect(); let h = Fp::<N>::one().div(&Fp::from_i64(ih)); let n = nodes.len();
    let v: Vec<(Vec<C<N>>, Vec<C<N>>)> = nodes.iter().map(|k| { oneloop_live::stop::check(); let e = h.mul_i64(*k); let f = cx.exp(&(e * cx.euler)) * Fp::from_i64(*k); let (a, b) = crate::tri6::ordfr::transport(cx, &g, &e, phase, nt, frac, requested.is_some()); (a.iter().map(|x| x.scale(&f)).collect(), b.iter().map(|x| x.scale(&f)).collect()) }).collect();
    let m: Vec<Vec<Fp<N>>> = nodes.iter().map(|k| (0..n).map(|j| Fp::from_i64(k.pow(j as u32))).collect()).collect(); let (iv, _) = crate::tri6::lin::inv_det(&m);
    let get = |w: usize| -> Vec<Vec<C<6>>> { (0..16).map(|s| (0..4).map(|j| { if j == 3 { return C::ZERO; } let mut x = C::<N>::ZERO; for i in 0..n { let y = if w == 0 { v[i].0[s] } else { v[i].1[s] }; x += y.scale(&iv[j][i]); } convc(&x.scale(&h.powi(1 - j as i64))) }).collect()).collect() };
    let mut k = Kexp { d4: get(0), d2: get(1), name: format!("{} bit phase={phase} nt={nt} frac={frac} h=1/{ih} nodes={nn}", 64 * N) }; if let Some(n) = requested {
        // Exact list from theory: UV poles in d=4, scaleless massless tadpoles,
        // real tadpoles and bubbles at or below threshold, and the
        // constant term of exp(gamma*eps) Gamma(eps) for unit mass.
        // In d-2 the on-shell bubble has Gamma(1+eps)/(-1-2eps)
        // and the two-mass bubble is finite. No magnitude cut.
        for m in 1..16usize {
            let residue = match m.count_ones() {
                1 => -g8.m2[m.trailing_zeros() as usize],
                2 => 1,
                _ => 0,
            };
            let pole = C::real(Fp::from_i64(residue));
            assert!((k.d4[m][0]-pole).log2abs() < -((n+2) as f64)*std::f64::consts::LOG2_10,
                    "ordinary pole of subset {m} missed requested accuracy");
            k.d4[m][0]=pole;
            match m {
                1|2 => {k.d4[m].fill(C::ZERO); k.d2[m].fill(C::ZERO);}
                4|8|5|10|12 => {
                    for x in k.d4[m].iter_mut().chain(&mut k.d2[m]) { x.im=Fp::ZERO; }
                    if matches!(m,4|8) { k.d2[m][1]=C::ZERO; }
                    else { k.d2[m][0]=C::ZERO; }
                }
                _=>()
            }
        }
    } else { k.exact_poles(g8); }
    k
}
impl Kexp {
    /// the poles in d dimensions are exact numbers: -m^2 for one line, 1 for two lines, 0 otherwise (no infrared poles); in d-2 dimensions those that vanish are set to zero.
    /// Small y amplifies violations of these values, so that the noise of the fit must be removed. A deviation above 1e-12 is an error.
    pub fn exact_poles(&mut self, g: &Geo<8>) { for m in 0..16usize { let e = match m.count_ones() { 1 => -g.m2[m.trailing_zeros() as usize], 2 => 1, _ => 0 }; let x = C { re: Fp::from_i64(e), im: Fp::ZERO }; if m > 0 { let d = (self.d4[m][0] - x).log2abs(); assert!(d < -40.0, "pole of set {}: 2^{}", m, d); self.d4[m][0] = x; }
        for v in [&mut self.d4[m], &mut self.d2[m]] { for x in v.iter_mut() { if x.re.is_zero() || x.re.log2() < -46.0 { x.re = Fp::ZERO; } if x.im.is_zero() || x.im.log2() < -46.0 { x.im = Fp::ZERO; } } } } }
}
