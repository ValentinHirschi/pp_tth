//! One set of one-loop integrals for q36, mixed8, q11 and the lower orders together.
//! The method and the formulas are those of crate::lower::flow::run at dd = 0 (common shift x of all squared masses, transport from -i infinity to 0).
//! Differences: integrals with the same matrix S of invariants are computed once; the number of orders in e is a parameter; a series stops when its terms
//! no longer change the sum; empty sectors are skipped.
use crate::lower::exact::*;
use crate::lower::fl::*;
use std::collections::BTreeMap;

pub struct T { pub n: usize, pub xs: Q, pub gam: Vec<(usize, Q)> }
#[derive(Default)]
pub struct Pool { pub t: Vec<T>, key: BTreeMap<(usize, Vec<Q>), usize> }
impl Pool {
    /// index of the integral with this matrix; adds it and everything below it when new
    pub fn find(&mut self, s: &[Vec<Q>]) -> usize {
        let n = s.len(); let mut inv: Vec<(Q, Vec<Q>, usize)> = (0..n).map(|i| { let mut r = s[i].clone(); r.sort(); (s[i][i].clone(), r, i) }).collect(); inv.sort();
        let ix: Vec<usize> = inv.iter().map(|x| x.2).collect(); let s: Vec<Vec<Q>> = ix.iter().map(|&i| ix.iter().map(|&j| s[i][j].clone()).collect()).collect();
        let key = (n, s.iter().flatten().cloned().collect::<Vec<Q>>()); if let Some(i) = self.key.get(&key) { return *i; }
        let mut subs = vec![]; if n > 1 { for i in 0..n { let r: Vec<Vec<Q>> = (0..n).filter(|a| *a != i).map(|a| (0..n).filter(|b| *b != i).map(|b| s[a][b].clone()).collect()).collect(); subs.push(self.find(&r)); } }
        let t = if n > 1 && s.iter().all(|r| r.iter().all(|x| x.is_zero())) { assert!(n == 2); T { n, xs: Q::zero(), gam: subs.iter().map(|i| (*i, q(1, 4))).collect() } }
            else { let sol = solve(&s); T { n, xs: sol[n].clone(), gam: if n == 1 { vec![] } else { (0..n).filter(|&i| !sol[i].is_zero()).map(|i| (subs[i], sol[i].clone())).collect() } } };
        self.t.push(t); self.key.insert(key, self.t.len() - 1); self.t.len() - 1
    }
}
/// [S 1; 1 0] (g, x*) = (0, 1/2)
fn solve(s: &[Vec<Q>]) -> Vec<Q> {
    let n = s.len(); let mut a: Vec<Vec<Q>> = s.iter().map(|r| { let mut r = r.clone(); r.push(qi(1)); r.push(qi(0)); r }).collect(); let mut l = vec![qi(1); n]; l.push(qi(0)); l.push(q(1, 2)); a.push(l);
    for c in 0..=n { let p = (c..=n).find(|&r| !a[r][c].is_zero()).expect("singular system of a one-loop integral"); a.swap(c, p); let w = a[c][c].inv(); for j in c..n + 2 { a[c][j] = &a[c][j] * &w; }
        for r in 0..=n { if r == c || a[r][c].is_zero() { continue; } let f = a[r][c].clone(); for j in c..n + 2 { let y = &f * &a[c][j]; a[r][j] = &a[r][j] - &y; } } }
    a.into_iter().map(|mut r| r.pop().unwrap()).collect()
}
/// constants of the regular sector at x = 0, orders e^-2 .. e^(M-3); one order is lost in collinear triangles, so the last one must not be used
pub fn run<const N: usize, const M: usize>(cx: &Ctx<N>, tp: &[T], other: bool) -> Vec<Ser<N, M>> {
    let bits = 64 * N as i64 + 8; let nt = tp.len(); let small = |a: i64, big: i64| a == i64::MIN || (big != i64::MIN && a < big - bits - 2);
    let gam: Vec<Vec<(usize, Fl<N>)>> = tp.iter().map(|t| t.gam.iter().map(|(j, g)| (*j, q_to_fl(g))).collect()).collect(); let xs: Vec<Fl<N>> = tp.iter().map(|t| q_to_fl(&t.xs)).collect();
    let mut rmax = 1f64; let mut rmin = f64::INFINITY; for x in &xs { let a = x.to_f64().abs(); rmax = rmax.max(a); if a > 0.0 { rmin = rmin.min(a); } }
    let mut lx = (rmax * 4.0).log2().ceil() as i64; let lend = (rmin / 4.0).log2().floor() as i64 - other as i64;
    // the other path has its points between those of the first one
    let c = if other { Fl::from_i64(11).shl(-3) } else { Fl::one() }; let lc = if other { cx.ln(c) } else { Fl::ZERO };
    let xpt = |l: i64| Cx::<N>::new(Fl::ZERO, -c.shl(l)); let lnx = |l: i64| Cx::new(cx.ln2.mul_i(l) + lc, -cx.pi.shl(-1)); let zz = Ser::<N, M>::ZERO;
    let inv: Vec<Fl<N>> = (0..2 * bits as u64 + 8).map(|k| if k == 0 { Fl::ZERO } else { Fl::one().div_u(k) }).collect();
    let tt: Ser<N, M> = cx.gam1::<M>(1).divlin(-2, 1).shift(1);
    // large x: exponent 2-n-k-e
    let xi = xpt(lx).recip(); let mut ser: Vec<Vec<Ser<N, M>>> = Vec::with_capacity(nt);
    for (i, t) in tp.iter().enumerate() {
        let n = t.n as i64; let mut v: Vec<Ser<N, M>> = Vec::with_capacity(bits as usize / 2 + 9); let mut big = i64::MIN; let mut low = 0; let kmax = bits / 2 + 8;
        if n == 1 { let m = xi.scale(-xs[i]); let mut c = tt.cmul(xpt(lx)); v.push(c); big = c.mag(); for k in 0..kmax - 1 { if m.is_zero() { break; } c = c.lin(2 * (1 - k), -1).cmul(m).scale(inv[k as usize + 1]); v.push(c); if small(c.mag(), big) { low += 1; if low > 2 { break; } } else { low = 0; } } }
        else { let xr = xi.scale(xs[i]); let ln = gam[i].iter().map(|(j, _)| ser[*j].len()).max().unwrap_or(0) as i64;
            for k in 0..kmax {
                let mut a = zz; if k < ln { for (j, g) in &gam[i] { if let Some(x) = ser[*j].get(k as usize) { a.add_scaled(x, *g); } } a = a.cmul(xi); } if k > 0 { a = a + v[k as usize - 1].cmul(xr); }
                a = a.lin(2 * (3 - n - k), -1).scale(inv[(n + 2 * k - 1) as usize]); for z in a.c.iter_mut() { *z = -(z.shl(1)); } v.push(a); let m = a.mag(); big = big.max(m); if small(m, big) { low += 1; if low > 2 { break; } } else { low = 0; } } }
        ser.push(v);
    }
    let sum = |v: &[Ser<N, M>]| { let mut s = zz; for t in v.iter().rev() { s = s + *t; } s };
    let pref: Ser<N, M> = Ser::expe(-lnx(lx)); let mut val: Vec<Ser<N, M>> = ser.iter().map(|v| sum(v).mul(&pref)).collect();
    // Taylor steps x -> x/2
    let kt = bits + 8; let mut buf: Vec<Vec<Ser<N, M>>> = vec![Vec::with_capacity(kt as usize + 1); nt];
    while lx > lend {
        oneloop_live::stop::check();
        let x0 = xpt(lx); let h = -x0.shl(-1);
        for i in 0..nt {
            let n = tp[i].n as i64; let d = (x0 - Cx::real(xs[i])).recip(); let hd = -(h * d); let mut v = std::mem::take(&mut buf[i]); v.clear(); v.push(val[i]); let mut s = val[i]; let mut big = s.mag(); let mut low = 0;
            for k in 0..kt { let c = v[k as usize]; let mut r = if n == 1 { c.lin(2 * (1 - k), -1).cmul(-hd) } else { c.lin(2 * k + n - 3, 1).cmul(hd) }.scale(inv[k as usize + 1]);
                if n > 1 { let mut a = zz; let mut any = false; for (j, g) in &gam[i] { if let Some(b) = buf[*j].get(k as usize + 1) { a.add_scaled(b, *g); any = true; } } if any { r = r + a.cmul(d); } }
                v.push(r); s = s + r; let m = r.mag(); big = big.max(m); if small(m, big) { low += 1; if low > 2 { break; } } else { low = 0; } }
            val[i] = s; buf[i] = v;
        }
        lx -= 1;
    }
    // expansion at x = 0; sectors x^n, x^(n-e), x^(n+1/2-e), x^(n-e) ln x ; an empty list is a sector that vanishes
    let x0 = xpt(lx); let xinv = x0.recip(); let l0 = lnx(lx); let len = bits as usize / 2 + 18; let pe: Ser<N, M> = Ser::expe(-l0); let ps: [Ser<N, M>; 4] = [Ser::one(), pe, pe.cmul(cx.cexp(l0.shl(-1))), pe.cmul(l0)];
    let sg = [(0i64, 0i64), (0, -1), (1, -1), (0, -1)]; let mut z: Vec<[Vec<Ser<N, M>>; 4]> = Vec::with_capacity(nt); let mut res = vec![];
    for (i, t) in tp.iter().enumerate() {
        let n = t.n as i64; let mut out: [Vec<Ser<N, M>>; 4] = Default::default();
        if n == 1 { if t.xs.is_zero() { out[1] = vec![zz, tt.cmul(x0)]; } else { assert!(t.xs == qi(-1), "tadpole mass"); let mut c = tt; out[0].push(c); let big = c.mag(); for k in 0..len as i64 - 1 { c = c.lin(2 * (1 - k), -1).cmul(x0).scale(inv[k as usize + 1]); out[0].push(c); if k > 2 && small(c.mag(), big) { break; } } }
            res.push(out[0].first().copied().unwrap_or(zz)); z.push(out); continue; }
        let src = |s: usize, k: usize| { let mut a = zz; for (j, g) in &gam[i] { if let Some(x) = z[*j][s].get(k) { a.add_scaled(x, *g); } } a }; let slen = |s: usize| gam[i].iter().map(|(j, _)| z[*j][s].len()).max().unwrap_or(0);
        let kap2 = n - 3; let mut hv = vec![Ser::<N, M>::one()]; let hom;
        if !t.xs.is_zero() {
            let xr = xs[i].recip(); hom = 0;
            for s in [0usize, 3, 1, 2] { let (a, b) = sg[s]; let mut ls = slen(s); if s == 1 { ls = ls.max(out[3].len()); } if ls == 0 { continue; }
                let mut v = vec![if s > 0 { src(s, 0).scale(-xr) } else { zz }]; let mut big = v[0].mag(); let mut low = 0;
                for k in 0..len - 1 { let kk = k as i64; let mut r = v[k].lin(2 * kk + a + kap2, b + 1).cmul(x0);
                    if s == 1 && !out[3].is_empty() { let g = |k: usize| out[3].get(k).copied().unwrap_or(zz); r = r + g(k).cmul(x0) - g(k + 1).scale(xs[i]) - src(3, k + 1); }
                    let r = r.divlin(2 * kk + 2 + a, b); let r = if k + 1 < slen(s) { r - src(s, k + 1) } else { r }.scale(xr); v.push(r); let m = r.mag(); big = big.max(m); if k > 2 && small(m, big) { low += 1; if low > 2 { break; } } else { low = 0; } }
                out[s] = v; }
            for k in 0..len - 1 { let kk = k as i64; let r = hv[k].lin(2 * kk + kap2, 1).divlin(2 * kk + 2, 0).cmul(x0).scale(xr); hv.push(r); if k > 2 && small(r.mag(), 1) { break; } }
        } else {
            assert!(n == 2 || n == 3, "vanishing singular point for {n} lines"); hom = if n == 2 { 2 } else { 1 };
            for s in [0usize, 3, 1, 2] { let (a, b) = sg[s]; let mut ls = slen(s); if s == 1 { ls = ls.max(slen(3)).max(out[3].len() + 1); } if ls == 0 { continue; } out[s] = vec![zz; ls]; if s == 1 && out[3].is_empty() { out[3] = vec![zz; 1]; }
                for k in 0..ls - 1 { let kk = k as i64; let mut r = src(s, k + 1).cmul(xinv).lin(2 * kk + 2 + a, b); let (da, db) = (2 * kk + a + kap2, b + 1); let o3 = out[3].get(k).copied().unwrap_or(zz);
                    if s == 1 { r = r + src(3, k + 1).cmul(xinv) - o3; }
                    if da == 0 && db == 0 { if s == 1 { assert!(o3.mag() == i64::MIN); out[3][k] = r + o3; } else { assert!(r.mag() < -(40 * N as i64), "resonance in sector {s}"); } out[s][k] = zz; }
                    else if da == 0 { out[s][k] = r.shift(-1).scale(Fl::one().div_i(db)); } else { out[s][k] = r.divlin(da, db); } } }
        }
        let mut part = zz; for s in 0..4 { if !out[s].is_empty() { part = part + sum(&out[s]).mul(&ps[s]); } }
        let hval = sum(&hv).mul(&ps[hom]); let c = (val[i] - part).div(&hval); if out[hom].len() < hv.len() { out[hom].resize(hv.len(), zz); } for (k, a) in hv.iter().enumerate() { if a.mag() != i64::MIN { out[hom][k] = out[hom][k] + a.mul(&c); } }
        res.push(out[0].first().copied().unwrap_or(zz)); z.push(out);
    }
    res
}
