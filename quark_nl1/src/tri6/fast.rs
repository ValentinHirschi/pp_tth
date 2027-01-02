//! Four-dimensional remainder: integral over b on the ray b = 1/(1+i t) at fixed y, and over y.
use crate::tri6::four::*;
use crate::tri6::fpx::Ctx;
use crate::tri6::graphs::*;
use crate::tri6::rules::*;
use crate::tri6::numer::*;
use crate::tri6::real::*;
use crate::tri6::red::*;

pub struct Fast<R> { pub bs: Base<R>, pub rg: RGeo<R>, pub mo: Mon, pub fnm: Fnum<R>, pub lam: Vec<Vec<((u8, u8, u8), R, R)>>, pub cx: &'static Ctx<6>, pub ru: Rules<R>, pub o: Opt, inv: Vec<R> }
#[derive(Clone, Copy, Debug, Default)]
pub struct Info { pub steps: usize, pub nodes: usize, pub pole: f64, pub clear: f64, pub tail: f64, pub size: [f64; NG], pub po: [(f64, f64); NG] }
impl<R: Real> Fast<R> {
    pub fn make(geo: &crate::tri6::ordinary::Geo<8>, nums: &[Num], k: &Kexp, lam: &[Vec<((u8, u8, u8), Hp, Hp)>], o: Opt) -> Self { let j = o.jit; let mo = Mon::new(); let fnm = fnum(&mo, nums, j); Fast { bs: base(geo, k, j), rg: rgeo(geo, j), fnm, mo, lam: lam.iter().map(|v| v.iter().map(|(k, a, b)| (*k, R::hpj(a, j), R::hpj(b, j))).collect()).collect(), cx: Ctx::get(), ru: rules(&o), inv: (0..=o.nt + 1).map(|n| if n == 0 { R::zero() } else { R::f(n as f64).recip() }).collect(), o } }
    pub fn at_y(&self, y: R, yb: R) -> ([Cx<R>; NG], Info) { oneloop_live::stop::check();
        let (bs, o) = (&self.bs, &self.o); let s = system(bs, y, yb); let red = reduce(&self.mo, bs, &self.rg, &self.fnm, y, yb, o.alt); let mm = red.iter().map(|x| x.1).max().unwrap(); let mom = moments(bs, &s, mm.max(1));
        let am0 = -s.m0; let m0f = am0.to_f64(); let rmax = s.roots.iter().map(|r| r.0.hypot(r.1)).fold(0.0, f64::max).max(m0f); let tmax = o.far * rmax / m0f; let lr = Cx::real(R::f(rmax)).ln(self.cx).re; let inf = infinity(bs, &s, &mom, rmax, lr, o.ninf);
        // reference: lambda at this y as polynomial in b
        let mut l0 = [[R::zero(); NB]; NG]; let mut l1 = l0; for f in 0..NG { for ((i, j, l), a, b) in &self.lam[f] { let mut yp = R::one(); for _ in 0..*l { yp = yp * y; } let mut bi = 1.0; for q in 0..=*j { l0[f][(i + q) as usize] += (*a * yp).mf(bi); l1[f][(i + q) as usize] += (*b * yp).mf(bi); bi = -bi * (j - q) as f64 / (q as f64 + 1.0); } } }
        // zeros of the determinants in w = M/M0 - 1; the ray w = i exp(-i tilt) t is turned away from them (all physical singularities are at real M)
        let wr: Vec<(f64, f64)> = s.roots.iter().map(|r| (-r.0 / m0f - 1.0, -r.1 / m0f)).filter(|x| x.0.hypot(x.1) > 1e-5 && x.0.is_finite()).collect();
        let score = |tl: f64| -> f64 { let (c, q) = (tl.sin(), tl.cos()); wr.iter().map(|x| { let h = x.0.hypot(x.1); if x.0 * c + x.1 * q > 0.0 { (x.0 * q - x.1 * c).abs() / h } else { 1.0 } }).fold(1.0, f64::min) };
        let mut tl = o.tilt; let mut sb = score(tl); if sb < 0.35 { for k in 1..=9 { for g in [1.0, -1.0] { let x = o.tilt + g * 0.1 * k as f64; if x.abs() > 0.95 { continue; } let q = score(x); if q > sb + 0.02 { sb = q; tl = x; } } } }
        let dir = Cx::new(R::f(tl.sin()), R::f(tl.cos())); let dn = dir; let z = Cx::<R>::zero();
        let at = |t: R| -> Cx<R> { -(Cx::real(am0) + dn.sc(am0 * t)) }; let mut acc = [z; NG]; let mut nodes = 0; let mut pole = 0f64; let mut size = [0f64; NG]; let mut pc = [z; NG];
        let flat: Vec<Vec<(usize, usize, R, R)>> = red.iter().map(|x| (0..CH).filter(|&i| !(x.2[i].is_zero() && x.3[i].is_zero())).map(|i| (i / NB, i % NB, x.2[i], x.3[i])).collect()).collect();
        let mut add = |t: R, wt: R, st: &St<R>, nodes: &mut usize| { *nodes += 1; let m = at(t); let st = full(bs, &s, st, (m - Cx::real(s.m0)).recip()); let b = (Cx::one() + dn.sc(t)).recip(); let mut mp = [Cx::one(); MM + 2]; for i in 1..MM + 2 { mp[i] = mp[i - 1] * m; }
            let mut ch = [[z; NB]; NG]; let mut po = [[z; NB]; NG];
            for ((k, n, _, _), fl) in red.iter().zip(&flat) { let pa = pa::<R>(*k); let mut j0 = mp[*n] * st[*k]; let mut jp = mp[*n] * (Cx::real(pa[0]) + m.sc(pa[1])); for i in 0..*n { j0 -= mp[n - 1 - i] * mom[*k][i][1]; jp -= mp[n - 1 - i] * mom[*k][i][0]; }
                if pa[0].is_zero() && pa[1].is_zero() && *n == 0 { for &(f, q, a, _) in fl { ch[f][q] += j0.sc(a); } } else { for &(f, q, a, c) in fl { ch[f][q] += j0.sc(a) + jp.sc(c); po[f][q] += jp.sc(a); } } }
            // ln M = 1 + a_0/M ; <reference> = lambda (1/eps - ln M + 1)
            let l = -(st[0] * m.recip()); for f in 1..NG { for q in 0..NB { ch[f][q] -= l.sc(l0[f][q]) + Cx::real(l1[f][q]); po[f][q] -= Cx::real(l0[f][q]); } }
            let w = b * dn.sc(wt); for f in 0..NG { let mut v = z; let mut p = z; for q in (0..NB).rev() { v = v * b + ch[f][q]; p = p * b + po[f][q]; } acc[f] += v * w; pole += (p * w).abs(); pc[f] += p * w; size[f] += (v * w).abs(); } };
        // tail |M| > far rmax: b = M0/M, term by term; the powers that do not converge cancel (measured in tail)
        let mut act = [z; NG]; let tm = R::f(tmax); let mu = at(tm).sc(R::f(rmax).recip()); let lmu = mu.ln(self.cx); let mut tail = 0f64;
        { let rr = R::f(rmax); let rp = |k: i64| -> R { let b = if k < 0 { rr.recip() } else { rr }; let mut v = R::one(); for _ in 0..k.abs() { v = v * b; } v }; let kn = o.ninf + 4; const K0: i64 = 6; let mut mz = [R::one(); NB]; for q in 1..NB { mz[q] = mz[q - 1] * s.m0; }
            for f in 0..NG { let mut co = vec![[z; 2]; kn + K0 as usize]; let mut ab = [0f64; K0 as usize + 2]; let mut put = |k: i64, u: Cx<R>, v: Cx<R>, co: &mut Vec<[Cx<R>; 2]>| { let i = (k + K0) as usize; if i < co.len() { co[i][0] += u; co[i][1] += v; if k < 2 { ab[i] += u.abs() + v.abs(); } } };
                for (kk, n, r0, r1) in &red { let pa = pa::<R>(*kk); for q in 0..NB { let (a, c) = (r0[f * NB + q], r1[f * NB + q]); if a.is_zero() && c.is_zero() { continue; } let (n, q) = (*n as i64, q as i64); let g = mz[q as usize] * rp(n - q);
                    for (i, x) in inf.a[*kk].iter().enumerate() { put(i as i64 - 1 + q + 1 - n, x[0].sc(a * g), x[1].sc(a * g), &mut co); } for j in 0..2 { if !pa[j].is_zero() { put(q + 1 - n - j as i64, Cx::real(pa[j] * c * g * rp(j as i64)), z, &mut co); } }
                    for j in 0..n { let t = mom[*kk][j as usize]; let g = mz[q as usize] * rp(n - 1 - j - q); put(q + 2 + j - n, -(t[1].sc(a * g) + t[0].sc(c * g)), z, &mut co); } } }
                if f > 0 { for q in 0..NB { let g = mz[q] * rp(-(q as i64)); put(q as i64 + 1, Cx::real(-(l0[f][q] * (R::one() - lr) + l1[f][q]) * g), Cx::real(l0[f][q] * g), &mut co); } }
                for i in 0..K0 as usize + 2 { if ab[i] > 0.0 { tail = tail.max((co[i][0].abs() + co[i][1].abs()) / ab[i]); } }
                let im = mu.recip(); let mut pw = im; for k in 2..kn as i64 { let c = co[(k + K0) as usize]; let h = R::f((k - 1) as f64).recip(); act[f] += pw * ((c[0] + c[1] * lmu).sc(h) + c[1].sc(h * h)); pw = pw * im; } } }
        let mut cur = tm; let mut st = inf.eval(mu, lmu); let mut steps = 0; let mut fail = false;
        while cur.to_f64() > 0.0 { oneloop_live::stop::check(); steps += 1; if steps > 200 { fail = true; break; } let m = at(cur); let rad = radius(&s, m.f()); let rho = R::f(rad); let ir = rho.recip(); let ta = taylor(bs, &s, &self.inv, m, &st, o.nt, rho); let mut nx = cur - R::f(o.frac * rad / m0f);
            if nx.to_f64() < 0.0 { nx = R::zero(); } let len = cur - nx; for (x, w) in &self.ru.gl { let t = nx + len * *x; add(t, len * *w, &ta.eval(at(t), ir), &mut nodes); } if nx.is_zero() { break; } st = ta.eval(at(nx), ir); cur = nx; }
        if fail { acc = [Cx::real(R::f(f64::NAN)); NG]; } for f in 0..NG { acc[f] += act[f]; size[f] += act[f].abs(); }
        (acc, Info { steps, nodes, pole: pole / (1e-300 + size.iter().sum::<f64>()), clear: sb, tail, size, po: pc.map(|x| x.f()) })
    }
    /// remainder, node by node
    pub fn run(&self) -> ([Cx<R>; NG], Vec<([Cx<R>; NG], Info)>) { let v: Vec<_> = self.ru.y.iter().map(|(y, yb, _)| self.at_y(*y, *yb)).collect(); let mut t = [Cx::zero(); NG]; for ((_, _, w), (x, _)) in self.ru.y.iter().zip(&v) { for f in 0..NG { t[f] += x[f].sc(*w); } } (t, v) }
}
pub fn norm(ev: &Event, cx: &Ctx<6>) -> Hp { let s = Hp::from_rat(&ev.s); let k = (cx.pi * cx.pi).mul_u64(16).recip(); let mt = crate::masses::mt(); let mt = Hp::from_rat(&crate::tri6::exact::q(mt.0, mt.1)); k * k * (s * s * mt * mt).recip() }
