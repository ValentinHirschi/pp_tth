//! Scalar one-loop integrals with one shifted line from the exact linear system in an added mass eta.
//!
//! I_S(alpha) = int d^dk/(i pi^(d/2)) 1/( P_b^alpha prod_{i in S} P_i ),  P_i = m_i^2 + eta - (k+r_i)^2.
//! For every subset S (|S| = n) the pair J = I_S(alpha-1), I = I_S(alpha) and K = alpha I_S(alpha+1) obey
//!   (DA + 2 eta GA) J' = -(n+alpha-d)   GA J + sum_i B_i J'_{S\i} - (alpha-1) h I
//!   (DA + 2 eta GA) I' = -(n+alpha-d+1) GA I + sum_i B_i I'_{S\i} - h K
//!   (DF + 2 eta GF) K  =  (n+alpha-d) GA J + (n+2 alpha-d) h I - sum_i B_i J'_{S\i} + sum_i V_i(eta) I'_{S\i}
//! which follow from integration by parts at fixed d. DA, GA belong to the Cayley matrix Y_SS, DF, GF to
//! Y with the dressed line added, B = adj(Y_SS) 1, u = Y_Sb, h = DA - B.u, V = adj(Y_SS + 2 eta) (u + 2 eta).
//! Boundary: eta -> infinity, where only the vacuum integral of the total power survives.
use crate::dressed::fpx::*;
use crate::dressed::numer::{adj, det, q};
use crate::dressed::reduce::Family;
use numerica::domains::rational::Rational;

#[derive(Clone, Debug, PartialEq)]
pub enum Kind {
    Tad,
    Full,
    /// single massless line at light-like distance from b: I = T(alpha+1)
    LightBc,
    /// two massless lines at light-like distance (Y_SS = 0): reducible for every eta
    Pair(usize, usize),
}
#[derive(Clone)]
pub struct Sec {
    pub mask: u8,
    pub n: usize,
    pub kind: Kind,
    /// (sector index of S without line i, B_i, V0_i, V1_i)
    pub subs: Vec<(usize, Rational, Rational, Rational)>,
    pub da: Rational,
    pub ga: Rational,
    pub df: Rational,
    pub gf: Rational,
    pub h: Rational,
    pub delta: Rational, // Y_xb - Y_yb for Pair
}
pub struct System {
    pub secs: Vec<Sec>,
    pub index: Vec<usize>, // mask -> position (usize::MAX when absent)
    pub sing: Vec<Rational>, // finite nonzero singular points eta_k
}
fn sum_all(m: &[Vec<Rational>]) -> Rational {
    let mut s = q(0);
    for r in m {
        for x in r {
            s += x;
        }
    }
    s
}
impl System {
    pub fn new(fam: &Family, tops: &[u8]) -> System {
        let n = fam.n();
        let mut masks: Vec<u8> = (0..(1u16 << n)).map(|x| x as u8).filter(|m| *m == 0 || tops.iter().any(|t| m & !t == 0)).collect();
        // a Pair needs its two singles, they are always present because subsets are closed
        masks.sort_by_key(|m| (m.count_ones(), *m));
        let mut index = vec![usize::MAX; 1 << n];
        for (i, m) in masks.iter().enumerate() {
            index[*m as usize] = i;
        }
        let mut sing: Vec<Rational> = vec![];
        let two = q(2);
        let secs = masks
            .iter()
            .map(|&mask| {
                let s: Vec<usize> = (0..n).filter(|i| mask >> i & 1 == 1).collect();
                let ns = s.len();
                let z = q(0);
                let mut sec = Sec { mask, n: ns, kind: Kind::Tad, subs: vec![], da: z.clone(), ga: z.clone(), df: z.clone(), gf: z.clone(), h: z.clone(), delta: z };
                if ns == 0 {
                    return sec;
                }
                let y0: Vec<Vec<Rational>> = s.iter().map(|&i| s.iter().map(|&j| fam.y[i][j].clone()).collect()).collect();
                let u0: Vec<Rational> = s.iter().map(|&i| fam.y[i][n].clone()).collect();
                let ad = adj(&y0);
                sec.da = det(&y0);
                sec.ga = sum_all(&ad);
                let mut all = s.clone();
                all.push(n);
                let yf: Vec<Vec<Rational>> = all.iter().map(|&i| all.iter().map(|&j| fam.y[i][j].clone()).collect()).collect();
                sec.df = det(&yf);
                sec.gf = sum_all(&adj(&yf));
                let b: Vec<Rational> = (0..ns)
                    .map(|i| {
                        let mut t = q(0);
                        for j in 0..ns {
                            t += &ad[i][j];
                        }
                        t
                    })
                    .collect();
                let mut hh = q(0);
                for i in 0..ns {
                    hh += &(&b[i] * &u0[i]);
                }
                sec.h = &sec.da - &hh;
                // V(eta) = adj(Y+2 eta)(u+2 eta) = V0 + 2 eta V1, sampled at eta = 0, 1/2, 1
                let vat = |two_eta: &Rational| -> Vec<Rational> {
                    let ys: Vec<Vec<Rational>> = y0.iter().map(|r| r.iter().map(|x| x + two_eta).collect()).collect();
                    let a = adj(&ys);
                    (0..ns)
                        .map(|i| {
                            let mut t = q(0);
                            for j in 0..ns {
                                t += &(&a[i][j] * &(&u0[j] + two_eta));
                            }
                            t
                        })
                        .collect()
                };
                let v0 = vat(&q(0));
                let vh = vat(&q(1));
                let v2 = vat(&two);
                for i in 0..ns {
                    let v1 = &vh[i] - &v0[i];
                    assert!(&v2[i] - &v0[i] == &v1 * &two, "V is not linear in eta");
                    let sub = index[(mask & !(1 << s[i])) as usize];
                    sec.subs.push((sub, b[i].clone(), v0[i].clone(), v1));
                }
                let zero_a = sec.da.is_zero() && sec.ga.is_zero();
                let zero_f = sec.df.is_zero() && sec.gf.is_zero();
                sec.kind = if zero_a {
                    assert!(ns == 2 && y0.iter().all(|r| r.iter().all(|x| x.is_zero())), "unsupported degenerate sector {:05b}", mask);
                    sec.delta = &u0[0] - &u0[1];
                    assert!(!sec.delta.is_zero(), "unsupported fully degenerate pair {:05b}", mask);
                    Kind::Pair(index[1usize << s[0]], index[1usize << s[1]])
                } else if zero_f {
                    assert!(ns == 1 && y0[0][0].is_zero() && u0[0].is_zero(), "unsupported degenerate sector {:05b}", mask);
                    Kind::LightBc
                } else {
                    // det identity DA GF = DF GA + h^2
                    assert!(&sec.da * &sec.gf == &(&sec.df * &sec.ga) + &(&sec.h * &sec.h), "Jacobi identity");
                    for (d, g) in [(&sec.da, &sec.ga), (&sec.df, &sec.gf)] {
                        assert!(!g.is_zero(), "vanishing Gram determinant in sector {:05b}", mask);
                        if !d.is_zero() {
                            let e = (d / &(g * &two)).neg();
                            if !sing.contains(&e) {
                                sing.push(e);
                            }
                        }
                    }
                    Kind::Full
                };
                sec
            })
            .collect();
        sing.sort();
        System { secs, index, sing }
    }
}

/// path control for the continuation
#[derive(Clone, Debug)]
pub struct PathOpt {
    pub start: f64, // |eta_0| in units of the largest singular point
    pub ratio: f64, // |eta_{j+1}| / |eta_j|
    pub phi: f64,   // rotation of the ray away from the negative imaginary axis
    pub end: f64,   // matching point in units of the smallest singular point
    pub detour: Option<f64>, // control only: run once around this singular point before going to zero
}
impl Default for PathOpt {
    fn default() -> Self {
        PathOpt { start: 2.0, ratio: 0.5, phi: 0.0, end: 0.5, detour: None }
    }
}

struct Num<const N: usize> {
    n: usize,
    kind: Kind,
    subs: Vec<(usize, Fp<N>, Fp<N>, Fp<N>)>, // sub, B, V0, 2 V1
    a0: Fp<N>,
    a1: Fp<N>,
    f0: Fp<N>,
    f1: Fp<N>,
    h: Fp<N>,
    ah: Fp<N>, // (alpha-1) h
    cj: Fp<N>,
    ci: Fp<N>,
    g1: Fp<N>,
    g2: Fp<N>,
    // Pair: 1/((alpha-1) delta), 1/((alpha-2) delta)
    pi: Fp<N>,
    pj: Fp<N>,
    // lowering relation for singles: 1/((n+alpha-1-d) GA), (alpha-1), (n+2alpha-2-d) h
    li: Fp<N>,
    lh: Fp<N>,
}
#[derive(Clone, Default)]
struct Ser<const N: usize> {
    j: Vec<C<N>>,
    i: Vec<C<N>>,
    m: Vec<C<N>>, // I(alpha-2), singles only
}
pub struct Flow<'a, const N: usize> {
    pub ctx: &'a Ctx<N>,
    pub sys: &'a System,
    pub d: Rational,
    pub al: Rational,
    num: Vec<Num<N>>,
    alf: Fp<N>,
    /// T_k = t_k eta^(d/2-alpha-k), k = -2..=1
    pub t: [Fp<N>; 4],
    pub bits: f64, // where the series are cut, 64 N as before unless set otherwise
    p: Fp<N>, // d/2 - alpha
}
/// number of dressed powers kept: alpha .. alpha-LEV+1 (one less for the reducible pair)
pub const LEV: usize = 7;
/// regular values at eta = 0: lev[k][sector][taylor order] = coefficient of eta^o in I_S(alpha-k)
pub struct Values<const N: usize> {
    pub lev: Vec<Vec<Vec<C<N>>>>,
    /// I_S(alpha+1)
    pub up: Vec<C<N>>,
    /// largest violation of the local consistency conditions (log2, relative)
    pub defect: f64,
    pub steps: usize,
    pub orders: usize,
}
impl<'a, const N: usize> Flow<'a, N> {
    pub fn new(ctx: &'a Ctx<N>, sys: &'a System, d: &Rational, al: &Rational) -> Self {
        let f = |x: &Rational| Fp::<N>::from_rat(x);
        let one = q(1);
        let two = q(2);
        let inv0 = |x: Rational| if x.is_zero() { Fp::ZERO } else { f(&x.inv()) };
        let num = sys
            .secs
            .iter()
            .map(|s| {
                let n = q(s.n as i64);
                let e = &(&n + al) - d; // n+alpha-d
                let g2 = &(&e + al) * &s.h;
                Num {
                    n: s.n,
                    kind: s.kind.clone(),
                    subs: s.subs.iter().map(|(i, b, v0, v1)| (*i, f(b), f(v0), f(&(v1 * &two)))).collect(),
                    a0: f(&s.da),
                    a1: f(&(&s.ga * &two)),
                    f0: f(&s.df),
                    f1: f(&(&s.gf * &two)),
                    h: f(&s.h),
                    ah: f(&(&(al - &one) * &s.h)),
                    cj: f(&(&e * &s.ga).neg()),
                    ci: f(&(&(&e + &one) * &s.ga).neg()),
                    g1: f(&(&e * &s.ga)),
                    g2: f(&g2),
                    pi: inv0(&(al - &one) * &s.delta),
                    pj: inv0(&(al - &two) * &s.delta),
                    li: inv0(&(&e - &one) * &s.ga),
                    lh: f(&(&(&(&e + al) - &two) * &s.h)),
                }
            })
            .collect();
        let h = Rational::from((1, 2));
        let p = &(d * &h) - al;
        // t_k = Gamma(alpha+k-d/2)/Gamma(alpha+k)
        let am = al - &two;
        let t_m2 = ctx.gamma(&f(&(&am - &(d * &h)))).div(&ctx.gamma(&f(&am)));
        let mut t = [t_m2; 4];
        for k in 0..3 {
            let a = &am + &q(k as i64);
            t[k + 1] = t[k] * f(&(&(&a - &(d * &h)) / &a));
        }
        Flow { ctx, sys, d: d.clone(), al: al.clone(), num, alf: f(al), t, bits: (64 * N) as f64, p: f(&p) }
    }
    /// changes the last bit of every input number, so that the comparison of two runs also shows the rounding of the inputs,
    /// which two paths with the same inputs have in common
    pub fn jitter(&mut self) {
        let mut z = 0x9E3779B97F4A7C15u64;
        let mut f = |x: &mut Fp<N>| {
            z ^= z << 13;
            z ^= z >> 7;
            z ^= z << 17;
            let u = x.mul_2exp(1 - 64 * N as i64);
            *x = if z >> 40 & 1 == 0 { *x + u } else { *x - u };
        };
        for s in self.num.iter_mut() {
            for x in s.subs.iter_mut() {
                f(&mut x.1);
                f(&mut x.2);
                f(&mut x.3);
            }
            for x in [&mut s.a0, &mut s.a1, &mut s.f0, &mut s.f1, &mut s.h, &mut s.ah, &mut s.cj, &mut s.ci, &mut s.g1, &mut s.g2, &mut s.pi, &mut s.pj, &mut s.li, &mut s.lh] {
                f(x);
            }
        }
        for x in self.t.iter_mut() {
            f(x);
        }
    }
    /// values (J, I) of all sectors at a large eta from the expansion in 1/eta
    pub fn infinity(&mut self, eta: &C<N>, ord: usize) -> Vec<(C<N>, C<N>)> {
        // coefficients of eta^(P0 - j), P0 = d/2 - alpha + 1; all real
        let p0 = self.p + Fp::one();
        let ns = self.num.len();
        let len = |n: usize| ord + 8 - 2 * n.min(3);
        let z = Fp::<N>::ZERO;
        let mut js: Vec<Vec<Fp<N>>> = vec![vec![]; ns];
        let mut is: Vec<Vec<Fp<N>>> = vec![vec![]; ns];
        let mut ms: Vec<Vec<Fp<N>>> = vec![vec![]; ns];
        let mu: Vec<Fp<N>> = (0..ord + 12).map(|j| p0 - Fp::from_u64(j as u64)).collect();
        let mono = |k: i64, l: usize| -> Vec<Fp<N>> {
            let mut v = vec![z; l];
            if k + 1 >= 0 && ((k + 1) as usize) < l {
                v[(k + 1) as usize] = self.t[(k + 2) as usize];
            }
            v
        };
        for (si, s) in self.num.iter().enumerate() {
            oneloop_live::stop::check();
            let l = len(s.n);
            match s.kind {
                Kind::Tad => {
                    js[si] = mono(-1, l);
                    is[si] = mono(0, l);
                }
                Kind::LightBc => {
                    js[si] = mono(0, l);
                    is[si] = mono(1, l);
                    ms[si] = mono(-1, l);
                }
                Kind::Pair(x, y) => {
                    let mut j = vec![z; l];
                    let mut i = vec![z; l];
                    for a in 1..l {
                        i[a] = (js[x][a - 1] - js[y][a - 1]) * mu[a - 1] * s.pi;
                        j[a] = (ms[x][a - 1] - ms[y][a - 1]) * mu[a - 1] * s.pj;
                    }
                    js[si] = j;
                    is[si] = i;
                }
                Kind::Full => {
                    let mut j = vec![z; l];
                    let mut i = vec![z; l];
                    let mut k = vec![z; l + 1];
                    let f1i = s.f1.recip();
                    for a in 0..l {
                        let (mut sj, mut si2, mut sv) = (z, z, z);
                        for (sub, b, v0, v1) in &s.subs {
                            if a > 0 {
                                let dj = js[*sub][a - 1] * mu[a - 1];
                                let di = is[*sub][a - 1] * mu[a - 1];
                                sj += *b * dj;
                                si2 += *b * di;
                                sv += *v0 * di;
                            }
                            sv += *v1 * is[*sub][a] * mu[a];
                        }
                        let (mut r2, mut r1) = (si2 - s.h * k[a], sj);
                        if a > 0 {
                            r2 -= s.a0 * i[a - 1] * mu[a - 1];
                            r1 -= s.a0 * j[a - 1] * mu[a - 1];
                        }
                        i[a] = r2.div(&(s.a1 * mu[a] - s.ci));
                        r1 -= s.ah * i[a];
                        j[a] = r1.div(&(s.a1 * mu[a] - s.cj));
                        k[a + 1] = (s.g1 * j[a] + s.g2 * i[a] - sj + sv - s.f0 * k[a]) * f1i;
                    }
                    if s.n == 1 {
                        // I(alpha-2)
                        let (b, v0, v1) = (s.subs[0].1, s.subs[0].2, s.subs[0].3);
                        let am1 = self.alf - Fp::one();
                        let mut m = vec![z; l - 1];
                        for a in 0..l - 1 {
                            let mut r = am1 * (s.f0 * i[a] + s.f1 * i[a + 1]) - s.lh * j[a];
                            if a == 0 {
                                r += b * self.t[0] * (p0 + Fp::one()) - v1 * self.t[1] * p0;
                            }
                            if a == 1 {
                                r -= v0 * self.t[1] * p0;
                            }
                            m[a] = r * s.li;
                        }
                        ms[si] = m;
                    }
                    js[si] = j;
                    is[si] = i;
                }
            }
        }
        let iota = eta.recip();
        let pre = self.ctx.cpow(eta, &p0);
        let ev = |v: &Vec<Fp<N>>| -> C<N> {
            let mut r = C::ZERO;
            for c in v.iter().rev() {
                r = r * iota + C::real(*c);
            }
            r * pre
        };
        (0..ns).map(|s| (ev(&js[s]), ev(&is[s]))).collect()
    }
    /// one regular step from eta0 to eta1 by the Taylor series around eta0
    pub fn step(&mut self, st: &[(C<N>, C<N>)], eta0: &C<N>, eta1: &C<N>, ord: usize) -> Vec<(C<N>, C<N>)> {
        let io = eta0.recip();
        let io2 = io * io;
        let t1 = (*eta1 - *eta0) * io;
        let inv = &self.ctx.inv;
        let ns = self.num.len();
        let len = |n: usize| if n <= 1 { ord + 4 } else { ord };
        // powers of eta0 for the scaling J~ = eta0^(n-1) J, I~ = eta0^n I
        let mut pw = vec![C::<N>::one()];
        for _ in 0..6 {
            let l = pw[pw.len() - 1] * *eta0;
            pw.push(l);
        }
        // tadpole series: T_k(eta0(1+t)) = T_k(eta0) (1+t)^(p-k)
        let base = self.ctx.cpow(eta0, &(self.p + Fp::from_u64(2))); // eta0^(p+2)
        let tads: Vec<Vec<C<N>>> = (0..4)
            .map(|k| {
                let mut c = base.scale(&self.t[k]);
                for _ in 0..k {
                    c = c * io;
                }
                let ex = self.p - Fp::from_i64(k as i64 - 2);
                let mut v = vec![c];
                for m in 0..ord + 6 {
                    let f = (ex - Fp::from_u64(m as u64)) * inv[m + 1];
                    c = c.scale(&f);
                    v.push(c);
                }
                v
            })
            .collect();
        let mulv = |v: &Vec<C<N>>, f: &C<N>, l: usize| -> Vec<C<N>> { v[..l].iter().map(|x| *x * *f).collect() };
        let mut ser: Vec<Ser<N>> = Vec::with_capacity(ns);
        for (si, s) in self.num.iter().enumerate() {
            oneloop_live::stop::check();
            let l = len(s.n);
            let mut o = Ser::default();
            match s.kind {
                Kind::Tad => {
                    o.j = mulv(&tads[1], &io, l + 1);
                    o.i = tads[2][..l + 1].to_vec();
                }
                Kind::LightBc => {
                    o.j = tads[2][..l + 1].to_vec();
                    o.i = mulv(&tads[3], eta0, l + 1);
                    o.m = tads[1][..l + 1].to_vec();
                }
                Kind::Pair(x, y) => {
                    let e0 = eta0.scale(&s.pi);
                    let mut i = Vec::with_capacity(l + 1);
                    let mut j = Vec::with_capacity(l + 1);
                    for m in 0..=l {
                        let k = (m + 1) as u64;
                        i.push((ser[x].j[m + 1] - ser[y].j[m + 1]).mul_u64(k) * e0);
                        j.push((ser[x].m[m + 1] - ser[y].m[m + 1]).mul_u64(k).scale(&s.pj));
                    }
                    o.i = i;
                    o.j = j;
                }
                Kind::Full => {
                    let p0 = (io.scale(&s.a0) + C::real(s.a1)).recip();
                    let ahi = io.scale(&s.ah);
                    let hi = io.scale(&s.h);
                    let g2i = io.scale(&s.g2);
                    let r1 = io.scale(&s.f1);
                    let r0 = (io2.scale(&s.f0) + r1).recip();
                    let vv: Vec<C<N>> = s.subs.iter().map(|x| io.scale(&x.2) + C::real(x.3)).collect();
                    let mut j = Vec::with_capacity(l + 1);
                    let mut i = Vec::with_capacity(l + 1);
                    let mut k: Vec<C<N>> = Vec::with_capacity(l + 1);
                    j.push(if s.n >= 1 { st[si].0 * pw[s.n - 1] } else { st[si].0 });
                    i.push(st[si].1 * pw[s.n]);
                    for m in 0..l {
                        let (mut sj, mut si2, mut sv) = (C::ZERO, C::ZERO, C::ZERO);
                        for (x, vc) in s.subs.iter().zip(vv.iter()) {
                            let sb = &ser[x.0];
                            let dj = sb.j[m + 1].mul_u64((m + 1) as u64);
                            let di = sb.i[m + 1].mul_u64((m + 1) as u64);
                            sj += dj.scale(&x.1);
                            si2 += di.scale(&x.1);
                            sv += di * *vc;
                            if m > 0 {
                                sv += sb.i[m].mul_u64(m as u64).scale(&x.3);
                            }
                        }
                        let mf = s.a1.mul_u64(m as u64);
                        let mut rk = j[m].scale(&s.g1) + i[m] * g2i - sj + sv;
                        if m > 0 {
                            rk -= k[m - 1] * r1;
                        }
                        let km = rk * r0;
                        k.push(km);
                        let dj = (j[m].scale(&(s.cj - mf)) - i[m] * ahi + sj) * p0;
                        let di = (i[m].scale(&(s.ci - mf)) - km * hi + si2) * p0;
                        j.push(dj.scale(&inv[m + 1]));
                        i.push(di.scale(&inv[m + 1]));
                    }
                    if s.n == 1 {
                        // I(alpha-2) with n = 1: J = J~, I = I~/eta0
                        let (b, v0) = (s.subs[0].1, s.subs[0].2);
                        let v1e = eta0.scale(&s.subs[0].3);
                        let am1 = self.alf - Fp::one();
                        let c0 = (io.scale(&s.f0) + C::real(s.f1)).scale(&am1);
                        let c1 = s.f1 * am1;
                        let vc = C::real(v0) + v1e;
                        let mut mm = Vec::with_capacity(l);
                        for m in 0..l {
                            let mut r = i[m] * c0 - j[m].scale(&s.lh);
                            if m > 0 {
                                r += i[m - 1].scale(&c1);
                            }
                            let d2 = tads[0][m + 1].mul_u64((m + 1) as u64) * io;
                            let d1 = tads[1][m + 1].mul_u64((m + 1) as u64) * io;
                            r += d2.scale(&b) - d1 * vc;
                            if m > 0 {
                                r -= (tads[1][m].mul_u64(m as u64) * io) * v1e;
                            }
                            mm.push(r.scale(&s.li));
                        }
                        o.m = mm;
                    }
                    o.j = j;
                    o.i = i;
                }
            }
            ser.push(o);
        }
        let ipw: Vec<C<N>> = pw.iter().map(|x| x.recip()).collect();
        let ev = |v: &Vec<C<N>>| -> C<N> {
            let mut r = C::ZERO;
            if t1.im.is_zero() {
                for c in v.iter().rev() {
                    r = r.scale(&t1.re) + *c;
                }
            } else {
                for c in v.iter().rev() {
                    r = r * t1 + *c;
                }
            }
            r
        };
        self.num
            .iter()
            .enumerate()
            .map(|(k, s)| {
                let i = ev(&ser[k].i) * ipw[s.n];
                let j = if s.n == 0 { ev(&ser[k].j) * *eta0 } else { ev(&ser[k].j) * ipw[s.n - 1] };
                (j, i)
            })
            .collect()
    }
    /// local solution at eta = 0 matched to the values at eta1; returns the regular branch.
    /// Every class is a series eta^lam sum_m eta^m (c0_m + c1_m ln eta). The logarithms are real: with a
    /// common mass eta the soft and the collinear region of the same gluon have equal exponents.
    pub fn zero(&mut self, st: &[(C<N>, C<N>)], eta1: &C<N>, ord: usize) -> Values<N> {
        const OF: usize = 5; // lowest integer offset is -OF
        const LP: usize = 2; // number of log powers kept (0, 1); the next one must vanish
        let half = Rational::from((1, 2));
        let dh = &self.d * &half;
        let z = Fp::<N>::ZERO;
        let cz = C::<N>::ZERO;
        // exponent classes: regular, soft/collinear region of an undressed massless line, of the dressed line
        let lam: [Rational; 5] = [q(0), dh.clone(), &dh - &half, &dh - &self.al, &(&dh - &self.al) - &half];
        let lf: Vec<Fp<N>> = lam.iter().map(|x| Fp::from_rat(x)).collect();
        let ns = self.num.len();
        let tot = |n: usize| OF + ord + 14 - 3 * n;
        let mu: Vec<Vec<Fp<N>>> = lf.iter().map(|l| (0..OF + ord + 20).map(|m| *l + Fp::from_i64(m as i64 - OF as i64)).collect()).collect();
        let slot = |c: usize, e: &Rational| -> Option<usize> {
            // index m with lam[c] + m - OF == e
            let x = &(e - &lam[c]) + &q(OF as i64);
            if x.is_integer() {
                x.numerator().to_i64().and_then(|v| if v >= 0 { Some(v as usize) } else { None })
            } else {
                None
            }
        };
        type Lg<const N: usize> = [Vec<C<N>>; 2];
        #[derive(Clone)]
        struct Cl<const N: usize> {
            j: Lg<N>,
            i: Lg<N>,
            l: Lg<N>,
            m: Lg<N>,
            on: [bool; 2],
        }
        let empty = |l: usize| {
            let e = || [vec![cz; l], vec![cz; l]];
            Cl::<N> { j: e(), i: e(), l: e(), m: e(), on: [false; 2] }
        };
        // (theta F)_m at log power pw : mu F^p_m + (p+1) F^(p+1)_m
        let theta = |f: &Lg<N>, on: &[bool; 2], c: usize, m: usize, p: usize| -> C<N> {
            let mut r = if on[p] { f[p][m].scale(&mu[c][m]) } else { cz };
            if p + 1 < LP && on[p + 1] {
                r += f[p + 1][m].mul_u64((p + 1) as u64);
            }
            r
        };
        let mut all: Vec<Vec<Cl<N>>> = vec![];
        let mut defect = f64::NEG_INFINITY;
        // eta1^(lam_c), powers and logarithm
        let fac: Vec<C<N>> = lf.iter().map(|l| if l.is_zero() { C::one() } else { self.ctx.cpow(eta1, l) }).collect();
        let lneta = self.ctx.cln(eta1);
        let e1i = eta1.recip();
        let mut low = C::one();
        for _ in 0..OF {
            low = low * e1i;
        }
        let ev = |v: &Lg<N>, on: &[bool; 2], c: usize| -> C<N> {
            let mut t = cz;
            for p in (0..LP).rev() {
                let mut r = cz;
                if on[p] {
                    for x in v[p].iter().rev() {
                        r = r * *eta1 + *x;
                    }
                }
                t = t * lneta + r;
            }
            t * low * fac[c]
        };
        for (si, s) in self.num.iter().enumerate() {
            oneloop_live::stop::check();
            let len = tot(s.n);
            let mut cl: Vec<Cl<N>> = (0..5).map(|_| empty(len)).collect();
            match s.kind {
                Kind::Tad => {
                    // T_k has power d/2-alpha-k: class 3, offset -k
                    cl[3].j[0][OF + 1] = C::real(self.t[1]);
                    cl[3].i[0][OF] = C::real(self.t[2]);
                    cl[3].on[0] = true;
                }
                Kind::LightBc => {
                    cl[3].j[0][OF] = C::real(self.t[2]);
                    cl[3].i[0][OF - 1] = C::real(self.t[3]);
                    cl[3].m[0][OF + 1] = C::real(self.t[1]);
                    cl[3].on[0] = true;
                }
                Kind::Pair(x, y) => {
                    for c in 0..5 {
                        let (ax, ay) = (&all[x][c], &all[y][c]);
                        for p in 0..LP {
                            if !(ax.on[p] || ay.on[p]) {
                                continue;
                            }
                            cl[c].on[p] = true;
                            for m in 0..len - 1 {
                                cl[c].i[p][m] = (theta(&ax.j, &ax.on, c, m + 1, p) - theta(&ay.j, &ay.on, c, m + 1, p)).scale(&s.pi);
                                cl[c].j[p][m] = (theta(&ax.m, &ax.on, c, m + 1, p) - theta(&ay.m, &ay.on, c, m + 1, p)).scale(&s.pj);
                            }
                        }
                    }
                }
                Kind::Full => {
                    let a0z = s.a0.is_zero();
                    let f0z = s.f0.is_zero();
                    assert!(!(a0z && f0z), "eta = 0: sector with DA = DF = 0 is not supported");
                    let n = q(s.n as i64);
                    let star = if a0z {
                        Some(&(&(&self.d - &n) - &q(1)) * &half)
                    } else if f0z {
                        Some(&(&(&self.d - &n) - &(&self.al * &q(2))) * &half)
                    } else {
                        None
                    };
                    // class and slot of the second homogeneous solution
                    let hom2: (usize, usize) = match &star {
                        None => (0, OF),
                        Some(e) => (1..5).find_map(|c| slot(c, e).map(|m| (c, m))).expect("exponent class"),
                    };
                    let f0i = if f0z { z } else { s.f0.recip() };
                    let f1i = s.f1.recip();
                    let a0i = if a0z { z } else { s.a0.recip() };
                    // hom = 0: particular solution with the sources of the subsectors
                    let run = |c: usize, hom: usize, defect: &mut f64| -> Cl<N> {
                        let mut o = empty(len);
                        let mut act = [hom > 0, false];
                        if hom == 0 {
                            for (sub, ..) in &s.subs {
                                for p in 0..LP {
                                    act[p] |= all[*sub][c].on[p];
                                }
                            }
                            if !act[0] && !act[1] {
                                return o;
                            }
                            // a resonance in this class can switch on the logarithm
                            if c == hom2.0 && star.is_some() {
                                act[1] = true;
                            }
                        }
                        o.on = act;
                        let src = |m: usize, p: usize| -> (C<N>, C<N>, C<N>) {
                            let (mut s1, mut s2, mut s3) = (cz, cz, cz);
                            if hom > 0 {
                                return (s1, s2, s3);
                            }
                            for (sub, b, v0, v1) in &s.subs {
                                let y = &all[*sub][c];
                                if !(y.on[0] || y.on[1]) {
                                    continue;
                                }
                                let dj = theta(&y.j, &y.on, c, m, p);
                                let di = theta(&y.i, &y.on, c, m, p);
                                s1 += dj.scale(b);
                                s2 += di.scale(b);
                                s3 += di.scale(v0);
                                if m > 0 {
                                    s3 += theta(&y.i, &y.on, c, m - 1, p).scale(v1);
                                }
                            }
                            (s1, s2, s3 - s1)
                        };
                        let start = match hom {
                            0 => 0,
                            1 => OF,
                            _ => hom2.1,
                        };
                        let mut cur = [src(start, 0), src(start, 1)];
                        let mut chk = |r: C<N>, scale: f64| {
                            let e = r.log2abs() - scale.max(-50.0);
                            if e > *defect {
                                *defect = e;
                            }
                        };
                        let mag = |a: &C<N>, b: &C<N>| a.log2abs().max(b.log2abs());
                        for m in start..len {
                            let nxt = [src(m + 1, 0), src(m + 1, 1)];
                            let u = mu[c][m];
                            let um = u - Fp::one();
                            let res1 = c == 0 && m == OF;
                            let res2 = c == hom2.0 && m == hom2.1;
                            let ui = if res1 { z } else { u.recip() };
                            for p in (0..LP).rev() {
                                if !act[p] {
                                    continue;
                                }
                                let g = |v: &Lg<N>, m: usize, p: usize| -> C<N> { if p < LP && act[p] { v[p][m] } else { cz } };
                                let (pj, pi, pl) = if m > 0 { (o.j[p][m - 1], o.i[p][m - 1], o.l[p][m - 1]) } else { (cz, cz, cz) };
                                let (cu, nx) = (cur[p], nxt[p]);
                                let pf = (p + 1) as u64;
                                if !a0z {
                                    // a0 (theta J)_m + a1 (theta J)_{m-1} = cJ J_{m-1} - (al-1) h I_{m-1} + s1_m
                                    let mut rj = pj.scale(&(s.cj - s.a1 * um)) - pi.scale(&s.ah) + cu.0;
                                    if m > 0 {
                                        rj -= g(&o.j, m - 1, p + 1).mul_u64(pf).scale(&s.a1);
                                    }
                                    rj -= g(&o.j, m, p + 1).mul_u64(pf).scale(&s.a0);
                                    let j = if res1 {
                                        // mu = 0: no logarithm may appear in the regular class
                                        chk(rj, mag(&cu.0, &cz));
                                        if hom == 1 {
                                            C::one()
                                        } else {
                                            cz
                                        }
                                    } else {
                                        rj.scale(&(a0i * ui))
                                    };
                                    let mut ri = pi.scale(&(s.ci - s.a1 * um)) + cu.1;
                                    if m > 0 {
                                        ri -= g(&o.i, m - 1, p + 1).mul_u64(pf).scale(&s.a1);
                                    }
                                    if !f0z {
                                        let l = (pj.scale(&s.g1) + pi.scale(&s.g2) - pl.scale(&s.f1) + cu.2).scale(&f0i);
                                        ri -= g(&o.i, m, p + 1).mul_u64(pf).scale(&s.a0) + l.scale(&s.h);
                                        o.i[p][m] = if res1 {
                                            chk(ri, mag(&cu.1, &cu.2));
                                            if hom == 2 {
                                                C::one()
                                            } else {
                                                cz
                                            }
                                        } else {
                                            ri.scale(&(a0i * ui))
                                        };
                                        o.j[p][m] = if res1 && hom == 2 { cz } else { j };
                                        o.l[p][m] = l;
                                    } else {
                                        let hf = s.h * f1i;
                                        ri -= (j.scale(&s.g1) + nx.2).scale(&hf);
                                        let i;
                                        if res2 {
                                            // (p+1) a0 I^(p+1)_m = ri
                                            if p + 1 < LP {
                                                let up = ri.scale(&a0i).scale(&Fp::one().div_u64(pf));
                                                o.i[p + 1][m] = up;
                                                o.l[p + 1][m] = (o.j[p + 1][m].scale(&s.g1) + up.scale(&s.g2) + nxt[p + 1].2).scale(&f1i);
                                            } else {
                                                chk(ri, mag(&nxt[0].2, &cur[0].1));
                                            }
                                            i = if hom == 2 && p == 0 { C::one() } else { cz };
                                        } else {
                                            ri -= g(&o.i, m, p + 1).mul_u64(pf).scale(&s.a0);
                                            i = ri.scale(&(s.a0 * u + hf * s.g2).recip());
                                        }
                                        o.j[p][m] = j;
                                        o.i[p][m] = i;
                                        o.l[p][m] = (j.scale(&s.g1) + i.scale(&s.g2) + nx.2).scale(&f1i);
                                    }
                                } else {
                                    // DA = 0, DF != 0: the order m+1 equations fix X = (J_m, I_m): M X^p = R^p - (p+1) a1 X^(p+1)
                                    let l = (pj.scale(&s.g1) + pi.scale(&s.g2) - pl.scale(&s.f1) + cu.2).scale(&f0i);
                                    let hf = s.h * f0i;
                                    let m11 = s.a1 * u - s.cj;
                                    let m12 = s.ah;
                                    let m21 = hf * s.g1;
                                    let m22 = s.a1 * u - s.ci + hf * s.g2;
                                    let a1p = s.a1.mul_u64(pf);
                                    let r1 = nx.0 - g(&o.j, m, p + 1).scale(&a1p);
                                    let r2 = nx.1 - (nx.2 - l.scale(&s.f1)).scale(&hf) - g(&o.i, m, p + 1).scale(&a1p);
                                    if res1 || res2 {
                                        // left null vector (-m21, m11), right null vector (-m12/m11, 1)
                                        let m11i = m11.recip();
                                        let sol = r2.scale(&m11) - r1.scale(&m21);
                                        let mut r1c = r1;
                                        if p + 1 < LP && res2 {
                                            // shift X^(p+1) by c (-m12/m11, 1) so that level p becomes solvable
                                            let ln = m11 + m21 * m12 * m11i;
                                            let cc = sol.scale(&(a1p * ln).recip());
                                            let dj = cc.scale(&(-(m12 * m11i)));
                                            o.j[p + 1][m] += dj;
                                            o.i[p + 1][m] += cc;
                                            r1c -= dj.scale(&a1p);
                                        } else {
                                            chk(sol, mag(&nxt[0].1, &nxt[0].2) + m11.log2());
                                        }
                                        let is_h = p == 0 && ((res1 && hom == 1) || (res2 && hom == 2));
                                        let i = if is_h { C::one() } else { cz };
                                        o.j[p][m] = (r1c - i.scale(&m12)).scale(&m11i);
                                        o.i[p][m] = i;
                                    } else {
                                        let di = (m11 * m22 - m12 * m21).recip();
                                        o.j[p][m] = (r1.scale(&m22) - r2.scale(&m12)).scale(&di);
                                        o.i[p][m] = (r2.scale(&m11) - r1.scale(&m21)).scale(&di);
                                    }
                                    o.l[p][m] = l;
                                }
                            }
                            cur = nxt;
                        }
                        o
                    };
                    let part: Vec<Cl<N>> = (0..5).map(|c| run(c, 0, &mut defect)).collect();
                    let mut dum = f64::NEG_INFINITY;
                    let h1 = run(0, 1, &mut dum);
                    let h2 = run(hom2.0, 2, &mut dum);
                    // match
                    let (mut rj, mut ri) = st[si];
                    for c in 0..5 {
                        rj -= ev(&part[c].j, &part[c].on, c);
                        ri -= ev(&part[c].i, &part[c].on, c);
                    }
                    let (a, b) = (ev(&h1.j, &h1.on, 0), ev(&h2.j, &h2.on, hom2.0));
                    let (cc, dd) = (ev(&h1.i, &h1.on, 0), ev(&h2.i, &h2.on, hom2.0));
                    let dt = (a * dd - b * cc).recip();
                    let x1 = (rj * dd - ri * b) * dt;
                    let x2 = (ri * a - rj * cc) * dt;
                    cl = part;
                    cl[0].on[0] = true;
                    cl[hom2.0].on[0] = true;
                    for m in 0..len {
                        cl[0].j[0][m] += h1.j[0][m] * x1;
                        cl[0].i[0][m] += h1.i[0][m] * x1;
                        cl[0].l[0][m] += h1.l[0][m] * x1;
                        let c = hom2.0;
                        cl[c].j[0][m] += h2.j[0][m] * x2;
                        cl[c].i[0][m] += h2.i[0][m] * x2;
                        cl[c].l[0][m] += h2.l[0][m] * x2;
                    }
                    if s.n == 1 {
                        // I(alpha-2) per class
                        let (b, v0, v1) = (s.subs[0].1, s.subs[0].2, s.subs[0].3);
                        let am1 = self.alf - Fp::one();
                        for c in 0..5 {
                            assert!(!cl[c].on[1] || cl[c].i[1].iter().all(|x| x.log2abs() < -(32.0 * N as f64)), "logarithm in a single-line sector");
                            for m in 0..len {
                                let mut r = cl[c].i[0][m].scale(&(am1 * s.f0)) - cl[c].j[0][m].scale(&s.lh);
                                if m > 0 {
                                    r += cl[c].i[0][m - 1].scale(&(am1 * s.f1));
                                }
                                if c == 3 {
                                    // d/deta T_-2 : offset 2-1 = 1 ; d/deta T_-1 : offset 1-1 = 0
                                    if m == OF + 1 {
                                        r += C::real(b * self.t[0] * mu[3][OF + 2]);
                                        r -= C::real(v1 * self.t[1] * mu[3][OF + 1]);
                                    }
                                    if m == OF {
                                        r -= C::real(v0 * self.t[1] * mu[3][OF + 1]);
                                    }
                                }
                                cl[c].m[0][m] = r.scale(&s.li);
                            }
                        }
                        cl[3].on[0] = true;
                    }
                }
            }
            // the regular class must stay free of logarithms and of negative powers
            if cl[0].on[1] {
                for m in 0..len {
                    defect = defect.max(cl[0].i[1][m].log2abs());
                }
            }
            for m in 0..OF {
                defect = defect.max(cl[0].i[0][m].log2abs()).max(cl[0].j[0][m].log2abs());
            }
            all.push(cl);
        }
        // regular branch: Taylor coefficients in eta, then lower the dressed power
        const R: usize = 9;
        let ser0 = |v: &Lg<N>| -> Vec<C<N>> { v[0][OF..OF + R].to_vec() };
        let mut lev: Vec<Vec<Vec<C<N>>>> = vec![vec![vec![cz; R]; ns]; LEV];
        let mut up = vec![cz; ns];
        for si in 0..ns {
            lev[0][si] = ser0(&all[si][0].i);
            lev[1][si] = ser0(&all[si][0].j);
            up[si] = match self.sys.secs[si].kind {
                // I_xy(alpha+1) = d(I_x - I_y)(alpha)/(alpha delta); the singles come first in the order
                Kind::Pair(x, y) => (lev[0][x][1] - lev[0][y][1]).scale(&Fp::from_rat(&(&self.al * &self.sys.secs[si].delta).inv())),
                _ => all[si][0].l[0][OF + 1].scale(&self.alf.recip()),
            };
        }
        let dser = |v: &Vec<C<N>>| -> Vec<C<N>> { (0..R).map(|m| if m + 1 < R { v[m + 1].mul_u64((m + 1) as u64) } else { cz }).collect() };
        for k in 2..LEV {
            // alpha' = alpha - k + 1; I(alpha'-1) = lev[k]
            let ap = &self.al - &q(k as i64 - 1);
            for (si, s) in self.num.iter().enumerate() {
                oneloop_live::stop::check();
                let sx = &self.sys.secs[si];
                match s.kind {
                    Kind::Full => {
                        let e = &(&q(s.n as i64) + &ap) - &self.d;
                        let li = Fp::<N>::from_rat(&(&e * &sx.ga).inv());
                        let apf = Fp::<N>::from_rat(&ap);
                        let lh = Fp::<N>::from_rat(&(&(&e + &ap) * &sx.h));
                        let mut r = vec![cz; R];
                        for m in 0..R {
                            r[m] = lev[k - 2][si][m].scale(&(apf * s.f0)) - lev[k - 1][si][m].scale(&lh);
                            if m > 0 {
                                r[m] += lev[k - 2][si][m - 1].scale(&(apf * s.f1));
                            }
                        }
                        for (sub, b, v0, v1) in &s.subs {
                            let da = dser(&lev[k][*sub]);
                            let db = dser(&lev[k - 1][*sub]);
                            for m in 0..R {
                                r[m] += da[m].scale(b) - db[m].scale(v0);
                                if m > 0 {
                                    r[m] -= db[m - 1].scale(v1);
                                }
                            }
                        }
                        lev[k][si] = r.iter().map(|x| x.scale(&li)).collect();
                    }
                    Kind::Pair(x, y) => {
                        if k < LEV - 1 {
                            // I_xy(alpha-k) = d(I_x - I_y)(alpha-k-1)/((alpha-k-1) delta): needs one more level of the singles
                            let xs = self.lower_single(&lev, x, k + 1);
                            let ys = self.lower_single(&lev, y, k + 1);
                            let f = Fp::<N>::from_rat(&(&(&self.al - &q(k as i64 + 1)) * &sx.delta).inv());
                            let df: Vec<C<N>> = (0..R).map(|m| xs[m] - ys[m]).collect();
                            lev[k][si] = dser(&df).iter().map(|c| c.scale(&f)).collect();
                        }
                    }
                    _ => {}
                }
            }
        }
        Values { lev, up, defect, steps: 0, orders: ord }
    }
    /// regular part of I_{x}(alpha-k) for a single-line sector from the two levels above
    fn lower_single(&self, lev: &[Vec<Vec<C<N>>>], x: usize, k: usize) -> Vec<C<N>> {
        let r = lev[0][x].len();
        let s = &self.num[x];
        if s.kind != Kind::Full {
            return vec![C::ZERO; r];
        }
        let sx = &self.sys.secs[x];
        // make sure level k-1 and k-2 exist: recompute recursively
        let l1 = if k - 1 >= 2 { self.lower_single(lev, x, k - 1) } else { lev[k - 1][x].clone() };
        let l2 = if k - 2 >= 2 { self.lower_single(lev, x, k - 2) } else { lev[k - 2][x].clone() };
        let ap = &self.al - &q(k as i64 - 1);
        let e = &(&q(1) + &ap) - &self.d;
        let li = Fp::<N>::from_rat(&(&e * &sx.ga).inv());
        let apf = Fp::<N>::from_rat(&ap);
        let lh = Fp::<N>::from_rat(&(&(&e + &ap) * &sx.h));
        (0..r)
            .map(|m| {
                let mut v = l2[m].scale(&(apf * s.f0)) - l1[m].scale(&lh);
                if m > 0 {
                    v += l2[m - 1].scale(&(apf * s.f1));
                }
                v.scale(&li)
            })
            .collect()
    }
    /// complete run: infinity -> path -> regular branch at eta = 0
    pub fn run(&mut self, opt: &PathOpt) -> Values<N> {
        let bits = self.bits;
        let sing: Vec<f64> = self.sys.sing.iter().map(|x| x.to_f64()).collect();
        let big = sing.iter().fold(1e-3f64, |a, b| a.max(b.abs()));
        let small = sing.iter().fold(f64::INFINITY, |a, b| a.min(b.abs())).min(big);
        let dir = {
            // -i e^{i phi}
            let (c, s) = self.ctx.cossin(&Fp::from_f64(opt.phi));
            C { re: s, im: -c }
        };
        let mut lam = opt.start.max(1.2) * big;
        let ord_inf = (bits / (lam / big).log2()).ceil() as usize + 12;
        let mut eta = dir.scale(&Fp::from_f64(lam));
        let mut st = self.infinity(&eta, ord_inf);
        let mut steps = 0;
        let mut maxord = ord_inf;
        let rad = |e: (f64, f64)| -> f64 { sing.iter().map(|k| ((e.0 - k).powi(2) + e.1 * e.1).sqrt()).fold((e.0 * e.0 + e.1 * e.1).sqrt(), f64::min) };
        let mut go = |me: &mut Self, st: &mut Vec<(C<N>, C<N>)>, eta: &mut C<N>, to: C<N>| {
            let (a, b) = (eta.to_f64(), to.to_f64());
            let dist = ((a.0 - b.0).powi(2) + (a.1 - b.1).powi(2)).sqrt();
            let r = dist / rad(a);
            assert!(r < 0.85, "step too long: ratio {}", r);
            let o = (bits / -r.log2()).ceil() as usize + 10;
            maxord = maxord.max(o);
            *st = me.step(st, eta, &to, o);
            *eta = to;
            steps += 1;
        };
        let target = opt.end * small;
        let ratio = Fp::<N>::from_f64(opt.ratio);
        let mut det = opt.detour;
        while lam > target {
            if let Some(ek) = det {
                if lam <= 1.01 * ek.abs() {
                    // closed loop: from here to just below eta_k, once around it, back
                    let start = eta;
                    let gap = sing.iter().map(|s| (s - ek).abs()).filter(|d| *d > 1e-12 * ek.abs()).fold(ek.abs(), f64::min);
                    let r0 = 0.45 * gap;
                    let mut pts: Vec<(f64, f64)> = vec![];
                    let s0 = start.to_f64();
                    let e0 = (ek, -r0);
                    // straight line in small pieces
                    let mut cur = s0;
                    let mut fwd = vec![];
                    while ((cur.0 - e0.0).powi(2) + (cur.1 - e0.1).powi(2)).sqrt() > 1e-9 {
                        let dx = (e0.0 - cur.0, e0.1 - cur.1);
                        let l = (dx.0 * dx.0 + dx.1 * dx.1).sqrt();
                        let st = (0.3 * rad(cur)).min(l);
                        cur = if st >= l { e0 } else { (cur.0 + dx.0 / l * st, cur.1 + dx.1 / l * st) };
                        fwd.push(cur);
                    }
                    pts.extend(fwd.iter());
                    let nst = 14;
                    for a in 1..=nst {
                        let th = -std::f64::consts::FRAC_PI_2 + 2.0 * std::f64::consts::PI * a as f64 / nst as f64;
                        pts.push(if a == nst { e0 } else { (ek + r0 * th.cos(), r0 * th.sin()) });
                    }
                    let mut back = fwd.clone();
                    back.pop();
                    back.reverse();
                    pts.extend(back.iter());
                    for p in pts {
                        let to = C { re: Fp::from_f64(p.0), im: Fp::from_f64(p.1) };
                        go(self, &mut st, &mut eta, to);
                    }
                    go(self, &mut st, &mut eta, start);
                    det = None;
                }
            }
            let to = eta.scale(&ratio);
            go(self, &mut st, &mut eta, to);
            lam *= opt.ratio;
        }
        let ord0 = (bits / (small / lam).log2()).ceil() as usize + 10;
        let mut v = self.zero(&st, &eta, ord0);
        v.steps = steps;
        v.orders = maxord.max(ord0);
        v
    }
}
