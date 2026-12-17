//! Adapted verbatim from the project's earlier route-A dressed-box kernel.
//! Complex helpers on numerica's Complex<f64> (no num-complex). Hot-path exp/log use the f64 fields directly.
pub use numerica::domains::float::Complex;
pub type C = Complex<f64>;

#[inline(always)]
pub fn c(re: f64, im: f64) -> C {
    Complex { re, im }
}
#[inline(always)]
pub fn cr(re: f64) -> C {
    Complex { re, im: 0.0 }
}
pub const ZERO: C = Complex { re: 0.0, im: 0.0 };
pub const ONE: C = Complex { re: 1.0, im: 0.0 };
pub const I: C = Complex { re: 0.0, im: 1.0 };

#[inline(always)]
pub fn cexp(z: C) -> C {
    let e = z.re.exp();
    let (s, co) = z.im.sin_cos();
    c(e * co, e * s)
}
/// principal log
#[inline(always)]
pub fn clog(z: C) -> C {
    c(z.re.hypot(z.im).ln(), z.im.atan2(z.re))
}
/// principal log with exactly-real negative values on the -i0 side (secdec.clog)
#[inline(always)]
pub fn clog_m(z: C) -> C {
    if z.im == 0.0 && z.re < 0.0 { c((-z.re).ln(), -std::f64::consts::PI) } else { clog(z) }
}
#[inline(always)]
pub fn cabs(z: C) -> f64 {
    z.re.hypot(z.im)
}
#[inline(always)]
pub fn cmul(a: C, b: C) -> C {
    c(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
}
pub fn cinv(a: C) -> C {
    let d = a.re * a.re + a.im * a.im;
    c(a.re / d, -a.im / d)
}
pub fn cpowi(a: C, n: i32) -> C {
    let mut r = ONE;
    let (mut b, mut k) = (if n < 0 { cinv(a) } else { a }, n.unsigned_abs());
    while k > 0 {
        if k & 1 == 1 {
            r = cmul(r, b);
        }
        b = cmul(b, b);
        k >>= 1;
    }
    r
}

const LG: f64 = 7.0;
const LC: [f64; 9] = [
    0.999_999_999_999_809_93,
    676.520_368_121_885_1,
    -1_259.139_216_722_402_8,
    771.323_428_777_653_13,
    -176.615_029_162_140_59,
    12.507_343_278_686_905,
    -0.138_571_095_265_720_12,
    9.984_369_578_019_571_6e-6,
    1.505_632_735_149_311_6e-7,
];

/// complex Gamma (Lanczos g = 7, n = 9, reflection for Re z < 1/2); relative accuracy ~1e-15 near the real axis
pub fn cgamma(z: C) -> C {
    if z.re < 0.5 {
        // Gamma(z) = pi / (sin(pi z) Gamma(1 - z))
        let pz = z * std::f64::consts::PI;
        let s = csin(pz);
        return cr(std::f64::consts::PI) / (s * cgamma(ONE - z));
    }
    let z1 = z - ONE;
    let mut x = cr(LC[0]);
    for (i, &v) in LC.iter().enumerate().skip(1) {
        x += cr(v) / (z1 + cr(i as f64));
    }
    let t = z1 + cr(LG + 0.5);
    let lt = clog(t);
    // sqrt(2 pi) t^(z1+1/2) e^-t x
    cexp(lt * (z1 + cr(0.5)) - t) * x * (2.0 * std::f64::consts::PI).sqrt()
}

pub fn csin(z: C) -> C {
    c(z.re.sin() * z.im.cosh(), z.re.cos() * z.im.sinh())
}

/// eps circle: rho exp(2 pi i (k + 1/2)/K)
pub fn circle(k: usize, rho: f64) -> Vec<C> {
    (0..k).map(|j| {
        let th = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / k as f64;
        c(rho * th.cos(), rho * th.sin())
    }).collect()
}

/// discrete Cauchy: c_n = mean(v eps^-n)
pub fn laurent(eps: &[C], vals: &[C], nmin: i32, nmax: i32) -> Vec<(i32, C)> {
    (nmin..=nmax).map(|n| {
        let mut s = ZERO;
        for (e, v) in eps.iter().zip(vals) {
            s += *v * cpowi(*e, -n);
        }
        (n, s / cr(eps.len() as f64))
    }).collect()
}

/// b'(eps) = -2(D-2)/(D-1) Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps) / (16 pi^2)
pub fn bubble_factor(e: C) -> C {
    let d = cr(4.0) - e * 2.0;
    let g = cgamma(e) * cgamma(ONE - e) * cgamma(ONE - e) / cgamma(cr(2.0) - e * 2.0);
    cr(-2.0) * (d - cr(2.0)) / (d - ONE) * g / cr(16.0 * std::f64::consts::PI * std::f64::consts::PI)
}

// ---------------------------------------------------------------------------------------------------------------
// Exact truncated Laurent series in eps (analytic route). A series is known exactly for orders lo..=hi(); every
// product propagates the order up to which it is still exact (no silent truncation).
const ZETA: [f64; 17] = [
    0.0,
    0.0,
    1.644_934_066_848_226_4,
    1.202_056_903_159_594_3,
    1.082_323_233_711_138_2,
    1.036_927_755_143_369_9,
    1.017_343_061_984_449_1,
    1.008_349_277_381_922_8,
    1.004_077_356_197_944_3,
    1.002_008_392_826_082_2,
    1.000_994_575_127_818_1,
    1.000_494_188_604_119_5,
    1.000_246_086_553_308_0,
    1.000_122_713_347_578_5,
    1.000_061_248_135_058_7,
    1.000_030_588_236_307_0,
    1.000_015_282_259_408_7,
];
pub fn zeta(k: usize) -> f64 {
    if k < ZETA.len() {
        ZETA[k]
    } else {
        // k >= 17: 1 + 2^-k + ... converges to binary64 after a few terms
        (1..=60).rev().map(|n| (n as f64).powi(-(k as i32))).sum()
    }
}

/// Laurent series sum_{i} c[i] eps^(lo + i), exact for orders lo..=lo+len-1
#[derive(Clone, Debug)]
pub struct Ls {
    pub lo: i32,
    pub c: Vec<C>,
}
impl Ls {
    pub fn hi(&self) -> i32 {
        self.lo + self.c.len() as i32 - 1
    }
    pub fn at(&self, n: i32) -> C {
        if n < self.lo || n > self.hi() { ZERO } else { self.c[(n - self.lo) as usize] }
    }
    /// constant known to order hi (all higher coefficients exactly zero)
    pub fn konst(v: C, hi: i32) -> Ls {
        let mut c = vec![ZERO; (hi + 1).max(1) as usize];
        c[0] = v;
        Ls { lo: 0, c }
    }
    /// a + b eps, known to order hi
    pub fn lin(a: f64, b: f64, hi: i32) -> Ls {
        let mut s = Ls::konst(cr(a), hi.max(1));
        s.c[1] = cr(b);
        s
    }
    /// 1/(a + b eps): Taylor if a != 0, exact simple pole 1/(b eps) if a == 0 (b != 0 required)
    pub fn inv(a: f64, b: f64, hi: i32) -> Result<Ls, String> {
        if a == 0.0 {
            if b == 0.0 {
                return Err("series: 1/(0 + 0 eps)".into());
            }
            let mut c = vec![ZERO; (hi + 2).max(1) as usize];
            c[0] = cr(1.0 / b);
            return Ok(Ls { lo: -1, c });
        }
        let r = -b / a;
        let mut c = vec![ZERO; (hi + 1).max(1) as usize];
        let mut t = 1.0 / a;
        for x in c.iter_mut() {
            *x = cr(t);
            t *= r;
        }
        Ok(Ls { lo: 0, c })
    }
    /// exp(e eps) Taylor to order hi (direct recurrence e^k/k!)
    pub fn exp_lin(e: C, hi: i32) -> Ls {
        let mut c = vec![ONE; (hi + 1).max(1) as usize];
        for k in 1..c.len() {
            c[k] = cmul(c[k - 1], e) / cr(k as f64);
        }
        Ls { lo: 0, c }
    }
    /// product, exact up to min(lo1 + hi2, lo2 + hi1)
    pub fn mul(&self, o: &Ls) -> Ls {
        let lo = self.lo + o.lo;
        let hi = (self.lo + o.hi()).min(o.lo + self.hi());
        let len = (hi - lo + 1).max(0) as usize;
        let mut c = vec![ZERO; len];
        for (i, a) in self.c.iter().enumerate() {
            if *a == ZERO {
                continue;
            }
            for (j, b) in o.c.iter().enumerate() {
                if i + j >= len {
                    break;
                }
                c[i + j] += cmul(*a, *b);
            }
        }
        Ls { lo, c }
    }
    /// sum; exact up to the smaller hi
    pub fn add(&self, o: &Ls) -> Ls {
        let lo = self.lo.min(o.lo);
        let hi = self.hi().min(o.hi());
        Ls { lo, c: (lo..=hi).map(|n| self.at(n) + o.at(n)).collect() }
    }
    pub fn scale(&self, v: C) -> Ls {
        Ls { lo: self.lo, c: self.c.iter().map(|x| cmul(*x, v)).collect() }
    }
    /// coefficient-wise modulus (for magnitude transport)
    pub fn absc(&self) -> Ls {
        Ls { lo: self.lo, c: self.c.iter().map(|x| cr(cabs(*x))).collect() }
    }
    /// exp(g) for a Taylor series g with g(0) = 0: f_k = (1/k) sum_j j g_j f_{k-j}
    pub fn exp0(g: &Ls) -> Result<Ls, String> {
        if g.lo != 0 || g.c[0] != ZERO {
            return Err("series: exp0 needs g(0) = 0".into());
        }
        let len = g.c.len();
        let mut f = vec![ZERO; len];
        f[0] = ONE;
        for k in 1..len {
            let mut s = ZERO;
            for j in 1..=k {
                s += cmul(g.c[j], f[k - j]) * (j as f64);
            }
            f[k] = s / cr(k as f64);
        }
        Ok(Ls { lo: 0, c: f })
    }
}

/// Gamma(n + c eps) (or its reciprocal) as an exact Laurent series known to order hi:
/// ln Gamma(1+x) = -gamma_E x + sum_{k>=2} (-1)^k zeta(k) x^k / k, shifted by (j + c eps) recurrences;
/// a non-positive integer n gives the explicit pole 1/(c eps) (c != 0 required).
pub fn gamma_ls(n: i32, c: f64, hi: i32, recip: bool) -> Result<Ls, String> {
    let extra = if n <= 0 { (1 - n) + 2 } else { 2 };
    let h = hi + extra;
    let ge = 0.577_215_664_901_532_9_f64;
    let mut g = vec![ZERO; (h + 1).max(2) as usize];
    for (k, x) in g.iter_mut().enumerate().skip(1) {
        let v = if k == 1 { -ge } else { (if k % 2 == 0 { 1.0 } else { -1.0 }) * zeta(k) / k as f64 };
        *x = cr(v * c.powi(k as i32) * if recip { -1.0 } else { 1.0 });
    }
    let mut s = Ls::exp0(&Ls { lo: 0, c: g })?;
    if n >= 1 {
        for j in 1..n {
            let f = if recip { Ls::inv(j as f64, c, h)? } else { Ls::lin(j as f64, c, h) };
            s = s.mul(&f);
        }
    } else {
        for j in n..=0 {
            let f = if recip { Ls::lin(j as f64, c, h) } else { Ls::inv(j as f64, c, h)? };
            s = s.mul(&f);
        }
    }
    if s.hi() < hi {
        return Err(format!("series: Gamma({n} + {c} eps) known only to {}", s.hi()));
    }
    // drop exact structural zeros at the front (1/Gamma at a pole)
    while s.c.len() > 1 && s.c[0] == ZERO && s.lo < hi {
        s.c.remove(0);
        s.lo += 1;
    }
    s.c.truncate((hi - s.lo + 1).max(1) as usize);
    Ok(s)
}

/// b'(eps) = -2(D-2)/(D-1) Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps) / (16 pi^2) as an exact Laurent series
pub fn bubble_ls(hi: i32) -> Result<Ls, String> {
    let h = hi + 3;
    let mut s = Ls::lin(-4.0, 4.0, h); // -2 (D - 2) = -2 (2 - 2 eps)
    s = s.mul(&Ls::inv(3.0, -2.0, h)?);
    s = s.mul(&gamma_ls(0, 1.0, h, false)?);
    let g1 = gamma_ls(1, -1.0, h, false)?;
    s = s.mul(&g1).mul(&g1);
    s = s.mul(&gamma_ls(2, -2.0, h, true)?);
    let s = s.scale(cr(1.0 / (16.0 * std::f64::consts::PI * std::f64::consts::PI)));
    if s.hi() < hi {
        return Err("series: bubble factor truncated".into());
    }
    Ok(s)
}
