//! Synthetic exact-algebra regression for the gg n_l^2 hard-error erratum.
//!
//! Scope: invented Gaussian-rational inputs only. Nothing is read at run time.
//! It checks the scalar-only response algebra of the README (bubble source
//! cells -> P, W -> 2<M0|M2>, <M1|M1>, signed sum) and reproduces why copying the
//! renormalized 2Re<M0|M2> error to the hard coefficient is not an enclosure.
//! It is not a physics evaluation and produces no event numbers.
//!
//! Two independent routes:
//!   A  brute-force series expansion of explicit colour-like vectors B(t), J(t),
//!      with the hard amplitudes formed literally as H1 = L_ren - z B and
//!      H2 = M_ren - z L_ren;
//!   B  the closed coefficient rules (G, P_q, Z, Q, H, U, V) documented in the
//!      erratum, which is the implementation under test (mutants act here only).
//!
//! Usage: erratum-algebra check [--mutant NAME] | trace
//! Exit: 0 all expected; 1 identity/trace failure; 2 undetected or equivalent
//! mutant; 3 expected red check absent or corrected bound failed; 4 arithmetic
//! overflow; 64 usage.

use std::fmt;
use std::ops::{Add, Mul, Neg, Sub};
use std::process::ExitCode;

// ---------------------------------------------------------------- rationals
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}
fn cm(a: i128, b: i128) -> i128 {
    a.checked_mul(b).expect("arithmetic overflow")
}
fn ca(a: i128, b: i128) -> i128 {
    a.checked_add(b).expect("arithmetic overflow")
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Q {
    n: i128,
    d: i128,
}
impl Q {
    fn new(n: i128, d: i128) -> Q {
        assert!(d != 0, "zero denominator");
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Q { n: cm(s, n / g), d: cm(s, d / g) }
    }
    fn int(n: i128) -> Q {
        Q { n, d: 1 }
    }
    fn zero() -> Q {
        Q::int(0)
    }
    fn is_zero(self) -> bool {
        self.n == 0
    }
    fn abs(self) -> Q {
        Q { n: self.n.abs(), d: self.d }
    }
    fn gt(self, o: Q) -> bool {
        cm(self.n, o.d) > cm(o.n, self.d)
    }
    fn isqrt(n: i128) -> Option<i128> {
        if n < 0 {
            return None;
        }
        let mut x = (n as f64).sqrt() as i128;
        while x > 0 && cm(x, x) > n {
            x -= 1;
        }
        while cm(x + 1, x + 1) <= n {
            x += 1;
        }
        if cm(x, x) == n { Some(x) } else { None }
    }
    /// Exact rational square root, None when irrational (never rounded).
    fn sqrt(self) -> Option<Q> {
        Some(Q::new(Q::isqrt(self.n)?, Q::isqrt(self.d)?))
    }
}
impl Add for Q {
    type Output = Q;
    fn add(self, o: Q) -> Q {
        let g = gcd(self.d, o.d);
        Q::new(ca(cm(self.n, o.d / g), cm(o.n, self.d / g)), cm(self.d / g, o.d))
    }
}
impl Neg for Q {
    type Output = Q;
    fn neg(self) -> Q {
        Q { n: -self.n, d: self.d }
    }
}
impl Sub for Q {
    type Output = Q;
    fn sub(self, o: Q) -> Q {
        self + (-o)
    }
}
impl Mul for Q {
    type Output = Q;
    fn mul(self, o: Q) -> Q {
        let g1 = gcd(self.n, o.d).max(1);
        let g2 = gcd(o.n, self.d).max(1);
        Q::new(cm(self.n / g1, o.n / g2), cm(self.d / g2, o.d / g1))
    }
}
impl fmt::Display for Q {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.d == 1 { write!(f, "{}", self.n) } else { write!(f, "{}/{}", self.n, self.d) }
    }
}

// ---------------------------------------------------------- Gaussian rationals
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct C {
    re: Q,
    im: Q,
}
impl C {
    fn new(re: Q, im: Q) -> C {
        C { re, im }
    }
    fn real(re: Q) -> C {
        C { re, im: Q::zero() }
    }
    fn int(n: i128) -> C {
        C::real(Q::int(n))
    }
    fn zero() -> C {
        C::int(0)
    }
    fn i() -> C {
        C::new(Q::zero(), Q::int(1))
    }
    fn conj(self) -> C {
        C { re: self.re, im: -self.im }
    }
    fn re_part(self) -> C {
        C::real(self.re)
    }
    fn abs2(self) -> Q {
        self.re * self.re + self.im * self.im
    }
    /// Exact rational modulus, or None for an irrational result. Either check fails on None.
    fn modulus(self) -> Option<Q> {
        if self.im.is_zero() {
            return Some(self.re.abs());
        }
        if self.re.is_zero() {
            return Some(self.im.abs());
        }
        self.abs2().sqrt()
    }
}
impl Add for C {
    type Output = C;
    fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
}
impl Neg for C {
    type Output = C;
    fn neg(self) -> C {
        C::new(-self.re, -self.im)
    }
}
impl Sub for C {
    type Output = C;
    fn sub(self, o: C) -> C {
        self + (-o)
    }
}
impl Mul for C {
    type Output = C;
    fn mul(self, o: C) -> C {
        C::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl fmt::Display for C {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.im.is_zero() { write!(f, "{}", self.re) } else { write!(f, "{}{}i", self.re, Signed(self.im)) }
    }
}
struct Signed(Q);
impl fmt::Display for Signed {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.0.n >= 0 { write!(f, "+{}", self.0) } else { write!(f, "{}", self.0) }
    }
}
fn q(n: i128, d: i128) -> Q {
    Q::new(n, d)
}
fn cr(n: i128, d: i128) -> C {
    C::real(q(n, d))
}
fn cx(rn: i128, rd: i128, inn: i128, id: i128) -> C {
    C::new(q(rn, rd), q(inn, id))
}

type Win = [C; 6]; // Laurent powers -4,-3,-2,-1,0,+1
fn wfmt(w: &Win) -> String {
    let v: Vec<String> = w.iter().map(|x| x.to_string()).collect();
    format!("[{}]", v.join(","))
}
fn wzip(a: &Win, b: &Win, f: impl Fn(C, C) -> C) -> Win {
    std::array::from_fn(|i| f(a[i], b[i]))
}
fn wre(a: &Win) -> Win {
    std::array::from_fn(|i| a[i].re_part())
}
fn wscale(a: &Win, s: C) -> Win {
    std::array::from_fn(|i| a[i] * s)
}

// ------------------------------------------------------------- Laurent series
const MAXP: i32 = 6; // Truncate at t^6. The reported window ends at t^1 and needs S only through t^2.
#[derive(Clone, Debug)]
struct Ser {
    lo: i32,
    c: Vec<C>,
}
impl Ser {
    fn zero() -> Ser {
        Ser { lo: 0, c: vec![] }
    }
    fn mono(x: C, p: i32) -> Ser {
        if p > MAXP { Ser::zero() } else { Ser { lo: p, c: vec![x] } }
    }
    fn poly(cs: &[C]) -> Ser {
        let mut s = Ser { lo: 0, c: cs.to_vec() };
        s.c.truncate((MAXP + 1) as usize);
        s
    }
    fn coef(&self, p: i32) -> C {
        let k = p - self.lo;
        if k < 0 || k as usize >= self.c.len() { C::zero() } else { self.c[k as usize] }
    }
    fn hi(&self) -> i32 {
        self.lo + self.c.len() as i32 - 1
    }
    fn map(&self, f: impl Fn(C) -> C) -> Ser {
        Ser { lo: self.lo, c: self.c.iter().map(|&x| f(x)).collect() }
    }
    fn add(&self, o: &Ser) -> Ser {
        if self.c.is_empty() {
            return o.clone();
        }
        if o.c.is_empty() {
            return self.clone();
        }
        let lo = self.lo.min(o.lo);
        let hi = self.hi().max(o.hi());
        Ser { lo, c: (lo..=hi).map(|p| self.coef(p) + o.coef(p)).collect() }
    }
    fn sub(&self, o: &Ser) -> Ser {
        self.add(&o.map(|x| -x))
    }
    fn scale(&self, s: C) -> Ser {
        self.map(|x| x * s)
    }
    fn mul(&self, o: &Ser) -> Ser {
        if self.c.is_empty() || o.c.is_empty() {
            return Ser::zero();
        }
        let lo = self.lo + o.lo;
        if lo > MAXP {
            return Ser::zero();
        }
        let mut c = vec![C::zero(); (MAXP - lo + 1) as usize];
        for (i, &a) in self.c.iter().enumerate() {
            for (j, &b) in o.c.iter().enumerate() {
                let k = i + j;
                if k < c.len() {
                    c[k] = c[k] + a * b;
                }
            }
        }
        Ser { lo, c }
    }
    fn conj(&self) -> Ser {
        self.map(|x| x.conj())
    }
    fn re(&self) -> Ser {
        self.map(|x| x.re_part())
    }
    fn window(&self) -> Win {
        std::array::from_fn(|i| self.coef(i as i32 - 4))
    }
}
type V2 = [Ser; 2];
fn vmul(s: &Ser, v: &V2) -> V2 {
    [s.mul(&v[0]), s.mul(&v[1])]
}
fn vadd(a: &V2, b: &V2) -> V2 {
    [a[0].add(&b[0]), a[1].add(&b[1])]
}
fn vsub(a: &V2, b: &V2) -> V2 {
    [a[0].sub(&b[0]), a[1].sub(&b[1])]
}
fn inner(a: &V2, b: &V2) -> Ser {
    a[0].conj().mul(&b[0]).add(&a[1].conj().mul(&b[1]))
}

// ------------------------------------------------------------------- model
#[derive(Clone)]
struct Inp {
    c: Q,
    f: Q,
    g: Q,
    k: Q,
    raw: [C; 4],      // coefficients of t*B_raw at t^0..t^3 (cells -1,0,1,2)
    b: [[C; 2]; 2],   // B[component][degree in t]
    j: [[C; 2]; 2],   // J[component][degree in t]
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Scheme {
    Bare,
    Ren,
    Hard,
}
const SCHEMES: [Scheme; 3] = [Scheme::Bare, Scheme::Ren, Scheme::Hard];
impl Scheme {
    fn mr(self) -> (i128, i128) {
        match self {
            Scheme::Bare => (0, 0),
            Scheme::Ren => (2, 1),
            Scheme::Hard => (1, 0),
        }
    }
    fn name(self) -> &'static str {
        match self {
            Scheme::Bare => "bare",
            Scheme::Ren => "renormalized",
            Scheme::Hard => "hard",
        }
    }
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Mutant {
    None,
    OmitDw,
    ZSign,
    ColumnOrder,
    ProjectorUnshifted,
    SquareNoConj,
}
const MUTANTS: [Mutant; 5] =
    [Mutant::OmitDw, Mutant::ZSign, Mutant::ColumnOrder, Mutant::ProjectorUnshifted, Mutant::SquareNoConj];
impl Mutant {
    fn name(self) -> &'static str {
        match self {
            Mutant::None => "none",
            Mutant::OmitDw => "omit_dw",
            Mutant::ZSign => "z_sign",
            Mutant::ColumnOrder => "column_order",
            Mutant::ProjectorUnshifted => "projector_unshifted",
            Mutant::SquareNoConj => "square_no_conj",
        }
    }
    fn parse(s: &str) -> Option<Mutant> {
        MUTANTS.iter().copied().find(|m| m.name() == s)
    }
}
#[derive(Clone, Debug, PartialEq)]
struct Obs {
    b2: Win,  // complex 2<B|M>
    sq: Win,  // <L|L>
    sum: Win, // Re b2 + sq
}
fn obs_sub(a: &Obs, b: &Obs) -> Obs {
    let s = |x: &Win, y: &Win| wzip(x, y, |p, q| p - q);
    Obs { b2: s(&a.b2, &b.b2), sq: s(&a.sq, &b.sq), sum: s(&a.sum, &b.sum) }
}
fn raw_add(a: &[C; 4], d: &[C; 4]) -> [C; 4] {
    std::array::from_fn(|i| a[i] + d[i])
}
fn f_series(inp: &Inp) -> Ser {
    Ser::poly(&[C::int(1), C::real(inp.f), C::real(inp.g), C::real(inp.k)])
}
fn h_series() -> Ser {
    Ser::poly(&(0..=MAXP).map(|k| C::int(k as i128 + 1)).collect::<Vec<_>>())
}
fn vec_of(m: &[[C; 2]; 2]) -> V2 {
    [Ser::poly(&m[0]), Ser::poly(&m[1])]
}

// ----------------------------------------------------- route A (brute force)
struct Fields {
    p: Ser,
    w: Ser,
    z: Ser,
    bv: V2,
    jv: V2,
}
fn fields(inp: &Inp, raw: &[C; 4]) -> Fields {
    let c = C::real(inp.c);
    let s = f_series(inp).mul(&Ser::poly(raw));
    Fields {
        p: s.mul(&Ser::mono(-c, -1)),
        w: h_series().mul(&s).scale(-c * cr(1, 2)),
        z: Ser::mono(c, -1),
        bv: vec_of(&inp.b),
        jv: vec_of(&inp.j),
    }
}
fn route_a(inp: &Inp, raw: &[C; 4], sch: Scheme) -> Obs {
    let fl = fields(inp, raw);
    let wj = vmul(&fl.w, &fl.jv);
    let zb = vmul(&fl.z, &fl.bv);
    let z2b = vmul(&fl.z.mul(&fl.z), &fl.bv);
    let l_ren = vadd(&wj, &zb);
    let m_ren = vadd(&vmul(&fl.p.add(&fl.z.scale(C::int(2))), &wj), &z2b);
    let (l, m) = match sch {
        Scheme::Bare => (wj.clone(), vmul(&fl.p, &wj)),
        Scheme::Ren => (l_ren, m_ren),
        // literal minimal subtraction with exact, error-free z
        Scheme::Hard => (vsub(&l_ren, &zb), vsub(&m_ren, &vmul(&fl.z, &l_ren))),
    };
    let b2 = inner(&fl.bv, &m).scale(C::int(2)).window();
    let sq = inner(&l, &l).window();
    let sum = wzip(&wre(&b2), &sq, |a, b| a + b);
    Obs { b2, sq, sum }
}

// ---------------------------------------- route B (closed coefficient rules)
struct Ovl {
    i: [C; 3],
    n: [C; 3],
    t: [C; 3],
}
fn ovl(inp: &Inp) -> Ovl {
    let mut o = Ovl { i: [C::zero(); 3], n: [C::zero(); 3], t: [C::zero(); 3] };
    for comp in 0..2 {
        for a in 0..2 {
            for b in 0..2 {
                o.i[a + b] = o.i[a + b] + C::int(2) * inp.b[comp][a].conj() * inp.j[comp][b];
                o.n[a + b] = o.n[a + b] + inp.j[comp][a].conj() * inp.j[comp][b];
                o.t[a + b] = o.t[a + b] + inp.b[comp][a].conj() * inp.b[comp][b];
            }
        }
    }
    o
}
struct Coef {
    r: C,
    a: C,
    d: C,
    j: [C; 3],
    big_c: C,
    zz: Win,
    n0: C,
    n1: C,
    m_hard: i128,
}
fn coef(inp: &Inp, raw: &[C; 4], mu: Mutant) -> Coef {
    let o = ovl(inp);
    let (f, g) = (C::real(inp.f), C::real(inp.g));
    let c = C::real(inp.c);
    let c2 = c * c;
    let j1 = if mu == Mutant::ProjectorUnshifted { o.i[1] } else { o.i[1] + C::int(2) * o.i[0] };
    Coef {
        r: raw[0],
        a: raw[1] + f * raw[0],
        d: raw[2] + f * raw[1] + g * raw[0],
        j: [o.i[0], j1, o.i[2] + C::int(2) * o.i[1] + C::int(3) * o.i[0]],
        big_c: c2 * cr(1, 2),
        zz: [C::zero(), C::zero(), c2 * o.t[0], c2 * o.t[1], c2 * o.t[2], C::zero()],
        n0: o.n[0],
        n1: o.n[1],
        m_hard: if mu == Mutant::ZSign { -1 } else { 1 },
    }
}
fn conj_or(mu: Mutant, x: C) -> C {
    if mu == Mutant::SquareNoConj { x } else { x.conj() }
}
fn proj(k: &Coef, g: [C; 3]) -> Win {
    let j = k.j;
    let mut o = [C::zero(); 6];
    o[3] = k.big_c * (j[0] * g[0]);
    o[4] = k.big_c * (j[0] * g[1] + j[1] * g[0]);
    o[5] = k.big_c * (j[0] * g[2] + j[1] * g[1] + j[2] * g[0]);
    o
}
fn g_triple(k: &Coef, q: i128) -> [C; 3] {
    let qq = C::int(q);
    let two_r = k.r + k.r;
    [(k.r - qq) * k.r, (two_r - qq) * k.a, (two_r - qq) * k.d + k.a * k.a]
}
fn assemble(k: &Coef, sch: Scheme, pq: &dyn Fn(i128) -> Win, qv: &Win, with_z: bool) -> Obs {
    let (m0, r) = sch.mr();
    let m = if sch == Scheme::Hard { k.m_hard } else { m0 };
    let rr = C::int(r);
    let zz = if with_z { k.zz } else { [C::zero(); 6] };
    let b2 = wzip(&pq(m), &wscale(&zz, C::int(2) * rr), |a, b| a + b);
    let d10 = wre(&wzip(&pq(1), &pq(0), |a, b| a - b));
    let sq = wzip(&wzip(qv, &wscale(&d10, rr), |a, b| a + b), &wscale(&zz, rr), |a, b| a + b);
    let sum = wzip(&wzip(&wre(&pq(m + r)), qv, |a, b| a + b), &wscale(&zz, C::int(3) * rr), |a, b| a + b);
    Obs { b2, sq, sum }
}
fn route_b(inp: &Inp, raw: &[C; 4], sch: Scheme, mu: Mutant) -> Obs {
    let k = coef(inp, raw, mu);
    let pq = |q: i128| proj(&k, g_triple(&k, q));
    let half_c = k.big_c * cr(1, 2);
    let rr = (conj_or(mu, k.r) * k.r).re_part();
    let ra = (conj_or(mu, k.r) * k.a).re_part();
    let mut qv = [C::zero(); 6];
    qv[4] = half_c * k.n0 * rr;
    qv[5] = half_c * (C::int(2) * k.n0 * ra + (C::int(4) * k.n0 + k.n1) * rr);
    assemble(&k, sch, &pq, &qv, true)
}
/// Exact variation by the H/U/V replacement rules (shared columns X, Y, Zs).
fn var_b(inp: &Inp, raw: &[C; 4], dl: &[C; 4], sch: Scheme, mu: Mutant) -> Obs {
    let k = coef(inp, raw, mu);
    let (f, g) = (C::real(inp.f), C::real(inp.g));
    let (u, v, w) = (dl[0], dl[1], dl[2]); // dl[3] (cell 2) has no window response
    let x = u;
    let y = v + f * u;
    let zs = if mu == Mutant::ColumnOrder { w + g * v + f * u } else { w + f * v + g * u };
    let two = C::int(2);
    let hq = |q: i128| -> Win {
        let c = k.r + k.r - C::int(q);
        let h0 = c * x + x * x;
        let h1 = c * y + two * k.a * x + two * x * y;
        let h2 = c * zs + two * k.a * y + two * k.d * x + two * x * zs + y * y;
        proj(&k, [h0, h1, h2])
    };
    // the old transfer: hard response replaced by the renormalized one
    let omit = mu == Mutant::OmitDw && sch == Scheme::Hard;
    let pq = |q: i128| if omit && (q == k.m_hard) { hq(2) } else { hq(q) };
    let uu = (two * conj_or(mu, k.r) * x + conj_or(mu, x) * x).re_part();
    let vv = (two * (conj_or(mu, k.r) * y + conj_or(mu, x) * k.a + conj_or(mu, x) * y)).re_part();
    let half_c = k.big_c * cr(1, 2);
    let mut qv = [C::zero(); 6];
    qv[4] = half_c * k.n0 * uu;
    qv[5] = half_c * (k.n0 * vv + (C::int(4) * k.n0 + k.n1) * uu);
    assemble(&k, sch, &pq, &qv, false)
}
/// Corrected direct hard response: I(t) [W dP + (P+z) dW + dP dW].
fn hard_direct(inp: &Inp, raw: &[C; 4], dl: &[C; 4], mu: Mutant) -> Win {
    let c0 = fields(inp, raw);
    let c1 = fields(inp, &raw_add(raw, dl));
    let dp = c1.p.sub(&c0.p);
    let dw = c1.w.sub(&c0.w);
    let zf = match mu {
        Mutant::ZSign => c0.z.scale(C::int(-1)),
        Mutant::OmitDw => c0.z.scale(C::int(2)),
        _ => c0.z.clone(),
    };
    let o = ovl(inp);
    let it = Ser::poly(&o.i);
    let resp = c0.w.mul(&dp).add(&c0.p.add(&zf).mul(&dw)).add(&dp.mul(&dw));
    it.mul(&resp).window()
}
fn delta_w(inp: &Inp, dl: &[C; 4]) -> Ser {
    let c = C::real(inp.c);
    let ds = f_series(inp).mul(&Ser::poly(dl));
    h_series().mul(&ds).scale(-c * cr(1, 2))
}

// ------------------------------------------------------------------- inputs
fn generic() -> Inp {
    Inp {
        c: q(2, 3),
        f: q(1, 2),
        g: q(-1, 3),
        k: q(5, 7),
        raw: [cx(1, 1, 1, 5), cx(3, 2, 1, 1), cx(-1, 4, 2, 3), cx(2, 1, -1, 1)],
        b: [[cx(1, 1, 0, 1), cx(1, 2, 1, 3)], [cx(0, 1, -1, 2), cx(2, 5, 0, 1)]],
        j: [[cx(1, 3, 1, 1), cx(-1, 1, 1, 4)], [cx(3, 4, 0, 1), cx(1, 5, -2, 3)]],
    }
}
fn generic_deltas() -> Vec<(&'static str, [C; 4])> {
    let z = C::zero();
    vec![
        ("u_only", [cx(1, 3, -1, 2), z, z, z]),
        ("v_only", [z, cx(2, 5, 1, 7), z, z]),
        ("w_only", [z, z, cx(-1, 1, 1, 4), z]),
        ("imag_v", [z, cx(0, 1, 3, 4), z, z]),
        ("imag_u", [cx(0, 1, -2, 3), z, z, z]),
        ("mixed_uv", [cx(1, 3, -1, 2), cx(2, 5, 1, 7), z, z]),
        ("mixed_all", [cx(1, 3, -1, 2), cx(2, 5, 1, 7), cx(-1, 1, 1, 4), cx(1, 2, 1, 2)]),
        ("signed_pair_neg", [cx(-1, 3, 1, 2), cx(-2, 5, -1, 7), cx(1, 1, -1, 4), z]),
    ]
}
fn primary() -> Inp {
    let (o, z) = (C::int(1), C::zero());
    Inp {
        c: q(1, 1),
        f: Q::zero(),
        g: Q::zero(),
        k: Q::zero(),
        raw: [o, o, z, z],
        b: [[o, z], [z, z]],
        j: [[cr(1, 2), z], [cr(1, 2), z]],
    }
}
fn phase_inp() -> Inp {
    let mut p = primary();
    p.j = [[cx(3, 2, 2, 1), C::zero()], [C::zero(), C::zero()]];
    p
}
fn cell(i: usize, s: C) -> [C; 4] {
    let mut d = [C::zero(); 4];
    d[i] = s;
    d
}

// ------------------------------------------------------------------ bounds
#[derive(Debug)]
enum BoundErr {
    Rounding,
    NotQuadratic,
}
/// One complex cell, holomorphic response phi(s) = L s + Qd s^2: |L| + |Qd| per power.
fn holo_bound(phi: &dyn Fn(C) -> Win) -> Result<[Q; 6], BoundErr> {
    let (p1, m1, pi, p2) = (phi(C::int(1)), phi(C::int(-1)), phi(C::i()), phi(C::int(2)));
    let mut out = [Q::zero(); 6];
    for n in 0..6 {
        let l = (p1[n] - m1[n]) * cr(1, 2);
        let qd = (p1[n] + m1[n]) * cr(1, 2);
        if pi[n] != C::i() * l - qd || p2[n] != C::int(2) * l + C::int(4) * qd {
            return Err(BoundErr::NotQuadratic);
        }
        out[n] = l.modulus().ok_or(BoundErr::Rounding)? + qd.modulus().ok_or(BoundErr::Rounding)?;
    }
    Ok(out)
}
/// One complex cell, real response 2Re(al s) + 2Re(be s^2) + ka |s|^2: 2|al| + 2|be| + |ka|.
fn real_bound(phi: &dyn Fn(C) -> Win) -> Result<[Q; 6], BoundErr> {
    let i = C::i();
    let pts = [C::int(1), C::int(-1), i, -i, C::int(1) + i, C::int(2), C::int(2) * i];
    let v: Vec<Win> = pts.iter().map(|&s| phi(s)).collect();
    let mut out = [Q::zero(); 6];
    for n in 0..6 {
        let f: Vec<Q> = v.iter().map(|w| w[n].re).collect();
        if v.iter().any(|w| !w[n].im.is_zero()) {
            return Err(BoundErr::NotQuadratic);
        }
        let re_al = (f[0] - f[1]) * q(1, 4);
        let im_al = (f[3] - f[2]) * q(1, 4);
        let ka = (f[0] + f[1] + f[2] + f[3]) * q(1, 4);
        let re_be = (f[0] + f[1] - f[2] - f[3]) * q(1, 8);
        let im_be = (Q::int(2) * (re_al - im_al) + Q::int(2) * ka - f[4]) * q(1, 4);
        let ok2 = f[5] == Q::int(4) * re_al + Q::int(8) * re_be + Q::int(4) * ka;
        let ok2i = f[6] == Q::int(-4) * im_al - Q::int(8) * re_be + Q::int(4) * ka;
        if !ok2 || !ok2i {
            return Err(BoundErr::NotQuadratic);
        }
        let al = C::new(re_al, im_al).modulus().ok_or(BoundErr::Rounding)?;
        let be = C::new(re_be, im_be).modulus().ok_or(BoundErr::Rounding)?;
        out[n] = Q::int(2) * al + Q::int(2) * be + ka.abs();
    }
    Ok(out)
}
fn qfmt(w: &[Q; 6]) -> String {
    let v: Vec<String> = w.iter().map(|x| x.to_string()).collect();
    format!("[{}]", v.join(","))
}
fn qadd(a: &[Q; 6], b: &[Q; 6]) -> [Q; 6] {
    std::array::from_fn(|i| a[i] + b[i])
}
/// exact |x| > b via squares (b >= 0)
fn exceeds(x: C, b: Q) -> bool {
    x.abs2().gt(b * b)
}

// -------------------------------------------------------------- the suite
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Outcome {
    Pass,
    IdentityFailed,
    TraceMismatch,
    OldTransferViolated,
    OldTransferNotViolated,
    CorrectedCovered,
    CorrectedNotCovered,
    InconclusiveRounding,
}
struct Run {
    lines: Vec<String>,
    worst: u8,
    quiet: bool,
}
impl Run {
    fn rec(&mut self, name: &str, o: Outcome, detail: String) {
        let code = match o {
            Outcome::Pass | Outcome::OldTransferViolated | Outcome::CorrectedCovered => 0,
            Outcome::IdentityFailed | Outcome::TraceMismatch => 1,
            Outcome::OldTransferNotViolated | Outcome::CorrectedNotCovered | Outcome::InconclusiveRounding => 3,
        };
        // identity/trace failures (1) dominate: they are reported before any other gate
        if code != 0 && (self.worst == 0 || code < self.worst) {
            self.worst = code;
        }
        let red_or_cover = matches!(o, Outcome::OldTransferViolated | Outcome::CorrectedCovered);
        if !self.quiet || code != 0 || red_or_cover {
            self.lines.push(format!("{:?} {} {}", o, name, detail));
        }
    }
    fn eq(&mut self, name: &str, ok: bool, detail: String) {
        self.rec(name, if ok { Outcome::Pass } else { Outcome::IdentityFailed }, if ok { String::new() } else { detail });
    }
    fn trace(&mut self, name: &str, got: String, want: &str) {
        let ok = got == want;
        self.rec(name, if ok { Outcome::Pass } else { Outcome::TraceMismatch }, format!("got={} want={}", got, want));
    }
}

fn stage1_identities(run: &mut Run, mu: Mutant) {
    let inp = generic();
    let raw = inp.raw;
    // shared columns of the evolved source
    let s = f_series(&inp).mul(&Ser::poly(&raw));
    let k = coef(&inp, &raw, mu);
    run.eq("I01 source columns R,A,D", s.coef(0) == k.r && s.coef(1) == k.a && s.coef(2) == k.d, String::new());
    for sch in SCHEMES {
        let a = route_a(&inp, &raw, sch);
        let b = route_b(&inp, &raw, sch, mu);
        run.eq(&format!("I02 central {} B2", sch.name()), a.b2 == b.b2, format!("A={} B={}", wfmt(&a.b2), wfmt(&b.b2)));
        run.eq(&format!("I03 central {} square", sch.name()), a.sq == b.sq, format!("A={} B={}", wfmt(&a.sq), wfmt(&b.sq)));
        run.eq(&format!("I04 central {} sum", sch.name()), a.sum == b.sum, format!("A={} B={}", wfmt(&a.sum), wfmt(&b.sum)));
        run.eq(&format!("I05 {} square real", sch.name()), a.sq.iter().all(|x| x.im.is_zero()), wfmt(&a.sq));
        for (dn, dl) in generic_deltas() {
            let da = obs_sub(&route_a(&inp, &raw_add(&raw, &dl), sch), &a);
            let db = var_b(&inp, &raw, &dl, sch, mu);
            run.eq(&format!("I06 delta {} {} B2", sch.name(), dn), da.b2 == db.b2, format!("A={} B={}", wfmt(&da.b2), wfmt(&db.b2)));
            run.eq(&format!("I07 delta {} {} square", sch.name(), dn), da.sq == db.sq, format!("A={} B={}", wfmt(&da.sq), wfmt(&db.sq)));
            run.eq(&format!("I08 delta {} {} sum", sch.name(), dn), da.sum == db.sum, format!("A={} B={}", wfmt(&da.sum), wfmt(&db.sum)));
        }
    }
    let it = Ser::poly(&ovl(&inp).i);
    let fl = fields(&inp, &raw);
    for (dn, dl) in generic_deltas() {
        // hard minus renormalized response is exactly -z I dW, including phases
        let dh = obs_sub(&route_a(&inp, &raw_add(&raw, &dl), Scheme::Hard), &route_a(&inp, &raw, Scheme::Hard));
        let dr = obs_sub(&route_a(&inp, &raw_add(&raw, &dl), Scheme::Ren), &route_a(&inp, &raw, Scheme::Ren));
        let want = it.mul(&fl.z.scale(C::int(-1))).mul(&delta_w(&inp, &dl)).window();
        run.eq(&format!("I09 hard-ren = -z I dW {}", dn), wzip(&dh.b2, &dr.b2, |a, b| a - b) == want, String::new());
        let dd = hard_direct(&inp, &raw, &dl, mu);
        run.eq(&format!("I10 direct hard response {}", dn), dd == dh.b2, format!("A={} D={}", wfmt(&dh.b2), wfmt(&dd)));
    }
    // renormalized sum minus hard sum = 2 z Re(I W) + 3 z^2 T
    let t = Ser::poly(&ovl(&inp).t);
    let want = fl.z.mul(&it.mul(&fl.w)).re().scale(C::int(2)).add(&fl.z.mul(&fl.z).mul(&t).scale(C::int(3))).window();
    let got = wzip(&route_a(&inp, &raw, Scheme::Ren).sum, &route_a(&inp, &raw, Scheme::Hard).sum, |a, b| a - b);
    run.eq("I11 sum_ren - sum_hard", got == want, format!("got={} want={}", wfmt(&got), wfmt(&want)));
    // unit-residue triples
    let mut r1 = inp.clone();
    r1.raw[0] = C::int(1);
    let k1 = coef(&r1, &r1.raw, mu);
    let (a1, d1) = (k1.a, k1.d);
    let want3 = |sch: Scheme| match sch {
        Scheme::Bare => [C::int(1), C::int(2) * a1, C::int(2) * d1 + a1 * a1],
        Scheme::Ren => [C::int(-1), C::zero(), a1 * a1],
        Scheme::Hard => [C::zero(), a1, d1 + a1 * a1],
    };
    for sch in SCHEMES {
        let m = if sch == Scheme::Hard { k1.m_hard } else { sch.mr().0 };
        run.eq(&format!("I12 R=1 triple {}", sch.name()), g_triple(&k1, m) == want3(sch), String::new());
    }
    // fixed residue slice (R=1, u=0), generic projector with I1, I2 nonzero
    let c_big = k1.big_c;
    let (i0, j1) = (k1.j[0], k1.j[1]);
    let f = C::real(r1.f);
    let (v, w) = (cx(2, 5, 1, 7), cx(-1, 1, 1, 4));
    let dl = [C::zero(), v, w, C::zero()];
    for sch in SCHEMES {
        let (m, r) = sch.mr();
        let (mc, rc) = (C::int(m), C::int(r));
        let two = C::int(2);
        let da = obs_sub(&route_a(&r1, &raw_add(&r1.raw, &dl), sch), &route_a(&r1, &r1.raw, sch));
        let b2_0 = c_big * i0 * (two - mc) * v;
        let b2_1 = c_big * (i0 * ((two - mc) * (w + f * v) + two * k1.a * v + v * v) + j1 * (two - mc) * v);
        let sq_0 = -(rc * c_big * i0 * v).re_part();
        let sum_0 = (c_big * i0 * (two - mc - rc) * v).re_part();
        let ok = da.b2[3] == C::zero() && da.sq[3] == C::zero() && da.b2[4] == b2_0 && da.b2[5] == b2_1 && da.sq[4] == sq_0 && da.sum[4] == sum_0;
        run.eq(&format!("I13 fixed-residue slice {}", sch.name()), ok, wfmt(&da.b2));
        // pure W square +1 shift C N0 Re v and the renormalized cross term
        let sq_1 = c_big * k1.n0 * v.re_part() - (rc * c_big * (i0 * (w + f * v) + j1 * v)).re_part();
        run.eq(&format!("I14 fixed-residue square +1 {}", sch.name()), da.sq[5] == sq_1, format!("{} vs {}", da.sq[5], sq_1));
    }
    // cell 2 (t^3 of S) and higher truncation terms have no window response
    for sch in SCHEMES {
        let a = route_a(&inp, &raw, sch);
        let y = route_a(&inp, &raw_add(&raw, &cell(3, cx(7, 3, -5, 2))), sch);
        let mut kk = inp.clone();
        kk.k = q(-11, 13);
        let kz = route_a(&kk, &raw, sch);
        run.eq(&format!("I15 truncation/e-cell invariance {}", sch.name()), a == y && a == kz, String::new());
    }
}

fn stage2_traces(run: &mut Run, mu: Mutant) {
    let p = primary();
    let raw = p.raw;
    let v1 = cell(1, C::int(1));
    let ren_c = route_b(&p, &raw, Scheme::Ren, mu);
    let hard_c = route_b(&p, &raw, Scheme::Hard, mu);
    run.trace("T01 central_ren_B2", wfmt(&ren_c.b2), "[0,0,2,-1/2,-1,-1]");
    run.trace("T02 central_hard_B2", wfmt(&hard_c.b2), "[0,0,0,0,1/2,3/2]");
    let dr = var_b(&p, &raw, &v1, Scheme::Ren, mu);
    let dh = var_b(&p, &raw, &v1, Scheme::Hard, mu);
    run.trace("T03 delta_ren_B2_v1", wfmt(&dr.b2), "[0,0,0,0,0,3/2]");
    run.trace("T04 delta_hard_B2_v1", wfmt(&dh.b2), "[0,0,0,0,1/2,5/2]");
    run.trace("T05 delta_hard_square_v1", wfmt(&dh.sq), "[0,0,0,0,0,1/4]");
    run.trace("T06 delta_ren_square_v1", wfmt(&dr.sq), "[0,0,0,0,-1/2,-3/4]");
    run.trace("T07 delta_hard_sum_v1", wfmt(&dh.sum), "[0,0,0,0,1/2,11/4]");
    run.trace("T08 delta_ren_sum_v1", wfmt(&dr.sum), "[0,0,0,0,-1/2,3/4]");
    let u1 = cell(0, C::int(1));
    let du_r = var_b(&p, &raw, &u1, Scheme::Ren, mu);
    let du_h = var_b(&p, &raw, &u1, Scheme::Hard, mu);
    run.trace("T09 residue_u ren B2[-1], hard B2[-1], hard square[-1]", format!("{},{},{}", du_r.b2[3], du_h.b2[3], du_h.sq[3]), "1/2,1,0");
    let w1 = cell(2, C::int(1));
    let dw_r = var_b(&p, &raw, &w1, Scheme::Ren, mu);
    let dw_h = var_b(&p, &raw, &w1, Scheme::Hard, mu);
    run.trace("T10 cell_w ren B2[+1], hard square[+1], hard B2[+1]", format!("{},{},{}", dw_r.b2[5], dw_h.sq[5], dw_h.b2[5]), "0,0,1/2");
    let ph = phase_inp();
    let al = var_b(&ph, &ph.raw, &cell(1, cx(3, 5, -4, 5)), Scheme::Hard, mu);
    let im = var_b(&ph, &ph.raw, &cell(1, cx(4, 5, 3, 5)), Scheme::Hard, mu);
    run.trace("T11 phase aligned / imaginary hard B2[0]", format!("{} / {}", al.b2[4], im.b2[4]), "5/2 / 0+5/2i");
    run.trace("T12 phase imaginary real-part change of hard sum[0]", format!("{}", im.sum[4]), "0");
}

/// The adverse prediction: the old transfer misses exact responses on the disk.
fn stage3_bounds(run: &mut Run, mu: Mutant) {
    let p = primary();
    let raw = p.raw;
    let examples: [(&str, usize, &Inp); 4] = [("v", 1, &p), ("u", 0, &p), ("w", 2, &p), ("v_phase", 1, &phase_inp())];
    for (nm, ci, inp) in examples {
        let raw = if nm == "v_phase" { inp.raw } else { raw };
        let ren_b2 = |s: C| var_b(inp, &raw, &cell(ci, s), Scheme::Ren, mu).b2;
        let hard_b2 = |s: C| var_b(inp, &raw, &cell(ci, s), Scheme::Hard, mu).b2;
        let hard_sq = |s: C| var_b(inp, &raw, &cell(ci, s), Scheme::Hard, mu).sq;
        let direct = |s: C| hard_direct(inp, &raw, &cell(ci, s), mu);
        let (rb, hsq, nb) = match (holo_bound(&ren_b2), real_bound(&hard_sq), holo_bound(&direct)) {
            (Ok(a), Ok(b), Ok(c)) => (a, b, c),
            e => {
                run.rec(&format!("B00 bounds {}", nm), Outcome::InconclusiveRounding, format!("{:?}", e.0.err().or(e.1.err()).or(e.2.err())));
                continue;
            }
        };
        // fallback: renormalized bound + |c| |[t^(n+1)] I dW| for the unit cell
        let it = Ser::poly(&ovl(inp).i);
        let iw = it.mul(&delta_w(inp, &cell(ci, C::int(1))));
        let mut fb = rb;
        let mut fb_ok = true;
        for n in 0..6 {
            match iw.coef(n as i32 - 4 + 1).modulus() {
                Some(m) => fb[n] = rb[n] + inp.c.abs() * m,
                None => fb_ok = false,
            }
        }
        let old_sum = qadd(&hsq, &rb);
        let new_sum = qadd(&hsq, &nb);
        // witnesses on the boundary of the unit disk (exact rational points)
        let i = C::i();
        let wit = [C::int(1), C::int(-1), i, -i, cx(3, 5, 4, 5), cx(3, 5, -4, 5), cx(-4, 5, 3, 5), cx(5, 13, 12, 13), cx(4, 5, 3, 5)];
        let mut old_b2_viol = [false; 6];
        let mut old_sum_viol = [false; 6];
        let mut new_ok = fb_ok;
        for &s in &wit {
            let hb = hard_b2(s);
            let hs = var_b(inp, &raw, &cell(ci, s), Scheme::Hard, mu).sum;
            for n in 0..6 {
                old_b2_viol[n] |= exceeds(hb[n], rb[n]);
                old_sum_viol[n] |= exceeds(hs[n], old_sum[n]);
                new_ok &= !exceeds(hb[n], nb[n]) && !exceeds(hb[n], fb[n]) && !exceeds(hs[n], new_sum[n]);
            }
        }
        let pw = |v: &[bool; 6]| -> String {
            let p: Vec<String> = (0..6).filter(|&n| v[n]).map(|n| format!("{:+}", n as i32 - 4)).collect();
            format!("[{}]", p.join(","))
        };
        let (want_b2, want_sum) = match nm {
            "v" => ("[+0,+1]", "[+0,+1]"),
            "u" => ("[-1,+0,+1]", "[-1,+0,+1]"),
            "w" => ("[+1]", "[+1]"),
            _ => ("[+0,+1]", "[+0,+1]"),
        };
        let (gb, gs) = (pw(&old_b2_viol), pw(&old_sum_viol));
        let red = gb == want_b2 && gs == want_sum;
        run.rec(
            &format!("B01 old transfer cell {}", nm),
            if red { Outcome::OldTransferViolated } else { Outcome::OldTransferNotViolated },
            format!("B2 violated at {} (predicted {}), sum violated at {} (predicted {}); old_B2_bound={} hard_square_bound={}", gb, want_b2, gs, want_sum, qfmt(&rb), qfmt(&hsq)),
        );
        run.rec(
            &format!("B02 corrected bounds cell {}", nm),
            if new_ok { Outcome::CorrectedCovered } else { Outcome::CorrectedNotCovered },
            format!("direct={} fallback={}", qfmt(&nb), qfmt(&fb)),
        );
        if nm == "v" {
            run.trace("T13 old_ren_B2_bound", qfmt(&rb), "[0,0,0,0,0,3/2]");
            run.trace("T14 hard_square_bound", qfmt(&hsq), "[0,0,0,0,0,1/4]");
            run.trace("T15 old_hard_sum_bound", qfmt(&old_sum), "[0,0,0,0,0,7/4]");
            run.trace("T16 new_hard_B2_bound_direct", qfmt(&nb), "[0,0,0,0,1/2,5/2]");
            run.trace("T17 new_hard_B2_bound_fallback", qfmt(&fb), "[0,0,0,0,1/2,5/2]");
        }
    }
}

fn suite(mu: Mutant, quiet: bool, with_bounds: bool) -> Run {
    let mut run = Run { lines: vec![], worst: 0, quiet };
    stage1_identities(&mut run, mu);
    stage2_traces(&mut run, mu);
    if with_bounds {
        stage3_bounds(&mut run, mu);
    }
    run
}

/// A mutant is non-equivalent if any route-B/direct output differs from the unmutated one.
fn non_equivalent(mu: Mutant) -> bool {
    let mut out = false;
    for inp in [generic(), primary(), phase_inp()] {
        for sch in SCHEMES {
            out |= route_b(&inp, &inp.raw, sch, mu) != route_b(&inp, &inp.raw, sch, Mutant::None);
            for (_, dl) in generic_deltas() {
                out |= var_b(&inp, &inp.raw, &dl, sch, mu) != var_b(&inp, &inp.raw, &dl, sch, Mutant::None);
            }
        }
        for (_, dl) in generic_deltas() {
            out |= hard_direct(&inp, &inp.raw, &dl, mu) != hard_direct(&inp, &inp.raw, &dl, Mutant::None);
        }
    }
    out
}

fn main_inner(args: &[String]) -> u8 {
    println!("erratum-algebra: SYNTHETIC exact Gaussian-rational check; invented inputs; reads no files");
    match args.first().map(|s| s.as_str()) {
        Some("trace") => {
            let run = suite(Mutant::None, false, true);
            for l in run.lines.iter().filter(|l| l.contains(" T") || l.contains(" B0")) {
                println!("{}", l);
            }
            run.worst
        }
        Some("check") => {
            let mu = match (args.get(1).map(|s| s.as_str()), args.get(2)) {
                (None, _) => Mutant::None,
                (Some("--mutant"), Some(n)) => match Mutant::parse(n) {
                    Some(m) => m,
                    None => {
                        eprintln!("unknown mutant {}", n);
                        return 64;
                    }
                },
                _ => {
                    eprintln!("usage: check [--mutant NAME] | trace");
                    return 64;
                }
            };
            let run = suite(mu, true, true);
            let failing: Vec<&String> = run.lines.iter().filter(|l| !l.starts_with("OldTransferViolated") && !l.starts_with("CorrectedCovered")).collect();
            for l in run.lines.iter().filter(|l| l.starts_with("OldTransferViolated") || l.starts_with("CorrectedCovered")) {
                println!("{}", l);
            }
            for l in failing.iter().take(12) {
                println!("{}", l);
            }
            if failing.len() > 12 {
                println!("... {} further failing checks", failing.len() - 12);
            }
            if mu != Mutant::None {
                println!("MUTANT {} active: exit {}", mu.name(), run.worst);
                return run.worst;
            }
            if run.worst != 0 {
                println!("RESULT FAIL exit {}", run.worst);
                return run.worst;
            }
            let mut code = 0u8;
            for m in MUTANTS {
                let r = suite(m, true, false);
                let detected = r.worst == 1;
                let neq = non_equivalent(m);
                let first = r.lines.first().map(|s| s.split(' ').take(4).collect::<Vec<_>>().join(" ")).unwrap_or_default();
                let tag = match (detected, neq) {
                    (true, true) => "MutantDetected",
                    (false, true) => "MutantUndetected",
                    (_, false) => "MutantEquivalent",
                };
                println!("{} {} failing_checks={} first=[{}]", tag, m.name(), r.lines.len(), first);
                if !(detected && neq) {
                    code = 2;
                }
            }
            println!("RESULT {} exit {}", if code == 0 { "PASS" } else { "FAIL" }, code);
            code
        }
        _ => {
            eprintln!("usage: erratum-algebra check [--mutant NAME] | trace");
            64
        }
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    std::panic::set_hook(Box::new(|info| {
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string())
            .or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        eprintln!("PANIC {}", msg);
    }));
    match std::panic::catch_unwind(|| main_inner(&args)) {
        Ok(c) => ExitCode::from(c),
        Err(_) => ExitCode::from(4),
    }
}
