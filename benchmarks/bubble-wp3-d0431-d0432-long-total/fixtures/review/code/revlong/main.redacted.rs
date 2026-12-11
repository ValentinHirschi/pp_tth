// redacted copy (sha256 of the original: ef8e99614908bd8ffc97ce59fdb77e3508978bc82008d42a7f7baab268ba1c17); redaction rule: a path under a private file-system root -> '<private path>' | the producer's private working directory name -> '<producer directory>'; the reviewer's -> '<review directory>'; any other directory of the campaign's private checks tree -> '<private directory>'; the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the reviewer's two-letter account label -> 'reviewer' ('account <label>' -> 'independent account'; lower-case forms in names: '<label>-review/' -> 'independent-review/', '<label>long' -> 'revlong', '<label>-wp3...' build-cache names -> '<private path>'); any other account label -> 'another account' | the at-sign -> ' at '
// revlong: independent evaluation of the longitudinal parts of D0431/D0432 [gg-two_loop_born-1]
// (light-quark bubble on the soft s-channel box gluon) via the exact Ward reduction to a closed
// two-point function, plus light-quark top self energies for calibration / Ward checks.
// Std only. Reviewer reviewer, 2026-12-11. See prereg/PREREGISTRATION.md.
use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Neg, Sub};

// ---------------------------------------------------------------- complex
#[derive(Clone, Copy, Debug, PartialEq)]
struct C {
    re: f64,
    im: f64,
}
const fn c(re: f64, im: f64) -> C {
    C { re, im }
}
const ZERO: C = c(0.0, 0.0);
const ONE: C = c(1.0, 0.0);
const I: C = c(0.0, 1.0);
impl Add for C {
    type Output = C;
    fn add(self, o: C) -> C {
        c(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C {
    type Output = C;
    fn sub(self, o: C) -> C {
        c(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C {
    type Output = C;
    fn mul(self, o: C) -> C {
        c(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Mul<f64> for C {
    type Output = C;
    fn mul(self, o: f64) -> C {
        c(self.re * o, self.im * o)
    }
}
impl Div for C {
    type Output = C;
    fn div(self, o: C) -> C {
        let d = o.re * o.re + o.im * o.im;
        c((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
}
impl Neg for C {
    type Output = C;
    fn neg(self) -> C {
        c(-self.re, -self.im)
    }
}
impl C {
    fn conj(self) -> C {
        c(self.re, -self.im)
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn exp(self) -> C {
        let e = self.re.exp();
        c(e * self.im.cos(), e * self.im.sin())
    }
    fn ln(self) -> C {
        c(self.abs().ln(), self.im.atan2(self.re))
    }
    fn sin(self) -> C {
        c(self.re.sin() * self.im.cosh(), self.re.cos() * self.im.sinh())
    }
    fn r(x: f64) -> C {
        c(x, 0.0)
    }
}
// log of w carrying the -i0 prescription: on the negative real axis arg = -pi
fn ln_mi0(w: C) -> C {
    if w.im == 0.0 && w.re < 0.0 {
        c((-w.re).ln(), -PI)
    } else {
        w.ln()
    }
}

// Lanczos complex Gamma (g = 7, n = 9)
fn gamma(z: C) -> C {
    const G: f64 = 7.0;
    const P: [f64; 9] = [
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
    if z.re < 0.5 {
        // reflection
        return C::r(PI) / ((z * PI).sin() * gamma(ONE - z));
    }
    let z = z - ONE;
    let mut x = C::r(P[0]);
    for (i, p) in P.iter().enumerate().skip(1) {
        x = x + C::r(*p) / (z + C::r(i as f64));
    }
    let t = z + C::r(G + 0.5);
    // sqrt(2 pi) t^(z+1/2) e^-t x
    let lt = t.ln();
    C::r((2.0 * PI).sqrt()) * ((z + C::r(0.5)) * lt - t).exp() * x
}

// ---------------------------------------------------------------- Dirac algebra (Dirac representation)
type M4 = [[C; 4]; 4];
type V4 = [C; 4];
fn mzero() -> M4 {
    [[ZERO; 4]; 4]
}
fn mid() -> M4 {
    let mut m = mzero();
    for i in 0..4 {
        m[i][i] = ONE;
    }
    m
}
fn mmul(a: &M4, b: &M4) -> M4 {
    let mut r = mzero();
    for i in 0..4 {
        for k in 0..4 {
            if a[i][k] == ZERO {
                continue;
            }
            for j in 0..4 {
                r[i][j] = r[i][j] + a[i][k] * b[k][j];
            }
        }
    }
    r
}
fn madd(a: &M4, b: &M4) -> M4 {
    let mut r = mzero();
    for i in 0..4 {
        for j in 0..4 {
            r[i][j] = a[i][j] + b[i][j];
        }
    }
    r
}
fn mscale(a: &M4, s: C) -> M4 {
    let mut r = mzero();
    for i in 0..4 {
        for j in 0..4 {
            r[i][j] = a[i][j] * s;
        }
    }
    r
}
fn gammas() -> [M4; 4] {
    // sigma matrices
    let sx = [[ZERO, ONE], [ONE, ZERO]];
    let sy = [[ZERO, -I], [I, ZERO]];
    let sz = [[ONE, ZERO], [ZERO, -ONE]];
    let mut g = [mzero(); 4];
    g[0][0][0] = ONE;
    g[0][1][1] = ONE;
    g[0][2][2] = -ONE;
    g[0][3][3] = -ONE;
    for (k, s) in [sx, sy, sz].iter().enumerate() {
        for i in 0..2 {
            for j in 0..2 {
                g[k + 1][i][j + 2] = s[i][j];
                g[k + 1][i + 2][j] = -s[i][j];
            }
        }
    }
    g
}
type P4 = [f64; 4];
fn mdot(a: &P4, b: &P4) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn cdot(a: &V4, b: &P4) -> C {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn slash_c(g: &[M4; 4], v: &V4) -> M4 {
    // gamma^mu v_mu = g0 v0 - gi vi  (v contravariant)
    let mut r = mscale(&g[0], v[0]);
    for k in 1..4 {
        r = madd(&r, &mscale(&g[k], -v[k]));
    }
    r
}
fn slash(g: &[M4; 4], p: &P4) -> M4 {
    slash_c(g, &[C::r(p[0]), C::r(p[1]), C::r(p[2]), C::r(p[3])])
}
fn padd(a: &P4, b: &P4, s: f64) -> P4 {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2], a[3] + s * b[3]]
}

// spinors (Dirac rep). xi_s: (1,0),(0,1)
fn sigma_dot(p: &P4) -> [[C; 2]; 2] {
    // sigma . pvec
    [
        [C::r(p[3]), c(p[1], -p[2])],
        [c(p[1], p[2]), C::r(-p[3])],
    ]
}
fn u_spinor(p: &P4, m: f64, s: usize) -> V4 {
    let n = (p[0] + m).sqrt();
    let sd = sigma_dot(p);
    let xi = if s == 0 { [ONE, ZERO] } else { [ZERO, ONE] };
    let lo = [sd[0][0] * xi[0] + sd[0][1] * xi[1], sd[1][0] * xi[0] + sd[1][1] * xi[1]];
    [xi[0] * n, xi[1] * n, lo[0] * (1.0 / n), lo[1] * (1.0 / n)]
}
fn v_spinor(p: &P4, m: f64, s: usize) -> V4 {
    let n = (p[0] + m).sqrt();
    let sd = sigma_dot(p);
    let eta = if s == 0 { [ONE, ZERO] } else { [ZERO, ONE] };
    let up = [sd[0][0] * eta[0] + sd[0][1] * eta[1], sd[1][0] * eta[0] + sd[1][1] * eta[1]];
    [up[0] * (1.0 / n), up[1] * (1.0 / n), eta[0] * n, eta[1] * n]
}
fn bar(u: &V4) -> V4 {
    // u^dagger gamma0
    [u[0].conj(), u[1].conj(), -u[2].conj(), -u[3].conj()]
}
fn row_mul(r: &V4, m: &M4) -> V4 {
    let mut o = [ZERO; 4];
    for j in 0..4 {
        for i in 0..4 {
            o[j] = o[j] + r[i] * m[i][j];
        }
    }
    o
}
fn row_col(r: &V4, v: &V4) -> C {
    r[0] * v[0] + r[1] * v[1] + r[2] * v[2] + r[3] * v[3]
}

// ---------------------------------------------------------------- event
#[derive(Clone)]
struct Event {
    name: String,
    mt: f64,
    mh: f64,
    p: [P4; 5], // p1 p2 pt ptb pH
}

// minimal JSON number extraction for the public point files
fn parse_event(path: &str, name: &str) -> Event {
    let s = std::fs::read_to_string(path).expect("read event");
    let grab = |key: &str| -> f64 {
        let i = s.find(key).expect("key");
        let rest = &s[i + key.len()..];
        let j = rest.find(':').unwrap();
        let rest = rest[j + 1..].trim_start();
        let end = rest.find(|ch: char| ch == ',' || ch == '\n' || ch == '}').unwrap();
        rest[..end].trim().parse::<f64>().unwrap()
    };
    let mt = grab("\"mt_GeV\"");
    let mh = grab("\"mh_GeV\"");
    let i = s.find("\"momenta_GeV\"").unwrap();
    let rest = &s[i..];
    let a = rest.find('[').unwrap();
    // collect 20 numbers
    let mut nums = Vec::new();
    let mut cur = String::new();
    for ch in rest[a..].chars() {
        if ch.is_ascii_digit() || ch == '.' || ch == '-' || ch == 'e' || ch == 'E' || ch == '+' {
            cur.push(ch);
        } else {
            if !cur.is_empty() {
                nums.push(cur.parse::<f64>().unwrap());
                cur.clear();
            }
            if nums.len() == 20 {
                break;
            }
        }
    }
    assert_eq!(nums.len(), 20);
    let mut p = [[0.0; 4]; 5];
    for k in 0..5 {
        for mu in 0..4 {
            p[k][mu] = nums[4 * k + mu];
        }
    }
    Event { name: name.to_string(), mt, mh, p }
}

// ---------------------------------------------------------------- amplitudes
#[derive(Clone, Copy, PartialEq, Debug)]
enum Tok {
    G1,
    G2,
    H,
    S, // s-channel gluon vertex (free Lorentz index)
}

struct Hel {
    e1: V4,
    e2: V4,
    ubar: V4,
    v: V4,
}

fn helicity_states(ev: &Event) -> Vec<Hel> {
    let mut out = Vec::new();
    let pol = [
        [ZERO, ONE, ZERO, ZERO],
        [ZERO, ZERO, ONE, ZERO],
    ];
    for a in 0..2 {
        for b in 0..2 {
            for s3 in 0..2 {
                for s4 in 0..2 {
                    out.push(Hel {
                        e1: pol[a],
                        e2: pol[b],
                        ubar: bar(&u_spinor(&ev.p[2], ev.mt, s3)),
                        v: v_spinor(&ev.p[3], ev.mt, s4),
                    });
                }
            }
        }
    }
    out
}

fn top_prop(g: &[M4; 4], p: &P4, m: f64) -> M4 {
    // i (pslash + m)/(p^2 - m^2)
    let num = madd(&slash(g, p), &mscale(&mid(), C::r(m)));
    mscale(&num, I * (1.0 / (mdot(p, p) - m * m)))
}

// Insert: replace propagator at position `pos` by matrix produced by closure f(Q, S(Q))
struct Ctx<'a> {
    g: &'a [M4; 4],
    ev: &'a Event,
}

impl<'a> Ctx<'a> {
    // chain ubar V1 S V2 ... v ; returns 4 values (sigma) if S token present, else value in [0]
    fn chain(&self, h: &Hel, order: &[Tok], repl: Option<(usize, &dyn Fn(&P4, &M4) -> M4)>, e1: &V4, e2: &V4) -> [C; 4] {
        let ev = self.ev;
        let q = padd(&ev.p[0], &ev.p[1], 1.0);
        let has_s = order.contains(&Tok::S);
        let nsig = if has_s { 4 } else { 1 };
        let mut res = [ZERO; 4];
        for sig in 0..nsig {
            let mut row = h.ubar;
            let mut mom = ev.p[2];
            for (k, t) in order.iter().enumerate() {
                let vtx: M4 = match t {
                    Tok::G1 => {
                        mom = padd(&mom, &ev.p[0], -1.0);
                        mscale(&slash_c(self.g, e1), I)
                    }
                    Tok::G2 => {
                        mom = padd(&mom, &ev.p[1], -1.0);
                        mscale(&slash_c(self.g, e2), I)
                    }
                    Tok::H => {
                        mom = padd(&mom, &ev.p[4], 1.0);
                        mscale(&mid(), -I)
                    }
                    Tok::S => {
                        mom = padd(&mom, &q, -1.0);
                        mscale(&self.g[sig], I)
                    }
                };
                row = row_mul(&row, &vtx);
                if k + 1 < order.len() {
                    let sp = top_prop(self.g, &mom, ev.mt);
                    let m = match &repl {
                        Some((pos, f)) if *pos == k => f(&mom, &sp),
                        _ => sp,
                    };
                    row = row_mul(&row, &m);
                }
            }
            res[sig] = row_col(&row, &h.v);
        }
        res
    }

    fn ggg_current(&self, e1: &V4, e2: &V4) -> V4 {
        let p1 = self.ev.p[0];
        let p2 = self.ev.p[1];
        let r = [-(p1[0] + p2[0]), -(p1[1] + p2[1]), -(p1[2] + p2[2]), -(p1[3] + p2[3])];
        let e1e2 = {
            e1[0] * e2[0] - e1[1] * e2[1] - e1[2] * e2[2] - e1[3] * e2[3]
        };
        let kmp = padd(&p1, &p2, -1.0);
        let pmr = padd(&p2, &r, -1.0);
        let rmk = padd(&r, &p1, -1.0);
        let a = cdot(e1, &pmr);
        let b = cdot(e2, &rmk);
        let mut u = [ZERO; 4];
        for mu in 0..4 {
            u[mu] = e1e2 * kmp[mu] + e2[mu] * a + e1[mu] * b;
        }
        u
    }

    // s-channel diagram value (f stripped), order (H,S) or (S,H)
    fn s_diag(&self, h: &Hel, order: &[Tok], repl: Option<(usize, &dyn Fn(&P4, &M4) -> M4)>, e1: &V4, e2: &V4) -> C {
        let j = self.chain(h, order, repl, e1, e2);
        let u = self.ggg_current(e1, e2);
        let s = 2.0 * mdot(&self.ev.p[0], &self.ev.p[1]);
        let md = u[0] * j[0] - u[1] * j[1] - u[2] * j[2] - u[3] * j[3];
        md * c(0.0, -1.0 / s)
    }

    // colour-stripped Born b_AB, b_BA  (B = -i * sum diagrams; f T = -i c_AB + i c_BA)
    fn born(&self, h: &Hel, e1: &V4, e2: &V4) -> (C, C) {
        use Tok::*;
        let mut ab = ZERO;
        let mut ba = ZERO;
        let perms: [[Tok; 3]; 6] = [
            [G1, G2, H],
            [G1, H, G2],
            [H, G1, G2],
            [G2, G1, H],
            [G2, H, G1],
            [H, G2, G1],
        ];
        for o in perms.iter() {
            let d = self.chain(h, o, None, e1, e2)[0];
            let i1 = o.iter().position(|t| *t == G1).unwrap();
            let i2 = o.iter().position(|t| *t == G2).unwrap();
            if i1 < i2 {
                ab = ab + d;
            } else {
                ba = ba + d;
            }
        }
        let sd = self.s_diag(h, &[H, S], None, e1, e2) + self.s_diag(h, &[S, H], None, e1, e2);
        // colour of s: -i c_AB + i c_BA
        ab = ab + (-I) * sd;
        ba = ba + I * sd;
        (-I * ab, -I * ba)
    }
}

const CMAT: [[f64; 2]; 2] = [[16.0 / 3.0, -2.0 / 3.0], [-2.0 / 3.0, 16.0 / 3.0]];

// ---------------------------------------------------------------- integrals
// tanh-sinh nodes on (0,1): returns (t, 1-t, w)
fn ts_nodes(level: u32) -> Vec<(f64, f64, f64)> {
    let h = 1.0 / (1u64 << level) as f64;
    let mut out = Vec::new();
    let kmax = (4.5 / h) as i64;
    for k in -kmax..=kmax {
        let tau = k as f64 * h;
        let z = PI * tau.sinh();
        // t = 1/(1+e^-z), 1-t = 1/(1+e^z)
        let (t, u) = if z >= 0.0 {
            let e = (-z).exp();
            (1.0 / (1.0 + e), e / (1.0 + e))
        } else {
            let e = z.exp();
            (e / (1.0 + e), 1.0 / (1.0 + e))
        };
        let w = h * t * u * PI * tau.cosh();
        if t <= 0.0 || u <= 0.0 || w < 1e-300 {
            continue;
        }
        out.push((t, u, w));
    }
    out
}

#[derive(Clone, Copy)]
struct Quad {
    lam: f64,
    level: u32,
}

// generic deformed-x integral:  int_0^1 dx x^{a} (1-x)^{b} (m^2 - x Q2 - i0)^{cpow}
// with optional endpoint subtraction at x=1 (needed when Re b <= -1).
// Path x = t + i lam t (1-t) (lam set to 0 if Q2 <= m^2). Split at t0 = m^2/Q2 if inside (0,1).
fn xint(a: C, b: C, cpow: C, m2: f64, q2: f64, quad: Quad, subtract: bool) -> C {
    let lam = if q2 > m2 { quad.lam } else { 0.0 };
    xint_core(a, b, cpow, m2, q2, lam, quad.level, subtract)
}

fn log1p_c(z: C) -> C {
    if z.abs() < 1e-3 {
        // series z - z^2/2 + ... (|z| < 1e-3: 7 terms -> 1e-21)
        let mut acc = ZERO;
        let mut zp = z;
        for k in 1..8 {
            let s = if k % 2 == 1 { 1.0 } else { -1.0 };
            acc = acc + zp * (s / k as f64);
            zp = zp * z;
        }
        acc
    } else {
        (ONE + z).ln()
    }
}
fn expm1_c(z: C) -> C {
    let sh = (0.5 * z.im).sin();
    c(z.re.exp_m1() * z.im.cos() - 2.0 * sh * sh, z.re.exp() * z.im.sin())
}

fn xint_core(a: C, b: C, cpow: C, m2: f64, q2: f64, lam: f64, level: u32, subtract: bool) -> C {
    let nodes = ts_nodes(level);
    let mut cuts = vec![0.0];
    if q2 > m2 {
        let t0 = m2 / q2;
        if t0 > 0.0 && t0 < 1.0 {
            cuts.push(t0);
        }
    }
    cuts.push(1.0);
    // g(t,u) = x^a (1 - i lam t)^b w^cpow x'(t) ;  integrand = u^b g
    let g = |t: f64, u: f64| -> C {
        let lnx = C::r(t.ln()) + c(1.0, lam * u).ln();
        let ln1mx_rest = c(1.0, -lam * t).ln();
        let x = c(t, lam * t * u);
        let w = C::r(m2) - x * q2;
        let lw = ln_mi0(w);
        let jac = c(1.0, lam * (u - t));
        (a * lnx + b * ln1mx_rest + cpow * lw).exp() * jac
    };
    let g1 = if subtract { g(1.0, 0.0) } else { ZERO };
    let w1 = C::r(m2 - q2);
    let one_m_il = c(1.0, -lam);
    // accurate g(t,u) - g(1) for small u: g(1) expm1(Delta)
    let gdiff = |t: f64, u: f64| -> C {
        if u < 0.25 {
            let d = a * (C::r((-u).ln_1p()) + log1p_c(c(0.0, lam * u)))
                + b * log1p_c(c(0.0, lam * u) / one_m_il)
                + cpow * log1p_c(c(u, -lam * t * u) * q2 / w1)
                + log1p_c(c(0.0, 2.0 * lam * u) / one_m_il);
            g1 * expm1_c(d)
        } else {
            g(t, u) - g1
        }
    };
    let mut acc = ZERO;
    for wnd in cuts.windows(2) {
        let (lo, hi) = (wnd[0], wnd[1]);
        let len = hi - lo;
        for &(s, sc, w) in nodes.iter() {
            let t = lo + len * s;
            let u = if hi == 1.0 { len * sc } else { 1.0 - t };
            let lu = C::r(u.ln());
            let f = if subtract { gdiff(t, u) } else { g(t, u) };
            acc = acc + (b * lu).exp() * f * (w * len);
        }
    }
    if subtract {
        // int_0^1 u^b du = 1/(b+1)
        acc = acc + g1 / (b + ONE);
    }
    acc
}

// Laurent coefficients eps^-3..eps^1 of f via Cauchy circle on eps^3 f
fn laurent<F: Fn(C) -> C>(f: F, n: usize, r: f64) -> [C; 5] {
    let mut co = [ZERO; 5];
    for k in 0..n {
        let th = 2.0 * PI * (k as f64 + 0.5) / n as f64;
        let e = c(r * th.cos(), r * th.sin());
        let gv = e * e * e * f(e);
        for j in 0..5 {
            // coefficient of eps^j in g -> eps^(j-3) in f
            let ej = c((r).powi(j as i32) * (j as f64 * th).cos(), (r).powi(j as i32) * (j as f64 * th).sin());
            co[j] = co[j] + gv / ej;
        }
    }
    for j in 0..5 {
        co[j] = co[j] * (1.0 / n as f64);
    }
    co
}

#[derive(Clone, Copy)]
struct Num {
    quad: Quad,
    n_circ: usize,
    r_circ: f64,
}

// scalar prefactor functions for the long replacement:
//   S(Q) -> i * [ fP(eps) Qslash + f1(eps) m ]
//   fP = T_F G c_L Gamma(1+2e)/Gamma(2+e) J1 /(16pi^2)^2, f1 same with J0
fn g_bubble(e: C) -> C {
    gamma(e) * gamma(ONE - e) * gamma(ONE - e) / gamma(C::r(2.0) - e * 2.0)
}
fn c_l(e: C) -> C {
    // -2(D-2)/(D-1), D = 4 - 2e
    let d = C::r(4.0) - e * 2.0;
    C::r(-2.0) * (d - C::r(2.0)) / (d - ONE)
}
fn long_scalars(q2: f64, m: f64, num: Num) -> ([C; 5], [C; 5]) {
    let m2 = m * m;
    let norm = 1.0 / (16.0 * PI * PI).powi(2);
    let pref = |e: C| -> C { C::r(0.5) * g_bubble(e) * c_l(e) * gamma(ONE + e * 2.0) / gamma(C::r(2.0) + e) * norm };
    let j = |e: C, n: f64| -> C {
        xint(ONE + e + C::r(n), C::r(-1.0) - e * 2.0, C::r(-1.0) - e * 2.0, m2, q2, num.quad, true)
    };
    let fp = laurent(|e| pref(e) * j(e, 1.0), num.n_circ, num.r_circ);
    let f1 = laurent(|e| pref(e) * j(e, 0.0), num.n_circ, num.r_circ);
    (fp, f1)
}
// metric self-energy insertion: S(Q) -> S(Q) X S(Q), X = -i [hP(eps) Qslash + h1(eps) m]
//   hP = T_F G c_g C?(colour outside) Gamma(2e)/Gamma(1+e) (-(D-2)) I1 /(16pi^2)^2 ; h1 = same with D I0
fn metric_se_scalars(q2: f64, m: f64, num: Num) -> ([C; 5], [C; 5]) {
    let m2 = m * m;
    let norm = 1.0 / (16.0 * PI * PI).powi(2);
    let pref = |e: C| -> C { C::r(0.5) * g_bubble(e) * c_l(e) * gamma(e * 2.0) / gamma(ONE + e) * norm };
    let ii = |e: C, n: f64| -> C { xint(e + C::r(n), -e * 2.0, -e * 2.0, m2, q2, num.quad, false) };
    let hp = laurent(
        |e| {
            let d = C::r(4.0) - e * 2.0;
            pref(e) * (-(d - C::r(2.0))) * ii(e, 1.0)
        },
        num.n_circ,
        num.r_circ,
    );
    let h1 = laurent(
        |e| {
            let d = C::r(4.0) - e * 2.0;
            pref(e) * d * ii(e, 0.0)
        },
        num.n_circ,
        num.r_circ,
    );
    (hp, h1)
}

// ---------------------------------------------------------------- graph evaluation
// Returns per colour component (c_AB, c_BA) the two interference numbers R_k,P and R_k,1
// for the given diagram (order, colour weights of the diagram w.r.t. c_AB,c_BA) with the propagator at
// position `pos` replaced by matrix builder.
fn interference(ctx: &Ctx, hels: &[Hel], order: &[Tok], pos: usize, mode: u8) -> [[C; 2]; 2] {
    // mode 0: long replacement S -> i Qslash  (P) / i m 1 (1)
    // mode 1: metric SE: S -> S Qslash S / S m S times (-i)
    let mut out = [[ZERO; 2]; 2];
    let m = ctx.ev.mt;
    for h in hels.iter() {
        let (bab, bba) = ctx.born(h, &h.e1, &h.e2);
        let bj = [bab, bba];
        for which in 0..2 {
            let g = ctx.g;
            let f: Box<dyn Fn(&P4, &M4) -> M4 + '_> = match (mode, which) {
                (0, 0) => Box::new(move |q: &P4, _s: &M4| mscale(&slash(g, q), I)),
                (0, _) => Box::new(move |_q: &P4, _s: &M4| mscale(&mid(), I * m)),
                (_, 0) => Box::new(move |q: &P4, s: &M4| mscale(&mmul(&mmul(s, &slash(g, q)), s), -I)),
                (_, _) => Box::new(move |_q: &P4, s: &M4| mscale(&mmul(s, s), -I * m)),
            };
            let val = if order.contains(&Tok::S) {
                ctx.s_diag(h, order, Some((pos, &*f)), &h.e1, &h.e2)
            } else {
                ctx.chain(h, order, Some((pos, &*f)), &h.e1, &h.e2)[0]
            };
            let k = -I * val; // M = -i diagram
            for comp in 0..2 {
                let mut acc = ZERO;
                for j in 0..2 {
                    acc = acc + bj[j].conj() * CMAT[j][comp];
                }
                out[comp][which] = out[comp][which] + acc * k * 2.0;
            }
        }
    }
    out
}

fn prop_momentum(ev: &Event, order: &[Tok], pos: usize) -> P4 {
    let q = padd(&ev.p[0], &ev.p[1], 1.0);
    let mut mom = ev.p[2];
    for (k, t) in order.iter().enumerate() {
        mom = match t {
            Tok::G1 => padd(&mom, &ev.p[0], -1.0),
            Tok::G2 => padd(&mom, &ev.p[1], -1.0),
            Tok::H => padd(&mom, &ev.p[4], 1.0),
            Tok::S => padd(&mom, &q, -1.0),
        };
        if k == pos {
            return mom;
        }
    }
    panic!()
}

const EG: f64 = 0.577_215_664_901_532_9;
fn transport(raw: &[C; 5], l: f64) -> [C; 5] {
    let mut o = [ZERO; 5];
    for n in 0..5 {
        let mut f = 1.0;
        for k in 0..=n {
            if k > 0 {
                f *= l / k as f64;
            }
            o[n] = o[n] + raw[n - k] * f;
        }
    }
    o
}
fn charts(mt: f64) -> Vec<(&'static str, f64)> {
    let lm = 2.0 * (mt * mt).ln();
    vec![("raw_mu2=1", 0.0), ("raw_mu=mt", lm), ("exp_mu2=1", 2.0 * EG), ("exp_mu=mt", lm + 2.0 * EG)]
}

fn fmt_c(z: C) -> String {
    format!("[{:.17e}, {:.17e}]", z.re, z.im)
}

// raw_mu2=1 series per component (c_AB, c_BA) and full, for a diagram with a given colour factor gamma_k
fn series_long(ev: &Event, g: &[M4; 4], order: &[Tok], pos: usize, gam: [C; 2], num: Num) -> [[C; 5]; 2] {
    let ctx = Ctx { g, ev };
    let hels = helicity_states(ev);
    let r = interference(&ctx, &hels, order, pos, 0);
    let q = prop_momentum(ev, order, pos);
    let (fp, f1) = long_scalars(mdot(&q, &q), ev.mt, num);
    let mut out = [[ZERO; 5]; 2];
    for k in 0..2 {
        for n in 0..5 {
            out[k][n] = gam[k] * (r[k][0] * fp[n] + r[k][1] * f1[n]);
        }
    }
    out
}
fn series_metric_se(ev: &Event, g: &[M4; 4], order: &[Tok], pos: usize, gam: [C; 2], num: Num) -> [[C; 5]; 2] {
    let ctx = Ctx { g, ev };
    let hels = helicity_states(ev);
    let r = interference(&ctx, &hels, order, pos, 1);
    let q = prop_momentum(ev, order, pos);
    let (hp, h1) = metric_se_scalars(mdot(&q, &q), ev.mt, num);
    let mut out = [[ZERO; 5]; 2];
    for k in 0..2 {
        for n in 0..5 {
            out[k][n] = gam[k] * (r[k][0] * hp[n] + r[k][1] * h1[n]);
        }
    }
    out
}

fn variants() -> Vec<(&'static str, Num)> {
    let base = Num { quad: Quad { lam: 0.5, level: 7 }, n_circ: 64, r_circ: 0.25 };
    vec![
        ("central", base),
        ("lam0.35", Num { quad: Quad { lam: 0.35, level: 7 }, ..base }),
        ("lam0.7", Num { quad: Quad { lam: 0.7, level: 7 }, ..base }),
        ("level8", Num { quad: Quad { lam: 0.5, level: 8 }, ..base }),
        ("circ48_r0.2", Num { n_circ: 48, r_circ: 0.2, ..base }),
        ("circ64_r0.3", Num { n_circ: 64, r_circ: 0.3, ..base }),
    ]
}

fn events(dir: &str) -> Vec<Event> {
    vec![
        parse_event(&format!("{}/archived-point.json", dir), "archived500"),
        parse_event(&format!("{}/authors1tev-point.json", dir), "authors1tev"),
    ]
}

// ---------------------------------------------------------------- graph table
struct GraphDef {
    name: &'static str,
    order: Vec<Tok>,
    pos: usize,
    // colour factor per (c_AB, c_BA) relative to the colour-stripped M = -i diagram
    gam: [C; 2],
}

fn graph_defs(variant: &str) -> Vec<GraphDef> {
    use Tok::*;
    let i6 = c(0.0, 1.0 / 6.0);
    let mut gab = i6;
    let mut gba = -i6;
    if variant == "N4" {
        gab = -i6;
        gba = i6;
    }
    let mut v = vec![
        // D0431: H on the antitop side: ubar V_s S(-ptb-pH) Y v  -> order (S, H), position 0
        GraphDef { name: "D0431", order: vec![S, H], pos: 0, gam: [gab, gba] },
        // D0432: H on the top side: ubar Y S(pt+pH) V_s v -> order (H, S), position 0
        GraphDef { name: "D0432", order: vec![H, S], pos: 0, gam: [gab, gba] },
    ];
    if variant == "N2" {
        // wrong geometry: swap Higgs side
        v[0].order = vec![H, S];
        v[1].order = vec![S, H];
    }
    v
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("selftest");
    let dir = args.get(2).cloned().unwrap_or_else(|| "../../inputs".to_string());
    let g = gammas();
    let evs = events(&dir);
    match mode {
        "selftest" => selftest(&g, &evs),
        "calib" => calib(&g, &evs, &args[3..]),
        "blind" => blind(&g, &evs, args.get(3).map(|s| s.as_str()).unwrap_or("none")),
        "se_long_s" => se_s(&g, &evs),
        _ => panic!("mode"),
    }
}

fn selftest(g: &[M4; 4], evs: &[Event]) {
    println!("{{");
    // Clifford check
    let mut worst: f64 = 0.0;
    let metric = [1.0, -1.0, -1.0, -1.0];
    for a in 0..4 {
        for b in 0..4 {
            let ac = madd(&mmul(&g[a], &g[b]), &mmul(&g[b], &g[a]));
            for i in 0..4 {
                for j in 0..4 {
                    let want = if a == b && i == j { 2.0 * metric[a] } else { 0.0 };
                    worst = worst.max((ac[i][j] - C::r(want)).abs());
                }
            }
        }
    }
    println!(" \"clifford_worst\": {:.3e},", worst);
    for ev in evs {
        let ctx = Ctx { g, ev };
        let hels = helicity_states(ev);
        let mut sq = 0.0;
        let mut gauge_worst: f64 = 0.0;
        let mut typ: f64 = 0.0;
        let p1c = [C::r(ev.p[0][0]), C::r(ev.p[0][1]), C::r(ev.p[0][2]), C::r(ev.p[0][3])];
        let p2c = [C::r(ev.p[1][0]), C::r(ev.p[1][1]), C::r(ev.p[1][2]), C::r(ev.p[1][3])];
        for h in hels.iter() {
            let (a, b) = ctx.born(h, &h.e1, &h.e2);
            let bj = [a, b];
            for j in 0..2 {
                for k in 0..2 {
                    sq += (bj[j].conj() * bj[k] * CMAT[j][k]).re;
                }
            }
            typ = typ.max(a.abs()).max(b.abs());
            let (ga, gb) = ctx.born(h, &p1c, &h.e2);
            let (gc, gd) = ctx.born(h, &h.e1, &p2c);
            gauge_worst = gauge_worst.max(ga.abs()).max(gb.abs()).max(gc.abs()).max(gd.abs());
        }
        // spinor completeness
        let mut comp_worst: f64 = 0.0;
        for (pi, sgn) in [(2usize, 1.0), (3usize, -1.0)] {
            let mut sum = mzero();
            for s in 0..2 {
                let sp = if sgn > 0.0 { u_spinor(&ev.p[pi], ev.mt, s) } else { v_spinor(&ev.p[pi], ev.mt, s) };
                let sb = bar(&sp);
                for i in 0..4 {
                    for j in 0..4 {
                        sum[i][j] = sum[i][j] + sp[i] * sb[j];
                    }
                }
            }
            let want = madd(&slash(g, &ev.p[pi]), &mscale(&mid(), C::r(sgn * ev.mt)));
            for i in 0..4 {
                for j in 0..4 {
                    comp_worst = comp_worst.max((sum[i][j] - want[i][j]).abs());
                }
            }
        }
        let mut momcons = [0.0; 4];
        for mu in 0..4 {
            momcons[mu] = ev.p[0][mu] + ev.p[1][mu] - ev.p[2][mu] - ev.p[3][mu] - ev.p[4][mu];
        }
        println!(
            " \"{}\": {{\"born_sum_hel_col_abs2\": {:.17e}, \"gauge_worst_over_typ\": {:.3e}, \"spin_completeness_worst\": {:.3e}, \"momcons\": [{:.2e},{:.2e},{:.2e},{:.2e}], \"pt2-mt2\": {:.3e}, \"ptb2-mt2\": {:.3e}, \"pH2-mH2\": {:.3e}}},",
            ev.name,
            sq,
            gauge_worst / typ,
            comp_worst,
            momcons[0], momcons[1], momcons[2], momcons[3],
            mdot(&ev.p[2], &ev.p[2]) - ev.mt * ev.mt,
            mdot(&ev.p[3], &ev.p[3]) - ev.mt * ev.mt,
            mdot(&ev.p[4], &ev.p[4]) - ev.mh * ev.mh
        );
    }
    // K3a: Q2 = 0: J0 = m^{-2-4e} B(2+e,-2e) ; test at a few eps
    let m = 173.3f64;
    let mut k3a: f64 = 0.0;
    let mut k3b: f64 = 0.0;
    for &e in [c(-0.2, 0.05), c(0.13, -0.11), c(-0.31, 0.0), c(0.21, 0.17)].iter() {
        let num = Quad { lam: 0.5, level: 7 };
        let jv = xint(ONE + e, C::r(-1.0) - e * 2.0, C::r(-1.0) - e * 2.0, m * m, 0.0, num, true);
        let want = (C::r((m * m).ln()) * (C::r(-1.0) - e * 2.0)).exp() * gamma(C::r(2.0) + e) * gamma(-e * 2.0) / gamma(C::r(2.0) - e);
        k3a = k3a.max(((jv - want) / want).abs());
        // K3b euclidean-ish Q2 = 0.6 m^2 : lam 0 vs lam 0.5 (force deformation by calling with q2<m2 -> lam forced 0; so compare level 7 vs 8 and a direct deformation)
        let q2 = 0.6 * m * m;
        let a = xint(ONE + e, C::r(-1.0) - e * 2.0, C::r(-1.0) - e * 2.0, m * m, q2, Quad { lam: 0.0, level: 7 }, true);
        // deformed path evaluated by hand with the lam>0 branch: emulate by tiny trick: call internal with lam via q2>m2 not possible -> use generic below
        let b = xint_forced(ONE + e, C::r(-1.0) - e * 2.0, C::r(-1.0) - e * 2.0, m * m, q2, 0.4, 8);
        k3b = k3b.max(((a - b) / a).abs());
    }
    println!(" \"K3a_Q2zero_rel_worst\": {:.3e},", k3a);
    println!(" \"K3b_euclid_deformed_vs_real_rel_worst\": {:.3e},", k3b);
    // gamma check: Gamma(5) = 24, Gamma(0.5)=sqrt(pi), Gamma(1+i) known
    let g1 = (gamma(C::r(5.0)) - C::r(24.0)).abs() / 24.0;
    let g2 = (gamma(C::r(0.5)) - C::r(PI.sqrt())).abs() / PI.sqrt();
    let g3 = (gamma(c(1.0, 1.0)) - c(0.498_015_668_118_356_04, -0.154_949_828_301_810_68)).abs() / 0.52;
    println!(" \"gamma_checks\": [{:.2e}, {:.2e}, {:.2e}]", g1, g2, g3);
    println!("}}");
}

// deformed integral with forced lambda (for unit test K3b)
fn xint_forced(a: C, b: C, cpow: C, m2: f64, q2: f64, lam: f64, level: u32) -> C {
    xint_core(a, b, cpow, m2, q2, lam, level, true)
}

fn calib(g: &[M4; 4], evs: &[Event], names: &[String]) {
    use Tok::*;
    // light-quark top self energies (full colour, raw mu2=1): colour C_F times the diagram colour
    let cf = 4.0 / 3.0;
    let defs: Vec<(&str, Vec<Tok>, usize, usize)> = vec![
        ("D1065", vec![H, G1, G2], 1, 0),
        ("D1066", vec![G1, H, G2], 0, 0),
        ("D1071", vec![G1, H, G2], 1, 0),
        ("D1078", vec![H, G2, G1], 1, 1),
    ];
    let num = variants()[0].1;
    println!("{{");
    let mut first = true;
    for (name, order, pos, col) in defs.iter() {
        if !names.is_empty() && !names.iter().any(|n| n == name) {
            continue;
        }
        for ev in evs {
            // colour weight: diagram colour c_col, so gamma = C_F on that component, 0 on the other
            let mut gam = [ZERO; 2];
            gam[*col] = C::r(cf);
            let l = series_long(ev, g, order, *pos, gam, num);
            let mm = series_metric_se(ev, g, order, *pos, gam, num);
            let full_l: Vec<C> = (0..5).map(|n| l[0][n] + l[1][n]).collect();
            let full_m: Vec<C> = (0..5).map(|n| mm[0][n] + mm[1][n]).collect();
            if !first {
                println!(",");
            }
            first = false;
            print!(
                " \"{} {}\": {{\"long\": [{}], \"metric\": [{}]}}",
                name,
                ev.name,
                full_l.iter().map(|z| fmt_c(*z)).collect::<Vec<_>>().join(", "),
                full_m.iter().map(|z| fmt_c(*z)).collect::<Vec<_>>().join(", ")
            );
        }
    }
    println!("\n}}");
}

// self energies on the s-channel propagators (Ward partners D0444 / D0450), long and metric, full colour raw mu2=1
fn se_s(g: &[M4; 4], evs: &[Event]) {
    use Tok::*;
    let cf = 4.0 / 3.0;
    // s-channel colour: f T = -i c_AB + i c_BA -> gamma = C_F * (-i, +i)
    let gam = [c(0.0, -cf), c(0.0, cf)];
    let num = variants()[0].1;
    println!("{{");
    let mut first = true;
    for (name, order) in [("D0444", vec![H, S]), ("D0450", vec![S, H])] {
        for ev in evs {
            let l = series_long(ev, g, &order, 0, gam, num);
            let mm = series_metric_se(ev, g, &order, 0, gam, num);
            if !first {
                println!(",");
            }
            first = false;
            let f = |s: &[[C; 5]; 2]| (0..5).map(|n| fmt_c(s[0][n] + s[1][n])).collect::<Vec<_>>().join(", ");
            print!(" \"{} {}\": {{\"long\": [{}], \"metric\": [{}]}}", name, ev.name, f(&l), f(&mm));
        }
    }
    println!("\n}}");
}

fn blind(g: &[M4; 4], evs: &[Event], negctl: &str) {
    let defs = graph_defs(negctl);
    let vars = variants();
    println!("{{\n \"schema\": \"independent-review/d0431-d0432-long-blind/1\",");
    println!(" \"negative_control\": \"{}\",", negctl);
    println!(" \"orders\": [-3, -2, -1, 0, 1],");
    println!(" \"entry\": \"[re, im, u_R]\",");
    println!(" \"graphs\": {{");
    for (gi, gd) in defs.iter().enumerate() {
        println!("  \"{}\": {{", gd.name);
        for (ei, ev) in evs.iter().enumerate() {
            // raw series for each variant
            let mut ser: Vec<[[C; 5]; 2]> = Vec::new();
            for (_, num) in vars.iter() {
                let mut s = series_long(ev, g, &gd.order, gd.pos, gd.gam, *num);
                if negctl == "N1" {
                    for k in 0..2 {
                        for n in 0..5 {
                            s[k][n] = -s[k][n];
                        }
                    }
                }
                ser.push(s);
            }
            println!("   \"{}\": {{", ev.name);
            let chs = charts(ev.mt);
            for (ci, (chn, l)) in chs.iter().enumerate() {
                println!("    \"{}\": {{", chn);
                let comps = ["c_AB", "c_BA", "c_d", "full"];
                for (ki, kn) in comps.iter().enumerate() {
                    // build per variant transported series of this component
                    let pick = |s: &[[C; 5]; 2]| -> [C; 5] {
                        let mut o = [ZERO; 5];
                        for n in 0..5 {
                            o[n] = match ki {
                                0 => s[0][n],
                                1 => s[1][n],
                                2 => ZERO,
                                _ => s[0][n] + s[1][n],
                            };
                        }
                        transport(&o, *l)
                    };
                    let cen = pick(&ser[0]);
                    let mut scale: f64 = 0.0;
                    for n in 1..5 {
                        scale = scale.max(cen[n].abs());
                    }
                    let mut ent = Vec::new();
                    for n in 0..5 {
                        let mut dv: f64 = 0.0;
                        for s in ser.iter().skip(1) {
                            dv = dv.max((pick(s)[n] - cen[n]).abs());
                        }
                        let u = if ki == 2 { 0.0 } else { 2.0 * dv + 1e-14 * scale };
                        ent.push(format!("[{:.17e}, {:.17e}, {:.3e}]", cen[n].re, cen[n].im, u));
                    }
                    println!(
                        "     \"{}\": [{}]{}",
                        kn,
                        ent.join(", "),
                        if ki + 1 < comps.len() { "," } else { "" }
                    );
                }
                println!("    }}{}", if ci + 1 < chs.len() { "," } else { "" });
            }
            println!("   }}{}", if ei + 1 < evs.len() { "," } else { "" });
        }
        println!("  }}{}", if gi + 1 < defs.len() { "," } else { "" });
    }
    println!(" }}\n}}");
}
