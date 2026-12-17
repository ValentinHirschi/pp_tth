use numerica::domains::float::{Complex, Real};
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use serde_json::{Value, json};
use std::str::FromStr;
use std::time::Instant;

type C = Complex<f64>;
#[inline]
fn cx(re: f64, im: f64) -> C {
    Complex::new(re, im)
}
const Z: C = Complex { re: 0.0, im: 0.0 };
const ONE: C = Complex { re: 1.0, im: 0.0 };
const I: C = Complex { re: 0.0, im: 1.0 };
#[inline]
fn cabs(z: C) -> f64 {
    z.re.hypot(z.im)
}
#[inline]
fn clog(z: C) -> C {
    Real::log(&z)
}
#[inline]
fn cexp(z: C) -> C {
    Real::exp(&z)
}
fn cj(z: C) -> Value {
    json!([z.re, z.im])
}

// ------------------------------------------------------------------------------------------ exact event
fn qr(s: &str) -> Rational {
    let mut it = s.trim().split('/');
    let n = Integer::from_str(it.next().unwrap().trim()).unwrap();
    let d = match it.next() {
        Some(x) => Integer::from_str(x.trim()).unwrap(),
        None => Integer::from(1i64),
    };
    Rational::from((n, d))
}
fn rz() -> Rational {
    Rational::from(0i64)
}
fn ri(v: i64) -> Rational {
    Rational::from(v)
}

struct Event {
    gram: Vec<Vec<Rational>>, // 5x5 exact, mt^2 units
    mom: [[f64; 4]; 5],       // mt units, binary64
    label: String,
}
fn mdot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
// shift vectors as coefficients over p1..p5
type Sh = [i64; 5];
const K0: Sh = [0, 0, 0, 0, 0];
const KQ: Sh = [1, 1, 0, 0, 0];
const SA: Sh = [0, 0, 1, 0, 0];
const SB: Sh = [1, 1, 0, -1, 0];
const SC: Sh = [0, 0, 0, -1, 0];
const SD: Sh = [-1, -1, 1, 0, 0];
fn sh_dot_exact(e: &Event, a: &Sh, b: &Sh) -> Rational {
    let mut r = rz();
    for i in 0..5 {
        for j in 0..5 {
            if a[i] != 0 && b[j] != 0 {
                r = r + ri(a[i] * b[j]) * &e.gram[i][j];
            }
        }
    }
    r
}
fn sh_vec(e: &Event, a: &Sh) -> [f64; 4] {
    let mut v = [0.0; 4];
    for i in 0..5 {
        for m in 0..4 {
            v[m] += a[i] as f64 * e.mom[i][m];
        }
    }
    v
}

// ------------------------------------------------------------------------------------------ Clifford algebra
#[derive(Clone)]
struct Mono {
    perm: Vec<usize>,
    val: Vec<C>,
}
fn kron(a: &Mono, b: &Mono) -> Mono {
    let nb = b.perm.len();
    let n = a.perm.len() * nb;
    let mut perm = vec![0; n];
    let mut val = vec![Z; n];
    for r in 0..n {
        let (ra, rb) = (r / nb, r % nb);
        perm[r] = a.perm[ra] * nb + b.perm[rb];
        val[r] = a.val[ra] * b.val[rb];
    }
    Mono { perm, val }
}
fn ident(n: usize) -> Mono {
    Mono { perm: (0..n).collect(), val: vec![ONE; n] }
}
fn dirac4() -> (Vec<Mono>, Mono) {
    let s1 = ([1usize, 0], [ONE, ONE]);
    let s2 = ([1usize, 0], [-I, I]);
    let s3 = ([0usize, 1], [ONE, -ONE]);
    let g0 = Mono { perm: vec![0, 1, 2, 3], val: vec![ONE, ONE, -ONE, -ONE] };
    let mut gs = vec![g0];
    for s in [s1, s2, s3] {
        let mut perm = vec![0; 4];
        let mut val = vec![Z; 4];
        for r in 0..2 {
            perm[r] = 2 + s.0[r];
            val[r] = s.1[r];
            perm[r + 2] = s.0[r];
            val[r + 2] = -s.1[r];
        }
        gs.push(Mono { perm, val });
    }
    let g5 = Mono { perm: vec![2, 3, 0, 1], val: vec![ONE; 4] };
    (gs, g5)
}
struct Cliff {
    d: usize,
    n: usize,
    de: usize,
    g: Vec<Mono>,
    metric: Vec<f64>,
}
impl Cliff {
    fn new(d: usize) -> Cliff {
        if d % 2 == 1 {
            // odd D = (D-1)-dim algebra plus Gamma_{D-1} = c * Gamma_0 ... Gamma_{D-2}, c fixed by Gamma^2 = -1.
            // Extra indices only ever occur in contracted pairs, so the non-faithful odd representation reproduces the
            // formal-D polynomial (checked against the even D set in the validation route).
            let mut c = Cliff::new(d - 1);
            let mut prod = ident(c.n);
            for g in &c.g {
                // prod = prod * g  (monomial matrices: (A B)[r] = A[r] * B[A.perm[r]])
                let mut perm = vec![0; c.n];
                let mut val = vec![Z; c.n];
                for r in 0..c.n {
                    perm[r] = g.perm[prod.perm[r]];
                    val[r] = prod.val[r] * g.val[prod.perm[r]];
                }
                prod = Mono { perm, val };
            }
            // square of prod
            let sq = prod.val[0] * prod.val[prod.perm[0]];
            assert!(prod.perm[prod.perm[0]] == 0, "odd clifford square");
            // want (f prod)^2 = -1 -> f^2 = -1/sq
            let f2 = -ONE / sq;
            let f = if (f2 - ONE).re.abs() < 1e-12 && f2.im.abs() < 1e-12 { ONE } else { I };
            assert!(cabs(f * f - f2) < 1e-12, "odd clifford phase");
            c.g.push(Mono { perm: prod.perm.clone(), val: prod.val.iter().map(|v| *v * f).collect() });
            c.metric.push(-1.0);
            c.d = d;
            c.check();
            return c;
        }
        let (g4, g5) = dirac4();
        let m = (d - 4) / 2;
        let de = 1usize << m;
        let ie = ident(de);
        let mut g: Vec<Mono> = g4.iter().map(|x| kron(x, &ie)).collect();
        let ig5 = Mono { perm: g5.perm.clone(), val: g5.val.iter().map(|v| *v * I).collect() };
        let sx = Mono { perm: vec![1, 0], val: vec![ONE, ONE] };
        let sy = Mono { perm: vec![1, 0], val: vec![-I, I] };
        let sz = Mono { perm: vec![0, 1], val: vec![ONE, -ONE] };
        let i2 = ident(2);
        for j in 0..m {
            for s in [&sx, &sy] {
                let mut mats: Vec<&Mono> = vec![];
                for _ in 0..j {
                    mats.push(&sz);
                }
                mats.push(s);
                for _ in 0..(m - j - 1) {
                    mats.push(&i2);
                }
                let mut mm = mats[0].clone();
                for x in &mats[1..] {
                    mm = kron(&mm, x);
                }
                g.push(kron(&ig5, &mm));
            }
        }
        let mut metric = vec![-1.0; d];
        metric[0] = 1.0;
        let c = Cliff { d, n: 4 * de, de, g, metric };
        c.check();
        c
    }
    fn gam(&self, mu: usize, v: &[C]) -> Vec<C> {
        let m = &self.g[mu];
        (0..self.n).map(|r| m.val[r] * v[m.perm[r]]).collect()
    }
    // a contravariant (D components, complex); slash = sum_mu g_mumu a^mu Gamma^mu
    fn sl(&self, a: &[C], v: &[C]) -> Vec<C> {
        let mut out = vec![Z; self.n];
        for mu in 0..a.len() {
            if a[mu].re == 0.0 && a[mu].im == 0.0 {
                continue;
            }
            let f = a[mu] * self.metric[mu];
            let m = &self.g[mu];
            for r in 0..self.n {
                out[r] += f * m.val[r] * v[m.perm[r]];
            }
        }
        out
    }
    fn check(&self) {
        let v: Vec<C> = (0..self.n).map(|i| cx(0.3 + i as f64 * 0.17, -0.11 * i as f64)).collect();
        for a in 0..self.d {
            for b in 0..self.d {
                let x = self.gam(a, &self.gam(b, &v));
                let y = self.gam(b, &self.gam(a, &v));
                let expect = if a == b { 2.0 * self.metric[a] } else { 0.0 };
                for r in 0..self.n {
                    assert!(cabs(x[r] + y[r] - v[r] * expect) < 1e-12, "clifford");
                }
            }
        }
    }
}
fn vadd(a: &[C], b: &[C]) -> Vec<C> {
    a.iter().zip(b).map(|(x, y)| *x + *y).collect()
}
fn vscale(a: &[C], f: C) -> Vec<C> {
    a.iter().map(|x| *x * f).collect()
}
fn vaxpy(acc: &mut [C], f: C, b: &[C]) {
    for (x, y) in acc.iter_mut().zip(b) {
        *x += f * *y;
    }
}
// top propagator numerator i(p/ + m), m = 1
fn prop(cl: &Cliff, p: &[C], v: &[C]) -> Vec<C> {
    let s = cl.sl(p, v);
    s.iter().zip(v).map(|(a, b)| (*a + *b) * I).collect()
}
fn dvec(cl: &Cliff, k: &[C], r: &[f64; 4]) -> Vec<C> {
    let mut p = k.to_vec();
    for m in 0..4 {
        p[m] += cx(r[m], 0.0);
    }
    p.truncate(cl.d);
    p
}
fn ext(cl: &Cliff, r: &[f64; 4]) -> Vec<C> {
    let mut p = vec![Z; cl.d];
    for m in 0..4 {
        p[m] = cx(r[m], 0.0);
    }
    p
}

// 4x4 dense helpers (Born side, 4-dim)
type M4 = [[C; 4]; 4];
fn m4_of(m: &Mono) -> M4 {
    let mut a = [[Z; 4]; 4];
    for r in 0..4 {
        a[r][m.perm[r]] = m.val[r];
    }
    a
}
fn m4mul(a: &M4, b: &M4) -> M4 {
    let mut c = [[Z; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let mut s = Z;
            for k in 0..4 {
                s += a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}
fn m4add(a: &M4, b: &M4) -> M4 {
    let mut c = [[Z; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[i][j] + b[i][j];
        }
    }
    c
}
fn m4scale(a: &M4, f: C) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[i][j] * f;
        }
    }
    c
}
fn m4id() -> M4 {
    let mut a = [[Z; 4]; 4];
    for i in 0..4 {
        a[i][i] = ONE;
    }
    a
}
fn m4slash(g: &[M4], p: &[f64; 4]) -> M4 {
    let met = [1.0, -1.0, -1.0, -1.0];
    let mut a = [[Z; 4]; 4];
    for mu in 0..4 {
        a = m4add(&a, &m4scale(&g[mu], cx(met[mu] * p[mu], 0.0)));
    }
    a
}
fn m4dag(a: &M4) -> M4 {
    let mut c = [[Z; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = a[j][i].conj();
        }
    }
    c
}

// ------------------------------------------------------------------------------------------ words
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    W3,
    W4,
    W5,
    W6,
    W7,
    W8,
    W9,
    W10,
    W0,
    W1,
    W2,
    Scalar, // numerator 1 (controls)
}
#[derive(Clone)]
struct Word {
    w: usize,
    id: &'static str,
    kind: Kind,
    props: Vec<(Sh, f64)>, // shift, mass^2
    colour: C,
    family: &'static str,
    sub: Option<usize>, // index (in props) of the off-shell propagator used for the soft subtraction
    mirror: usize,
}
fn words() -> Vec<Word> {
    let cf = cx(4.0 / 3.0, 0.0);
    let ca = cx(-1.0 / 6.0, 0.0);
    let na = cx(0.0, 1.5);
    let g = (K0, 0.0);
    let gq = (KQ, 0.0);
    let a = (SA, 1.0);
    let b = (SB, 1.0);
    let c = (SC, 1.0);
    let d = (SD, 1.0);
    vec![
        Word { w: 0, id: "D042", kind: Kind::W0, props: vec![g, gq, a, b], colour: na, family: "F0", sub: None, mirror: 0 },
        // directed ID map: D048 = Higgs on the antitop leg (tree D) = W1
        Word { w: 1, id: "D048", kind: Kind::W1, props: vec![g, gq, a], colour: na, family: "F0", sub: None, mirror: 2 },
        // D045 = Higgs on the external top leg (tree B = pt + pH) = W2
        Word { w: 2, id: "D045", kind: Kind::W2, props: vec![g, gq, b], colour: na, family: "F0", sub: None, mirror: 1 },
        Word { w: 3, id: "D126", kind: Kind::W3, props: vec![g, a, b, c], colour: ca, family: "F3", sub: Some(2), mirror: 4 },
        Word { w: 4, id: "D125", kind: Kind::W4, props: vec![g, a, d, c], colour: ca, family: "F4", sub: Some(2), mirror: 3 },
        Word { w: 5, id: "D143", kind: Kind::W5, props: vec![g, b, c], colour: ca, family: "F3", sub: None, mirror: 6 },
        Word { w: 6, id: "D155", kind: Kind::W6, props: vec![g, a, d], colour: ca, family: "F4", sub: None, mirror: 5 },
        Word { w: 7, id: "D129", kind: Kind::W7, props: vec![g, d, c], colour: cf, family: "F4", sub: None, mirror: 9 },
        Word { w: 8, id: "D158", kind: Kind::W8, props: vec![g, d], colour: cf, family: "F4", sub: None, mirror: 10 },
        Word { w: 9, id: "D127", kind: Kind::W9, props: vec![g, a, b], colour: cf, family: "F3", sub: None, mirror: 7 },
        Word { w: 10, id: "D148", kind: Kind::W10, props: vec![g, b], colour: cf, family: "F3", sub: None, mirror: 8 },
    ]
}

struct Kin {
    pt: [f64; 4],
    pb: [f64; 4],
    q: [f64; 4],
    b: [f64; 4],
    d: [f64; 4],
    ib2: f64, // 1/(B^2 - 1)
    id2: f64,
    y: Vec<[M4; 4]>, // projections (rows) Y_mu = sum_nu P_{mu nu} (pb/ - m) Gbar_B^nu
    born_norm: f64,
    born_ward: f64,
    p1p2: f64,
    ql_rel: f64,     // max_nu |q^mu L_{mu nu}| / max|L|
    wct_unit: C,     // sum_mu Tr4[Y1_mu (pt/+m) Gamma_CT^mu] per unit M (on-shell mass insertion, Ward row q x p1)
}
fn kin(e: &Event) -> Kin {
    let (g4, _) = dirac4();
    let g: Vec<M4> = g4.iter().map(m4_of).collect();
    let p1 = e.mom[0];
    let p2 = e.mom[1];
    let pt = e.mom[2];
    let pb = e.mom[3];
    let q = sh_vec(e, &KQ);
    let b = sh_vec(e, &SB);
    let d = sh_vec(e, &SD);
    let ib2 = 1.0 / (sh_dot_exact(e, &SB, &SB) - ri(1)).to_f64();
    let id2 = 1.0 / (sh_dot_exact(e, &SD, &SD) - ri(1)).to_f64();
    let id = m4id();
    let prop4 = |p: &[f64; 4]| m4scale(&m4add(&m4slash(&g, p), &id), I);
    // Born Gamma_B^nu = (-i) S(B)/(B^2-1) (i g^nu) + (i g^nu) S(D)/(D^2-1) (-i)
    let mut gb = vec![];
    for nu in 0..4 {
        let t1 = m4scale(&m4mul(&prop4(&b), &g[nu]), cx(ib2, 0.0) * (-I) * I);
        let t2 = m4scale(&m4mul(&g[nu], &prop4(&d)), cx(id2, 0.0) * I * (-I));
        gb.push(m4add(&t1, &t2));
    }
    let gbar: Vec<M4> = gb.iter().map(|x| m4mul(&g[0], &m4mul(&m4dag(x), &g[0]))).collect();
    let met = [1.0, -1.0, -1.0, -1.0];
    let pbm = m4add(&m4slash(&g, &pb), &m4scale(&id, -ONE));
    let ptp = m4add(&m4slash(&g, &pt), &id);
    let p12 = mdot(&p1, &p2);
    // lowered L_{mu nu} = 4 (p2_mu p1_nu + p1_mu p2_nu - p1.p2 g_mu nu)
    let low = |v: &[f64; 4], m: usize| met[m] * v[m];
    let mut y = vec![[[[Z; 4]; 4]; 4]; 2];
    for mu in 0..4 {
        let mut a = [[Z; 4]; 4];
        let mut w = [[Z; 4]; 4];
        for nu in 0..4 {
            let l = 4.0 * (low(&p2, mu) * low(&p1, nu) + low(&p1, mu) * low(&p2, nu) - if mu == nu { p12 * met[mu] } else { 0.0 });
            a = m4add(&a, &m4scale(&m4mul(&pbm, &gbar[nu]), cx(l, 0.0)));
            let wl = low(&q, mu) * low(&p1, nu);
            w = m4add(&w, &m4scale(&m4mul(&pbm, &gbar[nu]), cx(wl, 0.0)));
        }
        y[0][mu] = a;
        y[1][mu] = w;
    }
    // Born norm: sum L_{mu nu} Tr[(pt/+m) Gamma_B^mu (pb/-m) Gbar^nu]; tree Ward: |(pt/+m) q.Gamma_B (pb/-m)|
    let mut bn = Z;
    for mu in 0..4 {
        let m = m4mul(&ptp, &m4mul(&gb[mu], &y[0][mu]));
        for i in 0..4 {
            bn += m[i][i];
        }
    }
    let mut qg = [[Z; 4]; 4];
    for nu in 0..4 {
        qg = m4add(&qg, &m4scale(&gb[nu], cx(low(&q, nu), 0.0)));
    }
    let wm = m4mul(&ptp, &m4mul(&qg, &pbm));
    let mut wn = 0.0f64;
    let mut sc = 0.0f64;
    for i in 0..4 {
        for j in 0..4 {
            wn = wn.max(cabs(wm[i][j]));
            sc = sc.max(cabs(gb[0][i][j]) * 30.0);
        }
    }
    assert!(bn.im.abs() < 1e-12 * bn.re.abs());
    // P2: q^mu L_{mu nu} = 0 (massless p1, p2)
    let mut lmax = 0.0f64;
    let mut qlmax = 0.0f64;
    for nu in 0..4 {
        let mut acc = 0.0;
        for mu in 0..4 {
            let l = 4.0 * (low(&p2, mu) * low(&p1, nu) + low(&p1, mu) * low(&p2, nu) - if mu == nu { p12 * met[mu] } else { 0.0 });
            lmax = lmax.max(l.abs());
            acc += q[mu] * l;
        }
        qlmax = qlmax.max(acc.abs());
    }
    // WA: Born current with the on-shell mass counterterm (+iM per internal top propagator), per unit M
    let sb = m4scale(&prop4(&b), cx(ib2, 0.0));
    let sd = m4scale(&prop4(&d), cx(id2, 0.0));
    let mut wct = Z;
    for mu in 0..4 {
        let t1 = m4scale(&m4mul(&m4mul(&sb, &sb), &g[mu]), I * (-I) * I);
        let t2 = m4scale(&m4mul(&g[mu], &m4mul(&sd, &sd)), I * I * (-I));
        let gct = m4add(&t1, &t2);
        let m = m4mul(&y[1][mu], &m4mul(&ptp, &gct));
        for i in 0..4 {
            wct += m[i][i];
        }
    }
    Kin { pt, pb, q, b, d, ib2, id2, y, born_norm: bn.re, born_ward: wn / sc, p1p2: p12, ql_rel: qlmax / lmax, wct_unit: wct }
}

// Gamma_d^mu applied to vector v (D-dim loop momentum k, complex)
fn word_apply(cl: &Cliff, kn: &Kin, kind: Kind, mu: usize, k: &[C], v: &[C]) -> Vec<C> {
    let ka = dvec(cl, k, &kn.pt);
    let kb = dvec(cl, k, &kn.b);
    let kc = dvec(cl, k, &[-kn.pb[0], -kn.pb[1], -kn.pb[2], -kn.pb[3]]);
    let kd = dvec(cl, k, &kn.d);
    let eb = ext(cl, &kn.b);
    let ed = ext(cl, &kn.d);
    let ib = cx(kn.ib2, 0.0);
    let id = cx(kn.id2, 0.0);
    let mi = -I;
    let gmu = |x: &[C]| vscale(&cl.gam(mu, x), I); // i gamma^mu
    let n = cl.n;
    let mut out = vec![Z; n];
    // abelian: overall i (loop) * (-i) (gluon) * sum_rho g_rho [i gamma^rho ... i gamma^rho]
    let abel = |inner: &dyn Fn(&[C]) -> Vec<C>, out: &mut Vec<C>| {
        for rho in 0..cl.d {
            let t = vscale(&cl.gam(rho, v), I);
            let t = inner(&t);
            let t = vscale(&cl.gam(rho, &t), I);
            vaxpy(out, I * (-I) * cl.metric[rho], &t);
        }
    };
    match kind {
        Kind::W3 => abel(&|t| prop(cl, &ka, &vscale(&prop(cl, &kb, &gmu(&prop(cl, &kc, t))), mi)), &mut out),
        Kind::W4 => abel(&|t| prop(cl, &ka, &gmu(&prop(cl, &kd, &vscale(&prop(cl, &kc, t), mi)))), &mut out),
        Kind::W5 => {
            let mut tmp = vec![Z; n];
            abel(&|t| prop(cl, &kb, &gmu(&prop(cl, &kc, t))), &mut tmp);
            out = vscale(&prop(cl, &eb, &tmp), mi * ib);
        }
        Kind::W9 => {
            let x = vscale(&prop(cl, &eb, &gmu(v)), ib);
            let mut tmp = vec![Z; n];
            for rho in 0..cl.d {
                let t = vscale(&cl.gam(rho, &x), I);
                let t = prop(cl, &ka, &vscale(&prop(cl, &kb, &t), mi));
                let t = vscale(&cl.gam(rho, &t), I);
                vaxpy(&mut tmp, I * (-I) * cl.metric[rho], &t);
            }
            out = tmp;
        }
        Kind::W10 => {
            let x = vscale(&prop(cl, &eb, &gmu(v)), ib);
            let mut tmp = vec![Z; n];
            for rho in 0..cl.d {
                let t = vscale(&cl.gam(rho, &x), I);
                let t = prop(cl, &kb, &t);
                let t = vscale(&cl.gam(rho, &t), I);
                vaxpy(&mut tmp, I * (-I) * cl.metric[rho], &t);
            }
            out = vscale(&prop(cl, &eb, &tmp), mi * ib);
        }
        Kind::W6 => {
            let x = vscale(&prop(cl, &ed, &vscale(v, mi)), id);
            let mut tmp = vec![Z; n];
            for rho in 0..cl.d {
                let t = vscale(&cl.gam(rho, &x), I);
                let t = prop(cl, &ka, &gmu(&prop(cl, &kd, &t)));
                let t = vscale(&cl.gam(rho, &t), I);
                vaxpy(&mut tmp, I * (-I) * cl.metric[rho], &t);
            }
            out = tmp;
        }
        Kind::W7 => {
            let mut tmp = vec![Z; n];
            abel(&|t| prop(cl, &kd, &vscale(&prop(cl, &kc, t), mi)), &mut tmp);
            out = gmu(&vscale(&prop(cl, &ed, &tmp), id));
        }
        Kind::W8 => {
            let x = vscale(&prop(cl, &ed, &vscale(v, mi)), id);
            let mut tmp = vec![Z; n];
            for rho in 0..cl.d {
                let t = vscale(&cl.gam(rho, &x), I);
                let t = prop(cl, &kd, &t);
                let t = vscale(&cl.gam(rho, &t), I);
                vaxpy(&mut tmp, I * (-I) * cl.metric[rho], &t);
            }
            out = gmu(&vscale(&prop(cl, &ed, &tmp), id));
        }
        Kind::W0 | Kind::W1 | Kind::W2 => {
            // i (loop) * (-1) (two gluon props) * V^{mu nu sigma}(q, k, -k-q) contracted with [i X_b ... i X_c]
            let qv = ext(cl, &kn.q);
            let mut qmk = qv.clone(); // q - k
            let mut mk2q = vec![Z; cl.d]; // -k - 2q
            for m in 0..cl.d {
                qmk[m] = qv[m] - k[m];
                mk2q[m] = -k[m] - qv[m] * 2.0;
            }
            let k2q_mu = k[mu] * 2.0 + qv[mu]; // (2k+q)^mu
            // middle(t) is the part between the two gluon vertices, right part applied first
            let right: Vec<C> = match kind {
                Kind::W1 => vscale(&prop(cl, &ed, &vscale(v, mi)), id),
                _ => v.to_vec(),
            };
            let middle = |t: &[C]| -> Vec<C> {
                match kind {
                    Kind::W0 => prop(cl, &ka, &vscale(&prop(cl, &kb, t), mi)),
                    Kind::W1 => prop(cl, &ka, t),
                    _ => prop(cl, &kb, t),
                }
            };
            let mut tmp = vec![Z; n];
            // term1: X_b = gamma^mu, X_c = (q-k)/
            let t = vscale(&cl.sl(&qmk, &right), I);
            let t = middle(&t);
            let t = vscale(&cl.gam(mu, &t), I);
            vaxpy(&mut tmp, ONE, &t);
            // term3: X_b = (-k-2q)/, X_c = gamma^mu
            let t = vscale(&cl.gam(mu, &right), I);
            let t = middle(&t);
            let t = vscale(&cl.sl(&mk2q, &t), I);
            vaxpy(&mut tmp, ONE, &t);
            // term2: (2k+q)^mu g^{nu sigma}
            for rho in 0..cl.d {
                let t = vscale(&cl.gam(rho, &right), I);
                let t = middle(&t);
                let t = vscale(&cl.gam(rho, &t), I);
                vaxpy(&mut tmp, k2q_mu * cl.metric[rho], &t);
            }
            out = vscale(&tmp, I * (-ONE));
            if kind == Kind::W2 {
                out = vscale(&prop(cl, &eb, &out), mi * ib);
            }
        }
        Kind::Scalar => unreachable!(),
    }
    out
}

// Born-projected rows: (1/d_e) sum_mu Tr[Y_mu (pt/+m) Gamma^mu]
fn numerator(cl: &Cliff, kn: &Kin, kind: Kind, k: &[C]) -> [C; NR] {
    numerator_e(cl, kn, kind, k, true)
}
fn numerator_e(cl: &Cliff, kn: &Kin, kind: Kind, k: &[C], with_e: bool) -> [C; NR] {
    if kind == Kind::Scalar {
        return [ONE, Z, Z];
    }
    let ptv = ext(cl, &kn.pt);
    let de = cl.de;
    let mut res = [Z; NR];
    for mu in 0..4 {
        for j in 0..cl.n {
            let mut e = vec![Z; cl.n];
            e[j] = ONE;
            let w = word_apply(cl, kn, kind, mu, k, &e);
            let u = vadd(&cl.sl(&ptv, &w), &w); // (pt/ + m) w
            let (a, ee) = (j / de, j % de);
            for row in 0..2 {
                let ym = &kn.y[row][mu];
                let mut s = Z;
                for bb in 0..4 {
                    s += ym[a][bb] * u[bb * de + ee];
                }
                res[row] += s;
            }
        }
    }
    if with_e {
        // E = sum_{mu,nu in extra} L^{(D-4)}_{mu nu} Tr[(pt/+m) J^mu (pb/-m) Gbar^nu], L^{(D-4)} = -4 p1.p2 g  (g_{mu mu} = -1)
        //   = 4 p1.p2 sum_{mu>=4} Tr[(pb/-m) Gbar^mu (pt/+m) J^mu],  Gbar^mu = -i [ib2 g^mu (B/+m) + id2 (D/+m) g^mu]
        let pbv = ext(cl, &kn.pb);
        let bv = ext(cl, &kn.b);
        let dv = ext(cl, &kn.d);
        let mut ev = Z;
        for mu in 4..cl.d {
            for j in 0..cl.n {
                let mut e = vec![Z; cl.n];
                e[j] = ONE;
                let w = word_apply(cl, kn, kind, mu, k, &e);
                let x = vadd(&cl.sl(&ptv, &w), &w);
                let bx = vadd(&cl.sl(&bv, &x), &x);
                let t1 = vscale(&cl.gam(mu, &bx), cx(kn.ib2, 0.0));
                let gx = cl.gam(mu, &x);
                let t2 = vscale(&vadd(&cl.sl(&dv, &gx), &gx), cx(kn.id2, 0.0));
                let yv = vscale(&vadd(&t1, &t2), -I);
                let pz = cl.sl(&pbv, &yv);
                ev += pz[j] - yv[j];
            }
        }
        res[2] = ev * (4.0 * kn.p1p2);
    }
    [res[0] / de as f64, res[1] / de as f64, res[2] / de as f64]
}

// ------------------------------------------------------------------------------------------ polynomial fits
fn monomials(n: usize, deg: usize) -> Vec<Vec<usize>> {
    fn rec(n: usize, deg: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == n - 1 {
            let s: usize = cur.iter().sum();
            let mut c = cur.clone();
            c.push(deg - s);
            out.push(c);
            return;
        }
        let s: usize = cur.iter().sum();
        for e in 0..=(deg - s) {
            cur.push(e);
            rec(n, deg, cur, out);
            cur.pop();
        }
    }
    let mut out = vec![];
    rec(n, deg, &mut vec![], &mut out);
    out
}
fn lstsq(a: &[Vec<C>], b: &[C]) -> (Vec<C>, f64) {
    // modified Gram-Schmidt QR with reorthogonalisation
    let m = a.len();
    let n = a[0].len();
    let mut q: Vec<Vec<C>> = (0..n).map(|j| (0..m).map(|i| a[i][j]).collect()).collect();
    let mut r = vec![vec![Z; n]; n];
    for j in 0..n {
        for _pass in 0..2 {
            for i in 0..j {
                let mut d = Z;
                for t in 0..m {
                    d += q[i][t].conj() * q[j][t];
                }
                r[i][j] += d;
                for t in 0..m {
                    let qi = q[i][t];
                    q[j][t] -= d * qi;
                }
            }
        }
        let nn: f64 = q[j].iter().map(|z| z.norm_squared()).sum::<f64>().sqrt();
        r[j][j] = cx(nn, 0.0);
        for t in 0..m {
            q[j][t] = q[j][t] / nn;
        }
    }
    let mut qb = vec![Z; n];
    for j in 0..n {
        for t in 0..m {
            qb[j] += q[j][t].conj() * b[t];
        }
    }
    let mut c = vec![Z; n];
    for j in (0..n).rev() {
        let mut s = qb[j];
        for k in j + 1..n {
            s -= r[j][k] * c[k];
        }
        c[j] = s / r[j][j];
    }
    let mut res = 0.0f64;
    let mut sc = 1e-300f64;
    for i in 0..m {
        let mut v = Z;
        for j in 0..n {
            v += a[i][j] * c[j];
        }
        res = res.max(cabs(v - b[i]));
        sc = sc.max(cabs(b[i]));
    }
    (c, res / sc)
}
fn mono_eval(x: &[C], mon: &[usize]) -> C {
    let mut p = ONE;
    for (i, &e) in mon.iter().enumerate() {
        for _ in 0..e {
            p = p * x[i];
        }
    }
    p
}
fn mono_eval_r(x: &[f64], mon: &[usize]) -> f64 {
    let mut p = 1.0;
    for (i, &e) in mon.iter().enumerate() {
        p *= x[i].powi(e as i32);
    }
    p
}

/// Fitted support integrand: N0 = sum_p D^p sum_mon a[row][p][mon] x^mon (homogeneous deg 3), Q2 likewise deg 1.
#[derive(Clone)]
struct Fit {
    n: usize,
    y: Vec<Vec<f64>>,
    yr: Vec<Vec<String>>,
    m0: Vec<Vec<usize>>,
    m2: Vec<Vec<usize>>,
    a0: Vec<Vec<Vec<C>>>, // [row][p][mon]
    a2: Vec<Vec<Vec<C>>>,
    sub_c: Vec<Vec<C>>, // [row][p] coefficient N(0)/D_X(0) polynomial in D (soft add-back), empty if none
    info: Value,
}
fn dpoly(vals: &[C], ds: &[f64]) -> Vec<C> {
    // solve Vandermonde (len = ds.len())
    let n = ds.len();
    let a: Vec<Vec<C>> = ds.iter().map(|d| (0..n).map(|p| cx(d.powi(p as i32), 0.0)).collect()).collect();
    lstsq(&a, vals).0
}
fn dpoly_eval(c: &[C], d: f64) -> C {
    let mut s = Z;
    for (p, x) in c.iter().enumerate() {
        s += *x * d.powi(p as i32);
    }
    s
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

fn support_y(e: &Event, props: &[(Sh, f64)]) -> (Vec<Vec<f64>>, Vec<Vec<String>>) {
    let n = props.len();
    let mut y = vec![vec![0.0; n]; n];
    let mut ys = vec![vec![String::new(); n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut dd = [0i64; 5];
            for t in 0..5 {
                dd[t] = props[i].0[t] - props[j].0[t];
            }
            let r2 = sh_dot_exact(e, &dd, &dd);
            let v = (ri(props[i].1 as i64) + ri(props[j].1 as i64) - r2) * qr("1/2");
            y[i][j] = v.to_f64();
            ys[i][j] = format!("{}", v);
        }
    }
    (y, ys)
}

fn fit_word(e: &Event, kn: &Kin, wd: &Word, kind: Kind, ds_fit: &[usize], hold: usize, subtract: bool) -> Fit {
    fit_word_e(e, kn, wd, kind, ds_fit, hold, subtract, true)
}
fn fit_word_e(e: &Event, kn: &Kin, wd: &Word, kind: Kind, ds_fit: &[usize], hold: usize, subtract: bool, with_e: bool) -> Fit {
    let n = wd.props.len();
    let (y, yr) = support_y(e, &wd.props);
    let m0 = monomials(n, 3);
    let m2 = monomials(n, 1);
    let npts = m0.len() + 10;
    let mut rng = Rng(0x9E3779B97F4A7C15 ^ (wd.w as u64 * 7919 + n as u64));
    let pts: Vec<Vec<f64>> = (0..npts)
        .map(|_| {
            let v: Vec<f64> = (0..n).map(|_| 0.05 + rng.next()).collect();
            let s: f64 = v.iter().sum();
            v.iter().map(|x| x / s).collect()
        })
        .collect();
    let rvec: Vec<[f64; 4]> = wd.props.iter().map(|p| sh_vec(e, &p.0)).collect();
    let sub_shift = wd.sub.map(|i| rvec[i]);
    let mut per_d0: Vec<Vec<Vec<C>>> = vec![]; // [d][row][mon]
    let mut per_d2: Vec<Vec<Vec<C>>> = vec![];
    let mut per_dsub: Vec<Vec<C>> = vec![];
    let mut resid = 0.0f64;
    let mut sym_check = 0.0f64;
    let mut all_d: Vec<usize> = ds_fit.to_vec();
    all_d.push(hold);
    let t0 = Instant::now();
    for &dd in &all_d {
        let cl = cliff(dd);
        let kz = vec![Z; dd];
        let n_at0 = numerator_e(&cl, kn, kind, &kz, with_e);
        let dx0 = sub_shift.map(|r| mdot(&r, &r) - 1.0);
        let num = |k: &[C]| -> [C; NR] {
            let v = numerator_e(&cl, kn, kind, k, with_e);
            if subtract {
                if let Some(r) = sub_shift {
                    // D_X(k) = (k + r)^2 - 1 in D dims
                    let mut s = Z;
                    for m in 0..dd {
                        let km = k[m] + if m < 4 { cx(r[m], 0.0) } else { Z };
                        s += km * km * cl.metric[m];
                    }
                    let f = (s - ONE) / dx0.unwrap();
                    return [v[0] - n_at0[0] * f, v[1] - n_at0[1] * f, v[2] - n_at0[2] * f];
                }
            }
            v
        };
        let mut b0 = vec![vec![]; NR];
        let mut b2 = vec![vec![]; NR];
        for x in &pts {
            let mut k = vec![Z; dd];
            for i in 0..n {
                for m in 0..4 {
                    k[m] -= cx(x[i] * rvec[i][m], 0.0);
                }
            }
            let v0 = num(&k);
            let mut q2 = [Z; NR];
            let mut axes: Vec<usize> = vec![0, 1, 2, 3];
            if dd > 4 {
                axes.push(4);
            }
            for &mu in &axes {
                let mut kp = k.clone();
                kp[mu] += ONE;
                let mut km = k.clone();
                km[mu] -= ONE;
                let vp = num(&kp);
                let vm = num(&km);
                let mult = if mu == 4 { (dd - 4) as f64 } else { 1.0 };
                for r in 0..NR {
                    q2[r] += (vp[r] + vm[r] - v0[r] * 2.0) * (0.5 * cl.metric[mu] * mult);
                }
            }
            if dd == 8 && x == &pts[0] {
                // symmetry check of the extra-dimensional axes (4 vs 7)
                let mut k4 = k.clone();
                k4[4] += ONE;
                let mut k7 = k.clone();
                k7[7] += ONE;
                let a = num(&k4);
                let b = num(&k7);
                sym_check = sym_check.max(cabs(a[0] - b[0]) / (1e-300f64).max(cabs(a[0])));
            }
            for r in 0..NR {
                b0[r].push(v0[r]);
                b2[r].push(q2[r]);
            }
        }
        let a0m: Vec<Vec<C>> = pts.iter().map(|x| m0.iter().map(|m| cx(mono_eval_r(x, m), 0.0)).collect()).collect();
        let a2m: Vec<Vec<C>> = pts.iter().map(|x| m2.iter().map(|m| cx(mono_eval_r(x, m), 0.0)).collect()).collect();
        let mut c0 = vec![];
        let mut c2 = vec![];
        for r in 0..NR {
            let (c, re0) = lstsq(&a0m, &b0[r]);
            let (cc, re2) = lstsq(&a2m, &b2[r]);
            let sc2 = b2[r].iter().map(|z| cabs(*z)).fold(0.0, f64::max);
            let sc0 = b0[r].iter().map(|z| cabs(*z)).fold(0.0, f64::max);
            resid = resid.max(re0);
            if sc2 > 1e-12 * sc0 {
                resid = resid.max(re2);
            }
            c0.push(c);
            c2.push(cc);
        }
        per_d0.push(c0);
        per_d2.push(c2);
        per_dsub.push(match dx0 {
            Some(x) if subtract => vec![n_at0[0] / x, n_at0[1] / x, n_at0[2] / x],
            _ => vec![Z, Z, Z],
        });
    }
    // polynomial in D through ds_fit, holdout check
    let dsf: Vec<f64> = ds_fit.iter().map(|d| *d as f64).collect();
    let nf = ds_fit.len();
    let mut a0 = vec![vec![vec![Z; m0.len()]; nf]; NR];
    let mut a2 = vec![vec![vec![Z; m2.len()]; nf]; NR];
    let mut subc = vec![vec![Z; nf]; NR];
    let mut hold_err = 0.0f64;
    for r in 0..NR {
        let mut scale = 1e-300f64;
        for mi in 0..m0.len() {
            for di in 0..=nf {
                scale = scale.max(cabs(per_d0[di][r][mi]));
            }
        }
        for mi in 0..m0.len() {
            let vals: Vec<C> = (0..nf).map(|di| per_d0[di][r][mi]).collect();
            let c = dpoly(&vals, &dsf);
            hold_err = hold_err.max(cabs(dpoly_eval(&c, hold as f64) - per_d0[nf][r][mi]) / scale);
            for p in 0..nf {
                a0[r][p][mi] = c[p];
            }
        }
        for mi in 0..m2.len() {
            let vals: Vec<C> = (0..nf).map(|di| per_d2[di][r][mi]).collect();
            let c = dpoly(&vals, &dsf);
            hold_err = hold_err.max(cabs(dpoly_eval(&c, hold as f64) - per_d2[nf][r][mi]) / scale);
            for p in 0..nf {
                a2[r][p][mi] = c[p];
            }
        }
        let vals: Vec<C> = (0..nf).map(|di| per_dsub[di][r]).collect();
        let c = dpoly(&vals, &dsf);
        let ssc = (0..=nf).map(|di| cabs(per_dsub[di][r])).fold(1e-300, f64::max);
        hold_err = hold_err.max(cabs(dpoly_eval(&c, hold as f64) - per_dsub[nf][r]) / ssc.max(scale * 1e-30));
        subc[r] = c;
    }
    let info = json!({"word": wd.id, "w": wd.w, "kind": format!("{:?}", kind), "n": n, "fit_points": npts,
        "fit_resid_max_rel": resid, "holdout_D": hold, "holdout_max_rel": hold_err, "extra_axis_symmetry_rel": sym_check,
        "fit_seconds": t0.elapsed().as_secs_f64(), "subtracted": subtract && wd.sub.is_some(), "D_fit": ds_fit, "E_row": with_e});
    Fit { n, y, yr, m0, m2, a0, a2, sub_c: if subtract && wd.sub.is_some() { subc } else { vec![] }, info }
}

// ------------------------------------------------------------------------------------------ Gamma series
const EG: f64 = 0.577_215_664_901_532_9;
fn zeta(k: usize) -> f64 {
    const Z: [f64; 17] = [0.0, 0.0, 1.644_934_066_848_226_4, 1.202_056_903_159_594_3, 1.082_323_233_711_138_2, 1.036_927_755_143_37,
        1.017_343_061_984_449_1, 1.008_349_277_381_922_8, 1.004_077_356_197_944_3, 1.002_008_392_826_082_2, 1.000_994_575_127_818_1,
        1.000_494_188_604_119_5, 1.000_246_086_553_308_1, 1.000_122_713_347_578_5, 1.000_061_248_135_058_7, 1.000_030_588_236_307_0,
        1.000_015_282_259_408_7];
    if k < 17 {
        Z[k]
    } else {
        (1..60).map(|n| (n as f64).powi(-(k as i32))).sum()
    }
}
// ln Gamma(1+x), |x| < 1
fn lng1(x: C) -> C {
    let mut s = x * (-EG);
    let mut xp = x;
    for k in 2..80 {
        xp = xp * x;
        let t = xp * (zeta(k) / k as f64) * if k % 2 == 0 { 1.0 } else { -1.0 };
        s += t;
        if cabs(t) < 1e-19 * cabs(s).max(1e-300) && k > 10 {
            break;
        }
    }
    s
}
fn gamma1p(x: C) -> C {
    cexp(lng1(x))
}
// Gamma(a + eps) for integer a in {-1,0,1,2}
fn gamma_int_eps(a: i32, e: C) -> C {
    let g = gamma1p(e);
    match a {
        2 => g * (ONE + e),
        1 => g,
        0 => g / e,
        -1 => g / (e * (e - ONE)),
        _ => panic!(),
    }
}
// Laurent/Taylor series helpers: Vec<C> with offset
#[derive(Clone)]
struct Ser {
    lo: i32,
    c: Vec<C>,
}
impl Ser {
    fn mul(&self, o: &Ser, nmax: usize) -> Ser {
        let mut c = vec![Z; nmax];
        for i in 0..self.c.len() {
            for j in 0..o.c.len() {
                if i + j < nmax {
                    c[i + j] += self.c[i] * o.c[j];
                }
            }
        }
        Ser { lo: self.lo + o.lo, c }
    }
    fn at(&self, k: i32) -> C {
        let i = k - self.lo;
        if i < 0 || i as usize >= self.c.len() { Z } else { self.c[i as usize] }
    }
    fn add(&self, o: &Ser) -> Ser {
        let lo = self.lo.min(o.lo);
        let hi = (self.lo + self.c.len() as i32).max(o.lo + o.c.len() as i32);
        Ser { lo, c: (lo..hi).map(|k| self.at(k) + o.at(k)).collect() }
    }
    fn scale(&self, f: C) -> Ser {
        Ser { lo: self.lo, c: self.c.iter().map(|x| *x * f).collect() }
    }
}
fn exp_series(a: &[C], nmax: usize) -> Vec<C> {
    // exp(sum_{k>=1} a_k e^k), a[0] ignored
    let mut r = vec![Z; nmax];
    r[0] = ONE;
    for n in 1..nmax {
        let mut s = Z;
        for k in 1..=n {
            if k < a.len() {
                s += a[k] * (k as f64) * r[n - k];
            }
        }
        r[n] = s / n as f64;
    }
    r
}
fn gamma1p_series(nmax: usize) -> Vec<C> {
    let mut a = vec![Z; nmax];
    a[1] = cx(-EG, 0.0);
    for k in 2..nmax {
        a[k] = cx(zeta(k) / k as f64 * if k % 2 == 0 { 1.0 } else { -1.0 }, 0.0);
    }
    exp_series(&a, nmax)
}
fn gamma_int_series(a: i32, nmax: usize) -> Ser {
    let g = Ser { lo: 0, c: gamma1p_series(nmax + 2) };
    match a {
        2 => g.mul(&Ser { lo: 0, c: vec![ONE, ONE] }, nmax),
        1 => Ser { lo: 0, c: g.c[..nmax].to_vec() },
        0 => Ser { lo: -1, c: g.c[..nmax].to_vec() },
        -1 => {
            // 1/(e (e-1)) = -(1/e) (1 + e + e^2 + ...)
            let geo = Ser { lo: -1, c: vec![-ONE; nmax + 2] };
            g.mul(&geo, nmax)
        }
        _ => panic!(),
    }
}

// ------------------------------------------------------------------------------------------ integration
fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut pp = 0.0;
        for _ in 0..100 {
            let mut p1 = 1.0;
            let mut p2 = 0.0;
            for j in 0..n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j + 1) as f64 * z * p2 - j as f64 * p3) / (j + 1) as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-16 {
                break;
            }
        }
        x[i] = (1.0 - z) / 2.0;
        w[i] = 1.0 / ((1.0 - z * z) * pp * pp) * 2.0 / 2.0 * 2.0 / 2.0 * 2.0;
    }
    // map to [0,1]: weights 2/((1-z^2) pp^2) scaled by 1/2
    for i in 0..n {
        w[i] /= 2.0;
    }
    let s: f64 = w.iter().sum();
    assert!((s - 1.0).abs() < 1e-13, "GL weights");
    (x, w)
}

struct Cfg {
    nq: usize,
    lam: f64,
    eps: Vec<C>,    // circle points
    ntay: usize,    // Taylor orders computed
    secondary: bool,
    softw: bool,
}
struct PInt {
    circ: Vec<[[C; 2]; NR]>, // [eps][row][P0,P1]
    tay: Vec<[[C; 2]; NR]>,  // [order][row][P0,P1]
    points: usize,
}
fn det(m: &[Vec<C>]) -> C {
    match m.len() {
        1 => m[0][0],
        2 => m[0][0] * m[1][1] - m[0][1] * m[1][0],
        3 => {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        }
        _ => panic!(),
    }
}
fn integrate(fit: &Fit, cfg: &Cfg) -> PInt {
    let n = fit.n;
    let m = n - 1;
    let (u, wu) = gauss_legendre(cfg.nq);
    let tt: Vec<f64> = u.iter().map(|x| x * x * x).collect();
    let wt: Vec<f64> = u.iter().zip(&wu).map(|(x, w)| w * 3.0 * x * x).collect();
    let ymax = fit.y.iter().flatten().fold(0.0f64, |a, b| a.max(b.abs()));
    let lam = cfg.lam / ymax;
    let ne = cfg.eps.len();
    let nf = fit.a0[0].len();
    // D powers at circle points and Taylor expansion of D^p in eps
    let dpow: Vec<Vec<C>> = cfg.eps.iter().map(|e| { let d = ONE * 4.0 - *e * 2.0; (0..nf).map(|p| { let mut r = ONE; for _ in 0..p { r = r * d; } r }).collect() }).collect();
    let ntay = cfg.ntay;
    // (4-2e)^p = sum_j binom(p,j) 4^{p-j} (-2)^j e^j
    let binom = |p: usize, j: usize| -> f64 { let mut b = 1.0; for i in 0..j { b = b * (p - i) as f64 / (i + 1) as f64; } b };
    let dtay: Vec<Vec<f64>> = (0..nf).map(|p| (0..ntay).map(|j| if j <= p { binom(p, j) * 4f64.powi((p - j) as i32) * (-2f64).powi(j as i32) } else { 0.0 }).collect()).collect();
    let mut circ = vec![[[Z; 2]; NR]; ne];
    let mut tay = vec![[[Z; 2]; NR]; ntay];
    let mut npts = 0usize;
    let a_pow0 = (2 - n as i32) as f64;
    let a_pow1 = (3 - n as i32) as f64;
    for j in 0..n {
        let free: Vec<usize> = (0..n).filter(|&i| i != j).collect();
        let secs: Vec<Option<usize>> = if cfg.secondary && m >= 2 { (0..m).map(Some).collect() } else { vec![None] };
        for sec in &secs {
            let total = cfg.nq.pow(m as u32);
            for flat in 0..total {
                let mut idx = vec![0usize; m];
                let mut f = flat;
                for d in 0..m {
                    idx[d] = f % cfg.nq;
                    f /= cfg.nq;
                }
                let mut w = 1.0;
                let mut tv = vec![0.0f64; m];
                match sec {
                    Some(kmax) => {
                        let tau = tt[idx[0]];
                        w *= wt[idx[0]] * tau.powi(m as i32 - 1);
                        let mut o = 1;
                        for d in 0..m {
                            if d == *kmax {
                                tv[d] = tau;
                            } else {
                                tv[d] = tau * tt[idx[o]];
                                w *= wt[idx[o]];
                                o += 1;
                            }
                        }
                    }
                    None => {
                        for d in 0..m {
                            tv[d] = tt[idx[d]];
                            w *= wt[idx[d]];
                        }
                    }
                }
                // real x, gradient
                let mut xr = vec![0.0f64; n];
                xr[j] = 1.0;
                for (d, &i) in free.iter().enumerate() {
                    xr[i] = tv[d];
                }
                let grad: Vec<f64> = free.iter().map(|&i| 2.0 * (0..n).map(|k| fit.y[i][k] * xr[k]).sum::<f64>()).collect();
                let mut x = vec![ONE; n];
                let mut jac = vec![vec![Z; m]; m];
                for (a, &i) in free.iter().enumerate() {
                    let t = tv[a];
                    x[i] = cx(t, -lam * t * (1.0 - t) * grad[a]);
                    for (b, &i2) in free.iter().enumerate() {
                        let dlt = if a == b { 1.0 } else { 0.0 };
                        jac[a][b] = cx(dlt, -lam * ((1.0 - 2.0 * t) * grad[a] * dlt + t * (1.0 - t) * 2.0 * fit.y[i][i2]));
                    }
                }
                let dj = det(&jac);
                let mut uu = Z;
                for v in &x {
                    uu += *v;
                }
                let mut fh = Z;
                for a in 0..n {
                    for b in 0..n {
                        fh += x[a] * x[b] * fit.y[a][b];
                    }
                }
                let l = clog(fh) - clog(uu) * 2.0;
                let lu = clog(uu);
                let wgt = dj * w * cexp(lu * (-(n as f64)));
                // monomials
                let mv0: Vec<C> = fit.m0.iter().map(|mm| mono_eval(&x, mm)).collect();
                let mv2: Vec<C> = fit.m2.iter().map(|mm| mono_eval(&x, mm)).collect();
                let u3 = cexp(lu * (-3.0));
                let u1 = cexp(lu * (-1.0));
                let mut n0p = [[Z; 8]; NR];
                let mut n2p = [[Z; 8]; NR];
                for r in 0..NR {
                    for p in 0..nf {
                        let mut s0 = Z;
                        for (mi, v) in mv0.iter().enumerate() {
                            s0 += fit.a0[r][p][mi] * *v;
                        }
                        let mut s2 = Z;
                        for (mi, v) in mv2.iter().enumerate() {
                            s2 += fit.a2[r][p][mi] * *v;
                        }
                        n0p[r][p] = s0 * u3;
                        n2p[r][p] = s2 * u1;
                    }
                }
                let f0 = cexp(l * a_pow0) * wgt;
                let f1 = cexp(l * a_pow1) * wgt;
                for (ei, e) in cfg.eps.iter().enumerate() {
                    let fe = cexp(l * (-*e));
                    for r in 0..NR {
                        let mut s0 = Z;
                        let mut s2 = Z;
                        for p in 0..nf {
                            s0 += n0p[r][p] * dpow[ei][p];
                            s2 += n2p[r][p] * dpow[ei][p];
                        }
                        circ[ei][r][0] += s0 * f0 * fe;
                        circ[ei][r][1] += s2 * f1 * fe;
                    }
                }
                // Taylor: F^{-e} = sum (-L)^k/k!
                let mut lp = vec![ONE; ntay];
                for k in 1..ntay {
                    lp[k] = lp[k - 1] * (-l) / k as f64;
                }
                for r in 0..NR {
                    let mut nt0 = vec![Z; ntay];
                    let mut nt2 = vec![Z; ntay];
                    for p in 0..nf {
                        for jj in 0..ntay {
                            let c = dtay[p][jj];
                            if c != 0.0 {
                                nt0[jj] += n0p[r][p] * c;
                                nt2[jj] += n2p[r][p] * c;
                            }
                        }
                    }
                    for o in 0..ntay {
                        let mut s0 = Z;
                        let mut s2 = Z;
                        for k in 0..=o {
                            s0 += nt0[o - k] * lp[k];
                            s2 += nt2[o - k] * lp[k];
                        }
                        tay[o][r][0] += s0 * f0;
                        tay[o][r][1] += s2 * f1;
                    }
                }
                npts += 1;
            }
        }
    }
    PInt { circ, tay, points: npts }
}


// ------------------------------------------------------------------------------------------ iterated sector decomposition (exact)
#[derive(Clone)]
struct Poly {
    t: Vec<(Vec<u32>, Rational)>,
}
impl Poly {
    fn collect(mut self) -> Poly {
        self.t.sort_by(|a, b| a.0.cmp(&b.0));
        let mut out: Vec<(Vec<u32>, Rational)> = vec![];
        for (e, c) in self.t {
            if let Some(last) = out.last_mut() {
                if last.0 == e {
                    last.1 = last.1.clone() + c;
                    continue;
                }
            }
            out.push((e, c));
        }
        Poly { t: out.into_iter().filter(|x| x.1 != rz()).collect() }
    }
    fn vanishes_on(&self, s: &[usize]) -> bool {
        self.t.iter().all(|(e, _)| s.iter().any(|&i| e[i] > 0))
    }
}
#[derive(Clone)]
struct Sector {
    steps: Vec<(Vec<usize>, usize)>, // (S, k): y_old_i = y_new_k y_new_i for i in S\{k}
    mono: Vec<i32>,                  // F = t^mono * Ft
    jac: Vec<i32>,
    ft: Poly,
    fc: Vec<(Vec<u32>, f64)>,
    scale: f64,
}
fn decompose(p: Poly, m: usize, depth: usize) -> Vec<Sector> {
    let mut out = vec![];
    let mut stack = vec![Sector { steps: vec![], mono: vec![0; m], jac: vec![0; m], ft: p, fc: vec![], scale: 1.0 }];
    while let Some(sec) = stack.pop() {
        let has_const = sec.ft.t.iter().any(|(e, _)| e.iter().all(|&x| x == 0));
        if has_const || m == 0 {
            out.push(sec);
            continue;
        }
        assert!(sec.steps.len() < depth, "sector decomposition depth");
        // minimal subset S with Ft|_{t_S=0} == 0
        let mut best: Option<Vec<usize>> = None;
        for mask in 1u32..(1 << m) {
            let s: Vec<usize> = (0..m).filter(|i| mask & (1 << i) != 0).collect();
            if sec.ft.vanishes_on(&s) && best.as_ref().map_or(true, |b| s.len() < b.len()) {
                best = Some(s);
            }
        }
        let s = best.unwrap();
        for &k in &s {
            let mut ns = sec.clone();
            let sub = |e: &mut Vec<i32>| { let mut add = 0; for &i in &s { if i != k { add += e[i]; } } e[k] += add; };
            sub(&mut ns.mono);
            sub(&mut ns.jac);
            ns.jac[k] += s.len() as i32 - 1;
            let mut terms = vec![];
            for (e, c) in &sec.ft.t {
                let mut e2 = e.clone();
                let mut add = 0;
                for &i in &s {
                    if i != k {
                        add += e2[i];
                    }
                }
                e2[k] += add;
                terms.push((e2, c.clone()));
            }
            let mn = terms.iter().map(|(e, _)| e[k]).min().unwrap();
            for t in terms.iter_mut() {
                t.0[k] -= mn;
            }
            ns.mono[k] += mn as i32;
            ns.ft = Poly { t: terms }.collect();
            ns.steps.push((s.clone(), k));
            stack.push(ns);
        }
    }
    for s in out.iter_mut() {
        s.fc = s.ft.t.iter().map(|(e, c)| (e.clone(), c.to_f64())).collect();
        s.scale = s.fc.iter().fold(0.0f64, |a, b| a.max(b.1.abs()));
    }
    out
}
fn poly_val_grad_hess(fc: &[(Vec<u32>, f64)], t: &[f64]) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    let m = t.len();
    let mut v = 0.0;
    let mut g = vec![0.0; m];
    let mut h = vec![vec![0.0; m]; m];
    for (e, c) in fc {
        let pw = |i: usize, d: u32| -> f64 { if e[i] < d { 0.0 } else { let mut f = 1.0; for j in 0..d { f *= (e[i] - j) as f64; } f * t[i].powi((e[i] - d) as i32) } };
        let base: f64 = (0..m).map(|i| pw(i, 0)).product();
        v += c * base;
        for a in 0..m {
            let mut ga = *c;
            for i in 0..m { ga *= if i == a { pw(i, 1) } else { pw(i, 0) }; }
            g[a] += ga;
            for b in 0..m {
                let mut hb = *c;
                for i in 0..m {
                    let d = (i == a) as u32 + (i == b) as u32;
                    hb *= pw(i, d);
                }
                h[a][b] += hb;
            }
        }
    }
    (v, g, h)
}
fn poly_val_c(fc: &[(Vec<u32>, f64)], z: &[C]) -> C {
    let mut v = Z;
    for (e, c) in fc {
        let mut p = cx(*c, 0.0);
        for (i, &k) in e.iter().enumerate() {
            for _ in 0..k {
                p = p * z[i];
            }
        }
        v += p;
    }
    v
}
fn yexact(e: &Event, props: &[(Sh, f64)]) -> Vec<Vec<Rational>> {
    let n = props.len();
    let mut y = vec![vec![rz(); n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut dd = [0i64; 5];
            for t in 0..5 {
                dd[t] = props[i].0[t] - props[j].0[t];
            }
            y[i][j] = (ri(props[i].1 as i64) + ri(props[j].1 as i64) - sh_dot_exact(e, &dd, &dd)) * qr("1/2");
        }
    }
    y
}
/// primary sector j polynomial F(x_j=1, t) with exact coefficients, then iterated decomposition
fn sectors_for(y: &[Vec<Rational>]) -> Vec<(usize, Vec<Sector>)> {
    let n = y.len();
    let m = n - 1;
    let mut out = vec![];
    for j in 0..n {
        let free: Vec<usize> = (0..n).filter(|&i| i != j).collect();
        let mut terms = vec![];
        for a in 0..n {
            for b in 0..n {
                let mut e = vec![0u32; m];
                for (fi, &i) in free.iter().enumerate() {
                    if i == a { e[fi] += 1; }
                    if i == b { e[fi] += 1; }
                }
                terms.push((e, y[a][b].clone()));
            }
        }
        let p = Poly { t: terms }.collect();
        out.push((j, decompose(p, m, 8)));
    }
    out
}
fn integrate_sd(fit: &Fit, secs: &[(usize, Vec<Sector>)], cfg: &Cfg, pw: i32) -> PInt {
    let n = fit.n;
    let m = n - 1;
    let (u, wu) = gauss_legendre(cfg.nq);
    let tt: Vec<f64> = u.iter().map(|x| x.powi(pw)).collect();
    let wt: Vec<f64> = u.iter().zip(&wu).map(|(x, w)| w * pw as f64 * x.powi(pw - 1)).collect();
    let ne = cfg.eps.len();
    let nf = fit.a0[0].len();
    let dpow: Vec<Vec<C>> = cfg.eps.iter().map(|e| { let d = ONE * 4.0 - *e * 2.0; (0..nf).map(|p| { let mut r = ONE; for _ in 0..p { r = r * d; } r }).collect() }).collect();
    let ntay = cfg.ntay;
    let binom = |p: usize, j: usize| -> f64 { let mut b = 1.0; for i in 0..j { b = b * (p - i) as f64 / (i + 1) as f64; } b };
    let dtay: Vec<Vec<f64>> = (0..nf).map(|p| (0..ntay).map(|j| if j <= p { binom(p, j) * 4f64.powi((p - j) as i32) * (-2f64).powi(j as i32) } else { 0.0 }).collect()).collect();
    let mut circ = vec![[[Z; 2]; NR]; ne];
    let mut tay = vec![[[Z; 2]; NR]; ntay];
    let mut npts = 0usize;
    let a_pow0 = (2 - n as i32) as f64;
    let a_pow1 = (3 - n as i32) as f64;
    for (j, list) in secs {
        let free: Vec<usize> = (0..n).filter(|i| i != j).collect();
        for sec in list {
            let lam = cfg.lam / sec.scale;
            let total = cfg.nq.pow(m as u32);
            for flat in 0..total {
                let mut w = 1.0;
                let mut tv = vec![0.0f64; m];
                let mut f = flat;
                for d in 0..m {
                    let i = f % cfg.nq;
                    f /= cfg.nq;
                    tv[d] = tt[i];
                    w *= wt[i];
                }
                let (_, g, h) = poly_val_grad_hess(&sec.fc, &tv);
                let mut z = vec![Z; m];
                let mut jac = vec![vec![Z; m]; m];
                for a in 0..m {
                    let t = tv[a];
                    z[a] = cx(t, -lam * t * (1.0 - t) * g[a]);
                    for b in 0..m {
                        let dl = if a == b { 1.0 } else { 0.0 };
                        jac[a][b] = cx(dl, -lam * ((1.0 - 2.0 * t) * g[a] * dl + t * (1.0 - t) * h[a][b]));
                    }
                }
                let dj = if m > 0 { det(&jac) } else { ONE };
                let ft = poly_val_c(&sec.fc, &z);
                let lz: Vec<C> = z.iter().map(|v| clog(*v)).collect();
                // primary variables T = Phi(z): apply steps last-to-first
                let mut tvar = z.clone();
                for (s, k) in sec.steps.iter().rev() {
                    let zk = tvar[*k];
                    for &i in s {
                        if i != *k {
                            tvar[i] = tvar[i] * zk;
                        }
                    }
                }
                let mut x = vec![ONE; n];
                for (fi, &i) in free.iter().enumerate() {
                    x[i] = tvar[fi];
                }
                let mut uu = Z;
                for v in &x {
                    uu += *v;
                }
                let lu = clog(uu);
                let mut lmono = Z;
                let mut ljac = Z;
                for a in 0..m {
                    lmono += lz[a] * sec.mono[a] as f64;
                    ljac += lz[a] * sec.jac[a] as f64;
                }
                let l = lmono + clog(ft) - lu * 2.0;
                let wgt = dj * w * cexp(ljac - lu * (n as f64));
                let mv0: Vec<C> = fit.m0.iter().map(|mm| mono_eval(&x, mm)).collect();
                let mv2: Vec<C> = fit.m2.iter().map(|mm| mono_eval(&x, mm)).collect();
                let u3 = cexp(lu * (-3.0));
                let u1 = cexp(-lu);
                let mut n0p = [[Z; 8]; NR];
                let mut n2p = [[Z; 8]; NR];
                for r in 0..NR {
                    for p in 0..nf {
                        let mut s0 = Z;
                        for (mi, v) in mv0.iter().enumerate() {
                            s0 += fit.a0[r][p][mi] * *v;
                        }
                        let mut s2 = Z;
                        for (mi, v) in mv2.iter().enumerate() {
                            s2 += fit.a2[r][p][mi] * *v;
                        }
                        n0p[r][p] = s0 * u3;
                        n2p[r][p] = s2 * u1;
                    }
                }
                let f0 = cexp(l * a_pow0) * wgt;
                let f1 = cexp(l * a_pow1) * wgt;
                for (ei, e) in cfg.eps.iter().enumerate() {
                    let fe = cexp(l * (-*e));
                    for r in 0..NR {
                        let mut s0 = Z;
                        let mut s2 = Z;
                        for p in 0..nf {
                            s0 += n0p[r][p] * dpow[ei][p];
                            s2 += n2p[r][p] * dpow[ei][p];
                        }
                        circ[ei][r][0] += s0 * f0 * fe;
                        circ[ei][r][1] += s2 * f1 * fe;
                    }
                }
                let mut lp = vec![ONE; ntay];
                for k in 1..ntay {
                    lp[k] = lp[k - 1] * (-l) / k as f64;
                }
                for r in 0..NR {
                    let mut nt0 = vec![Z; ntay];
                    let mut nt2 = vec![Z; ntay];
                    for p in 0..nf {
                        for jj in 0..ntay {
                            let c = dtay[p][jj];
                            if c != 0.0 {
                                nt0[jj] += n0p[r][p] * c;
                                nt2[jj] += n2p[r][p] * c;
                            }
                        }
                    }
                    for o in 0..ntay {
                        let mut s0 = Z;
                        let mut s2 = Z;
                        for k in 0..=o {
                            s0 += nt0[o - k] * lp[k];
                            s2 += nt2[o - k] * lp[k];
                        }
                        tay[o][r][0] += s0 * f0;
                        tay[o][r][1] += s2 * f1;
                    }
                }
                npts += 1;
            }
        }
    }
    PInt { circ, tay, points: npts }
}


/// sector-decomposed real parametrisation of the simplex + global scale-free deformation on the simplex:
/// z = y - i lam d(y), d_i = y_i (f_i - G), f = 2 Y y, G = y.f, Var = sum y_j (f_j - G)^2 (lam scaled by 1/max|Y|),
/// exact for quadratic F: Im F(z) = -lam Var <= 0, sum z = 1.
fn integrate_sd2(fit: &Fit, secs: &[(usize, Vec<Sector>)], cfg: &Cfg, pw: i32) -> PInt {
    let n = fit.n;
    let m = n - 1;
    let (u, wu) = gauss_legendre(cfg.nq);
    let tt: Vec<f64> = u.iter().map(|x| x.powi(pw)).collect();
    let wt: Vec<f64> = u.iter().zip(&wu).map(|(x, w)| w * pw as f64 * x.powi(pw - 1)).collect();
    let ne = cfg.eps.len();
    let nf = fit.a0[0].len();
    let yy = &fit.y;
    let dpow: Vec<Vec<C>> = cfg.eps.iter().map(|e| { let d = ONE * 4.0 - *e * 2.0; (0..nf).map(|p| { let mut r = ONE; for _ in 0..p { r = r * d; } r }).collect() }).collect();
    let ntay = cfg.ntay;
    let binom = |p: usize, j: usize| -> f64 { let mut b = 1.0; for i in 0..j { b = b * (p - i) as f64 / (i + 1) as f64; } b };
    let dtay: Vec<Vec<f64>> = (0..nf).map(|p| (0..ntay).map(|j| if j <= p { binom(p, j) * 4f64.powi((p - j) as i32) * (-2f64).powi(j as i32) } else { 0.0 }).collect()).collect();
    let mut circ = vec![[[Z; 2]; NR]; ne];
    let mut tay = vec![[[Z; 2]; NR]; ntay];
    let mut npts = 0usize;
    let a_pow0 = (2 - n as i32) as f64;
    let a_pow1 = (3 - n as i32) as f64;
    let ymax = fit.y.iter().flatten().fold(0.0f64, |a, b| a.max(b.abs()));
    let lam = cfg.lam / ymax;
    let mut min_imf_ratio = 0.0f64; // diagnostics: max of Im F (must be <= 0)
    for (j, list) in secs {
        let free: Vec<usize> = (0..n).filter(|i| i != j).collect();
        for sec in list {
            let total = cfg.nq.pow(m as u32);
            for flat in 0..total {
                let mut w = 1.0;
                let mut tv = vec![0.0f64; m];
                let mut f = flat;
                for d in 0..m {
                    let i = f % cfg.nq;
                    f /= cfg.nq;
                    tv[d] = tt[i];
                    w *= wt[i];
                }
                let mut tvar = tv.clone();
                for (s, k) in sec.steps.iter().rev() {
                    let zk = tvar[*k];
                    for &i in s {
                        if i != *k {
                            tvar[i] *= zk;
                        }
                    }
                }
                let mut x = vec![1.0f64; n];
                for (fi, &i) in free.iter().enumerate() {
                    x[i] = tvar[fi];
                }
                let uu: f64 = x.iter().sum();
                let y: Vec<f64> = x.iter().map(|v| v / uu).collect();
                let mut jt = 1.0;
                let mut mono = 1.0;
                for a in 0..m {
                    jt *= tv[a].powi(sec.jac[a]);
                    mono *= tv[a].powi(sec.mono[a]);
                }
                let (ftv, _, _) = poly_val_grad_hess(&sec.fc, &tv);
                let freal = mono * ftv / (uu * uu);
                // deformation
                let fv: Vec<f64> = (0..n).map(|i| 2.0 * (0..n).map(|k| yy[i][k] * y[k]).sum::<f64>()).collect();
                let g: f64 = (0..n).map(|i| y[i] * fv[i]).sum();
                let h: Vec<f64> = fv.iter().map(|v| v - g).collect();
                // soft-adapted weights: w_i = 1/s for massive lines (s = sum of massive y), 1 for massless
                let massive: Vec<bool> = (0..n).map(|i| yy[i][i] != 0.0).collect();
                let nmassless = massive.iter().filter(|b| !**b).count();
                let use_w = cfg.softw && nmassless == 1 && n > 2 && (0..n).all(|kk| massive[kk] || (0..n).filter(|&jj| massive[jj] && yy[kk][jj] == 0.0).count() >= 2);
                let sm: f64 = if use_w { (0..n).filter(|&i| massive[i]).map(|i| y[i]).sum() } else { 1.0 };
                let wv: Vec<f64> = (0..n).map(|i| if use_w && massive[i] { 1.0 / sm } else { 1.0 }).collect();
                let cc: f64 = (0..n).map(|i| wv[i] * y[i] * h[i]).sum();
                let d: Vec<f64> = (0..n).map(|i| y[i] * (wv[i] * h[i] - cc)).collect();
                let fd: f64 = (0..n).map(|i| fv[i] * d[i]).sum();
                let mut dyd = 0.0;
                for a in 0..n {
                    for b in 0..n {
                        dyd += d[a] * yy[a][b] * d[b];
                    }
                }
                let fz = cx(freal - lam * lam * dyd, -lam * fd);
                min_imf_ratio = min_imf_ratio.max(fz.im);
                let z: Vec<C> = (0..n).map(|i| cx(y[i], -lam * d[i])).collect();
                // full partial derivatives dd[i][b] = d d_i / d y_b (y treated as n independent vars)
                let mut ddf = vec![vec![0.0f64; n]; n];
                for b in 0..n {
                    let mub = if use_w && massive[b] { 1.0 } else { 0.0 };
                    let dw: Vec<f64> = (0..n).map(|i| if use_w && massive[i] { -mub / (sm * sm) } else { 0.0 }).collect();
                    let dh: Vec<f64> = (0..n).map(|i| 2.0 * yy[i][b] - 2.0 * fv[b]).collect();
                    let mut dc = wv[b] * h[b];
                    for j in 0..n {
                        dc += dw[j] * y[j] * h[j] + wv[j] * y[j] * dh[j];
                    }
                    for i in 0..n {
                        let e = if i == b { wv[i] * h[i] - cc } else { 0.0 };
                        ddf[i][b] = e + y[i] * (dw[i] * h[i] + wv[i] * dh[i] - dc);
                    }
                }
                let last = n - 1;
                let mut jac = vec![vec![Z; m]; m];
                for a in 0..m {
                    for b in 0..m {
                        let eb = if a == b { 1.0 } else { 0.0 };
                        jac[a][b] = cx(eb, -lam * (ddf[a][b] - ddf[a][last]));
                    }
                }
                let dj = if m > 0 { det(&jac) } else { ONE };
                let wgt = dj * (w * jt * uu.powi(-(n as i32)));
                let l = clog(fz);
                let mv0: Vec<C> = fit.m0.iter().map(|mm| mono_eval(&z, mm)).collect();
                let mv2: Vec<C> = fit.m2.iter().map(|mm| mono_eval(&z, mm)).collect();
                let mut n0p = [[Z; 8]; NR];
                let mut n2p = [[Z; 8]; NR];
                for r in 0..NR {
                    for p in 0..nf {
                        let mut s0 = Z;
                        for (mi, v) in mv0.iter().enumerate() {
                            s0 += fit.a0[r][p][mi] * *v;
                        }
                        let mut s2 = Z;
                        for (mi, v) in mv2.iter().enumerate() {
                            s2 += fit.a2[r][p][mi] * *v;
                        }
                        n0p[r][p] = s0;
                        n2p[r][p] = s2;
                    }
                }
                let f0 = cexp(l * a_pow0) * wgt;
                let f1 = cexp(l * a_pow1) * wgt;
                for (ei, e) in cfg.eps.iter().enumerate() {
                    let fe = cexp(l * (-*e));
                    for r in 0..NR {
                        let mut s0 = Z;
                        let mut s2 = Z;
                        for p in 0..nf {
                            s0 += n0p[r][p] * dpow[ei][p];
                            s2 += n2p[r][p] * dpow[ei][p];
                        }
                        circ[ei][r][0] += s0 * f0 * fe;
                        circ[ei][r][1] += s2 * f1 * fe;
                    }
                }
                let mut lp = vec![ONE; ntay];
                for k in 1..ntay {
                    lp[k] = lp[k - 1] * (-l) / k as f64;
                }
                for r in 0..NR {
                    let mut nt0 = vec![Z; ntay];
                    let mut nt2 = vec![Z; ntay];
                    for p in 0..nf {
                        for jj in 0..ntay {
                            let c = dtay[p][jj];
                            if c != 0.0 {
                                nt0[jj] += n0p[r][p] * c;
                                nt2[jj] += n2p[r][p] * c;
                            }
                        }
                    }
                    for o in 0..ntay {
                        let mut s0 = Z;
                        let mut s2 = Z;
                        for k in 0..=o {
                            s0 += nt0[o - k] * lp[k];
                            s2 += nt2[o - k] * lp[k];
                        }
                        tay[o][r][0] += s0 * f0;
                        tay[o][r][1] += s2 * f1;
                    }
                }
                npts += 1;
            }
        }
    }
    assert!(min_imf_ratio <= 0.0 || lam < 0.0, "Im F > 0 on contour");
    PInt { circ, tay, points: npts }
}

// soft add-back C0_IR(k,A,C) = Gamma(1+e)/(2e) int_0^1 dy (P(y)^2 - i0)^{-1-e}; returns circle values and Taylor of Y(e)
fn c0ir(yac: f64, nq: usize, lam: f64, eps: &[C], ntay: usize) -> (Vec<C>, Vec<C>) {
    let (u, wu) = gauss_legendre(nq);
    let p2 = |y: C| -> C { (y * y + (ONE - y) * (ONE - y)) + y * (ONE - y) * (2.0 * yac) };
    let mut circ = vec![Z; eps.len()];
    let mut tay = vec![Z; ntay];
    let lam = lam / (1.0f64).max(yac.abs());
    for half in 0..2 {
        for (i, &uu) in u.iter().enumerate() {
            let y = 0.5 * (uu + half as f64);
            let w = wu[i] * 0.5;
            let d1 = 2.0 * y - 2.0 * (1.0 - y) + 2.0 * yac * (1.0 - 2.0 * y);
            let d2 = 4.0 - 4.0 * yac;
            let z = cx(y, -lam * y * (1.0 - y) * d1);
            let jac = cx(1.0, -lam * ((1.0 - 2.0 * y) * d1 + y * (1.0 - y) * d2));
            let pv = p2(z);
            let l = clog(pv);
            let base = cexp(-l) * jac * w;
            for (ei, e) in eps.iter().enumerate() {
                circ[ei] += base * cexp(l * (-*e));
            }
            let mut lp = ONE;
            for k in 0..ntay {
                if k > 0 {
                    lp = lp * (-l) / k as f64;
                }
                tay[k] += base * lp;
            }
        }
    }
    (circ, tay)
}

fn cauchy(vals: &[C], eps: &[C], lo: i32, hi: i32) -> Vec<C> {
    let k = vals.len() as f64;
    (lo..=hi).map(|o| { let mut s = Z; for (v, e) in vals.iter().zip(eps) { s += *v * cexp(clog(*e) * (-(o as f64))); } s / k }).collect()
}

/// Laurent coefficients (orders lo..=hi) of one support: circle route (two radii) and derivative route
struct Laur {
    circ: Vec<Vec<[C; NR]>>, // [radius][order][row]
    deriv: Vec<[C; NR]>,
}
const LO: i32 = -3;
const HI: i32 = 3;
fn support_laurent(fit: &Fit, pi: &PInt, cfg: &Cfg, nrad: usize, k: usize, c0: Option<&(Vec<C>, Vec<C>)>) -> Laur {
    let n = fit.n as i32;
    let sgn = if n % 2 == 0 { 1.0 } else { -1.0 };
    let mut circ = vec![];
    for rad in 0..nrad {
        let sl = &cfg.eps[rad * k..(rad + 1) * k];
        let mut g = vec![[Z; NR]; k];
        for (i, e) in sl.iter().enumerate() {
            let c0e = gamma_int_eps(n - 2, *e) * sgn;
            let c1e = gamma_int_eps(n - 3, *e) * (-0.5 * sgn);
            let d = ONE * 4.0 - *e * 2.0;
            for r in 0..NR {
                let p = &pi.circ[rad * k + i][r];
                let mut v = c0e * p[0] + c1e * p[1];
                if let Some(cc) = c0 {
                    if !fit.sub_c.is_empty() {
                        let coef = { let mut s = Z; let mut dp = ONE; for x in &fit.sub_c[r] { s += *x * dp; dp = dp * d; } s };
                        v += coef * gamma1p(*e) / (*e * 2.0) * cc.0[rad * k + i];
                    }
                }
                g[i][r] = v;
            }
        }
        let rows: Vec<Vec<C>> = (0..NR).map(|r| cauchy(&g.iter().map(|x| x[r]).collect::<Vec<_>>(), sl, LO, HI)).collect();
        circ.push((0..(HI - LO + 1) as usize).map(|o| [rows[0][o], rows[1][o], rows[2][o]]).collect());
    }
    // derivative route
    let nt = cfg.ntay;
    let c0s = gamma_int_series(n - 2, nt).scale(cx(sgn, 0.0));
    let c1s = gamma_int_series(n - 3, nt).scale(cx(-0.5 * sgn, 0.0));
    let mut deriv = vec![[Z; NR]; (HI - LO + 1) as usize];
    for r in 0..NR {
        let p0 = Ser { lo: 0, c: (0..nt).map(|o| pi.tay[o][r][0]).collect() };
        let p1 = Ser { lo: 0, c: (0..nt).map(|o| pi.tay[o][r][1]).collect() };
        let mut tot = c0s.mul(&p0, nt).add(&c1s.mul(&p1, nt));
        if let Some(cc) = c0 {
            if !fit.sub_c.is_empty() {
                // coef(D(e)) * Gamma(1+e)/(2e) * Y(e)
                let nf = fit.sub_c[r].len();
                let binom = |p: usize, j: usize| -> f64 { let mut b = 1.0; for i in 0..j { b = b * (p - i) as f64 / (i + 1) as f64; } b };
                let mut coef = vec![Z; nt];
                for p in 0..nf {
                    for j in 0..=p.min(nt - 1) {
                        coef[j] += fit.sub_c[r][p] * (binom(p, j) * 4f64.powi((p - j) as i32) * (-2f64).powi(j as i32));
                    }
                }
                let g1 = Ser { lo: -1, c: gamma1p_series(nt).iter().map(|x| *x * 0.5).collect() };
                let yv = Ser { lo: 0, c: cc.1.clone() };
                let t = Ser { lo: 0, c: coef }.mul(&g1, nt).mul(&yv, nt);
                tot = tot.add(&t);
            }
        }
        for o in LO..=HI {
            deriv[(o - LO) as usize][r] = tot.at(o);
        }
    }
    Laur { circ, deriv }
}

fn circle(rads: &[f64], k: usize) -> Vec<C> {
    let mut v = vec![];
    for r in rads {
        for j in 0..k {
            let ph = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / k as f64;
            v.push(cx(r * ph.cos(), r * ph.sin()));
        }
    }
    v
}

fn smul(a: &[C], alo: i32, b: &[C], blo: i32, lo: i32, hi: i32) -> Vec<C> {
    (lo..=hi).map(|o| {
        let mut s = Z;
        for (i, x) in a.iter().enumerate() {
            let oi = alo + i as i32;
            let j = o - oi - blo;
            if j >= 0 && (j as usize) < b.len() { s += *x * b[j as usize]; }
        }
        s
    }).collect()
}
fn smul_abs(a: &[C], alo: i32, u: &[f64], blo: i32, lo: i32, hi: i32) -> Vec<f64> {
    (lo..=hi).map(|o| {
        let mut s = 0.0;
        for (i, x) in a.iter().enumerate() {
            let j = o - (alo + i as i32) - blo;
            if j >= 0 && (j as usize) < u.len() { s += cabs(*x) * u[j as usize]; }
        }
        s
    }).collect()
}
fn exp_ser(l: f64, n: usize) -> Vec<C> {
    let mut v = vec![ONE; n];
    for k in 1..n { v[k] = v[k - 1] * (l / k as f64); }
    v
}
fn analytic_laurent(f: &dyn Fn(C) -> C, rho: f64, lo: i32, hi: i32) -> Vec<C> {
    let e = circle(&[rho], 64);
    let v: Vec<C> = e.iter().map(|x| f(*x)).collect();
    cauchy(&v, &e, lo, hi)
}
