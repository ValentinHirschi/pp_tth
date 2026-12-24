//! Exact kinematics, d-dimensional traces over two open fermion lines and graph definitions.
//! Units: m_t = 1. Metric (+,-,-,-). All coefficients are exact rationals.
use numerica::domains::rational::Rational;
use std::collections::BTreeMap;

pub fn q(a: i64) -> Rational {
    Rational::from(a)
}

/// p1 p2 -> p3 p4 p5 with p1^2 = p2^2 = 0, p3^2 = p4^2 = 1, p5^2 = mh2
#[derive(Clone)]
pub struct Kin {
    pub name: String,
    pub inv: [Rational; 5], // s t13 t14 t23 t24
    pub orient: i32,
    pub mh2: Rational,
    pub g: [[Rational; 4]; 4], // p_i.p_j
}
impl Kin {
    pub fn new(name: &str, inv: [Rational; 5], orient: i32) -> Kin {
        let mh2 = Rational::from(crate::masses::h2());
        let h = Rational::from((1, 2));
        let one = q(1);
        let half = |x: &Rational| x * &h;
        let p12 = half(&inv[0]);
        let p13 = half(&(&one - &inv[1]));
        let p14 = half(&(&one - &inv[2]));
        let p23 = half(&(&one - &inv[3]));
        let p24 = half(&(&one - &inv[4]));
        // mh2 = s + 2 + 2 p3.p4 - 2 (p1+p2).(p3+p4)
        let sum = &(&p13 + &p14) + &(&p23 + &p24);
        let p34 = half(&(&(&(&mh2 - &inv[0]) - &q(2)) + &(&sum * &q(2))));
        let z = q(0);
        let g = [
            [z.clone(), p12.clone(), p13.clone(), p14.clone()],
            [p12, z, p23.clone(), p24.clone()],
            [p13, p23, one.clone(), p34.clone()],
            [p14, p24, p34, one],
        ];
        Kin { name: name.into(), inv, orient, mh2, g }
    }
    pub fn dot(&self, a: &[Rational; 4], b: &[Rational; 4]) -> Rational {
        let mut s = q(0);
        for i in 0..4 {
            for j in 0..4 {
                if !a[i].is_zero() && !b[j].is_zero() {
                    s += &(&(&a[i] * &b[j]) * &self.g[i][j]);
                }
            }
        }
        s
    }
}

pub fn det(m: &[Vec<Rational>]) -> Rational {
    let n = m.len();
    if n == 0 {
        return q(1);
    }
    let mut a: Vec<Vec<Rational>> = m.to_vec();
    let mut d = q(1);
    for c in 0..n {
        let p = match (c..n).find(|&r| !a[r][c].is_zero()) {
            Some(p) => p,
            None => return q(0),
        };
        if p != c {
            a.swap(p, c);
            d = d.neg();
        }
        d = &d * &a[c][c];
        let iv = a[c][c].inv();
        for r in c + 1..n {
            if a[r][c].is_zero() {
                continue;
            }
            let f = &a[r][c] * &iv;
            for k in c..n {
                let t = &f * &a[c][k];
                a[r][k] = &a[r][k] - &t;
            }
        }
    }
    d
}
pub fn adj(m: &[Vec<Rational>]) -> Vec<Vec<Rational>> {
    let n = m.len();
    let mut out = vec![vec![q(0); n]; n];
    for i in 0..n {
        for j in 0..n {
            let minor: Vec<Vec<Rational>> =
                (0..n).filter(|&r| r != j).map(|r| (0..n).filter(|&c| c != i).map(|c| m[r][c].clone()).collect()).collect();
            let d = det(&minor);
            out[i][j] = if (i + j) % 2 == 0 { d } else { d.neg() };
        }
    }
    out
}
pub fn inverse(m: &[Vec<Rational>]) -> Vec<Vec<Rational>> {
    let d = det(m);
    assert!(!d.is_zero(), "singular matrix");
    let id = d.inv();
    adj(m).into_iter().map(|r| r.into_iter().map(|x| &x * &id).collect()).collect()
}

/// polynomial in (k^2, k.p1, k.p2, k.p3, k.p4)
pub type Mon = [u8; 5];
#[derive(Clone, Default, PartialEq)]
pub struct Poly(pub BTreeMap<Mon, Rational>);
impl Poly {
    pub fn c(x: Rational) -> Poly {
        let mut p = Poly::default();
        p.add_term([0; 5], x);
        p
    }
    pub fn add_term(&mut self, m: Mon, c: Rational) {
        if c.is_zero() {
            return;
        }
        let e = self.0.entry(m).or_insert_with(|| q(0));
        *e += &c;
        if e.is_zero() {
            self.0.remove(&m);
        }
    }
    pub fn add(&mut self, o: &Poly) {
        for (m, c) in &o.0 {
            self.add_term(*m, c.clone());
        }
    }
    pub fn scale(&self, x: &Rational) -> Poly {
        let mut r = Poly::default();
        for (m, c) in &self.0 {
            r.add_term(*m, c * x);
        }
        r
    }
    pub fn mul(&self, o: &Poly) -> Poly {
        let mut r = Poly::default();
        for (m, c) in &self.0 {
            for (n, d) in &o.0 {
                let mut e = *m;
                for i in 0..5 {
                    e[i] += n[i];
                }
                r.add_term(e, c * d);
            }
        }
        r
    }
    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
}

/// vector in the formal basis (k, p1, p2, p3, p4)
pub type V5 = [Rational; 5];
pub fn v5(k: i64, p: [i64; 4]) -> V5 {
    [q(k), q(p[0]), q(p[1]), q(p[2]), q(p[3])]
}
pub fn dot5(kin: &Kin, a: &V5, b: &V5) -> Poly {
    let mut r = Poly::default();
    r.add_term([1, 0, 0, 0, 0], &a[0] * &b[0]);
    for j in 0..4 {
        let mut m = [0u8; 5];
        m[j + 1] = 1;
        r.add_term(m, &(&a[0] * &b[j + 1]) + &(&a[j + 1] * &b[0]));
    }
    let pa = [a[1].clone(), a[2].clone(), a[3].clone(), a[4].clone()];
    let pb = [b[1].clone(), b[2].clone(), b[3].clone(), b[4].clone()];
    r.add_term([0; 5], kin.dot(&pa, &pb));
    r
}

/// one factor of a gamma string
#[derive(Clone)]
pub enum Fac {
    Mu,
    Nu,
    Rho,             // index of the Born gluon, contracted with the four-dimensional metric
    Sl(V5, Rational), // slashed vector plus mass times unity
}
#[derive(Clone)]
enum Slot {
    Mu,
    Nu,
    V(V5),
}
/// T^{mu nu} = g^{mu nu} g + sum_{x,y} x^mu y^nu t[x][y]
#[derive(Clone)]
pub struct Tens {
    pub g: Poly,
    pub t: Vec<Vec<Poly>>,
}
impl Tens {
    fn new() -> Tens {
        Tens { g: Poly::default(), t: vec![vec![Poly::default(); 5]; 5] }
    }
    fn add_scaled(&mut self, o: &Tens, c: &Rational) {
        self.g.add(&o.g.scale(c));
        for i in 0..5 {
            for j in 0..5 {
                self.t[i][j].add(&o.t[i][j].scale(c));
            }
        }
    }
}
fn pairings(kin: &Kin, sl: &[Slot], coef: Poly, mu: Option<V5>, nu: Option<V5>, gmn: bool, out: &mut Tens) {
    if coef.is_zero() {
        return;
    }
    if sl.is_empty() {
        if gmn {
            out.g.add(&coef);
        } else {
            let (a, b) = (mu.expect("mu"), nu.expect("nu"));
            for i in 0..5 {
                for j in 0..5 {
                    let c = &a[i] * &b[j];
                    if !c.is_zero() {
                        out.t[i][j].add(&coef.scale(&c));
                    }
                }
            }
        }
        return;
    }
    for k in 1..sl.len() {
        let rest: Vec<Slot> = sl.iter().enumerate().filter(|(i, _)| *i != 0 && *i != k).map(|(_, s)| s.clone()).collect();
        let c = if k % 2 == 1 { coef.clone() } else { coef.scale(&q(-1)) };
        match (&sl[0], &sl[k]) {
            (Slot::V(a), Slot::V(b)) => pairings(kin, &rest, c.mul(&dot5(kin, a, b)), mu.clone(), nu.clone(), gmn, out),
            (Slot::Mu, Slot::V(b)) | (Slot::V(b), Slot::Mu) => pairings(kin, &rest, c, Some(b.clone()), nu.clone(), gmn, out),
            (Slot::Nu, Slot::V(b)) | (Slot::V(b), Slot::Nu) => pairings(kin, &rest, c, mu.clone(), Some(b.clone()), gmn, out),
            (Slot::Mu, Slot::Nu) | (Slot::Nu, Slot::Mu) => pairings(kin, &rest, c, None, None, true, out),
            _ => panic!("repeated index inside one trace"),
        }
    }
}
/// trace (Tr 1 = 4) of a gamma string with the Born index replaced by the vector `rho`
pub fn trace(kin: &Kin, f: &[Fac], rho: &V5) -> Tens {
    let mut out = Tens::new();
    let nopt = f.len();
    // enumerate the choice slash / mass for every factor
    fn rec(kin: &Kin, f: &[Fac], i: usize, rho: &V5, cur: &mut Vec<Slot>, c: Rational, out: &mut Tens) {
        if c.is_zero() {
            return;
        }
        if i == f.len() {
            if cur.len() % 2 == 0 {
                pairings(kin, cur, Poly::c(&c * &q(4)), None, None, false, out);
            }
            return;
        }
        match &f[i] {
            Fac::Mu => cur.push(Slot::Mu),
            Fac::Nu => cur.push(Slot::Nu),
            Fac::Rho => cur.push(Slot::V(rho.clone())),
            Fac::Sl(v, m) => {
                rec(kin, f, i + 1, rho, cur, &c * m, out);
                cur.push(Slot::V(v.clone()));
            }
        }
        rec(kin, f, i + 1, rho, cur, c, out);
        cur.pop();
    }
    let mut cur = Vec::with_capacity(nopt);
    rec(kin, f, 0, rho, &mut cur, q(1), &mut out);
    out
}

/// projector of a gluon line: metric or q q
#[derive(Clone)]
pub enum Proj {
    Metric,
    Long(V5),
}
fn pform(kin: &Kin, p: &Proj, a: &V5, b: &V5) -> Poly {
    match p {
        Proj::Metric => dot5(kin, a, b),
        Proj::Long(q) => dot5(kin, a, q).mul(&dot5(kin, b, q)),
    }
}
fn unit(i: usize) -> V5 {
    let mut v = v5(0, [0; 4]);
    v[i] = q(1);
    v
}
/// contraction L^{mu nu} T_{mu' nu'} P1^{mu'}_mu P2^{nu'}_nu, at least one projector metric.
/// Result: (part without d, coefficient of d)
pub fn contract(kin: &Kin, l: &Tens, t: &Tens, p1: &Proj, p2: &Proj) -> (Poly, Poly) {
    let mut r0 = Poly::default();
    let mut r1 = Poly::default();
    // trace of P1.P2 over the index pair and the bilinear form seen by a g^{mu nu} on the other side
    let (both, other): (Option<Poly>, &Proj) = match (p1, p2) {
        (Proj::Metric, Proj::Metric) => (None, &Proj::Metric),
        (Proj::Metric, Proj::Long(q)) => (Some(dot5(kin, q, q)), p2),
        (Proj::Long(q), Proj::Metric) => (Some(dot5(kin, q, q)), p1),
        _ => panic!("two longitudinal projectors are not needed here"),
    };
    let gg = l.g.mul(&t.g);
    match both {
        None => r1.add(&gg),
        Some(q2) => r0.add(&gg.mul(&q2)),
    }
    let f1: Vec<Vec<Poly>> = (0..5).map(|i| (0..5).map(|j| pform(kin, p1, &unit(i), &unit(j))).collect()).collect();
    let f2: Vec<Vec<Poly>> = (0..5).map(|i| (0..5).map(|j| pform(kin, p2, &unit(i), &unit(j))).collect()).collect();
    for x in 0..5 {
        for y in 0..5 {
            let b = pform(kin, other, &unit(x), &unit(y));
            r0.add(&l.g.mul(&t.t[x][y]).mul(&b));
            r0.add(&t.g.mul(&l.t[x][y]).mul(&b));
        }
    }
    // sum_{x' } first
    for x in 0..5 {
        for y2 in 0..5 {
            let mut w = Poly::default(); // sum_{x'} (x.x')_1 t[x'][y']
            for x2 in 0..5 {
                if !t.t[x2][y2].is_zero() {
                    w.add(&f1[x][x2].mul(&t.t[x2][y2]));
                }
            }
            if w.is_zero() {
                continue;
            }
            for y in 0..5 {
                if !l.t[x][y].is_zero() {
                    r0.add(&l.t[x][y].mul(&f2[y][y2]).mul(&w));
                }
            }
        }
    }
    (r0, r1)
}

#[derive(Clone)]
pub struct Line {
    pub r: [i64; 4], // momentum k + sum r_i p_i
    pub m2: i64,
}
/// A graph: loop lines (the numerator refers to all of them), the dressed line and the two gamma strings.
#[derive(Clone)]
pub struct Graph {
    pub name: &'static str,
    pub colour: (i64, i64),
    pub lines: Vec<Line>,
    pub dressed: usize,
    pub light: Vec<Fac>,
    pub top: Vec<(Rational, Vec<Fac>)>,
    pub dressed_is_mu: bool,
    pub q_dressed: V5,
    /// lines cancelled by the Ward identities of the longitudinal part
    pub ward: Vec<usize>,
    /// gamma strings after the Ward identities (coefficient, light, top)
    pub ward_light: Vec<Fac>,
    pub ward_top: Vec<(Rational, Vec<Fac>)>,
    /// false when the dressed gluon ends on an off-shell top line: then the q q numerator is kept in full
    pub has_ward: bool,
    /// lines of the list that are not denominators of this graph (they only span the momentum space)
    pub absent: Vec<usize>,
}

pub const A: usize = 0; // k^2
pub const CL: usize = 1; // (k+p1)^2
pub const BL: usize = 2; // (k+P12)^2
pub const T4: usize = 3; // top line next to gluon a
pub const T5: usize = 4; // top line next to gluon b

/// The four pentabubbles D107, D110, D109, D108 and the eight boxes with one dressed gluon and the Higgs on an
/// external top leg: H = direct or X = crossed, then the leg (3 or 4), then the dressed gluon (a or b).
pub fn graph(kin: &Kin, name: &str) -> Graph {
    let (nm, direct, dressed_is_mu, leg): (&'static str, bool, bool, u8) = match name {
        "D107" => ("D107", true, false, 0),
        "D110" => ("D110", true, true, 0),
        "D109" => ("D109", false, false, 0),
        "D108" => ("D108", false, true, 0),
        "H3a" => ("H3a", true, true, 3),
        "H3b" => ("H3b", true, false, 3),
        "H4a" => ("H4a", true, true, 4),
        "H4b" => ("H4b", true, false, 4),
        "X3a" => ("X3a", false, true, 3),
        "X3b" => ("X3b", false, false, 3),
        "X4a" => ("X4a", false, true, 4),
        "X4b" => ("X4b", false, false, 4),
        _ => panic!("unknown graph"),
    };
    let colour = if direct { (7, 6) } else { (-1, 3) };
    let m = q(1);
    let z = q(0);
    let sl = |v: V5, m: &Rational| Fac::Sl(v, m.clone());
    let s = &kin.inv[0];
    // s35 - 1 and s45 - 1
    let two = q(2);
    let s35m = s - &(&two * &(&kin.g[0][3] + &kin.g[1][3]));
    let s45m = s - &(&two * &(&kin.g[0][2] + &kin.g[1][2]));
    let p3 = v5(0, [0, 0, 1, 0]);
    let p4 = v5(0, [0, 0, 0, 1]);
    // light line: p2 nu (k+p1) mu p1 rho
    let light = vec![sl(v5(0, [0, 1, 0, 0]), &z), Fac::Nu, sl(v5(1, [1, 0, 0, 0]), &z), Fac::Mu, sl(v5(0, [1, 0, 0, 0]), &z), Fac::Rho];
    let mk = |open: Vec<Fac>| -> Vec<(Rational, Vec<Fac>)> {
        // (p3+m) open (p4-m) [ gamma_rho S3 + S4 gamma_rho ]
        let mut base = vec![sl(p3.clone(), &m)];
        base.extend(open);
        base.push(sl(p4.clone(), &q(-1)));
        let mut a = base.clone();
        a.push(Fac::Rho);
        a.push(sl(v5(0, [1, 1, 0, -1]), &m)); // p3+p5
        let mut b = base;
        b.push(sl(v5(0, [-1, -1, 1, 0]), &m)); // -p4-p5
        b.push(Fac::Rho);
        vec![(s35m.inv(), a), (s45m.inv(), b)]
    };
    let (r4, r5) = if direct { ([0, 0, 1, 0], [1, 1, 0, -1]) } else { ([0, 0, 0, 1], [1, 1, -1, 0]) };
    let lines = vec![
        Line { r: [0; 4], m2: 0 },
        Line { r: [1, 0, 0, 0], m2: 0 },
        Line { r: [1, 1, 0, 0], m2: 0 },
        Line { r: r4, m2: 1 },
        Line { r: r5, m2: 1 },
    ];
    // external top lines after the Higgs emission: p3+p5 and -p4-p5
    let (e3, e4) = (sl(v5(0, [1, 1, 0, -1]), &m), sl(v5(0, [-1, -1, 1, 0]), &m));
    let (l4, l5) = if direct { (sl(v5(1, r4), &m), sl(v5(1, r5), &m)) } else { (sl(v5(-1, [0, 0, 0, -1]), &m), sl(v5(-1, [-1, -1, 1, 0]), &m)) };
    let open = match (direct, leg) {
        // u3 mu (k+p3+m)(k+P12-p4+m) nu v4
        (true, 0) => vec![Fac::Mu, l4.clone(), l5.clone(), Fac::Nu],
        (true, 3) => vec![e3.clone(), Fac::Mu, l5.clone(), Fac::Nu],
        (true, _) => vec![Fac::Mu, l4.clone(), Fac::Nu, e4.clone()],
        // u3 nu (p3-P12-k+m)(-k-p4+m) mu v4
        (false, 0) => vec![Fac::Nu, l5.clone(), l4.clone(), Fac::Mu],
        (false, 3) => vec![e3.clone(), Fac::Nu, l4.clone(), Fac::Mu],
        (false, _) => vec![Fac::Nu, l5.clone(), Fac::Mu, e4.clone()],
    };
    let absent = match (direct, leg) {
        (_, 0) => vec![],
        (true, 3) | (false, 4) => vec![T4],
        _ => vec![T5],
    };
    // propagator of the external top line
    let outer = match leg {
        3 => s35m.inv(),
        4 => s45m.inv(),
        _ => q(1),
    };
    let (dressed, q_dressed) = if dressed_is_mu { (A, v5(1, [0; 4])) } else { (BL, v5(1, [1, 1, 0, 0])) };
    // Longitudinal part after the Ward identities. The surviving index is carried by Mu in the light
    // trace and by Mu in the top trace; Nu is not used.
    let ward_light = vec![sl(v5(0, [0, 1, 0, 0]), &z), Fac::Mu, sl(v5(0, [1, 0, 0, 0]), &z), Fac::Rho];
    // a dressed: line T5 survives, b dressed: line T4 survives
    // the end of the top line that carries the dressed gluon: p3 for (direct, a) and (crossed, b), else p4
    let has_ward = leg == 0 || (leg == 4) == (direct == dressed_is_mu);
    let ward_open = match (leg, direct, dressed_is_mu) {
        (0, true, true) => vec![l5, Fac::Mu],
        (0, true, false) => vec![Fac::Mu, l4],
        (0, false, true) => vec![Fac::Mu, l5],
        (0, false, false) => vec![l4, Fac::Mu],
        (3, _, _) => vec![e3, Fac::Mu],
        _ => vec![Fac::Mu, e4],
    };
    let ward = if dressed_is_mu { vec![CL, T4] } else { vec![CL, T5] };
    // u3 kslash (k+p3+m) = -P_4 u3 on the direct top line, but (-k-p4+m) kslash v4 = +P_4 v4 on the crossed one;
    // the light line always gives -P_c. Hence q q -> +P_c P_t (direct) or -P_c P_t (crossed).
    let sign = q(if direct { 1 } else { -1 });
    let ward_top = mk(ward_open).into_iter().map(|(c, f)| (&(&c * &sign) * &outer, f)).collect();
    let top = mk(open).into_iter().map(|(c, f)| (&c * &outer, f)).collect();
    Graph { name: nm, colour, lines, dressed, light, top, dressed_is_mu, q_dressed, ward, ward_light, ward_top, has_ward, absent }
}

/// inverse Gram matrix of p1..p4: four-dimensional metric of the Born gluon
pub fn gram_inv(kin: &Kin) -> Vec<Vec<Rational>> {
    let m: Vec<Vec<Rational>> = kin.g.iter().map(|r| r.to_vec()).collect();
    inverse(&m)
}
fn weighted_top(kin: &Kin, top: &[(Rational, Vec<Fac>)]) -> Vec<Tens> {
    let gi = gram_inv(kin);
    let tj: Vec<Tens> = (0..4)
        .map(|j| {
            let mut t = Tens::new();
            for (c, f) in top {
                t.add_scaled(&trace(kin, f, &unit(j + 1)), c);
            }
            t
        })
        .collect();
    (0..4)
        .map(|i| {
            let mut t = Tens::new();
            for j in 0..4 {
                t.add_scaled(&tj[j], &gi[i][j]);
            }
            t
        })
        .collect()
}
/// numerators as (no d, times d) polynomials: metric part and q q part of the dressed gluon
pub struct Numerators {
    pub metric: (Poly, Poly),
    pub long: (Poly, Poly),
    pub ward: (Poly, Poly),
}
pub fn numerators(kin: &Kin, g: &Graph) -> Numerators {
    let tt = weighted_top(kin, &g.top);
    let gi = gram_inv(kin);
    let wj: Vec<Vec<Poly>> = (0..4)
        .map(|j| {
            let mut v = vec![Poly::default(); 5];
            for (c, f) in &g.ward_top {
                for (x, t) in trace1(kin, f, &unit(j + 1)).iter().enumerate() {
                    v[x].add(&t.scale(c));
                }
            }
            v
        })
        .collect();
    let mut metric = (Poly::default(), Poly::default());
    let mut long = (Poly::default(), Poly::default());
    let mut ward = (Poly::default(), Poly::default());
    for i in 0..4 {
        let l = trace(kin, &g.light, &unit(i + 1));
        let c = contract(kin, &l, &tt[i], &Proj::Metric, &Proj::Metric);
        metric.0.add(&c.0);
        metric.1.add(&c.1);
        let ql = Proj::Long(g.q_dressed.clone());
        let c = if g.dressed_is_mu { contract(kin, &l, &tt[i], &ql, &Proj::Metric) } else { contract(kin, &l, &tt[i], &Proj::Metric, &ql) };
        long.0.add(&c.0);
        long.1.add(&c.1);
        // Ward form: single open index, contracted with the metric
        let lw = trace1(kin, &g.ward_light, &unit(i + 1));
        let mut tw = vec![Poly::default(); 5];
        for j in 0..4 {
            for x in 0..5 {
                tw[x].add(&wj[j][x].scale(&gi[i][j]));
            }
        }
        for x in 0..5 {
            for y in 0..5 {
                ward.0.add(&lw[x].mul(&tw[y]).mul(&dot5(kin, &unit(x), &unit(y))));
            }
        }
    }
    Numerators { metric, long, ward }
}
/// trace with exactly one open index: result as a vector in the formal basis
pub fn trace1(kin: &Kin, f: &[Fac], rho: &V5) -> Vec<Poly> {
    fn rec(kin: &Kin, sl: &[Slot], coef: Poly, mu: Option<V5>, out: &mut Vec<Poly>) {
        if coef.is_zero() {
            return;
        }
        if sl.is_empty() {
            let a = mu.expect("open index");
            for i in 0..5 {
                if !a[i].is_zero() {
                    out[i].add(&coef.scale(&a[i]));
                }
            }
            return;
        }
        for k in 1..sl.len() {
            let rest: Vec<Slot> = sl.iter().enumerate().filter(|(i, _)| *i != 0 && *i != k).map(|(_, s)| s.clone()).collect();
            let c = if k % 2 == 1 { coef.clone() } else { coef.scale(&q(-1)) };
            match (&sl[0], &sl[k]) {
                (Slot::V(a), Slot::V(b)) => rec(kin, &rest, c.mul(&dot5(kin, a, b)), mu.clone(), out),
                (Slot::Mu, Slot::V(b)) | (Slot::V(b), Slot::Mu) => rec(kin, &rest, c, Some(b.clone()), out),
                _ => panic!("unexpected index"),
            }
        }
    }
    fn expand(f: &[Fac], i: usize, rho: &V5, cur: &mut Vec<Slot>, c: Rational, out: &mut Vec<(Rational, Vec<Slot>)>) {
        if c.is_zero() {
            return;
        }
        if i == f.len() {
            if cur.len() % 2 == 0 {
                out.push((c, cur.clone()));
            }
            return;
        }
        match &f[i] {
            Fac::Mu => cur.push(Slot::Mu),
            Fac::Nu => cur.push(Slot::Nu),
            Fac::Rho => cur.push(Slot::V(rho.clone())),
            Fac::Sl(v, m) => {
                expand(f, i + 1, rho, cur, &c * m, out);
                cur.push(Slot::V(v.clone()));
            }
        }
        expand(f, i + 1, rho, cur, c, out);
        cur.pop();
    }
    let mut terms = vec![];
    expand(f, 0, rho, &mut vec![], q(1), &mut terms);
    let mut out = vec![Poly::default(); 5];
    for (c, s) in terms {
        rec(kin, &s, Poly::c(&c * &q(4)), None, &mut out);
    }
    out
}
/// P_i = m_i^2 - (k+r_i)^2 as a polynomial in (k^2, k.p)
pub fn prop_poly(kin: &Kin, l: &Line) -> Poly {
    let r = [q(l.r[0]), q(l.r[1]), q(l.r[2]), q(l.r[3])];
    let mut p = Poly::default();
    p.add_term([1, 0, 0, 0, 0], q(-1));
    for j in 0..4 {
        let mut m = [0u8; 5];
        m[j + 1] = 1;
        p.add_term(m, &q(-2) * &r[j]);
    }
    p.add_term([0; 5], &q(l.m2) - &kin.dot(&r, &r));
    p
}
