//! prop: massless two-loop propagators. Lines E1=-k^2, E2=-(k+P)^2, E3=-l^2, E4=-(l+P)^2, E5=-(k-l)^2, unit -P^2 = 1; F(a) = int d^Dk d^Dl/(i pi^{D/2})^2 prod E_i^-a_i
use crate::fp::*; use std::collections::HashMap;
pub struct Prop { pub d: R, memo: HashMap<[i8; 5], R>, gm: HashMap<(i64, i64), R>, plant: bool }
fn bin(n: i64, k: i64) -> i64 { (0..k).fold(1, |b, i| b * (n - i) / (i + 1)) }
fn fac(n: i64) -> i64 { (1..=n).product() }
impl Prop {
    pub fn new(d: R, plant: bool) -> Self { Prop { d, memo: HashMap::new(), gm: HashMap::new(), plant } }
    /// Gamma(n + h D/2)
    fn g(&mut self, n: i64, h: i64) -> R { let d = self.d; *self.gm.entry((n, h)).or_insert_with(|| gamma(R::i(n) + d.mul2(-1) * R::i(h))) }
    /// int d^Dl (2 l.w)^r / ((-l^2)^a (-(l-q)^2)^b), a = n + h (-D/2): coefficients of (-2 w^2)^j (2 q.w)^{r-2j} (-q^2)^{D/2+j-a-b}, j = 0..r/2
    fn t(&mut self, n: i64, h: i64, b: i64, r: i64) -> Vec<R> { (0..=r / 2).map(|j| { if b <= 0 || h == 0 && n <= 0 { return Z } let c = R::i(fac(r)) / R::i(fac(j) * fac(r - 2 * j) << j);
        c * self.g(n + b - j, -h - 1) * self.g(r - j - n, 1 + h) * self.g(j - b, 1) / (self.g(n, -h) * self.g(b, 0) * self.g(r - n - b, 2 + h)) }).collect() }
    /// (1 + E1 - E2)^p times E1^-(n - h D/2) E2^-b, integrated over k
    fn last(&mut self, p: i64, n: i64, h: i64, b: i64) -> R { let mut s = Z; for i in 0..=p { for j in 0..=p - i { let c = bin(p, i) * bin(p - i, j) * if j % 2 == 1 { -1 } else { 1 }; let t = self.t(n - i, h, b - j, 0)[0]; if !t.is0() { s += t * R::i(c) } } } s }
    pub fn f(&mut self, a: [i8; 5]) -> R { if let Some(x) = self.memo.get(&a) { return *x } let [a1, a2, a3, a4, a5] = a.map(|x| x as i64);
        let x = if a5 <= 0 { let m = -a5; let mut s = Z; for i in 0..=m { for j in 0..=m - i { let r = m - i - j; let c = bin(m, i) * bin(m - i, j); let t = self.t(a3 - j, 0, a4, r); for (q, z) in t.iter().enumerate() { if z.is0() { continue } let q = q as i64; let p = r - 2 * q; let e = R::i(c * (1 << q) * if p % 2 == 1 { -1 } else { 1 }); /* -2k^2 = 2 E1, 2q.k = -2P.k */ s += *z * e * self.last(p, a1 - i - q, 0, a2) } } } s }
        else if a4 <= 0 { let m = -a4; let mut s = Z; for i in 0..=m { for r in 0..=m - i { let c = bin(m, i) * bin(m - i, r) * if r % 2 == 1 { -1 } else { 1 }; let t = self.t(a3 - i, 0, a5, r); for (q, z) in t.iter().enumerate() { if z.is0() { continue } let q = q as i64; /* -2P^2 = 2; E1^{D/2+q-a-b} */ s += *z * R::i(c * (1 << q)) * self.last(r - 2 * q, a1 + a3 - i + a5 - q, 1, a2) } } } s }
        else if a3 <= 0 { self.f([a[1], a[0], a[3], a[2], a[4]]) } else if a2 <= 0 { self.f([a[2], a[3], a[0], a[1], a[4]]) } else if a1 <= 0 { self.f([a[3], a[2], a[1], a[0], a[4]]) }
        else { let sh = |i: usize, j: usize| { let mut b = a; b[i] += 1; b[j] -= 1; b }; let x = (self.f(sh(2, 4)) - self.f(sh(2, 0))) * R::i(a3); let y = (self.f(sh(3, 4)) - self.f(sh(3, 1))) * R::i(a4); (if self.plant { x - y } else { x + y }) / (self.d - R::i(a3 + a4 + 2 * a5)) };
        self.memo.insert(a, x); x }
}
/// polynomial in E1..E5 (3 bits each)
pub type Q = Vec<(u32, R)>;
pub fn qm(a: &[(u32, R)], b: &[(u32, R)]) -> Q { let mut m: std::collections::BTreeMap<u32, R> = Default::default(); for (k, x) in a { for (l, y) in b { *m.entry(k + l).or_insert(Z) += *x * *y } } m.into_iter().filter(|x| !x.1.is0()).collect() }
pub fn qa(a: &mut Q, b: &[(u32, R)], f: R) { let mut m: std::collections::BTreeMap<u32, R> = a.iter().copied().collect(); for (k, x) in b { *m.entry(*k).or_insert(Z) += *x * f } *a = m.into_iter().filter(|x| !x.1.is0()).collect() }
/// average of x^a y^b kk^i (2kl)^c ll^j over the directions perpendicular to P, rank at most 3: (part without, part with 1/(D-1)). g: 2 p_a.p_b, r_j = p_j.P/s
pub fn aver(g: &[[R; 4]; 4], s: R, r: &[R; 4], x: [u8; 4], y: [u8; 4], i: u32, c: u32, j: u32) -> [Q; 2] { let m = -s; let one = R::i(1); let e = |i: u32| 1u32 << (3 * i);
    let u: Q = vec![(0, m), (e(0), m), (e(1), s)]; let v: Q = vec![(0, m), (e(2), m), (e(3), s)]; let kk: Q = vec![(e(0), s)]; let ll: Q = vec![(e(2), s)]; let kl: Q = vec![(e(0), s), (e(2), s), (e(4), m)];
    let q4 = -(R::i(4) * s).recip(); let half = R::q(1, 2); let mut perp: [[Q; 2]; 2] = Default::default(); for a in 0..2 { for b in 0..2 { let (n, l, r) = match (a, b) { (0, 0) => (&kk, one, (&u, &u)), (1, 1) => (&ll, one, (&v, &v)), _ => (&kl, half, (&u, &v)) }; let mut t = qm(n, &[(0, l)]); qa(&mut t, &qm(r.0, r.1), q4); perp[a][b] = t } }
    let mut fs: Vec<(usize, usize)> = vec![]; for q in 0..4 { for _ in 0..x[q] { fs.push((0, q)) } for _ in 0..y[q] { fs.push((1, q)) } } assert!(fs.len() <= 3, "rank above three"); let mut base: Q = vec![(0, one)]; for (n, p) in [(i, &kk), (c, &kl), (j, &ll)] { for _ in 0..n { base = qm(&base, p) } }
    let lon = |f: &(usize, usize)| qm(if f.0 == 0 { &u } else { &v }, &[(0, r[f.1])]); let mut o0 = base.clone(); for f in &fs { o0 = qm(&o0, &lon(f)) } let mut o1: Q = vec![];
    for a in 0..fs.len() { for b in a + 1..fs.len() { let (p, q) = (fs[a], fs[b]); let w = (g[p.1][q.1].mul2(-1) - r[p.1] * r[q.1] * s) * R::i(4); let mut t = qm(&base, &perp[p.0][q.0]); for (n, f) in fs.iter().enumerate() { if n != a && n != b { t = qm(&t, &lon(f)) } } qa(&mut o1, &t, w) } } [o0, o1] }
