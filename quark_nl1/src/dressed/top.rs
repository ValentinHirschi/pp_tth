//! The fourteen graphs in which both ends of the light bubble's gluon sit on the top line or on a three-gluon vertex:
//! topside6 (three-gluon vertex, one of the two gluons dressed) and topline8 (dressed gluon with both ends on the top line).
//! Chains run from ubar(p3) to v(p4).
use crate::dressed::numer::*;
use crate::dressed::tr::*;
use numerica::domains::rational::Rational;

pub const TOPSIDE: [&str; 6] = ["TSboxG", "TSboxQ", "TSp3G", "TSp3Q", "TSp4G", "TSp4Q"];
pub const TOPLINE: [&str; 8] = ["F3box", "F3hv", "F3gv", "F3se", "F4box", "F4hv", "F4gv", "F4se"];

/// one term of a chain: scalar factor and the gamma string between ubar(p3) and v(p4)
pub type Term = (Poly, Vec<E>);
pub struct TopGraph {
    pub name: &'static str,
    /// colour factor, contains T_F of the bubble and the colour sum 2 of the current product
    pub colour: Rational,
    /// k, k+p1 (spectator), two or three top lines
    pub lines: Vec<Line>,
    pub dressed: usize,
    pub absent: Vec<usize>,
    /// outside top propagators
    pub outer: Rational,
}
fn add(a: &V5, b: &V5, c: i64) -> V5 {
    std::array::from_fn(|i| &a[i] + &(&b[i] * &q(c)))
}
/// p = (p3+p5)^2-1 and r = (p4+p5)^2-1
pub fn off(kin: &Kin) -> (Rational, Rational) {
    let s = &kin.inv[0];
    let two = q(2);
    (s - &(&two * &(&kin.g[0][3] + &kin.g[1][3])), s - &(&two * &(&kin.g[0][2] + &kin.g[1][2])))
}
pub fn top_graph(kin: &Kin, name: &str) -> TopGraph {
    let (p, r) = off(kin);
    let (ip, ir) = (p.inv(), r.inv());
    let l = |r: [i64; 4], m2: i64| Line { r, m2 };
    let one = q(1);
    let na = Rational::from((-3, 2));
    let cf = Rational::from((4, 3));
    let nab = Rational::from((-1, 6));
    // topside: k, k+p1 (spectator), k+q, k+p3, k+q-p4
    let ts = || vec![l([0; 4], 0), l([1, 0, 0, 0], 0), l([1, 1, 0, 0], 0), l([0, 0, 1, 0], 1), l([1, 1, 0, -1], 1)];
    // F3: k, k+p1 (spectator), k-p4, k+p3, k+q-p4 ; F4: the last one is k+p3-q
    let f3 = || vec![l([0; 4], 0), l([1, 0, 0, 0], 0), l([0, 0, 0, -1], 1), l([0, 0, 1, 0], 1), l([1, 1, 0, -1], 1)];
    let f4 = || vec![l([0; 4], 0), l([1, 0, 0, 0], 0), l([0, 0, 0, -1], 1), l([0, 0, 1, 0], 1), l([-1, -1, 1, 0], 1)];
    let mk = |name, colour: &Rational, lines, dressed, absent: &[usize], outer: &Rational| TopGraph { name, colour: colour.clone(), lines, dressed, absent: absent.to_vec(), outer: outer.clone() };
    match name {
        "TSboxG" => mk("TSboxG", &na, ts(), 0, &[1], &one),
        "TSboxQ" => mk("TSboxQ", &na, ts(), 2, &[1], &one),
        "TSp3G" => mk("TSp3G", &na, ts(), 0, &[1, 3], &ip),
        "TSp3Q" => mk("TSp3Q", &na, ts(), 2, &[1, 3], &ip),
        "TSp4G" => mk("TSp4G", &na, ts(), 0, &[1, 4], &ir),
        "TSp4Q" => mk("TSp4Q", &na, ts(), 2, &[1, 4], &ir),
        "F3box" => mk("F3box", &nab, f3(), 0, &[1], &one),
        "F3hv" => mk("F3hv", &cf, f3(), 0, &[1, 2], &ip),
        "F3gv" => mk("F3gv", &nab, f3(), 0, &[1, 3], &ip),
        "F3se" => mk("F3se", &cf, f3(), 0, &[1, 2, 3], &(&ip * &ip)),
        "F4box" => mk("F4box", &nab, f4(), 0, &[1], &one),
        "F4hv" => mk("F4hv", &cf, f4(), 0, &[1, 3], &ir),
        "F4gv" => mk("F4gv", &nab, f4(), 0, &[1, 2], &ir),
        "F4se" => mk("F4se", &cf, f4(), 0, &[1, 2, 3], &(&ir * &ir)),
        _ => panic!("unknown graph {}", name),
    }
}
/// terms of the chain with the s-channel index replaced by the vector nu; `long`: the dressed metric replaced by l l
pub fn terms(kin: &Kin, name: &str, nu: &V5, long: bool) -> Vec<Term> {
    let k = v5(1, [0; 4]);
    let q4 = v5(0, [1, 1, 0, 0]);
    let l = add(&k, &q4, 1); // k+q
    let s = |v: V5| E::S(v, 1);
    let g = |v: &V5| E::S(v.clone(), 0);
    let (a, b) = (s(v5(1, [0, 0, 1, 0])), s(v5(1, [1, 1, 0, -1])));
    let (c, d) = (s(v5(1, [0, 0, 0, -1])), s(v5(1, [-1, -1, 1, 0])));
    let (pp, rr) = (s(v5(0, [1, 1, 0, -1])), s(v5(0, [-1, -1, 1, 0])));
    let n = g(nu);
    let one = || Poly::c(q(1));
    if name.starts_with("TS") {
        // chain X^al .. Y^be with V_{al be}^nu = nu_al (q-k)_be + g_{al be} (2k+q).nu - nu_be (k+2q)_al
        let (pre, mid, post): (Vec<E>, Vec<E>, Vec<E>) = match &name[2..4] {
            "bo" => (vec![], vec![a, b], vec![]),
            "p3" => (vec![pp], vec![b], vec![]),
            _ => (vec![], vec![a], vec![rr]),
        };
        let ch = |x: E, y: E| -> Vec<E> {
            let mut v = pre.clone();
            v.push(x);
            v.extend(mid.iter().cloned());
            v.push(y);
            v.extend(post.iter().cloned());
            v
        };
        let (qmk, kk2q, k2q) = (add(&q4, &k, -1), add(&k, &q4, 2), add(&add(&k, &k, 1), &q4, 1));
        let lam = dot5(kin, &k2q, nu);
        let m1 = q(-1);
        return match (long, name.ends_with('G')) {
            (false, _) => vec![(one(), ch(n.clone(), g(&qmk))), (lam, ch(E::G, E::G)), (Poly::c(m1), ch(g(&kk2q), n))],
            // k_al k_al' : gamma^al -> kslash, V contracted with k in al
            (true, true) => vec![(dot5(kin, &k, nu), ch(g(&k), g(&qmk))), (lam, ch(g(&k), g(&k))), (dot5(kin, &kk2q, &k).scale(&m1), ch(g(&k), n))],
            // l_be l_be' with l = k+q
            (true, false) => vec![(dot5(kin, &qmk, &l), ch(n, g(&l))), (lam, ch(g(&l), g(&l))), (dot5(kin, &l, nu).scale(&m1), ch(g(&kk2q), g(&l)))],
        };
    }
    let x = || if long { g(&k) } else { E::G };
    let v = match name {
        "F3box" => vec![x(), a, b, n, c, x()],
        "F3hv" => vec![x(), a, b, x(), pp, n],
        "F3gv" => vec![pp, x(), b, n, c, x()],
        "F3se" => vec![pp.clone(), x(), b, x(), pp, n],
        "F4box" => vec![x(), a, n, d, c, x()],
        "F4hv" => vec![n, rr, x(), d, c, x()],
        "F4gv" => vec![x(), a, n, d, x(), rr],
        "F4se" => vec![n, rr.clone(), x(), d, x(), rr],
        _ => panic!("unknown graph {}", name),
    };
    vec![(one(), v)]
}
/// light tensor 4 (p1 p2 + p2 p1 - (s/2) g4) = sum_ij w[i][j] p_i^mu p_j^nu
pub fn light_tensor(kin: &Kin) -> Vec<Vec<Rational>> {
    let gi = gram_inv(kin);
    let two_s = &kin.inv[0] * &q(2);
    (0..4)
        .map(|i| {
            (0..4)
                .map(|j| {
                    let c = if i + j == 1 { q(4) } else { q(0) };
                    &c - &(&two_s * &gi[i][j])
                })
                .collect()
        })
        .collect()
}
pub fn unit4(i: usize) -> V5 {
    std::array::from_fn(|j| q((j == i + 1) as i64))
}
/// tr[(p3+1) chain (p4-1) Born(mu)] summed with the light tensor; result includes the outside propagators, not 1/s
pub fn close(kin: &Kin, outer: &Rational, f: &dyn Fn(&V5) -> Vec<Term>, tr: &mut Tr) -> (Poly, Poly) {
    let (p, r) = off(kin);
    let w = light_tensor(kin);
    let (mut r0, mut r1) = (Poly::default(), Poly::default());
    for j in 0..4 {
        let mu: V5 = std::array::from_fn(|a| if a == 0 { q(0) } else { w[a - 1][j].clone() });
        let born = [
            (p.inv(), vec![E::S(mu.clone(), 0), E::S(v5(0, [1, 1, 0, -1]), 1)]),
            (r.inv(), vec![E::S(v5(0, [-1, -1, 1, 0]), 1), E::S(mu.clone(), 0)]),
        ];
        for (c, chain) in f(&unit4(j)) {
            for (bc, bf) in &born {
                let mut s = vec![E::S(v5(0, [0, 0, 1, 0]), 1)];
                s.extend(chain.iter().cloned());
                s.push(E::S(v5(0, [0, 0, 0, 1]), -1));
                s.extend(bf.iter().cloned());
                let t = tr.trace(&s);
                let c = c.scale(&(bc * outer));
                r0.add(&t.0.mul(&c));
                r1.add(&t.1.mul(&c));
            }
        }
    }
    (r0, r1)
}
/// (metric, longitudinal) numerators, each (without d, times d)
pub fn top_numerators(kin: &Kin, g: &TopGraph) -> ((Poly, Poly), (Poly, Poly)) {
    let mut tr = Tr::new(kin);
    let m = close(kin, &g.outer, &|nu| terms(kin, g.name, nu, false), &mut tr);
    let l = close(kin, &g.outer, &|nu| terms(kin, g.name, nu, true), &mut tr);
    (m, l)
}
