//! What is known exactly about an event, computed without the engine: only its momenta (put on their mass shells) are shared.
//! Trees from traces with explicit Dirac matrices, poles from the anomalous dimensions of arXiv:0904.1021
//! with colour operators from explicit SU(3) matrices.
use oneloop_live::{kinematics::*, num::*};

pub type T = Q256;
pub type Z = C<T>;
type M = [[Z; 4]; 4];
fn mul(a: &M, b: &M) -> M { let mut r = [[Z::ZERO; 4]; 4]; for i in 0..4 { for k in 0..4 { if a[i][k].is_zero() { continue; } for j in 0..4 { r[i][j] += a[i][k] * b[k][j]; } } } r }
fn add(a: &M, b: &M, s: T) -> M { std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j].scale(s))) }
fn trace(a: &M) -> Z { a[0][0] + a[1][1] + a[2][2] + a[3][3] }
/// Dirac representation, upper index.
fn gamma(mu: usize) -> M {
    let (o, p) = (Z::ZERO, Z::one());
    let i = p.mul_i(1);
    match mu {
        0 => [[p, o, o, o], [o, p, o, o], [o, o, -p, o], [o, o, o, -p]],
        1 => [[o, o, o, p], [o, o, p, o], [o, -p, o, o], [-p, o, o, o]],
        2 => [[o, o, o, -i], [o, o, i, o], [o, i, o, o], [-i, o, o, o]],
        _ => [[o, o, p, o], [o, o, o, -p], [-p, o, o, o], [o, p, o, o]],
    }
}
fn metric(m: usize) -> T { if m == 0 { T::one() } else { -T::one() } }
/// p-slash + m
fn slash(p: &[T; 4], m: T) -> M { let mut r: M = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { Z::real(m) } else { Z::ZERO })); for mu in 0..4 { r = add(&r, &gamma(mu), p[mu] * metric(mu)); } r }
fn prop(p: &[T; 4], m: T) -> M { let d = (mdot(p, p) - m * m).recip(); let s = slash(p, m); std::array::from_fn(|i| std::array::from_fn(|j| s[i][j].scale(d))) }
fn bar(a: &M) -> M { let g = gamma(0); let d: M = std::array::from_fn(|i| std::array::from_fn(|j| a[j][i].conj())); mul(&mul(&g, &d), &g) }
fn plus(a: &[T; 4], b: &[T; 4], s: i64) -> [T; 4] { std::array::from_fn(|m| a[m] + b[m] * T::int(s)) }

/// Physical momenta in units of m_t: beams incoming, tops and Higgs outgoing.
struct Momenta { p1: [T; 4], p2: [T; 4], t: [T; 4], b: [T; 4], h: [T; 4] }

/// Top line per colour structure (a, b), all indices up; `m` is the mass on inner lines only.
fn top_line(ch: Channel, k: &Momenta, m: T) -> Vec<Vec<M>> {
    let one = T::one();
    let (th, bh) = (plus(&k.t, &k.h, 1), plus(&k.b, &k.h, 1).map(|x| -x));
    let q = plus(&k.p1, &k.p2, 1);
    // One off-shell gluon: Higgs next to the top or next to the antitop.
    let single = |a: usize| add(&mul(&prop(&th, m), &gamma(a)), &mul(&gamma(a), &prop(&bh, m)), one);
    if ch == Channel::Qqbar { let s = mdot(&q, &q).recip(); return vec![(0..4).map(|a| single(a).map(|r| r.map(|x| x.scale(s)))).collect()]; }
    let mut out = vec![vec![], vec![]];
    for mu in 0..4 { for nu in 0..4 {
        // The s-channel gluon: V(mu nu rho) contracted with the line, over s.
        let mut three = [[Z::ZERO; 4]; 4];
        let s = mdot(&q, &q).recip();
        for r in 0..4 {
            let mut v = T::ZERO;
            if mu == nu { v += metric(mu) * (k.p1[r] - k.p2[r]) * metric(r); }
            if nu == r { v += k.p2[mu] + q[mu]; }
            if mu == r { v -= q[nu] + k.p1[nu]; }
            if !v.is_zero() { three = add(&three, &single(r), v * s); }
        }
        for (o, first) in [(0, true), (1, false)] {
            // Colour (first, second) from the top to the antitop.
            let (x, y, px, py) = if first { (mu, nu, &k.p1, &k.p2) } else { (nu, mu, &k.p2, &k.p1) };
            let (gx, gy) = (gamma(x), gamma(y));
            let (l1, l2) = (plus(&k.t, px, -1), plus(&th, px, -1));
            let r2 = plus(py, &k.b, -1);
            let d1 = mul(&mul(&mul(&prop(&th, m), &gx), &prop(&l2, m)), &gy);
            let d2 = mul(&mul(&mul(&gx, &prop(&l1, m)), &prop(&r2, m)), &gy);
            let d3 = mul(&mul(&mul(&gx, &prop(&l1, m)), &gy), &prop(&bh, m));
            let sum = add(&add(&d1, &d2, one), &d3, one);
            out[o].push(add(&sum, &three, if first { one } else { -one }));
        }
    } }
    out
}
/// Sum over the polarisations of a gluon, reference momentum n; indices up, down.
fn physical(p: &[T; 4], n: &[T; 4]) -> [[T; 4]; 4] { let d = mdot(p, n).recip(); std::array::from_fn(|a| std::array::from_fn(|b| { let g = if a == b { -T::one() } else { T::ZERO }; g + (p[a] * n[b] + n[a] * p[b]) * metric(b) * d })) }

/// B_ij = sum over spins of conj(b_i) b_j for the two colour structures, without the colour factor, in units of m_t.
fn bilinears(ch: Channel, k: &Momenta, x: &[Vec<M>], y: &[Vec<M>]) -> Vec<Vec<Z>> {
    let one = T::one();
    let (st, sb) = (slash(&k.t, one), slash(&k.b, -one));
    x.iter().map(|xi| y.iter().map(|yj| {
        let mut s = Z::ZERO;
        if ch == Channel::Qqbar {
            let light = |a: usize, b: usize| trace(&mul(&mul(&slash(&k.p2, T::ZERO), &gamma(a)), &mul(&slash(&k.p1, T::ZERO), &gamma(b))));
            for a in 0..4 { for b in 0..4 { s += trace(&mul(&mul(&st, &yj[a]), &mul(&sb, &bar(&xi[b])))) * light(a, b).scale(metric(a) * metric(b)); } }
        } else {
            let (p, q) = (physical(&k.p1, &k.p2), physical(&k.p2, &k.p1));
            // Indices of y lowered through the two polarisation sums.
            for m in 0..4 { for n in 0..4 {
                let mut z = [[Z::ZERO; 4]; 4];
                for a in 0..4 { for b in 0..4 { let f = p[m][a] * q[n][b]; if !f.is_zero() { z = add(&z, &yj[4 * a + b], f); } } }
                s += trace(&mul(&mul(&st, &z), &mul(&sb, &bar(&xi[4 * m + n])))).scale(metric(m) * metric(n));
            } }
        }
        s
    }).collect()).collect()
}

/// <k| T_i.T_j |l> for all pairs and <k|l>, in units 1/36, by brute force with explicit matrices.
pub fn colour_operators(ch: Channel) -> (Vec<Vec<T>>, Vec<Vec<Vec<T>>>) {
    let c = |re: f64, im: f64| C::<f64>::new(re, im);
    let r = 0.5 / 3f64.sqrt();
    let mut t = vec![[[c(0., 0.); 3]; 3]; 8];
    for (a, i, j) in [(0, 0, 1), (3, 0, 2), (5, 1, 2)] { t[a][i][j] = c(0.5, 0.); t[a][j][i] = c(0.5, 0.); t[a + 1][i][j] = c(0., -0.5); t[a + 1][j][i] = c(0., 0.5); }
    t[2][0][0] = c(0.5, 0.); t[2][1][1] = c(-0.5, 0.);
    for (i, v) in [r, r, -2. * r].into_iter().enumerate() { t[7][i][i] = c(v, 0.); }
    let mm = |a: &[[C<f64>; 3]; 3], b: &[[C<f64>; 3]; 3]| -> [[C<f64>; 3]; 3] { std::array::from_fn(|i| std::array::from_fn(|j| (0..3).fold(C::ZERO, |s, k| s + a[i][k] * b[k][j]))) };
    let mut f = vec![[[0f64; 8]; 8]; 8];
    for a in 0..8 { for b in 0..8 { for d in 0..8 { let (x, y) = (mm(&t[a], &t[b]), mm(&t[b], &t[a])); let z = (0..3).fold(C::<f64>::ZERO, |s, i| s + (0..3).fold(C::ZERO, |s, k| s + (x[i][k] - y[i][k]) * t[d][k][i])); f[a][b][d] = 2. * z.im; } } }
    // Dimensions of the four legs: beams, top, antitop. The top index is that of an outgoing quark.
    let dims = if ch == Channel::Gg { [8, 8, 3, 3] } else { [3, 3, 3, 3] };
    let len: usize = dims.iter().product();
    let at = |x: [usize; 4]| ((x[0] * dims[1] + x[1]) * dims[2] + x[2]) * dims[3] + x[3];
    let mut basis = vec![vec![C::<f64>::ZERO; len]; 2 + (ch == Channel::Gg) as usize];
    for a in 0..dims[0] { for b in 0..dims[1] { for i in 0..3 { for j in 0..3 {
        let n = at([a, b, i, j]);
        if ch == Channel::Gg { basis[0][n] = mm(&t[a], &t[b])[i][j]; basis[1][n] = mm(&t[b], &t[a])[i][j]; if a == b && i == j { basis[2][n] = c(1., 0.); } }
        // Quark colour a in, antiquark colour b in: T^c_ba T^c_ij.
        else { for d in 0..8 { basis[0][n] += t[d][b][a] * t[d][i][j]; } if a == b && i == j { basis[1][n] = c(1., 0.); } }
    } } } }
    // Generator e on a leg: outgoing quark or incoming antiquark t, outgoing antiquark or incoming quark -t^T, gluon -i f.
    let act = |leg: usize, e: usize, v: &[C<f64>]| -> Vec<C<f64>> {
        let g = |x: usize, y: usize| -> C<f64> { if dims[leg] == 8 { c(0., -f[e][x][y]) } else if leg == 2 || leg == 1 { t[e][x][y] } else { -t[e][y][x] } };
        let mut out = vec![C::ZERO; len];
        for a in 0..dims[0] { for b in 0..dims[1] { for i in 0..3 { for j in 0..3 { let x = [a, b, i, j]; let mut s = C::ZERO; for y in 0..dims[leg] { let w = g(x[leg], y); if !w.is_zero() { let mut z = x; z[leg] = y; s += w * v[at(z)]; } } out[at(x)] = s; } } } }
        out
    };
    let dot = |a: &[C<f64>], b: &[C<f64>]| a.iter().zip(b).fold(C::<f64>::ZERO, |s, (x, y)| s + x.conj() * *y);
    let exact = |z: C<f64>| { let v = z.re * 36.; assert!((v - v.round()).abs() < 1e-9 && z.im.abs() < 1e-10, "{z:?}"); T::ratio(v.round() as i64, 36) };
    let n = basis.len();
    // Colour conservation: the generators of all legs add up to zero.
    for b in &basis { for e in 0..8 { let mut s = vec![C::<f64>::ZERO; len]; for l in 0..4 { for (x, y) in s.iter_mut().zip(act(l, e, b)) { *x += y; } } assert!(s.iter().all(|x| x.abs_f64() < 1e-12)); } }
    let norm = (0..n).map(|k| (0..n).map(|l| exact(dot(&basis[k], &basis[l]))).collect()).collect();
    let pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let ops = pairs.iter().map(|&(i, j)| (0..n).map(|k| (0..n).map(|l| exact((0..8).fold(C::ZERO, |s, e| s + dot(&act(i, e, &basis[k]), &act(j, e, &basis[l]))))).collect()).collect()).collect();
    (norm, ops)
}

#[allow(dead_code)] // not every user needs every field
pub struct Theory {
    /// Sum over helicities and colours of the squared tree.
    pub born: Z,
    /// (name, quantity as in `api::QUANTITIES`, order from e^-2, value) for 2 <Born | quantity>.
    pub rows: Vec<(&'static str, usize, usize, Z)>,
    pub double: Z,
    pub single: Z,
}

pub fn theory(ch: Channel, p: &[[f64; 4]; 5], mt: f64, mh: f64, mu2: f64, n_light: i64) -> Theory {
    let (norm, ops) = colour_operators(ch);
    let ev = Event::<T>::new(ch, p, mt, mh, false).unwrap();
    let out = |i: usize| ev.sum[1 << i].map(|v| -v);
    let k = Momenta { p1: ev.sum[1], p2: ev.sum[2], t: out(2), b: out(3), h: out(4) };
    let one = T::one();
    let line = top_line(ch, &k, one);
    let d = <T as Real>::parse("1e-24").unwrap();
    let (up, down) = (top_line(ch, &k, one + d), top_line(ch, &k, one - d));
    let slope: Vec<Vec<M>> = up.iter().zip(&down).map(|(u, v)| u.iter().zip(v).map(|(u, v)| std::array::from_fn(|i| std::array::from_fn(|j| (u[i][j] - v[i][j]).scale((d + d).recip())))).collect()).collect();
    let (bb, bd) = (bilinears(ch, &k, &line, &line), bilinears(ch, &k, &line, &slope));
    let unit = T::from_f64(mt); // amplitude ~ 1/m_t
    let phys = (unit * unit).recip();
    let sandwich = |op: &Vec<Vec<T>>, b: &Vec<Vec<Z>>| { let mut s = Z::ZERO; for (i, r) in b.iter().enumerate() { for (j, z) in r.iter().enumerate() { s += z.scale(op[i][j]); } } s.scale(phys) };
    // Colour structures with a tree: the first (q qbar) or first two (g g).
    let born = sandwich(&norm, &bb);
    let insertion = sandwich(&norm, &bd).scale(T::int(2));
    // Anomalous dimensions: sum over i<j of 2 T_i.T_j w_ij, collinear and soft one-particle terms.
    let l_mu = (T::from_f64(mu2) / (unit * unit)).ln();
    let two = |a: &[T; 4], b: &[T; 4]| mdot(a, b).mul_pow2(1);
    let mixed = |a: &[T; 4], b: &[T; 4]| Z::real(l_mu.half() - two(a, b).ln());
    let beta = { let c = mdot(&k.t, &k.b).recip(); let rel = plus(&k.t, &k.b, -1); let e = -mdot(&rel, &rel).half(); (e * (mdot(&k.t, &k.b) + one)).sqrt() * c };
    // Velocity in the frame of the other top: v; cusp = (1/v) (artanh v - i pi).
    let cusp = Z::new(-(((one + beta) / (one - beta)).ln().half() / beta), T::pi() / beta);
    let w = [Z::new(l_mu - two(&k.p1, &k.p2).ln(), T::pi()), mixed(&k.p1, &k.t), mixed(&k.p1, &k.b), mixed(&k.p2, &k.t), mixed(&k.p2, &k.b), cusp];
    let n = (T::pi() * T::pi() * T::int(16)).recip();
    let (casimirs, gamma_beams) = if ch == Channel::Gg { (T::int(6), T::int(11) - T::ratio(2 * n_light, 3)) } else { (T::ratio(8, 3), T::int(4)) };
    let double = born.scale(-casimirs * n).scale(T::int(2));
    let mut single = born.scale(-(gamma_beams + T::ratio(8, 3)));
    for (w, o) in w.iter().zip(&ops) { single += *w * sandwich(o, &bb).scale(T::int(2)); }
    let single = single.scale(n).scale(T::int(2));
    // Renormalised = bare + counterterms: mass -4 on the insertion, field and Yukawa -8, coupling -11 + 10/3, heavy loop 2/3 (q qbar).
    let heavy = if ch == Channel::Qqbar { T::ratio(2, 3) } else { T::ZERO };
    let ct = born.scale((-T::int(8) - T::int(11) + T::ratio(2 * n_light, 3) + heavy).mul_pow2(1) * n) + insertion.scale(-T::int(4) * n);
    let zero = Z::ZERO;
    let light = |renormalized: bool| born.scale(T::ratio(if (ch == Channel::Gg) == renormalized { if renormalized { 2 } else { -2 } } else { 0 }, 3).mul_pow2(1) * n);
    let rows: Vec<(&str, usize, usize, Z)> = vec![
        ("bare e^-2", 0, 0, double), ("bare e^-1", 0, 1, single - ct), ("ren e^-2", 1, 0, double), ("ren e^-1", 1, 1, single),
        ("H e^-2 = 0", 2, 0, zero), ("H e^-1 = 0", 2, 1, zero), ("light e^-2 = 0", 3, 0, zero), ("light e^-1", 3, 1, light(false)), ("light ren e^-1", 4, 1, light(true)),
    ];
    Theory { born, rows, double, single }
}
