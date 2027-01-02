//! All scalar one-loop integrals of a channel in one common system.
//!
//! J_N = (-1)^N int [dk] / (D_1 ... D_N), [dk] = d^d k e^(gamma e) / (i pi^(d/2)), d = 4 - 2e, masses in units of the top mass.
//! Every squared line mass is shifted by the same x. Then
//!     (x - x*) J_N' + ((N-3)/2 + e) J_N = sum_i g_i J_{N-1,i}',   S g = -x* 1,  sum g = 1/2,
//! with S_ij = m_i^2 + m_j^2 - (r_i - r_j)^2. At x -> -i infinity the integrals are massive vacuum integrals.
//! Taylor series carry them along the negative imaginary axis, which has no singular point, down to x = 0.
//! There the solution splits into powers x^n and x^(n-e), x^(n+1/2-e), possibly with ln x;
//! the integral in dimensional regularisation is the constant of the first kind.
use crate::num::{cut, exp_e, gamma_series_with, solve, Constants, Eps, Real, C};
use std::collections::HashMap;

/// Set of external momenta as bits: 0, 1 the beams, 2 top, 3 antitop, 4 Higgs. All count as incoming.
pub type Set = u8;
pub const ALL: Set = 31;

/// Lines in cyclic order: (mass 0 or 1, momenta entering between this line and the next).
pub type Topology = Vec<(u8, Set)>;

/// Smallest representative under rotation and reflection.
fn canonical(t: &Topology) -> Topology {
    let n = t.len();
    let mut best = t.clone();
    for r in 0..n {
        let a: Topology = (0..n).map(|i| t[(r + i) % n]).collect();
        let b: Topology = (0..n).map(|i| (t[(r + n - i) % n].0, t[(r + 2 * n - i - 1) % n].1)).collect();
        best = best.min(a).min(b);
    }
    best
}

fn pinch(t: &Topology, i: usize) -> Topology {
    let n = t.len();
    let mut r = t.clone();
    r[(i + n - 1) % n].1 |= t[i].1;
    r.remove(i);
    r
}

#[derive(Clone, Debug)]
pub struct Node { pub lines: Topology, pub sub: Vec<usize> }

/// The integrals that are needed, closed under cancelling lines, smaller ones first.
#[derive(Clone, Debug, Default)]
pub struct Plan { pub nodes: Vec<Node>, index: HashMap<Topology, usize> }
impl Plan {
    pub fn add(&mut self, t: &Topology) -> usize {
        let c = canonical(t);
        if let Some(&i) = self.index.get(&c) { return i; }
        let sub = if c.len() > 1 { (0..c.len()).map(|i| self.add(&pinch(&c, i))).collect() } else { vec![] };
        self.nodes.push(Node { lines: c.clone(), sub });
        self.index.insert(c, self.nodes.len() - 1);
        self.nodes.len() - 1
    }
}

/// Settings of the path; two different ones give two independent roundings and truncations.
#[derive(Clone, Copy, Debug)]
pub struct Path {
    pub start: f64, pub end: f64, pub extra_steps: usize, pub extra_terms: usize,
    /// Everything in the evaluation that is not kinematics is determined in a second way: constants from series, logarithms split.
    pub second: bool,
    /// Limits inside the solution follow the number type instead of double precision.
    pub strict: bool,
    /// For tests: number of a constant that is cut to double precision, see `Cut`.
    pub cut: Cut,
}
/// Constants that a test can cut to double precision.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Cut { #[default] None, Pi, Zeta3, Zeta5, Scale, Measure, Counterterm, Dipole, Polarisation, Unit, Light, Eta, Cusp, Gamma1 }
impl Path {
    pub fn constants<T: Real>(&self) -> Constants<T> {
        if self.second { return Constants::series(); }
        let mut c = Constants::<T>::literal();
        match self.cut { Cut::Pi => c.pi = cut(c.pi), Cut::Zeta3 => c.zeta3 = cut(c.zeta3), Cut::Zeta5 => c.zeta5 = cut(c.zeta5), _ => {} }
        c
    }
}
pub const PATH_A: Path = Path { start: 2.0, end: 0.5, extra_steps: 0, extra_terms: 6, second: false, strict: false, cut: Cut::None };
pub const PATH_B: Path = Path { start: 2.7, end: 0.41, extra_steps: 2, extra_terms: 10, second: false, strict: false, cut: Cut::None };

/// Geometry of one integral.
#[derive(Clone, Debug)]
pub struct Geometry<T> { pub xs: T, pub g: Vec<T>, pub pair: bool }

/// Highest dimension shift d + 2j that the tensors need.
pub const SHIFTS: usize = 3;

#[derive(Debug)]
pub struct Scalars<T, const L: usize> {
    /// value[node][j] in d + 2j dimensions; for five lines and j > 0 multiplied by e.
    pub value: Vec<[Eps<T, L>; SHIFTS]>,
    pub smallest_gram: f64,
    pub smallest_xs: f64,
    pub steps: usize,
    pub geometry: Vec<Geometry<T>>,
    pub range: (f64, f64),
}

fn geometry<T: Real>(n: &Node, inv: &[T; 32]) -> Result<Geometry<T>, String> {
    let k = n.lines.len();
    if k == 1 { return Ok(Geometry { xs: { let m = T::line_mass(n.lines[0].0); -(m * m) }, g: vec![], pair: false }); }
    let mass = |i: usize| { let m = T::line_mass(n.lines[i].0); m * m };
    let between = |i: usize, j: usize| (i..j).fold(0, |s, l| s | n.lines[l].1);
    if k == 2 && n.lines[0].0 == n.lines[1].0 && inv[n.lines[0].1 as usize].is_zero() {
        return Ok(Geometry { xs: T::ZERO, g: vec![], pair: true });
    }
    let mut a = vec![vec![T::ZERO; k + 1]; k + 1];
    for i in 0..k {
        a[i][k] = T::one();
        a[k][i] = T::one();
        for j in 0..k { a[i][j] = mass(i) + mass(j) - if i == j { T::ZERO } else { inv[between(i.min(j), i.max(j)) as usize] }; }
    }
    let mut b = vec![T::ZERO; k + 1];
    b[k] = T::ratio(1, 2);
    let (s, _) = solve(&a, &[b]).ok_or_else(|| format!("singular Gram determinant for lines {:?}", n.lines))?;
    let mut g = s[0].clone();
    // Exact zeros (light-like legs, on-shell legs) come out as rounding noise.
    let tiny = 0.5f64.powi(T::BITS as i32 * 3 / 4);
    let big = g.iter().map(|v| v.to_f64().abs()).fold(0.0, f64::max);
    for v in g.iter_mut() { if v.to_f64().abs() < tiny * big { *v = T::ZERO; } }
    let xs = g.pop().unwrap();
    Ok(Geometry { xs, g, pair: false })
}

fn sum<T: Real, const L: usize>(a: &[Eps<T, L>]) -> Eps<T, L> { a.iter().rev().fold(Eps::ZERO, |s, v| s + *v) }

/// Coefficients at x -> infinity in t = x/x0, summed at t = 1.
fn start<T: Real, const L: usize>(plan: &Plan, geo: &[Geometry<T>], y0: T, terms: usize, dim: i64, k: &Constants<T>) -> Vec<Eps<T, L>> {
    let x0 = C::new(T::ZERO, -y0);
    let inv = x0.recip();
    let log = C::new(y0.ln(), -k.pi.half());
    let gam = gamma_series_with::<T>(L, k);
    let mut vac = Eps::<T, L>::ZERO;
    vac.0[1..].copy_from_slice(&gam[..L - 1]); // Gamma(1+e)/e
    let mut vac = vac.mul_pow(&exp_e(-log, L)); // Gamma(-1-dim+e) x0^(1+dim-e)
    for i in 0..=dim { vac = vac.div_lin(-T::int(1 + i), T::one()).cmul(x0); }
    let mut all: Vec<Vec<Eps<T, L>>> = Vec::with_capacity(plan.nodes.len());
    for (node, g) in plan.nodes.iter().zip(geo) {
        crate::stop::check();
        let n = node.lines.len() as i64;
        let mut a: Vec<Eps<T, L>> = Vec::with_capacity(terms);
        let ts = inv.scale(g.xs);
        for k in 0..terms as i64 {
            let al = 2 + dim - n - k; // exponent al - e
            if g.pair { a.push(all[node.sub[0]][k as usize].lin(-T::int(al + 1), T::one()).cmul(inv)); continue; }
            let mut r = Eps::ZERO;
            if n == 1 { if k == 0 { a.push(vac); continue; } } else {
                for (i, s) in node.sub.iter().enumerate() { if !g.g[i].is_zero() { r.add_scaled(&all[*s][k as usize], g.g[i]); } }
                r = r.cmul(inv).lin(T::int(al + 1), -T::one());
            }
            if k > 0 && !g.xs.is_zero() { r = r + a[k as usize - 1].lin(T::int(al + 1), -T::one()).cmul(ts); }
            a.push(r.scale(T::ratio(2, 1 - n - 2 * k)));
        }
        all.push(a);
    }
    all.iter().map(|a| sum(a)).collect()
}

/// One Taylor step from x = -i y to -i y'.
fn step<T: Real, const L: usize>(plan: &Plan, geo: &[Geometry<T>], val: &mut [Eps<T, L>], y: T, y1: T, terms: usize, dim: i64) {
    let (xc, h) = (C::new(T::ZERO, -y), C::new(T::ZERO, y - y1));
    let hinv = h.recip();
    let quot: Vec<T> = (0..=terms + 1).map(|n| if n == 0 { T::ZERO } else { T::ratio(1, n as i64) }).collect();
    let mut all: Vec<Vec<Eps<T, L>>> = Vec::with_capacity(plan.nodes.len());
    for (id, (node, g)) in plan.nodes.iter().zip(geo).enumerate() {
        crate::stop::check();
        let n = node.lines.len();
        let mut a = Vec::with_capacity(terms + 2);
        if g.pair {
            let t = &all[node.sub[0]];
            for k in 0..=terms { a.push(t[k + 1].cmul(hinv).scale(-T::int(k as i64 + 1))); }
        } else {
            let u = (xc - C::real(g.xs)).recip();
            let w = -(h * u);
            let c0 = T::ratio(n as i64 - 3 - 2 * dim, 2);
            a.push(val[id]);
            let top = if n == 1 { terms + 1 } else { terms };
            let gu: Vec<(usize, C<T>)> = node.sub.iter().zip(&g.g).filter(|(_, g)| !g.is_zero()).map(|(s, g)| (*s, u.scale(*g))).collect();
            for k in 0..top {
                let q = w.scale(quot[k + 1]);
                let mut r = a[k].lin(T::int(k as i64) + c0, T::one()).cmul(q);
                for (s, c) in &gu { r.add_cscaled(&all[*s][k + 1], *c); }
                a.push(r);
            }
        }
        val[id] = sum(&a);
        all.push(a);
    }
}

const LOW: i64 = -2;
/// Coefficients at x = 0 in t = x/xm: [kind][n - LOW]; kinds t^n, t^(n-e), t^(n+1/2-e), and the last two times ln t.
type Local<T, const L: usize> = [Vec<Eps<T, L>>; 5];

fn finish<T: Real, const L: usize>(plan: &Plan, geo: &[Geometry<T>], val: &[Eps<T, L>], ym: T, terms: usize, dim: i64, strict: bool) -> Result<Vec<Eps<T, L>>, String> {
    let inv = C::new(T::ZERO, -ym).recip();
    let vanish = if strict { 0.5f64.powi(T::BITS as i32 / 3).min(1e-12) } else { 1e-12 };
    let len = terms + 8;
    let mut all: Vec<Local<T, L>> = Vec::with_capacity(plan.nodes.len());
    for (id, (node, g)) in plan.nodes.iter().zip(geo).enumerate() {
        crate::stop::check();
        let n = node.lines.len();
        let mut a: Local<T, L> = std::array::from_fn(|_| vec![Eps::ZERO; len]);
        // Exponent lambda = n + h/2 - e_on * e.
        let lam = |kind: usize, m: usize| -> (T, T) { (T::ratio(2 * (m as i64 + LOW) + (kind == 2) as i64, 2), if kind == 0 { T::ZERO } else { -T::one() }) };
        let log_of = |kind: usize| if kind == 0 { None } else { Some(kind + 2) };
        if g.pair {
            let t = &all[node.sub[0]];
            for kind in 0..3 {
                for m in 0..len - 1 {
                    let (l0, l1) = lam(kind, m + 1);
                    let mut v = t[kind][m + 1].lin(l0, l1);
                    if let Some(j) = log_of(kind) { v = v + t[j][m + 1]; a[j][m] = -t[j][m + 1].lin(l0, l1).cmul(inv); }
                    a[kind][m] = -v.cmul(inv);
                }
            }
            all.push(a);
            continue;
        }
        let c0 = T::ratio(n as i64 - 3 - 2 * dim, 2);
        let one = T::one();
        let source = |kind: usize, m: usize| -> Eps<T, L> {
            let mut r = Eps::ZERO;
            for (s, g) in node.sub.iter().zip(&g.g) { if !g.is_zero() { r.add_scaled(&all[*s][kind][m], *g); } }
            r.cmul(inv)
        };
        let top = len - 1 - n;
        if g.xs.is_zero() {
            let mut free = None;
            for kind in 0..3 {
                for m in 0..top {
                    let (l0, l1) = lam(kind, m + 1);
                    let mut s = source(kind, m + 1).lin(l0, l1);
                    let twice = 2 * (m as i64 + LOW) + (kind == 2) as i64 + n as i64 - 3 - 2 * dim;
                    let kappa = T::ratio(twice, 2);
                    if let Some(j) = log_of(kind) {
                        let sl = source(j, m + 1);
                        s = s + sl;
                        let t = sl.lin(l0, l1);
                        if twice == 0 {
                            if t.0.iter().any(|c| c.abs_f64() > vanish) { return Err("squared logarithm at the end point".into()); }
                            a[j][m] = s;
                            free = Some((kind, m));
                        } else {
                            let d = t.scale(kappa.recip());
                            a[j][m] = d;
                            a[kind][m] = (s - d).scale(kappa.recip());
                        }
                    } else { a[kind][m] = if twice == 0 { s.div_e() } else { s.div_lin(kappa, one) }; }
                }
            }
            let (kind, m) = free.ok_or("no free constant at the end point")?;
            a[kind][m] = val[id] - (sum(&a[0]) + sum(&a[1]) + sum(&a[2]));
        } else {
            let ts = inv.scale(g.xs);
            let tinv = ts.recip();
            let zero = (-LOW) as usize; // index of n = 0
            for kind in 0..3 {
                for m in 0..top {
                    let (l0, l1) = lam(kind, m);
                    let (n0, n1) = lam(kind, m + 1);
                    let j = log_of(kind);
                    let s = source(kind, m + 1);
                    let sl = j.map(|j| source(j, m + 1)).unwrap_or(Eps::ZERO);
                    let low = a[kind][m].lin(l0 + c0, l1 + one) + j.map(|j| a[j][m]).unwrap_or(Eps::ZERO);
                    if kind == 0 {
                        if m + 1 == zero { continue; }
                        a[0][m + 1] = (low - s.lin(n0, n1)).cmul(tinv).scale(n0.recip());
                    } else {
                        let j = j.unwrap();
                        let lowl = a[j][m].lin(l0 + c0, l1 + one);
                        if kind == 1 && m + 1 == zero {
                            // lambda = -e: divide out e by hand, so that no order is lost in the usual case.
                            let d = -sl.cmul(tinv) - lowl.cmul(tinv).div_e();
                            a[j][m + 1] = d;
                            a[1][m + 1] = -s.cmul(tinv);
                            if !(low.is_zero() && lowl.is_zero()) { let e = (low - sl).cmul(tinv) - d; a[1][m + 1] = a[1][m + 1] - e.div_e(); }
                        } else {
                            let d = (lowl - sl.lin(n0, n1)).cmul(tinv).div_lin(n0, n1);
                            a[j][m + 1] = d;
                            a[kind][m + 1] = ((low - s.lin(n0, n1) - sl).cmul(tinv) - d).div_lin(n0, n1);
                        }
                    }
                }
            }
            let part = sum(&a[0]) + sum(&a[1]) + sum(&a[2]);
            // Homogeneous solution (1 - t/t*)^(-c), constant term one.
            let mut hom: Vec<Vec<C<T>>> = vec![vec![C::ZERO; L]];
            hom[0][0] = C::one();
            for k in 0..top - zero {
                let p = &hom[k];
                let f = tinv.scale(T::ratio(1, k as i64 + 1));
                let r = (0..L).map(|i| { let mut v = p[i].scale(T::int(k as i64) + c0); if i > 0 { v += p[i - 1]; } v * f }).collect();
                hom.push(r);
            }
            let mut tot = vec![C::ZERO; L];
            for h in hom.iter().rev() { for i in 0..L { tot[i] += h[i]; } }
            let k = (val[id] - part).div_pow(&tot);
            for (i, h) in hom.iter().enumerate() { a[0][zero + i] = a[0][zero + i] + k.mul_pow(h); }
        }
        all.push(a);
    }
    Ok(all.iter().map(|a| a[0][(-LOW) as usize]).collect())
}

/// Values of all integrals of the plan. `inv` holds the square of the momentum of every set of external legs.
/// Orders up to e^(L-4) are complete.
pub fn evaluate<T: Real, const L: usize>(plan: &Plan, inv: &[T; 32], path: Path) -> Result<Scalars<T, L>, String> { evaluate_with(plan, inv, path, None) }

/// `fault`: for tests, one integral changed by a relative amount before the higher dimensions follow from it.
pub fn evaluate_with<T: Real, const L: usize>(plan: &Plan, inv: &[T; 32], path: Path, fault: Option<(usize, f64)>) -> Result<Scalars<T, L>, String> {
    let mut geo: Vec<Geometry<T>> = vec![];
    for n in &plan.nodes { geo.push(geometry(n, inv)?); }
    let zero = 0.5f64.powi(T::BITS as i32 * 3 / 4);
    let (mut lo, mut hi, mut gram) = (f64::INFINITY, 1f64, f64::INFINITY);
    for g in geo.iter_mut() {
        let x = g.xs.to_f64().abs();
        if x < zero { g.xs = T::ZERO; } else { lo = lo.min(x); hi = hi.max(x); }
        let m = g.g.iter().map(|v| v.to_f64().abs()).fold(0.0, f64::max);
        if m > 0.0 { gram = gram.min(0.5 / m); }
    }
    // Beyond this a small number cannot be told from an exact zero, or a Gram determinant is lost in rounding.
    let reach = 2f64.powi(T::BITS as i32 * 3 / 5);
    if !(hi < reach && lo * reach > 1.0) { return Err(format!("a determinant vanishes within {} bits (momenta in one plane, or exactly at a threshold): special points of the integrals between {lo:.1e} and {hi:.1e} m_t^2", T::BITS)); }
    let (mut j0, steps) = solve_system(plan, &geo, (lo, hi), path, 0)?;
    if let Some((i, r)) = fault { j0[i] = j0[i].scale(T::from_f64(1.0 + r)); }
    let mut value: Vec<[Eps<T, L>; SHIFTS]> = vec![[Eps::ZERO; SHIFTS]; plan.nodes.len()];
    for id in 0..plan.nodes.len() {
        crate::stop::check();
        value[id][0] = j0[id];
        for j in 1..SHIFTS { value[id][j] = raise(plan, &geo, &value, id, j).0; }
    }
    Ok(Scalars { value, smallest_gram: gram, smallest_xs: lo, steps, geometry: geo, range: (lo, hi) })
}

/// Transport from infinity to x = 0 in d + 2 dim dimensions.
fn solve_system<T: Real, const L: usize>(plan: &Plan, geo: &[Geometry<T>], (lo, hi): (f64, f64), path: Path, dim: i64) -> Result<(Vec<Eps<T, L>>, usize), String> {
    let (ya, yb) = (hi * path.start, lo * path.end);
    let terms = T::BITS as usize + path.extra_terms;
    let mut val = start::<T, L>(plan, geo, T::from_f64(ya), terms, dim, &path.constants());
    let steps = (ya / yb).log2().ceil() as usize + path.extra_steps;
    let ys: Vec<f64> = (0..=steps).map(|i| if i == steps { yb } else { ya * (yb / ya).powf(i as f64 / steps as f64) }).collect();
    for w in ys.windows(2) { step(plan, geo, &mut val, T::from_f64(w[0]), T::from_f64(w[1]), terms, dim); }
    Ok((finish(plan, geo, &val, T::from_f64(yb), terms, dim, path.strict)?, steps))
}

/// Two dimensions more: ((N-3)/2 - j + e) J_N(j) = - x* J_N(j-1) - sum g_i J_{N-1,i}(j-1).
/// Also returns the size of the largest term per order.
fn raise<T: Real, const L: usize>(plan: &Plan, geo: &[Geometry<T>], value: &[[Eps<T, L>; SHIFTS]], id: usize, j: usize) -> (Eps<T, L>, [f64; L]) {
    let (node, g) = (&plan.nodes[id], &geo[id]);
    let n = node.lines.len();
    let size = |v: &Eps<T, L>| -> [f64; L] { std::array::from_fn(|o| v.0[o].abs_f64()) };
    if g.pair { let v = value[node.sub[0]][j - 1]; return (v, size(&v)); }
    let mut r = value[id][j - 1].scale(-g.xs);
    let mut top = size(&r);
    for (s, g) in node.sub.iter().zip(&g.g) {
        if g.is_zero() { continue; }
        let v = if n == 5 && j > 1 { value[*s][j - 1].mul_e() } else { value[*s][j - 1] }.scale(-*g);
        for (t, v) in top.iter_mut().zip(size(&v)) { *t = t.max(v); }
        r = r + v;
    }
    (if n == 5 && j == 1 { r } else { r.div_lin(T::ratio(n as i64 - 3 - 2 * j as i64, 2), T::one()) }, top)
}

/// Second determination of every integral: the system is solved once more directly in 6 - 2e dimensions and compared with
/// what the values in 4 - 2e dimensions give there. Returns the largest miss relative to the largest term of the relation.
pub fn dimension_miss<T: Real, const L: usize>(plan: &Plan, sc: &Scalars<T, L>, path: Path) -> Result<f64, String> {
    let (direct, _) = solve_system::<T, L>(plan, &sc.geometry, sc.range, path, 1)?;
    let mut worst = 0f64;
    for (id, node) in plan.nodes.iter().enumerate() {
        let (raised, top) = raise(plan, &sc.geometry, &sc.value, id, 1);
        let d = if node.lines.len() == 5 { direct[id].mul_e() } else { direct[id] };
        // Lower orders may vanish: they are measured against the size up to e^0.
        let mut size = (0..3).fold(0f64, |s, o| s.max(top[o]).max(d.0[o].abs_f64()));
        for o in 0..L - 1 {
            size = size.max(top[o]).max(d.0[o].abs_f64());
            let miss = (raised.0[o] - d.0[o]).abs_f64();
            if !miss.is_finite() { return Ok(f64::INFINITY); }
            if size > 0.0 { worst = worst.max(miss / size); }
        }
    }
    Ok(worst)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::num::Dd;

    /// Massless bubble Gamma(e) Gamma(1-e)^2 / Gamma(2-2e) (-s)^(-e) and the triangle with two light-like legs, J3 = Gamma(1+e) Gamma(-e)^2 / Gamma(1-2e) (-s)^(-1-e).
    #[test]
    fn closed_forms() {
        let mut plan = Plan::default();
        let bub = plan.add(&vec![(0, 3), (0, 28)]);
        let tri = plan.add(&vec![(0, 1), (0, 2), (0, 28)]);
        let top = plan.add(&vec![(1, 3), (1, 28)]);
        let mut inv = [Dd::ZERO; 32];
        let s = Dd::from_f64(7.3);
        for b in [3usize, 28] { inv[b] = s; }
        for path in [PATH_A, PATH_B] {
            let v = evaluate::<Dd, 5>(&plan, &inv, path).unwrap();
            let log = C::new(-s.ln(), Dd::pi());
            let l2 = log * log;
            let z2 = Dd::pi() * Dd::pi() / Dd::int(6);
            // e^(gamma e) Gamma(1+e) Gamma(1-e)^2/Gamma(1-2e) = 1 - z2/2 e^2 + O(e^3)
            let one = C::<Dd>::one();
            let b0 = one.scale(Dd::int(2)) + log;
            let b1 = one.scale(Dd::int(4)) + log.scale(Dd::int(2)) + l2.half_c() - C::real(z2.half());
            for (got, want) in [(v.value[bub][0].0[1], one), (v.value[bub][0].0[2], b0), (v.value[bub][0].0[3], b1)] { assert!((got - want).abs_f64() < 1e-28, "{got:?} {want:?}"); }
            let pre = C::real(-s.recip());
            for (i, want) in [one, log, l2.half_c() - C::real(z2.half())].into_iter().enumerate() { assert!((v.value[tri][0].0[i] - want * pre).abs_f64() < 1e-28, "{i} {:?}", v.value[tri][0].0[i]); }
            // Finite part of the bubble with two top lines: 2 + b ln((b-1)/(b+1)) + i pi b
            let b = (Dd::one() - Dd::int(4) / s).sqrt();
            let want = C::new(Dd::int(2) + b * ((Dd::one() - b) / (Dd::one() + b)).ln(), Dd::pi() * b);
            assert!((v.value[top][0].0[2] - want).abs_f64() < 1e-28, "{:?} {want:?}", v.value[top][0].0[2]);
        }
    }
}
