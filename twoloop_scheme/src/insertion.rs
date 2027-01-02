//! Derivative of the scalar integrals with respect to the mass of the top lines at fixed e and fixed outer momenta.
//!
//! m dJ_N(d)/dm = -2 sum_{i top} J_N(d-2)[x_i], and y_i = J_N(d-2)[x_i] solves
//!     sum_j S_ij y_j = J_{N-1,i}(d-2) + (N - 3 - 2j + 2e) J_N(d),   sum_i y_i = J_N(d-2),   d = 4 + 2j - 2e.
//! The bordered system is solved without the second term, which comes out as a multiplier and is a check.
//! The integrals in lower dimensions follow from those in 4 - 2e by the same recursion that raises the dimension.
use oneloop_live::num::{solve, Eps, Real};
use oneloop_live::scalars::{Plan, Scalars, SHIFTS};
use crate::dual::Du;
use std::collections::HashMap;

pub struct Lower<'a, T, const L: usize> { plan: &'a Plan, sc: &'a Scalars<T, L>, memo: HashMap<(usize, i64), Eps<T, L>> }
impl<'a, T: Real, const L: usize> Lower<'a, T, L> {
    pub fn new(plan: &'a Plan, sc: &'a Scalars<T, L>) -> Self { Lower { plan, sc, memo: HashMap::new() } }
    /// J in d + 2j dimensions, j <= 0; for j > 0 the stored value (five lines: times e).
    pub fn get(&mut self, id: usize, j: i64) -> Eps<T, L> {
        if j >= 0 { return self.sc.value[id][j as usize]; }
        if let Some(v) = self.memo.get(&(id, j)) { return *v; }
        let (node, g) = (&self.plan.nodes[id], &self.sc.geometry[id]);
        let n = node.lines.len() as i64;
        let r = if g.pair { self.get(node.sub[0], j - 1) }
        else if n == 1 && node.lines[0].0 == 0 { Eps::ZERO }
        else if g.xs.is_zero() {
            // ((n-3)/2 - j + e) J(j) = - sum g_i J_sub(j-1)
            let s = self.source(id, j - 1);
            (-s).div_lin(T::ratio(n - 3 - 2 * j, 2), T::one())
        } else {
            // J(j) = -[((n-3)/2 - j - 1 + e) J(j+1) + sum g_i J_sub(j)] / x*
            let up = self.get(id, j + 1).lin(T::ratio(n - 3 - 2 * (j + 1), 2), T::one());
            (up + self.source(id, j)).scale(-g.xs.recip())
        };
        self.memo.insert((id, j), r);
        r
    }
    fn source(&mut self, id: usize, j: i64) -> Eps<T, L> {
        let mut s = Eps::ZERO;
        let (plan, sc) = (self.plan, self.sc);
        for (k, g) in plan.nodes[id].sub.iter().zip(&sc.geometry[id].g) { if !g.is_zero() { let v = self.get(*k, j); s.add_scaled(&v, *g); } }
        s
    }
}

/// Values with derivatives; also the largest relative miss of the multiplier, orders up to e^`last`.
pub fn dual_scalars<T: Real, const L: usize>(plan: &Plan, inv: &[T; 32], sc: &Scalars<T, L>, last: i64) -> (Scalars<Du<T>, L>, f64) {
    let mut low = Lower::new(plan, sc);
    let mut miss = 0f64;
    let mut value = vec![[Eps::<Du<T>, L>::ZERO; SHIFTS]; plan.nodes.len()];
    for (id, node) in plan.nodes.iter().enumerate() {
        let n = node.lines.len();
        let g = &sc.geometry[id];
        // Inverse of the bordered matrix.
        let inverse = if g.pair || n == 1 { None } else {
            let mass = |i: usize| { let m = T::line_mass(node.lines[i].0); m * m };
            let between = |i: usize, j: usize| (i..j).fold(0u8, |s, l| s | node.lines[l].1);
            let mut a = vec![vec![T::ZERO; n + 1]; n + 1];
            for i in 0..n { a[i][n] = T::one(); a[n][i] = T::one(); for k in 0..n { a[i][k] = mass(i) + mass(k) - if i == k { T::ZERO } else { inv[between(i.min(k), i.max(k)) as usize] }; } }
            let unit: Vec<Vec<T>> = (0..=n).map(|r| (0..=n).map(|c| if r == c { T::one() } else { T::ZERO }).collect()).collect();
            Some(solve(&a, &unit).expect("singular Gram determinant").0)
        };
        for j in 0..SHIFTS {
            let ji = j as i64;
            let v = sc.value[id][j];
            let five = n == 5 && j > 0;
            let mut d = Eps::<T, L>::ZERO;
            if node.lines.iter().any(|l| l.0 == 1) {
                // The whole system times e for five lines in higher dimensions.
                let own = { let x = low.get(id, ji - 1); if five && j == 1 { x.mul_e() } else { x } };
                if g.pair || n == 1 { d = own.scale(T::int(-2)); } else {
                    let rhs: Vec<Eps<T, L>> = (0..=n).map(|i| if i == n { own } else { let x = low.get(node.sub[i], ji - 1); if five { x.mul_e() } else { x } }).collect();
                    let a = inverse.as_ref().unwrap();
                    let y: Vec<Eps<T, L>> = (0..=n).map(|r| { let mut s = Eps::ZERO; for c in 0..=n { if !a[c][r].is_zero() { s.add_scaled(&rhs[c], a[c][r]); } } s }).collect();
                    // S y + nu = J_sub, so nu = -(N - 3 - 2j + 2e) J.
                    let want = v.lin(T::int(n as i64 - 3 - 2 * ji), T::int(2));
                    let size = y.iter().chain([&want]).flat_map(|x| x.0[..(last + 3) as usize].iter()).map(|c| c.abs_f64()).fold(0.0, f64::max);
                    for o in 0..(last + 3) as usize { miss = miss.max((y[n].0[o] + want.0[o]).abs_f64() / size); }
                    for i in 0..n { if node.lines[i].0 == 1 { d.add_scaled(&y[i], T::int(-2)); } }
                }
            }
            for o in 0..L {
                value[id][j].0[o].re = Du { v: v.0[o].re, d: d.0[o].re };
                value[id][j].0[o].im = Du { v: v.0[o].im, d: d.0[o].im };
            }
        }
    }
    (Scalars { value, smallest_gram: sc.smallest_gram, smallest_xs: sc.smallest_xs, steps: sc.steps, geometry: vec![], range: sc.range }, miss)
}
