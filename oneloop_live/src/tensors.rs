//! Tensor integrals as numbers.
//!
//! For lines D_a = (k + r_a)^2 - m_a^2 the loop momentum splits into a part along the differences q_i = r_i - r_0,
//! which cancels lines, and a part orthogonal to them, which raises the dimension:
//!     k = -r_0 + sum_i v_i (D_i - D_0 + f_i)/2 + k_perp,   v_i . q_j = delta_ij,
//!     < k_perp^mu k^a k^b ... >_d = -1/2 ( g_perp^{mu a} < k^b ... >_{d+2} + ... ).
//! Only the inverse Gram matrix of the q_i appears.
use crate::kinematics::{mdot, Event};
use crate::num::{solve, Eps, Real};
use crate::poly::{tables, COUNT4, COUNT5};
use crate::scalars::{Plan, Scalars, Set, Topology, ALL, SHIFTS};
use std::collections::HashMap;

/// Loop lines with their momentum offsets (sets of legs), ordered along the loop.
pub type Lines = Vec<(Set, u8)>;

#[derive(Clone, Debug)]
pub struct Routed { pub lines: Lines, pub node: usize, pub sub: Vec<usize>, pub rank: usize }

#[derive(Clone, Debug, Default)]
pub struct TensorPlan { pub scalars: Plan, pub routed: Vec<Routed>, index: HashMap<Lines, usize> }

impl TensorPlan {
    /// A second list of tensors that uses the same scalar integrals.
    pub fn sharing(&self) -> TensorPlan { TensorPlan { scalars: self.scalars.clone(), ..Default::default() } }

    pub fn add(&mut self, lines: &Lines, rank: usize) -> usize {
        let id = match self.index.get(lines) {
            Some(&i) => i,
            None => {
                let n = lines.len();
                let topo: Topology = (0..n).map(|i| (lines[i].1, if i + 1 < n { lines[i + 1].0 ^ lines[i].0 } else { ALL ^ lines[i].0 ^ lines[0].0 })).collect();
                let node = self.scalars.add(&topo);
                self.routed.push(Routed { lines: lines.clone(), node, sub: vec![], rank: 0 });
                self.index.insert(lines.clone(), self.routed.len() - 1);
                self.routed.len() - 1
            }
        };
        if rank > self.routed[id].rank && lines.len() > 1 {
            self.routed[id].rank = rank;
            let sub = (0..lines.len()).map(|i| { let mut l = lines.clone(); l.remove(i); self.add(&l, rank - 1) }).collect();
            self.routed[id].sub = sub;
        }
        self.routed[id].rank = self.routed[id].rank.max(rank);
        id
    }
}

/// moments[j][monomial] in d + 2j dimensions; for five lines and j > 0 multiplied by e.
pub type Moments<T, const L: usize> = Vec<Vec<Eps<T, L>>>;

/// Integral of a product of two equal lines at light-like distance: k = -r_0 - x q + l.
fn light_like_pair<T: Real, const L: usize>(r0: &[T; 4], q: &[T; 4], val: &[Eps<T, L>; SHIFTS], rank: usize) -> Moments<T, L> {
    let t = tables();
    // table[j][s][monomial], s = power of x still to be integrated
    let mut tab: Vec<Vec<Vec<Eps<T, L>>>> = vec![vec![]; rank / 2 + 1];
    for j in (0..=rank / 2).rev() {
        let top = rank - 2 * j;
        for s in 0..=top { let mut v = vec![Eps::ZERO; COUNT4[top - s]]; v[0] = val[j].scale(T::ratio(1, s as i64 + 1)); tab[j].push(v); }
        for d in 1..=top {
            for m in COUNT4[d - 1]..COUNT4[d] {
                let e = t.exp4[m];
                let mu = (0..4).find(|&v| e[v] > 0).unwrap();
                let b = t.down4[m][mu] as usize;
                for s in 0..=top - d {
                    let mut r = tab[j][s][b].scale(-r0[mu]);
                    r.add_scaled(&tab[j][s + 1][b], -q[mu]);
                    // diagonal metric
                    let left = t.exp4[b][mu] as i64;
                    if left > 0 { let g = if mu == 0 { -left } else { left }; let c = t.down4[b][mu] as usize; let v = tab[j + 1][s][c]; r.add_scaled(&v, T::ratio(g, 2)); }
                    tab[j][s][m] = r;
                }
            }
        }
    }
    tab.into_iter().map(|mut v| v.swap_remove(0)).collect()
}

/// `last`: use the last line instead of the first as reference.
pub fn moments<T: Real, const L: usize>(plan: &TensorPlan, ev: &Event<T>, sc: &Scalars<T, L>, last: bool) -> Result<Vec<Moments<T, L>>, String> {
    let t = tables();
    let mut order: Vec<usize> = (0..plan.routed.len()).collect();
    order.sort_by_key(|&i| plan.routed[i].lines.len());
    let mut all: Vec<Moments<T, L>> = vec![vec![]; plan.routed.len()];
    for id in order {
        let r = &plan.routed[id];
        let n = r.lines.len();
        let val = &sc.value[r.node];
        let base = if last { n - 1 } else { 0 };
        let r0 = ev.sum[r.lines[base].0 as usize];
        let others: Vec<usize> = (0..n).filter(|&i| i != base).collect();
        let q: Vec<[T; 4]> = others.iter().map(|&i| { let a = ev.sum[r.lines[i].0 as usize]; std::array::from_fn(|m| a[m] - r0[m]) }).collect();
        let q2 = |i: usize| ev.square[(r.lines[i].0 ^ r.lines[base].0) as usize];
        if n == 2 && r.lines[0].1 == r.lines[1].1 && q2(others[0]).is_zero() {
            all[id] = light_like_pair(&r0, &q[0], val, r.rank);
            continue;
        }
        // Dual vectors, coefficients of the constant term and of the cancelled lines.
        let mut c0: [T; 4] = std::array::from_fn(|m| -r0[m]);
        let mut pin: Vec<[T; 4]> = vec![[T::ZERO; 4]; n];
        let mut perp = [[T::ZERO; 4]; 4];
        for m in 0..4 { perp[m][m] = if m == 0 { T::one() } else { -T::one() }; }
        if n > 1 && r.rank > 0 {
            let gram: Vec<Vec<T>> = q.iter().enumerate().map(|(a, x)| q.iter().enumerate().map(|(b, y)| if a == b { q2(others[a]) } else { mdot(x, y) }).collect()).collect();
            let rhs: Vec<Vec<T>> = (0..4).map(|m| q.iter().map(|x| x[m]).collect()).collect();
            let (v, _) = solve(&gram, &rhs).ok_or("singular Gram determinant in the tensor reduction")?;
            let sq = |m: u8| { let x = T::line_mass(m); x * x };
            let m0 = sq(r.lines[base].1);
            for (a, &i) in others.iter().enumerate() {
                let f = sq(r.lines[i].1) - m0 - q2(i);
                for m in 0..4 {
                    let h = v[m][a].half();
                    c0[m] += h * f;
                    pin[i][m] += h;
                    pin[base][m] -= h;
                    for w in 0..4 { perp[m][w] -= v[m][a] * q[a][w]; }
                }
            }
        }
        if n == 5 { perp = [[T::ZERO; 4]; 4]; }
        let shifts = r.rank / 2;
        let mut mom: Moments<T, L> = vec![vec![]; shifts + 1];
        for j in (0..=shifts).rev() {
            let top = r.rank - 2 * j;
            let mut v: Vec<Eps<T, L>> = vec![Eps::ZERO; COUNT4[top]];
            v[0] = if n % 2 == 0 { val[j] } else { -val[j] };
            for d in 1..=top {
                for m in COUNT4[d - 1]..COUNT4[d] {
                    let e = t.exp4[m];
                    let mu = (0..4).find(|&x| e[x] > 0).unwrap();
                    let b = t.down4[m][mu] as usize;
                    let mut s = v[b].scale(c0[mu]);
                    if n > 1 {
                        for (i, p) in pin.iter().enumerate() {
                            let w = &all[r.sub[i]][j][b];
                            if n == 5 && j > 0 { s.add_scaled(&w.mul_e(), p[mu]); } else { s.add_scaled(w, p[mu]); }
                        }
                    }
                    if n < 5 {
                        for nu in 0..4 {
                            let k = t.exp4[b][nu] as i64;
                            if k > 0 && !perp[mu][nu].is_zero() { s.add_scaled(&mom[j + 1][t.down4[b][nu] as usize], perp[mu][nu] * T::ratio(-k, 2)); }
                        }
                    }
                    v[m] = s;
                }
            }
            mom[j] = v;
        }
        all[id] = mom;
    }
    Ok(all)
}

/// Integrals of the monomials in k0..k3, mu. mu^2 -> -e in d+2, mu^4 -> e (e-1) in d+4.
pub fn weights<T: Real, const L: usize>(mom: &Moments<T, L>, lines: usize, rank: usize) -> Vec<Eps<T, L>> {
    let t = tables();
    let one = T::one();
    (0..COUNT5[rank]).map(|i| match t.split[i] {
        None => Eps::ZERO,
        Some((0, k)) => mom[0][k as usize],
        Some((1, k)) => { let v = mom[1][k as usize]; if lines == 5 { -v } else { -v.mul_e() } }
        Some((2, k)) => { let v = mom[2][k as usize].lin(-one, one); if lines == 5 { v } else { v.mul_e() } }
        Some(_) => unreachable!("rank above five"),
    }).collect()
}
