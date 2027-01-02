//! Exact tensor reduction of a one-loop integrand with one shifted (dressed) massless line.
//! Input : numerator polynomial in (k^2, k.p1..k.p4), lines, dressed line b, dimension d (exact rational).
//! Output: sum_{S,m} C[S][m] I_S(alpha + m), where I_S has the dressed line with power alpha + m and
//! every line of the subset S with unit power, P_i = m_i^2 - (k+r_i)^2 - i0, measure d^dk/(i pi^(d/2)).
use crate::dressed::numer::*;
use numerica::domains::rational::Rational;
use std::collections::BTreeMap;

pub struct Family {
    /// undressed lines in order; index into Graph.lines
    pub lines: Vec<usize>,
    /// y[i][j] for i,j over undressed lines then the dressed line (index n)
    pub y: Vec<Vec<Rational>>,
    /// rho_i . rho_j with rho_i = r_i - r_b (undressed lines)
    pub rr: Vec<Vec<Rational>>,
    /// p_a = sum_j pin[a][j] rho_j
    pub pin: Vec<Vec<Rational>>,
    pub rb: [Rational; 4],
}
impl Family {
    pub fn new(kin: &Kin, lines: &[Line], dressed: usize) -> Family {
        let idx: Vec<usize> = (0..lines.len()).filter(|&i| i != dressed).collect();
        let mut all = idx.clone();
        all.push(dressed);
        let rv = |i: usize| -> [Rational; 4] { std::array::from_fn(|a| q(lines[i].r[a])) };
        let diff = |i: usize, j: usize| -> [Rational; 4] { std::array::from_fn(|a| &rv(i)[a] - &rv(j)[a]) };
        let n = all.len();
        let mut y = vec![vec![q(0); n]; n];
        for a in 0..n {
            for b in 0..n {
                let d = diff(all[a], all[b]);
                y[a][b] = &q(lines[all[a]].m2 + lines[all[b]].m2) - &kin.dot(&d, &d);
            }
        }
        assert!(lines[dressed].m2 == 0, "the dressed line must be massless");
        let nn = idx.len();
        let rho: Vec<[Rational; 4]> = idx.iter().map(|&i| diff(i, dressed)).collect();
        let mut rr = vec![vec![q(0); nn]; nn];
        for a in 0..nn {
            for b in 0..nn {
                rr[a][b] = kin.dot(&rho[a], &rho[b]);
            }
        }
        // rho_j = sum_a R[j][a] p_a  =>  p_a = sum_j (R^-1)[a][j] rho_j
        let pin = if nn == 4 { inverse(&rho.iter().map(|r| r.to_vec()).collect::<Vec<_>>()) } else { vec![] };
        Family { lines: idx, y, rr, pin, rb: rv(dressed) }
    }
    pub fn n(&self) -> usize {
        self.lines.len()
    }
    /// scaleless subsets at eta = 0: no undressed line, or a single massless line light-like separated from b
    pub fn scaleless(&self, s: u8) -> bool {
        let n = self.n();
        let m: Vec<usize> = (0..n).filter(|i| s >> i & 1 == 1).collect();
        // all entries of the Cayley matrix vanish
        m.iter().all(|&i| self.y[i][n].is_zero() && m.iter().all(|&j| self.y[i][j].is_zero()))
    }
    /// rewrite a polynomial in (k^2, k.p) as polynomial in (P_b, v_1..v_4), v_j = q.rho_j, q = k + r_b
    pub fn to_q(&self, kin: &Kin, num: &Poly) -> Poly {
        // q.p_a = sum_j pin[a][j] v_j ; k.p_a = q.p_a - rb.p_a ; k^2 = -P_b - 2 q.rb + rb^2
        let mut sub: Vec<Poly> = vec![];
        let qp = |a: usize| -> Poly {
            let mut p = Poly::default();
            for j in 0..4 {
                let mut m = [0u8; 5];
                m[j + 1] = 1;
                p.add_term(m, self.pin[a][j].clone());
            }
            p
        };
        let mut k2 = Poly::default();
        k2.add_term([1, 0, 0, 0, 0], q(-1));
        for a in 0..4 {
            k2.add(&qp(a).scale(&(&q(-2) * &self.rb[a])));
        }
        k2.add_term([0; 5], kin.dot(&self.rb, &self.rb));
        sub.push(k2);
        for a in 0..4 {
            let mut p = qp(a);
            let e: [Rational; 4] = std::array::from_fn(|i| q((i == a) as i64));
            p.add_term([0; 5], kin.dot(&self.rb, &e).neg());
            sub.push(p);
        }
        let mut out = Poly::default();
        for (m, c) in &num.0 {
            let mut t = Poly::c(c.clone());
            for i in 0..5 {
                for _ in 0..m[i] {
                    t = t.mul(&sub[i]);
                }
            }
            out.add(&t);
        }
        out
    }
    /// full reduction of num / (P_b^alpha prod_{i in s0} P_i). `num` is a polynomial in (P_b, v)
    pub fn reduce(&self, num: &Poly, d: &Rational, s0: u8) -> BTreeMap<(u8, i32), Rational> {
        assert!(self.n() == 4);
        type Key = (u32, u8, i32, [u8; 4]); // degree, subset, shift, exponents
        let mut work: BTreeMap<Key, Rational> = BTreeMap::new();
        let mut out: BTreeMap<(u8, i32), Rational> = BTreeMap::new();
        fn push(w: &mut BTreeMap<Key, Rational>, s: u8, m: i32, n: [u8; 4], c: Rational) {
            if c.is_zero() {
                return;
            }
            let deg = n.iter().map(|&x| x as u32).sum();
            let e = w.entry((deg, s, m, n)).or_insert_with(|| q(0));
            *e += &c;
        }
        for (m, c) in &num.0 {
            push(&mut work, s0, -(m[0] as i32), [m[1], m[2], m[3], m[4]], c.clone());
        }
        let half = Rational::from((1, 2));
        while let Some((key, c)) = work.pop_last() {
            oneloop_live::stop::check();
            let (deg, s, sh, n) = key;
            if c.is_zero() || self.scaleless(s) {
                continue;
            }
            if deg == 0 {
                let e = out.entry((s, sh)).or_insert_with(|| q(0));
                *e += &c;
                continue;
            }
            if let Some(j) = (0..4).find(|&j| s >> j & 1 == 1 && n[j] > 0) {
                // v_j = (Y_jb + P_b - P_j)/2
                let mut n2 = n;
                n2[j] -= 1;
                let h = &c * &half;
                push(&mut work, s, sh, n2, &h * &self.y[j][4]);
                push(&mut work, s, sh - 1, n2, h.clone());
                push(&mut work, s & !(1 << j), sh, n2, h.neg());
                continue;
            }
            // all remaining factors belong to lines outside S: parallel / transverse split
            let ins: Vec<usize> = (0..4).filter(|j| s >> j & 1 == 1).collect();
            let ns = ins.len();
            let gr: Vec<Vec<Rational>> = ins.iter().map(|&i| ins.iter().map(|&j| self.rr[i][j].clone()).collect()).collect();
            let gi = inverse(&gr);
            let mut fac: Vec<usize> = vec![];
            for j in 0..4 {
                for _ in 0..n[j] {
                    fac.push(j);
                }
            }
            let lam = |j: usize| -> Vec<Rational> {
                (0..ns)
                    .map(|a| {
                        let mut x = q(0);
                        for b in 0..ns {
                            x += &(&gi[a][b] * &self.rr[ins[b]][j]);
                        }
                        x
                    })
                    .collect()
            };
            let lams: Vec<Vec<Rational>> = (0..4).map(lam).collect();
            let perp = |i: usize, j: usize| -> Rational {
                let mut x = self.rr[i][j].clone();
                for a in 0..ns {
                    x = &x - &(&lams[i][a] * &self.rr[ins[a]][j]);
                }
                x
            };
            // parallel part of v_j as polynomial
            let par = |j: usize| -> Poly {
                let mut p = Poly::default();
                for a in 0..ns {
                    let mut m = [0u8; 5];
                    m[ins[a] + 1] = 1;
                    p.add_term(m, lams[j][a].clone());
                }
                p
            };
            // q_perp^2 = -P_b - sum gi v v
            let mut qp2 = Poly::default();
            qp2.add_term([1, 0, 0, 0, 0], q(-1));
            for a in 0..ns {
                for b in 0..ns {
                    let mut m = [0u8; 5];
                    m[ins[a] + 1] += 1;
                    m[ins[b] + 1] += 1;
                    qp2.add_term(m, gi[a][b].neg());
                }
            }
            let dd = d - &q(ns as i64);
            let nf = fac.len();
            let mut tot = Poly::default();
            for mask in 0u32..(1 << nf) {
                let np = mask.count_ones() as usize;
                if np % 2 == 1 {
                    continue;
                }
                let tr: Vec<usize> = (0..nf).filter(|i| mask >> i & 1 == 1).map(|i| fac[i]).collect();
                let mut w = pair_sum(&tr, &perp);
                let mut den = q(1);
                for l in 0..np / 2 {
                    den = &den * &(&dd + &q(2 * l as i64));
                }
                w = &w / &den;
                if w.is_zero() {
                    continue;
                }
                let mut p = Poly::c(w);
                for _ in 0..np / 2 {
                    p = p.mul(&qp2);
                }
                for i in 0..nf {
                    if mask >> i & 1 == 0 {
                        p = p.mul(&par(fac[i]));
                    }
                }
                tot.add(&p);
            }
            for (m, x) in &tot.0 {
                push(&mut work, s, sh - m[0] as i32, [m[1], m[2], m[3], m[4]], &c * x);
            }
        }
        out.retain(|_, v| !v.is_zero());
        out
    }
}
fn pair_sum(v: &[usize], w: &dyn Fn(usize, usize) -> Rational) -> Rational {
    if v.is_empty() {
        return q(1);
    }
    let mut s = q(0);
    for k in 1..v.len() {
        let rest: Vec<usize> = v.iter().enumerate().filter(|(i, _)| *i != 0 && *i != k).map(|(_, x)| *x).collect();
        s += &(&w(v[0], v[k]) * &pair_sum(&rest, w));
    }
    s
}
