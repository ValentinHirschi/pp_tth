//! Exact reduction for families of five lines D_i = (k-r_i)^2 - m_i^2 with four independent shifts. Lines may be auxiliary (numerator only).
//! Vectors are given by contravariant components in an orthogonal rational basis with squares sq[0..4].
use crate::lower_float::exact::*;
use std::collections::BTreeMap;

pub type V = [Q; 4];
pub fn vdot(sq: &V, a: &V, b: &V) -> Q { let mut s = Q::zero(); for i in 0..4 { let t = &(&a[i] * &b[i]) * &sq[i]; s += &t; } s }
pub fn vlin(a: &V, x: i64, b: &V, y: i64) -> V { std::array::from_fn(|i| { let t = &b[i] * &qi(y); &(&a[i] * &qi(x)) + &t }) }
#[derive(Clone, Debug)]
pub struct Ln { pub name: char, pub r: V, pub m2: Q }
pub type Co = BTreeMap<u8, Es>;

pub struct Fam { pub sq: V, pub l: Vec<Ln>, pub kap: Vec<Rp>, pub mu2: Rp, red: BTreeMap<(u8, [u8; 5]), Vec<([u8; 5], Es)>>, zero: Vec<u8> }

impl Fam {
    /// first line must have r = 0
    pub fn new(sq: &V, l: Vec<Ln>) -> Self {
        assert!(l.len() == 5 && l[0].r.iter().all(|x| x.is_zero()));
        let k2 = Rp::var(0).add(&Rp::cst(l[0].m2.clone()));
        // k.r_i = (k^2 + r_i^2 - m_i^2 - D_i)/2 ; covariant components from the matrix of shifts
        let kr: Vec<Rp> = (1..5).map(|i| { let c = &vdot(sq, &l[i].r, &l[i].r) - &l[i].m2; k2.clone().add(&Rp::cst(c)).add(&Rp::var(i).scale(&qi(-1))).scale(&q(1, 2)) }).collect();
        let m: Vec<Vec<Q>> = (1..5).map(|i| (0..4).map(|a| &l[i].r[a] * &sq[a]).collect()).collect(); // k.r_i = sum_a m_ia kappa_a
        let mi = inverse(&m);
        let mut kap: Vec<Rp> = (0..4).map(|a| { let mut p = Rp::default(); for i in 0..4 { p = p.add(&kr[i].scale(&mi[a][i])); } p }).collect();
        let mut mu2 = k2.scale(&qi(-1)); for a in 0..4 { mu2 = mu2.add(&kap[a].mul(&kap[a]).scale(&sq[a])); }
        kap.push(Rp::default());
        let mut f = Fam { sq: sq.clone(), l, kap, mu2, red: BTreeMap::new(), zero: vec![] };
        for mask in 1u8..32 { let ix: Vec<usize> = (0..5).filter(|i| mask >> i & 1 == 1).collect();
            if ix.iter().all(|&i| f.l[i].m2.is_zero()) && ix.iter().all(|&i| ix.iter().all(|&j| { let d = vlin(&f.l[i].r, 1, &f.l[j].r, -1); vdot(sq, &d, &d).is_zero() })) { f.zero.push(mask); } }
        f
    }
    pub fn scaleless(&self, mask: u8) -> bool { self.zero.contains(&mask) }
    /// polynomial in kappa_0..3 (variables 0..3) and kappa_4 (extra-dimensional length, even powers) -> polynomial in D_0..D_4
    pub fn to_d(&self, p: &Rp) -> Rp {
        let mut pw: Vec<Vec<Rp>> = (0..5).map(|_| vec![Rp::cst(qi(1))]).collect(); let mut out = Rp::default();
        for (m, c) in &p.0 {
            assert!(m[4] % 2 == 0 && m[5] == 0, "odd extra-dimensional power");
            let mut t = Rp::cst(c.clone());
            for i in 0..5 { let n = if i == 4 { m[4] / 2 } else { m[i] } as usize; let b = if i == 4 { &self.mu2 } else { &self.kap[i] };
                while pw[i].len() <= n { let x = pw[i].last().unwrap().mul(b); pw[i].push(x); } if n > 0 { t = t.mul(&pw[i][n]); } }
            out = out.add(&t);
        }
        out
    }
    /// monomial in lines outside L on the integral L -> polynomial in the lines of L
    fn outside(&mut self, mask: u8, mono: [u8; 5]) -> Vec<([u8; 5], Es)> {
        if let Some(r) = self.red.get(&(mask, mono)) { return r.clone(); }
        let l: Vec<usize> = (0..5).filter(|i| mask >> i & 1 == 1).collect(); let outs: Vec<usize> = (0..5).filter(|i| mask >> i & 1 == 0).collect();
        let a = l[0]; let sq = self.sq.clone(); let la = self.l[a].clone(); let dperp = 4 - (l.len() as i64 - 1);
        // k' = k - r_a, q_b = r_b - r_a: D_b = k'^2 - 2 k'.q_b + q_b^2 - m_b^2, D_a = k'^2 - m_a^2
        let qs: Vec<V> = l[1..].iter().map(|&b| vlin(&self.l[b].r, 1, &la.r, -1)).collect();
        let g: Vec<Vec<Q>> = qs.iter().map(|x| qs.iter().map(|y| vdot(&sq, x, y)).collect()).collect(); let gi = if qs.is_empty() { vec![] } else { inverse(&g) };
        let kq: Vec<Rp> = l[1..].iter().enumerate().map(|(i, &b)| { let c = &(&la.m2 - &self.l[b].m2) + &g[i][i]; Rp::var(a).add(&Rp::var(b).scale(&qi(-1))).add(&Rp::cst(c)).scale(&q(1, 2)) }).collect();
        let mut kp = Rp::var(a).add(&Rp::cst(la.m2.clone()));
        for i in 0..qs.len() { for j in 0..qs.len() { kp = kp.add(&kq[i].mul(&kq[j]).scale(&(&gi[i][j] * &qi(-1)))); } }
        let mut ws: Vec<V> = vec![]; let mut sub: Vec<Rp> = vec![];
        for &j in &outs {
            let qj = vlin(&self.l[j].r, 1, &la.r, -1); let pq: Vec<Q> = qs.iter().map(|x| vdot(&sq, x, &qj)).collect(); let mut w = qj.clone();
            let mut p = Rp::var(a).add(&Rp::cst(&(&la.m2 + &vdot(&sq, &qj, &qj)) - &self.l[j].m2));
            for i in 0..qs.len() { let mut b = Q::zero(); for k in 0..qs.len() { let t = &gi[i][k] * &pq[k]; b += &t; } for c in 0..4 { let t = &qs[i][c] * &b; w[c] -= &t; } p = p.add(&kq[i].scale(&(&b * &qi(-2)))); }
            p = p.add(&Rp::var(j).scale(&qi(-2))); sub.push(p); ws.push(w); // slot j now means k'.w_j
        }
        let gw: Vec<Vec<Q>> = ws.iter().map(|x| ws.iter().map(|y| vdot(&sq, x, y)).collect()).collect();
        let mut t = Rp::cst(qi(1)); for (oi, &j) in outs.iter().enumerate() { if mono[j] > 0 { t = t.mul(&sub[oi].pow(mono[j])); } }
        let mut out = Poly::default(); let mut kpow = vec![Rp::cst(qi(1))];
        for (m, c) in &t.0 {
            let mut n: Vec<u8> = outs.iter().map(|&j| m[j]).collect(); let tot: u8 = n.iter().sum(); if tot % 2 == 1 { continue; } let h = (tot / 2) as usize;
            let w = wick(&mut n, &gw); if w.is_zero() { continue; }
            let mut f = Es::cst(&w * c); for i in 0..h { f = f.divlin(&qi(dperp + 2 * i as i64), &qi(-2)); }
            while kpow.len() <= h { let x = kpow.last().unwrap().mul(&kp); kpow.push(x); }
            for (mk, x) in &kpow[h].0 { let mut mm = *mk; for &i in &l { mm[i] += m[i]; } out.add_term(mm, &f.scale(x)); }
        }
        let r: Vec<([u8; 5], Es)> = out.0.into_iter().map(|(m, c)| ([m[0], m[1], m[2], m[3], m[4]], c)).collect();
        self.red.insert((mask, mono), r.clone()); r
    }
    /// numerator (polynomial in D_0..D_4) over the lines of `top` -> coefficients of the scalar integrals
    pub fn cancel(&mut self, top: u8, p: &Poly) -> Co {
        let mut st: Vec<Poly> = vec![Poly::default(); 32]; st[top as usize] = p.clone(); let mut out = Co::new();
        let mut order: Vec<u8> = (1..32u8).filter(|m| m & top == *m).collect(); order.sort_by_key(|m| std::cmp::Reverse(m.count_ones()));
        for mask in order {
            let cur = std::mem::take(&mut st[mask as usize]); if self.scaleless(mask) || cur.0.is_empty() { continue; }
            let mut ins = Poly::default();
            for (m, c) in &cur.0 {
                if (0..5).any(|i| mask >> i & 1 == 1 && m[i] > 0) { ins.add_term(*m, c); continue; }
                for (mm, x) in self.outside(mask, [m[0], m[1], m[2], m[3], m[4]]) { ins.add_term([mm[0], mm[1], mm[2], mm[3], mm[4], 0], &x.mul(c)); }
            }
            for (m, c) in &ins.0 {
                match (0..5).find(|&i| mask >> i & 1 == 1 && m[i] > 0) {
                    None => { assert!(m.iter().all(|&x| x == 0)); out.entry(mask).or_insert_with(Es::zero).add(c); }
                    Some(i) => { let nm = mask & !(1 << i); if nm != 0 { let mut mm = *m; mm[i] -= 1; st[nm as usize].add_term(mm, c); } }
                }
            }
        }
        out.retain(|_, c| !c.is_zero()); out
    }
    pub fn mask(&self, s: &str) -> u8 { s.chars().map(|c| 1u8 << self.l.iter().position(|x| x.name == c).unwrap()).sum() }
}
