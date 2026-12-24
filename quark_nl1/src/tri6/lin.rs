//! small dense linear algebra and interpolatory rules on power classes
use crate::tri6::fpx::*;
pub fn solve<const N: usize>(mut a: Vec<Vec<Fp<N>>>, mut b: Vec<Fp<N>>) -> Vec<Fp<N>> {
    let n = b.len();
    for c in 0..n {
        let p = (c..n).max_by(|&x, &y| a[x][c].log2().partial_cmp(&a[y][c].log2()).unwrap()).unwrap(); a.swap(c, p); b.swap(c, p);
        let iv = a[c][c].recip();
        for r in c + 1..n { if a[r][c].is_zero() { continue; } let f = a[r][c] * iv; for k in c + 1..n { let t = a[c][k] * f; a[r][k] -= t; } let t = b[c] * f; b[r] -= t; a[r][c] = Fp::ZERO; }
    }
    for c in (0..n).rev() { let mut s = b[c]; for k in c + 1..n { s -= a[c][k] * b[k]; } b[c] = s.div(&a[c][c]); }
    b
}
/// inverse and determinant (real)
pub fn inv_det<const N: usize>(a: &[Vec<Fp<N>>]) -> (Vec<Vec<Fp<N>>>, Fp<N>) {
    let n = a.len(); let mut m: Vec<Vec<Fp<N>>> = a.iter().enumerate().map(|(i, r)| { let mut r = r.clone(); for j in 0..n { r.push(if i == j { Fp::one() } else { Fp::ZERO }); } r }).collect(); let mut det = Fp::one();
    for c in 0..n {
        let p = (c..n).max_by(|&x, &y| m[x][c].log2().partial_cmp(&m[y][c].log2()).unwrap()).unwrap(); if p != c { m.swap(c, p); det = -det; }
        det = det * m[c][c]; let iv = m[c][c].recip(); for k in 0..2 * n { m[c][k] = m[c][k] * iv; }
        for r in 0..n { if r == c || m[r][c].is_zero() { continue; } let f = m[r][c]; for k in 0..2 * n { let t = m[c][k] * f; m[r][k] -= t; } }
    }
    (m.into_iter().map(|r| r[n..].to_vec()).collect(), det)
}
/// adjugate and determinant for singular matrices as well (cofactors)
pub fn adj_det<const N: usize>(a: &[Vec<Fp<N>>]) -> (Vec<Vec<Fp<N>>>, Fp<N>) {
    fn det<const N: usize>(a: &[Vec<Fp<N>>], rows: &[usize], cols: &[usize]) -> Fp<N> {
        if rows.is_empty() { return Fp::one(); } let mut s = Fp::ZERO; let r = &rows[1..];
        for (j, &c) in cols.iter().enumerate() { let x = a[rows[0]][c]; if x.is_zero() { continue; } let cc: Vec<usize> = cols.iter().filter(|&&k| k != c).cloned().collect(); let t = x * det(a, r, &cc); if j % 2 == 0 { s += t } else { s -= t } } s }
    let n = a.len(); let all: Vec<usize> = (0..n).collect(); let mut m = vec![vec![Fp::ZERO; n]; n];
    for i in 0..n { for j in 0..n { let r: Vec<usize> = all.iter().filter(|&&k| k != j).cloned().collect(); let c: Vec<usize> = all.iter().filter(|&&k| k != i).cloned().collect(); let t = det(a, &r, &c); m[i][j] = if (i + j) % 2 == 0 { t } else { -t }; } }
    (m, det(a, &all, &all))
}
/// Gauss-Legendre on [0,1]
pub fn gauss<const N: usize>(n: usize) -> Vec<(Fp<N>, Fp<N>)> {
    (0..n).map(|i| { let mut x = Fp::<N>::from_f64((std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos()); let mut dp = Fp::one();
        for _ in 0..8 { let (mut p0, mut p1) = (Fp::one(), x); for k in 2..=n { let t = (x * p1).mul_u64(2 * k as u64 - 1) - p0.mul_u64(k as u64 - 1); p0 = p1; p1 = t.div_u64(k as u64); }
            dp = (x * p1 - p0).mul_u64(n as u64).div(&(x * x - Fp::one())); x -= p1.div(&dp); }
        let w = Fp::from_i64(1).div(&((Fp::one() - x * x) * dp * dp)); ((Fp::one() + x).mul_2exp(-1), w) }).collect()
}
/// determinant only, by expansion (small matrices)
pub fn det_only<const N: usize>(a: &[Vec<Fp<N>>]) -> Fp<N> { match a.len() { 0 => Fp::one(), 1 => a[0][0], 2 => a[0][0] * a[1][1] - a[0][1] * a[1][0], _ => adj_det(a).1 } }
