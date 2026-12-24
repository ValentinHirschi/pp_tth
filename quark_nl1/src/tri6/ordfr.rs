//! Ordinary one-loop integrals K_S (dimension d) and I_S^{d-2} at numerical eps by a common mass shift x: transport from x = -i infinity and exact series at x -> 0
//! in the three classes x^n, x^{n-eps}, x^{n+1/2-eps}. Only the first class belongs to x = 0 in dimensional regularization. One constant per set is matched at x1.
use crate::tri6::fpx::*;
use crate::tri6::lin::adj_det;
use crate::tri6::ordinary::{bits, order, Geo};

pub(crate) fn transport<const N:usize>(cx:&Ctx<N>,g:&Geo<N>,eps:&Fp<N>,phase:f64,nt:usize,frac:f64, digits:bool)->(Vec<C<N>>,Vec<C<N>>) {
    let ord = order(); let one = Fp::<N>::one(); let d = Fp::from_i64(4) - eps.mul_2exp(1); let hd = d.mul_2exp(-1); let half = one.mul_2exp(-1); let int = |k: i64| Fp::<N>::from_i64(k);
    struct L<const N: usize> { det: Fp<N>, s0: Fp<N>, a: Vec<Fp<N>>, sub: Vec<usize>, n: i64, sing: bool, idet: Fp<N> }
    let ls: Vec<L<N>> = (0..16).map(|m| { let b = bits(m); let y: Vec<Vec<Fp<N>>> = b.iter().map(|&i| b.iter().map(|&j| g.y[i][j]).collect()).collect(); let (adj, det) = adj_det(&y);
        let a: Vec<Fp<N>> = adj.iter().map(|r| r.iter().fold(Fp::ZERO, |x, y| x + *y)).collect(); let s0 = a.iter().fold(Fp::ZERO, |x, y| x + *y); let sing = if digits { det.is_zero() } else { det.log2() < -100.0 }; L { det, s0, a, sub: b.iter().map(|c| m & !(1 << c)).collect(), n: b.len() as i64, sing, idet: if sing { Fp::ZERO } else { det.recip() } } }).collect();
    let roots: Vec<f64> = ls.iter().skip(1).filter(|l| !l.sing).map(|l| -(l.det.div(&l.s0).mul_2exp(-1)).to_f64()).collect(); let rmax = roots.iter().fold(0f64, |a, b| a.max(b.abs())); let rmin = roots.iter().fold(1e300f64, |a, b| a.min(b.abs()));
    let dir = C { re: Fp::from_f64(phase.sin()), im: Fp::from_f64(-phase.cos()) }; let far = 1.0 / frac;
    // large x
    let x0 = dir.scale(&Fp::from_f64(far * rmax)); let ix = x0.recip(); let mut val = vec![C::<N>::ZERO; 16]; let mut ser: Vec<Vec<Fp<N>>> = vec![vec![Fp::ZERO; nt]; 16]; let scale = Fp::<N>::from_f64(rmax); let is = scale.recip(); let lx0 = cx.cln(&x0);
    for &m in &ord[1..] { let l = &ls[m]; let h = hd - int(l.n); let ds = l.det * is; let i0 = l.s0.recip();
        for j in 0..nt { let hj = h - int(j as i64 - 1); if j == 0 && l.n == 1 { ser[m][0] = cx.gamma(&(one - hd)); continue; } let mut r = Fp::ZERO; for (k, &sm) in l.sub.iter().enumerate() { if sm != 0 { r += l.a[k] * ser[sm][j]; } } if j > 0 { r -= ds * ser[m][j - 1]; }
            ser[m][j] = r * hj * i0 * Fp::one().div(&int(1 - l.n - 2 * j as i64)); }
        let u = ix.scale(&scale); let mut v = C::ZERO; for j in (0..nt).rev() { v = v * u + C::real(ser[m][j]); } val[m] = v * cx.cexp(&lx0.scale(&h)); }
    // transport along the ray to x1
    let x1 = frac * rmin; let mut cur = far * rmax; let inv: Vec<Fp<N>> = (0..=nt + 1).map(|n| if n == 0 { Fp::ZERO } else { one.div_u64(n as u64) }).collect();
    while cur > x1 { let x = dir.scale(&Fp::from_f64(cur)); let (xr, xi) = x.to_f64(); let rad = roots.iter().map(|r| (xr - r).hypot(xi)).fold(xr.hypot(xi), f64::min); let mut nx = cur - frac * rad; if nx < x1 * 1.05 { nx = x1; } let u = dir.scale(&(Fp::from_f64(nx) - Fp::from_f64(cur)));
        // expansion in units of the step: value at the next point is the plain sum
        let mut t: Vec<Vec<C<N>>> = vec![vec![C::ZERO; nt + 1]; 16];
        for &m in &ord[1..] { let l = &ls[m]; t[m][0] = val[m]; let ip = (C::real(l.det) + x.scale(&l.s0.mul_2exp(1))).recip(); let fs = (int(l.n + 1) - d) * l.s0; let p1 = l.s0.mul_2exp(1); let ipu = ip * u; let ac: Vec<C<N>> = l.a.iter().map(|a| ip.scale(a)).collect();
            for n in 0..nt { let mut v = -(ipu * t[m][n].scale(&(fs + p1.mul_u64(n as u64)))).scale(&inv[n + 1]); for (k, &sm) in l.sub.iter().enumerate() { if sm != 0 { v += ac[k] * t[sm][n + 1]; } } t[m][n + 1] = v; } }
        for m in 1..16 { let mut v = C::ZERO; for n in (0..=nt).rev() { v += t[m][n]; } val[m] = v; } cur = nx; }
    // series at zero; classes 0: x^j, 1: x^{j-eps}, 2: x^{j+1/2-eps}
    let sh = [Fp::ZERO, -*eps, half - *eps]; let x = dir.scale(&Fp::from_f64(x1)); let lx = cx.cln(&x); let fac: Vec<C<N>> = sh.iter().map(|s| cx.cexp(&lx.scale(s))).collect(); let ne = nt + 4; let mut c: Vec<Vec<Vec<C<N>>>> = vec![vec![vec![C::ZERO; ne + 1]; 3]; 16];
    let ev = |v: &Vec<Vec<C<N>>>, k: usize| { let mut s = C::ZERO; for j in (0..=nt).rev() { s = s * x + v[k][j]; } s * fac[k] };
    for &m in &ord[1..] { let l = &ls[m]; let f = int(l.n + 1) - d; let cut = ne - l.n as usize; // highest order known
        let run = |c: &Vec<Vec<Vec<C<N>>>>, hom: bool, st: C<N>| -> Vec<Vec<C<N>>> { let mut o = vec![vec![C::ZERO; ne + 1]; 3]; for k in 0..3 { let src = |j: usize| -> C<N> { let mut s = C::ZERO; if !hom { for (q, &sm) in l.sub.iter().enumerate() { if sm != 0 { s += c[sm][k][j].scale(&l.a[q]); } } } s };
                if l.sing { for j in 0..=cut { let p = sh[k] + int(j as i64); let free = (k == 1 && l.n == 1 && j == 1) || (k == 2 && l.n == 2 && j == 0); if free { o[k][j] = st; continue; } if hom { continue; } let s = src(j + 1).scale(&(p + one)); o[k][j] = s.scale(&((f + p.mul_2exp(1)) * l.s0).recip()); } }
                else { for j in 0..=cut { if j == 0 { o[k][0] = if k == 0 { st } else { src(0).scale(&l.idet) }; continue; } let p = sh[k] + int(j as i64 - 1); let q = ((f + p.mul_2exp(1)) * l.s0).div(&(p + one)); o[k][j] = (src(j) - o[k][j - 1].scale(&q)).scale(&l.idet); } } } o };
        let a = run(&c, false, C::ZERO); let b = run(&c, true, C::one()); let t = |v: &Vec<Vec<C<N>>>| ev(v, 0) + ev(v, 1) + ev(v, 2); let u = (val[m] - t(&a)).div(&t(&b)); c[m] = (0..3).map(|k| (0..=ne).map(|j| a[k][j] + b[k][j] * u).collect()).collect(); }
    ((0..16).map(|m| c[m][0][0]).collect(), (0..16).map(|m| -c[m][0][1]).collect())
}
