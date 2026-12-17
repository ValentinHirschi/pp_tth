// analytic eps-Taylor route (fast path).
//
// Per support the eps dependence of the parameter integrals is exp(-eps L) with L = log F(z) on the causal contour and
// the D(eps) = 4 - 2 eps polynomial of the fitted numerator. Instead of sampling 128 eps points per node (circle
// route) the integrator accumulates the exact Taylor moments sum_k (-L)^k / k! * N_j through NT orders, with the
// D-polynomial pre-contracted into eps-Taylor coefficients once per support. All per-node buffers are fixed-size
// (n <= 4 propagators, m <= 3 integration variables); no heap allocation inside the node loop.
// The node map, sector decomposition, deformation and Jacobian are those of the circle route integrate_sd2 (ported 1:1).

/// Taylor orders 0..NT-1 of the parameter integrals: enough for S through eps^+3 (prefactor poles are at most 1/eps).
pub const NT: usize = 5;
const MAXN: usize = 4;
const MAXMON: usize = 20; // homogeneous degree-3 monomials in 4 variables

#[derive(Clone)]
struct Gl {
    pub nq: usize,
    tt: Vec<f64>,
    wt: Vec<f64>,
}
fn gl_nodes(nq: usize, pw: i32) -> Gl {
    let (u, wu) = gauss_legendre(nq);
    let tt: Vec<f64> = u.iter().map(|x| x.powi(pw)).collect();
    let wt: Vec<f64> = u.iter().zip(&wu).map(|(x, w)| w * pw as f64 * x.powi(pw - 1)).collect();
    Gl { nq, tt, wt }
}

/// support data pre-contracted for the Taylor route
struct FastFit {
    n: usize,
    rows: usize,
    nj: usize,
    m0: Vec<[usize; 3]>,
    m2: Vec<usize>,
    b0: Vec<Vec<Vec<C>>>, // [row][j][mon]  eps^j coefficient of N0(D(eps))
    b2: Vec<Vec<Vec<C>>>,
    y: [[f64; MAXN]; MAXN],
    massive: [bool; MAXN],
    use_w: bool,
    ymax: f64,
}
fn binom_f(p: usize, j: usize) -> f64 {
    let mut b = 1.0;
    for i in 0..j {
        b = b * (p - i) as f64 / (i + 1) as f64;
    }
    b
}
/// eps^j coefficient of D^p, D = 4 - 2 eps
fn dtay_coef(p: usize, j: usize) -> f64 {
    if j > p { 0.0 } else { binom_f(p, j) * 4f64.powi((p - j) as i32) * (-2f64).powi(j as i32) }
}
fn fast_fit(fit: &Fit, rows: usize, softw: bool) -> FastFit {
    let n = fit.n;
    assert!(n >= 2 && n <= MAXN && rows >= 1 && rows <= NR);
    assert!(fit.m0.len() <= MAXMON);
    let nf = fit.a0[0].len();
    let nj = nf.min(NT);
    let m0: Vec<[usize; 3]> = fit
        .m0
        .iter()
        .map(|e| {
            let mut v = vec![];
            for (i, &k) in e.iter().enumerate() {
                for _ in 0..k {
                    v.push(i);
                }
            }
            assert!(v.len() == 3);
            [v[0], v[1], v[2]]
        })
        .collect();
    let m2: Vec<usize> = fit.m2.iter().map(|e| e.iter().position(|&k| k == 1).unwrap()).collect();
    let pre = |a: &Vec<Vec<Vec<C>>>, nm: usize| -> Vec<Vec<Vec<C>>> {
        (0..rows)
            .map(|r| (0..nj).map(|j| (0..nm).map(|mi| (0..nf).fold(Z, |s, p| s + a[r][p][mi] * dtay_coef(p, j))).collect()).collect())
            .collect()
    };
    let b0 = pre(&fit.a0, m0.len());
    let b2 = pre(&fit.a2, m2.len());
    let mut y = [[0.0; MAXN]; MAXN];
    for i in 0..n {
        for j in 0..n {
            y[i][j] = fit.y[i][j];
        }
    }
    let mut massive = [false; MAXN];
    for i in 0..n {
        massive[i] = y[i][i] != 0.0;
    }
    let nmassless = (0..n).filter(|&i| !massive[i]).count();
    let use_w = softw && nmassless == 1 && n > 2 && (0..n).all(|kk| massive[kk] || (0..n).filter(|&jj| massive[jj] && y[kk][jj] == 0.0).count() >= 2);
    let ymax = fit.y.iter().flatten().fold(0.0f64, |a, b| a.max(b.abs()));
    FastFit { n, rows, nj, m0, m2, b0, b2, y, massive, use_w, ymax }
}

#[inline]
fn cpowi(z: C, k: i32) -> C {
    match k {
        0 => ONE,
        1 => z,
        -1 => ONE / z,
        -2 => ONE / (z * z),
        2 => z * z,
        _ => cexp(clog(z) * k as f64),
    }
}
#[inline]
fn poly_val_r(fc: &[(Vec<u32>, f64)], t: &[f64]) -> f64 {
    let mut v = 0.0;
    for (e, c) in fc {
        let mut p = *c;
        for (i, &k) in e.iter().enumerate() {
            for _ in 0..k {
                p *= t[i];
            }
        }
        v += p;
    }
    v
}
#[inline]
fn det_c(m: &[[C; 3]; 3], k: usize) -> C {
    match k {
        0 => ONE,
        1 => m[0][0],
        2 => m[0][0] * m[1][1] - m[0][1] * m[1][0],
        _ => {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        }
    }
}

struct TayInt {
    pub tay: Vec<[[C; 2]; NR]>, // [order][row][P0,P1]
    pub points: usize,
    pub max_im_f: f64,
    pub seconds: f64,
}

/// Taylor moments of the two parameter integrals of one support on the sector-decomposed simplex with the circle-route
/// global causal deformation (lam_rel / max|Y|).
fn integrate_tay(ff: &FastFit, secs: &[(usize, Vec<Sector>)], gl: &Gl, lam_rel: f64) -> TayInt {
    let t0 = Instant::now();
    let n = ff.n;
    let m = n - 1;
    let nq = gl.nq;
    let lam = lam_rel / ff.ymax;
    let yy = &ff.y;
    let a_pow0 = 2 - n as i32;
    let a_pow1 = 3 - n as i32;
    let rows = ff.rows;
    let nj = ff.nj;
    let mut tay = vec![[[Z; 2]; NR]; NT];
    let mut npts = 0usize;
    let mut max_im = f64::NEG_INFINITY;
    let total = nq.pow(m as u32);
    let mut mv0 = [Z; MAXMON];
    let nm0 = ff.m0.len();
    let nm2 = ff.m2.len();
    for (j, list) in secs {
        let mut free = [0usize; 3];
        {
            let mut c = 0;
            for i in 0..n {
                if i != *j {
                    free[c] = i;
                    c += 1;
                }
            }
        }
        for sec in list {
            let steps: Vec<(Vec<usize>, usize)> = sec.steps.iter().rev().cloned().collect();
            for flat in 0..total {
                let mut w = 1.0;
                let mut tv = [0.0f64; 3];
                let mut f = flat;
                for d in 0..m {
                    let i = f % nq;
                    f /= nq;
                    tv[d] = gl.tt[i];
                    w *= gl.wt[i];
                }
                let mut tvar = tv;
                for (s, k) in &steps {
                    let zk = tvar[*k];
                    for &i in s {
                        if i != *k {
                            tvar[i] *= zk;
                        }
                    }
                }
                let mut x = [1.0f64; MAXN];
                for fi in 0..m {
                    x[free[fi]] = tvar[fi];
                }
                let mut uu = 0.0;
                for i in 0..n {
                    uu += x[i];
                }
                let mut y = [0.0f64; MAXN];
                for i in 0..n {
                    y[i] = x[i] / uu;
                }
                let mut jt = 1.0;
                let mut mono = 1.0;
                for a in 0..m {
                    jt *= tv[a].powi(sec.jac[a]);
                    mono *= tv[a].powi(sec.mono[a]);
                }
                let ftv = poly_val_r(&sec.fc, &tv[..m]);
                let freal = mono * ftv / (uu * uu);
                let mut fv = [0.0f64; MAXN];
                for i in 0..n {
                    let mut s = 0.0;
                    for k in 0..n {
                        s += yy[i][k] * y[k];
                    }
                    fv[i] = 2.0 * s;
                }
                let mut g = 0.0;
                for i in 0..n {
                    g += y[i] * fv[i];
                }
                let mut h = [0.0f64; MAXN];
                for i in 0..n {
                    h[i] = fv[i] - g;
                }
                let mut sm = 1.0;
                if ff.use_w {
                    sm = 0.0;
                    for i in 0..n {
                        if ff.massive[i] {
                            sm += y[i];
                        }
                    }
                }
                let mut wv = [1.0f64; MAXN];
                if ff.use_w {
                    for i in 0..n {
                        if ff.massive[i] {
                            wv[i] = 1.0 / sm;
                        }
                    }
                }
                let mut cc = 0.0;
                for i in 0..n {
                    cc += wv[i] * y[i] * h[i];
                }
                let mut d = [0.0f64; MAXN];
                for i in 0..n {
                    d[i] = y[i] * (wv[i] * h[i] - cc);
                }
                let mut fd = 0.0;
                let mut dyd = 0.0;
                for a in 0..n {
                    fd += fv[a] * d[a];
                    for b in 0..n {
                        dyd += d[a] * yy[a][b] * d[b];
                    }
                }
                let fz = cx(freal - lam * lam * dyd, -lam * fd);
                if fz.im > max_im {
                    max_im = fz.im;
                }
                let mut z = [Z; MAXN];
                for i in 0..n {
                    z[i] = cx(y[i], -lam * d[i]);
                }
                let mut ddf = [[0.0f64; MAXN]; MAXN];
                for b in 0..n {
                    let mub = if ff.use_w && ff.massive[b] { 1.0 } else { 0.0 };
                    let mut dw = [0.0f64; MAXN];
                    let mut dh = [0.0f64; MAXN];
                    for i in 0..n {
                        dw[i] = if ff.use_w && ff.massive[i] { -mub / (sm * sm) } else { 0.0 };
                        dh[i] = 2.0 * yy[i][b] - 2.0 * fv[b];
                    }
                    let mut dc = wv[b] * h[b];
                    for jj in 0..n {
                        dc += dw[jj] * y[jj] * h[jj] + wv[jj] * y[jj] * dh[jj];
                    }
                    for i in 0..n {
                        let e = if i == b { wv[i] * h[i] - cc } else { 0.0 };
                        ddf[i][b] = e + y[i] * (dw[i] * h[i] + wv[i] * dh[i] - dc);
                    }
                }
                let last = n - 1;
                let mut jac = [[Z; 3]; 3];
                for a in 0..m {
                    for b in 0..m {
                        let eb = if a == b { 1.0 } else { 0.0 };
                        jac[a][b] = cx(eb, -lam * (ddf[a][b] - ddf[a][last]));
                    }
                }
                let dj = det_c(&jac, m);
                let wgt = dj * (w * jt * uu.powi(-(n as i32)));
                let l = clog(fz);
                // monomials of z (degree 3 and 1)
                let mut zz = [[Z; MAXN]; MAXN];
                for a in 0..n {
                    for b in a..n {
                        zz[a][b] = z[a] * z[b];
                    }
                }
                for (mi, t) in ff.m0.iter().enumerate() {
                    mv0[mi] = zz[t[0]][t[1]] * z[t[2]];
                }
                let f0 = cpowi(fz, a_pow0) * wgt;
                let f1 = cpowi(fz, a_pow1) * wgt;
                let mut lp = [ONE; NT];
                let ml = -l;
                for k in 1..NT {
                    lp[k] = lp[k - 1] * ml / k as f64;
                }
                for r in 0..rows {
                    let mut nt0 = [Z; NT];
                    let mut nt2 = [Z; NT];
                    for jj in 0..nj {
                        let b0 = &ff.b0[r][jj];
                        let mut s = Z;
                        for mi in 0..nm0 {
                            s += b0[mi] * mv0[mi];
                        }
                        nt0[jj] = s;
                        let b2 = &ff.b2[r][jj];
                        let mut s2 = Z;
                        for mi in 0..nm2 {
                            s2 += b2[mi] * z[ff.m2[mi]];
                        }
                        nt2[jj] = s2;
                    }
                    for o in 0..NT {
                        let mut s0 = Z;
                        let mut s2 = Z;
                        let kmin = if o + 1 > nj { o + 1 - nj } else { 0 };
                        for k in kmin..=o {
                            s0 += nt0[o - k] * lp[k];
                            s2 += nt2[o - k] * lp[k];
                        }
                        tay[o][r][0] += s0 * f0;
                        tay[o][r][1] += s2 * f1;
                    }
                }
                npts += 1;
            }
        }
    }
    assert!(max_im <= 0.0 || lam < 0.0, "Im F > 0 on contour");
    TayInt { tay, points: npts, max_im_f: max_im, seconds: t0.elapsed().as_secs_f64() }
}

/// Laurent coefficients (orders LO..=HI, rows 0..rows) from the Taylor moments, with the Gamma prefactors and the
/// optional soft add-back coef(D) Gamma(1+e)/(2e) Y(e) (Y = Taylor of the shared c0ir).
fn laurent_tay(fit: &Fit, ti: &TayInt, rows: usize, c0tay: Option<&[C]>) -> Vec<[C; NR]> {
    let n = fit.n as i32;
    let sgn = if n % 2 == 0 { 1.0 } else { -1.0 };
    let nt = NT;
    let c0s = gamma_int_series(n - 2, nt).scale(cx(sgn, 0.0));
    let c1s = gamma_int_series(n - 3, nt).scale(cx(-0.5 * sgn, 0.0));
    let mut out = vec![[Z; NR]; (HI - LO + 1) as usize];
    for r in 0..rows {
        let p0 = Ser { lo: 0, c: (0..nt).map(|o| ti.tay[o][r][0]).collect() };
        let p1 = Ser { lo: 0, c: (0..nt).map(|o| ti.tay[o][r][1]).collect() };
        let mut tot = c0s.mul(&p0, nt).add(&c1s.mul(&p1, nt));
        if let (Some(yv), false) = (c0tay, fit.sub_c.is_empty()) {
            let nf = fit.sub_c[r].len();
            let mut coef = vec![Z; nt];
            for p in 0..nf {
                for j in 0..=p.min(nt - 1) {
                    coef[j] += fit.sub_c[r][p] * dtay_coef(p, j);
                }
            }
            let g1 = Ser { lo: -1, c: gamma1p_series(nt).iter().map(|x| *x * 0.5).collect() };
            let t = Ser { lo: 0, c: coef }.mul(&g1, nt).mul(&Ser { lo: 0, c: yv[..nt].to_vec() }, nt);
            tot = tot.add(&t);
        }
        for o in LO..=HI {
            out[(o - LO) as usize][r] = tot.at(o);
        }
    }
    out
}
