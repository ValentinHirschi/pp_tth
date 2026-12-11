//! Route B: the dressed Feynman parameter in closed form.
//!
//! Same representation as route A (`secdec`): with the Cheng–Wu constraint on
//! the non-dressed parameters only, x_d = t ∈ [0, ∞), U = 1 + t and (dressed
//! line massless) F = G0 + t G1 with G0, G1 independent of t:
//!
//!   ∫_0^∞ dt t^{α−1} (1+t)^{−β} (G0 + t G1 − i0)^{−γ}
//!     = G0^{−γ} B(α, β+γ−α) ₂F₁(γ, α; β+γ; z + i0),   z = 1 − G1/G0,
//!
//! valid for G0 > 0 (the route condition F0 ≥ 0 ≥ F1 makes z ≥ 1). For z > 1
//! the 1/z transformation is used with (−z − i0)^{−a} = z^{−a} e^{iπa}.
//! α = ν_d + n_d, β = D + 2r + |n| − ν, γ = ν − D/2 − r for the w-monomial n.
//! With one further propagator there is nothing left; with two, the remaining
//! parameter y (x_a = y, x_b = 1 − y) is integrated numerically after the
//! endpoint factors y^{e0}(1−y)^{e1} are taken out analytically and
//! first-order subtractions applied where Re e → −1. Endpoints of order −2 or
//! worse are refused (the reduced longitudinal pieces avoid them).

use super::cx::{C, gamma};
use super::secdec::{Prop, Table, gauss_legendre, mdot};

fn beta(a: C, b: C) -> C {
    gamma(a) * gamma(b) / gamma(a + b)
}

fn series(a: C, b: C, c: C, z: f64) -> Result<C, String> {
    let mut term = C::new(1.0, 0.0);
    let mut sum = term;
    for n in 0..200_000 {
        let nf = n as f64;
        term *= (a + nf) * (b + nf) / ((c + nf) * (nf + 1.0)) * z;
        sum += term;
        if term.norm() < 1e-17 * sum.norm() && n > 4 {
            return Ok(sum);
        }
    }
    Err(format!("2F1 series did not converge at z = {z}"))
}

/// ₂F₁(a, b; c; z + i0) for real z, complex parameters.
pub fn hyp2f1(a: C, b: C, c: C, z: f64) -> Result<C, String> {
    if z.abs() <= 0.6 {
        return series(a, b, c, z);
    }
    if (-1.0..0.0).contains(&z) || (z < -0.6 && z >= -1.0) {
        // Pfaff: z/(z−1) ∈ [−… , 1/2]
        let w = z / (z - 1.0);
        return Ok(C::new(1.0 - z, 0.0).powc(-a) * series(a, c - b, c, w)?);
    }
    if z < -1.0 || z > 1.0 {
        // 1/z transformation, (−z)^{−a}: real positive base for z < −1,
        // z^{−a} e^{iπa} for z > 1 (+i0).
        let (base, ph) = if z < -1.0 { (-z, 0.0) } else { (z, std::f64::consts::PI) };
        let pw = |p: C| -> C { C::new(base, 0.0).powc(-p) * (C::new(0.0, ph) * p).exp() };
        let t1 = gamma(c) * gamma(b - a) / (gamma(b) * gamma(c - a)) * pw(a) * series(a, a - c + 1.0, a - b + 1.0, 1.0 / z)?;
        let t2 = gamma(c) * gamma(a - b) / (gamma(a) * gamma(c - b)) * pw(b) * series(b, b - c + 1.0, b - a + 1.0, 1.0 / z)?;
        return Ok(t1 + t2);
    }
    if z == 1.0 {
        return Ok(gamma(c) * gamma(c - a - b) / (gamma(c - a) * gamma(c - b)));
    }
    // 0.6 < z < 1: 1 − z transformation
    let s = 1.0 - z;
    let t1 = gamma(c) * gamma(c - a - b) / (gamma(c - a) * gamma(c - b)) * series(a, b, a + b - c + 1.0, s)?;
    let t2 = C::new(s, 0.0).powc(c - a - b) * gamma(c) * gamma(a + b - c) / (gamma(a) * gamma(b)) * series(c - a, c - b, c - a - b + 1.0, s)?;
    Ok(t1 + t2)
}

/// One-loop integral with exactly one dressed (massless, power n + aε)
/// propagator `dressed` and one or two further propagators.
pub struct HyperIntegrator {
    pub props: Vec<Prop>,
    pub dressed: usize,
    pub tables: Table,
    /// Other propagators (a, b): x_a = y, x_b = 1 − y.
    others: Vec<usize>,
    /// G0 = y(1−y)K + y² ma² + (1−y)² mb²; G1 = y La + (1−y) Lb.
    k_ab: f64,
    ma2: f64,
    mb2: f64,
    la: f64,
    lb: f64,
    /// endpoint factors of G0, G1: (1−y) when x_b → 0 (f1), y when x_a → 0 (f0)
    f0: bool,
    f1: bool,
    /// Largest dropped |coefficient| / largest kept, after the elimination.
    pub dropped: f64,
}

/// w_e = 1 − Σ_{j≠e} w_j substituted in every monomial; coefficients below
/// tol × the largest one (per rank) are dropped.
fn eliminate(t: &Table, e: usize, tol: f64) -> (Table, f64) {
    use std::collections::BTreeMap;
    let mut out = Table::new();
    let mut worst = 0.0f64;
    for (&r, rows) in t {
        let n = rows.first().map(|x| x.0.len()).unwrap_or(0);
        let mut acc: BTreeMap<Vec<u8>, Vec<C>> = BTreeMap::new();
        let add = |acc: &mut BTreeMap<Vec<u8>, Vec<C>>, m: Vec<u8>, cs: &[C], f: f64| {
            let v = acc.entry(m).or_default();
            if v.len() < cs.len() {
                v.resize(cs.len(), C::new(0.0, 0.0));
            }
            for (x, y) in v.iter_mut().zip(cs) {
                *x += y * f;
            }
        };
        for (m, cs) in rows {
            let k = m[e] as usize;
            // (1 − Σ_{j≠e} w_j)^k: expand as Σ over compositions
            let others: Vec<usize> = (0..n).filter(|&j| j != e).collect();
            let mut terms: Vec<(Vec<u8>, f64)> = vec![(m.iter().enumerate().map(|(j, &x)| if j == e { 0 } else { x }).collect(), 1.0)];
            for _ in 0..k {
                let mut next = vec![];
                for (mm, f) in &terms {
                    next.push((mm.clone(), *f));
                    for &j in &others {
                        let mut m2 = mm.clone();
                        m2[j] += 1;
                        next.push((m2, -f));
                    }
                }
                terms = next;
            }
            for (mm, f) in terms {
                add(&mut acc, mm, cs, f);
            }
        }
        let big = acc.values().flat_map(|v| v.iter().map(|c| c.norm())).fold(0.0, f64::max);
        let mut kept = vec![];
        for (m, cs) in acc {
            let mx = cs.iter().map(|c| c.norm()).fold(0.0, f64::max);
            if mx < tol * big {
                worst = worst.max(mx / big);
            } else {
                kept.push((m, cs));
            }
        }
        out.insert(r, kept);
    }
    (out, worst)
}

fn pair(p: &Prop, q: &Prop) -> f64 {
    let d: [f64; 4] = std::array::from_fn(|k| p.q[k] - q.q[k]);
    p.m2 + q.m2 - mdot(&d, &d)
}

impl HyperIntegrator {
    pub fn new(props: Vec<Prop>, dressed: usize, tables: Table) -> Result<Self, String> {
        if props[dressed].m2 != 0.0 {
            return Err("route B needs a massless dressed line".into());
        }
        let others: Vec<usize> = (0..props.len()).filter(|&i| i != dressed).collect();
        if others.is_empty() || others.len() > 2 {
            return Err(format!("route B handles 2 or 3 propagators, got {}", props.len()));
        }
        let sc = props.iter().map(|p| p.q.iter().map(|x| x * x).sum::<f64>() + p.m2).fold(1.0f64, f64::max);
        let tol = 1e-10 * sc;
        let clean = |x: f64| if x.abs() < tol { 0.0 } else { x };
        let a = others[0];
        let (k_ab, mb2, lb, b_ok) = if others.len() == 2 {
            let b = others[1];
            (clean(pair(&props[a], &props[b])), props[b].m2, clean(pair(&props[b], &props[dressed])), true)
        } else {
            (0.0, 0.0, 0.0, false)
        };
        let ma2 = props[a].m2;
        let la = clean(pair(&props[a], &props[dressed]));
        let (mut f0, mut f1) = (false, false);
        if b_ok {
            if ma2 == 0.0 {
                if la != 0.0 {
                    return Err("route B: soft–collinear endpoint (G0 → 0 with G1 ≠ 0 at x_b → 0)".into());
                }
                f1 = true;
            }
            if mb2 == 0.0 {
                if lb != 0.0 {
                    return Err("route B: soft–collinear endpoint (G0 → 0 with G1 ≠ 0 at x_a → 0)".into());
                }
                f0 = true;
            }
        }
        // The numerator tables do not impose Σw = 1, so an endpoint
        // cancellation between monomials is invisible term by term. Eliminate
        // the w of the line that → 1 at the singular endpoint (x_a at y → 1),
        // then drop round-off coefficients.
        let (tables, dropped) = if b_ok && (f1 || f0) {
            if f0 && f1 {
                return Err("route B: singular endpoints at both ends".into());
            }
            let elim = if f1 { a } else { others[1] };
            eliminate(&tables, elim, 1e-11)
        } else {
            (tables, 0.0)
        };
        let me = HyperIntegrator { props, dressed, tables, others, k_ab, ma2, mb2, la, lb, f0, f1, dropped };
        if b_ok {
            for i in 0..=200 {
                let y = i as f64 / 200.0;
                let (g0, _) = me.ghat(y);
                if g0 <= 0.0 {
                    return Err(format!("route B condition fails: Ĝ0({y}) = {g0} ≤ 0"));
                }
            }
        }
        Ok(me)
    }

    /// (Ĝ0, Ĝ1) with the endpoint factors removed.
    fn ghat(&self, y: f64) -> (f64, f64) {
        if self.others.len() == 1 {
            return (self.ma2, self.la);
        }
        let (k, ma2, mb2) = (self.k_ab, self.ma2, self.mb2);
        let g0 = match (self.f0, self.f1) {
            (false, false) => y * (1.0 - y) * k + y * y * ma2 + (1.0 - y) * (1.0 - y) * mb2,
            (false, true) => y * k + (1.0 - y) * mb2,
            (true, false) => (1.0 - y) * k + y * ma2,
            (true, true) => k,
        };
        let g1 = match (self.f0, self.f1) {
            (false, false) => y * self.la + (1.0 - y) * self.lb,
            (false, true) => self.lb,
            (true, false) => self.la,
            (true, true) => 0.0,
        };
        (g0, g1)
    }

    /// Value at each ε (no Laurent extraction). `npts` nodes per half of y.
    pub fn integrate(&self, eps: &[C], npts: usize) -> Result<Vec<C>, String> {
        let (gx, gw) = gauss_legendre(npts);
        let mut out = vec![];
        for &e in eps {
            let d = 4.0 - 2.0 * e;
            let nus: Vec<C> = self.props.iter().map(|p| p.nu.0 as f64 + p.nu.1 * e).collect();
            let nu: C = nus.iter().sum();
            let mut g_all = C::new(1.0, 0.0);
            for &x in &nus {
                g_all *= gamma(x);
            }
            let mut total = C::new(0.0, 0.0);
            for (&r, tab) in &self.tables {
                let gr = (-0.5f64).powi(r as i32) * gamma(nu - r as f64 - d / 2.0) / g_all;
                for (mono, cs) in tab {
                    let mut nd = C::new(0.0, 0.0);
                    let mut dp = C::new(1.0, 0.0);
                    for &cf in cs {
                        nd += cf * dp;
                        dp *= d;
                    }
                    if nd == C::new(0.0, 0.0) {
                        continue;
                    }
                    let ntot: u32 = mono.iter().map(|&x| x as u32).sum();
                    let alpha = nus[self.dressed] + mono[self.dressed] as f64;
                    let bet = d + 2.0 * r as f64 + ntot as f64 - nu;
                    let gam = nu - d / 2.0 - r as f64;
                    let bfac = beta(alpha, bet + gam - alpha);
                    // h(y) = Ĝ0^{−γ} B ₂F₁(γ, α; β+γ; z)
                    let h = |y: f64| -> Result<C, String> {
                        let (g0, g1) = self.ghat(y);
                        if g0 == 0.0 {
                            // F = t G1: ∫ t^{α−γ−1}(1+t)^{−β}
                            if g1 == 0.0 {
                                return Ok(C::new(0.0, 0.0));
                            }
                            let base = if g1 > 0.0 { C::new(g1, 0.0).powc(-gam) } else { C::new(-g1, 0.0).powc(-gam) * (C::new(0.0, std::f64::consts::PI) * gam).exp() };
                            return Ok(base * beta(alpha - gam, bet + gam - alpha));
                        }
                        let z = 1.0 - g1 / g0;
                        Ok(C::new(g0, 0.0).powc(-gam) * bfac * hyp2f1(gam, alpha, bet + gam, z)?)
                    };
                    let val = if self.others.len() == 1 {
                        h(0.0)?
                    } else {
                        let (a, b) = (self.others[0], self.others[1]);
                        let e0 = nus[a] - 1.0 + mono[a] as f64 - if self.f0 { gam } else { C::new(0.0, 0.0) };
                        let e1 = nus[b] - 1.0 + mono[b] as f64 - if self.f1 { gam } else { C::new(0.0, 0.0) };
                        // integer parts at ε = 0
                        let k0 = self.int_part(a, mono[a], r, ntot, 0);
                        let k1 = self.int_part(b, mono[b], r, ntot, 1);
                        if k0 <= -2 || k1 <= -2 {
                            return Err(format!("route B: endpoint exponent {} needs second-order subtraction", k0.min(k1)));
                        }
                        let q = |y: f64| -> Result<C, String> { Ok(C::new(1.0 - y, 0.0).powc(e1) * h(y)?) };
                        let rr = |u: f64| -> Result<C, String> { Ok(C::new(1.0 - u, 0.0).powc(e0) * h(1.0 - u)?) };
                        let mut s = C::new(0.0, 0.0);
                        // [0, 1/2] in y, [0, 1/2] in u = 1 − y; map x = s³/2
                        for (half, ex, kk) in [(0, e0, k0), (1, e1, k1)] {
                            let f: &dyn Fn(f64) -> Result<C, String> = if half == 0 { &q } else { &rr };
                            let f0v = if kk == -1 { f(0.0)? } else { C::new(0.0, 0.0) };
                            for (xs, ws) in gx.iter().zip(&gw) {
                                let x = 0.5 * xs.powi(3);
                                let jac = 1.5 * xs * xs * ws;
                                let v = f(x)? - f0v;
                                s += C::new(x, 0.0).powc(ex) * v * jac;
                            }
                            if kk == -1 {
                                s += f0v * C::new(0.5, 0.0).powc(ex + 1.0) / (ex + 1.0);
                            }
                        }
                        s
                    };
                    total += gr * nd * val;
                }
            }
            out.push(total);
        }
        Ok(out)
    }

    fn int_part(&self, i: usize, ni: u8, r: usize, _ntot: u32, side: usize) -> i32 {
        let nu_int: i32 = self.props.iter().map(|p| p.nu.0).sum();
        let gam_int = nu_int - 2 - r as i32;
        let f = if side == 0 { self.f0 } else { self.f1 };
        self.props[i].nu.0 - 1 + ni as i32 - if f { gam_int } else { 0 }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::two_loop::crossline::secdec::{SectorIntegrator, Settings, gauss_legendre, unit_table};

    /// Euler integral for z < 1 (b = 2, c = 5: polynomial endpoint weights).
    fn euler(a: C, z: f64) -> C {
        let (b, c) = (2.0, 5.0);
        let (x, w) = gauss_legendre(200);
        let mut s = C::new(0.0, 0.0);
        for (t, wt) in x.iter().zip(&w) {
            s += C::new(t.powf(b - 1.0) * (1.0 - t).powf(c - b - 1.0) * wt, 0.0) * C::new(1.0 - z * t, 0.0).powc(-a);
        }
        s * gamma(C::new(c, 0.0)) / (gamma(C::new(b, 0.0)) * gamma(C::new(c - b, 0.0)))
    }

    #[test]
    fn hypergeometric_branches() {
        let a = C::new(0.37, 0.21);
        for z in [-5.0, -0.8, 0.3, 0.75, 0.95] {
            let f = hyp2f1(a, C::new(2.0, 0.0), C::new(5.0, 0.0), z).unwrap();
            let g = euler(a, z);
            assert!((f - g).norm() < 1e-12 * g.norm(), "z = {z}: {f} vs {g}");
        }
    }

    /// Pilot-like triangle: dressed massless d, massless u with (q_d − q_u)² = 0,
    /// massive t; F0 ≥ 0 ≥ F1.
    fn props(nu_d: (i32, f64)) -> Vec<Prop> {
        let m2 = 173.3f64 * 173.3;
        let p2 = [250.0, 0.0, 0.0, -250.0];
        let q_u = [-20.0, 30.0, -40.0, 120.0]; // (q_d)² > m_t²: threshold, z > 1
        let q_d: [f64; 4] = std::array::from_fn(|i| q_u[i] + p2[i]);
        vec![
            Prop { q: [0.0; 4], m2, nu: (1, 0.0), label: "Top".into() },
            Prop { q: q_u, m2: 0.0, nu: (1, 0.0), label: "Gluon".into() },
            Prop { q: q_d, m2: 0.0, nu: nu_d, label: "Dressed".into() },
        ]
    }

    #[test]
    fn route_b_matches_route_a() {
        let mut rank1 = unit_table(3);
        rank1.insert(0, vec![(vec![0, 0, 0], vec![C::new(0.5, 0.1)]), (vec![1, 0, 0], vec![C::new(1.0, 0.0), C::new(-0.2, 0.0)]), (vec![0, 0, 1], vec![C::new(0.3, 0.0)])]);
        for (nu_d, tab) in [((1, 1.0), unit_table(3)), ((1, 0.0), rank1.clone()), ((1, 1.0), rank1)] {
            let p = props(nu_d);
            let hb = HyperIntegrator::new(p.clone(), 2, tab.clone()).unwrap();
            let ha = SectorIntegrator::new(p, tab, false).unwrap();
            let eps = [C::new(-0.2, 0.05), C::new(0.08, -0.06), C::new(0.1, 0.07)];
            let vb = hb.integrate(&eps, 96).unwrap();
            let (va, _) = ha.run(&eps, &Settings { npts: 128, ..Default::default() }).unwrap();
            for k in 0..eps.len() {
                assert!((va[k] - vb[k]).norm() < 1e-8 * va[k].norm(), "nu_d {nu_d:?} eps {}: {} vs {}", eps[k], va[k], vb[k]);
            }
        }
    }
}
