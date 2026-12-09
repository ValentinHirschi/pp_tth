//! Feynman-parameter control of D M¹_h for the open-H and two ordered Compton
//! blocks, at fixed external spinors, polarizations, momenta,
//! Yukawa and μ (D = m ∂/∂M, M the internal top mass):
//!
//!  * open-H: vacuum polarization + three-gluon top triangles on the s-channel
//!    gluon, H on the open line: W_O(s/M², μ²/M²) J_L(M) [Tᵃ,Tᵇ];
//!  * Compton: the closed Hg g*(R_a) triangle (beam a in the loop), the other
//!    beam and R_a on the open line: (m/M) F_a(t_a/M², h/M², μ²/M²) [x_a(M), y_a(M)]
//!    in the ordered colour basis (its {Tᵃ,Tᵇ} part is separately gauge invariant).
//!
//! The rational coefficient functions are the library's public tensor
//! reductions (`open_line_top_coefficients`, `closed_higgs::triangle_weights`).
//! The block controls evaluate the following quantities directly:
//!  * open-line currents with an explicit internal mass M in every top
//!    propagator numerator and denominator (own Dirac algebra, chiral basis),
//!    checked at M = m against the library's light-quark and Compton currents;
//!  * A0 and B0 checked against the support spectra; the open-H C0 value
//!    uses the support contour. The Compton C0 and mass derivatives use the
//!    Feynman-parameter integrands below;
//!  * route A: analytic derivative — exact current insertion, dotted
//!    Feynman-parameter integrands d/dλ F^{−ε} (no differencing of integrals),
//!    exact d/dλ of the μ²/M² measure, Richardson-differenced rational weights;
//!  * route B: 5-point finite differences in λ = M/m of the complete block at
//!    two steps (Richardson), with fresh master integrations at every λ.
//! Heavy-top probe: with all invariants scaled by σ → 0 the Compton weight
//! obeys D F/F → −1 (low-energy theorem at fixed Yukawa).
//!
//! usage: gg_heavy_mass_insertion_controls OUT.json
#[allow(dead_code)]
#[path = "support/closed_top_integrals.rs"]
mod integrals;

use pp_tth::{
    amplitude::{
        C64, ExternalStates, GG_COLOUR_GRAM, GgBorn, colour_inner_product, open_line_top_coefficients,
    },
    families::Channel,
    kinematics::PhaseSpacePoint,
    two_loop::double_polarization::closed_higgs::triangle_weights,
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, fs, path::Path, time::Instant};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type C = C64;
type Sp = [C; 4];
const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const EULER: f64 = 0.577_215_664_901_532_9;
const ZETA3: f64 = 1.202_056_903_159_594_2;
const LOOP: f64 = 0.5 / (16. * PI * PI);
/// Rows ε^-1, ε^0, ε^1, ε^2 throughout.
type Row = [C; 4];

fn c(x: f64) -> C {
    C::new(x, 0.)
}
fn zero() -> C {
    c(0.)
}
fn abs(z: C) -> f64 {
    z.re.hypot(z.im)
}
fn cj(z: C) -> Value {
    json!([z.re, z.im])
}
fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn cdot(a: &[C; 4], b: &[C; 4]) -> C {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn real4(p: &[f64; 4]) -> [C; 4] {
    p.map(c)
}

// ------------------------------------------------------------------ Dirac algebra (chiral basis, contravariant γ^μ)
fn gamma(mu: usize, x: &Sp) -> Sp {
    let i = C::new(0., 1.);
    match mu {
        0 => [x[2], x[3], x[0], x[1]],
        1 => [x[3], x[2], -x[1], -x[0]],
        2 => [-i * x[3], i * x[2], i * x[1], -i * x[0]],
        3 => [x[2], -x[3], -x[0], x[1]],
        _ => unreachable!(),
    }
}
fn slash(v: &[C; 4], x: &Sp) -> Sp {
    let g: [Sp; 4] = array::from_fn(|mu| gamma(mu, x));
    array::from_fn(|j| g[0][j] * v[0] - g[1][j] * v[1] - g[2][j] * v[2] - g[3][j] * v[3])
}
fn bil(u: &Sp, v: &Sp) -> C {
    (0..4).fold(zero(), |a, j| a + u[j] * v[j])
}
/// Top propagator (p̸+M)/(p²−M²) on x, and its M-insertion m d/dM at M = m·λ (scaled by λ).
struct Prop {
    p: [f64; 4],
}
impl Prop {
    fn den(&self, mass: f64) -> f64 {
        dot(&self.p, &self.p) - mass * mass
    }
    fn apply(&self, x: &Sp, mass: f64) -> Sp {
        let px = slash(&real4(&self.p), x);
        let d = 1. / self.den(mass);
        array::from_fn(|j| (px[j] + x[j] * mass) * d)
    }
    /// λ d/dλ of apply at M = λ m, i.e. M ∂/∂M: M/D + 2M² S/D.
    fn insertion(&self, x: &Sp, mass: f64) -> Sp {
        let d = 1. / self.den(mass);
        let s = self.apply(x, mass);
        array::from_fn(|j| x[j] * (mass * d) + s[j] * (2. * mass * mass * d))
    }
}

/// Currents of one helicity: J_L and the Compton ordered pairs, value or M-insertion.
#[derive(Clone, Copy)]
struct Currents {
    light: C,
    compton: [[C; 2]; 2],
}
fn currents(point: &PhaseSpacePoint, ext: [&Sp; 4], mass: f64, insertion: bool) -> Currents {
    let [p1, p2, pt, ptb, k] = *point.momenta();
    let m = point.top_mass();
    let [e1, e2, u, v] = ext;
    let ap = |pr: &Prop, x: &Sp| {
        if insertion {
            pr.insertion(x, mass)
        } else {
            pr.apply(x, mass)
        }
    };
    // H on the open line, g*(q) vertex γ^ρ: h^ρ = ū[S(pt+k) γ^ρ + γ^ρ S(−ptb−k)] v.
    let top = Prop {
        p: array::from_fn(|i| pt[i] + k[i]),
    };
    let anti = Prop {
        p: array::from_fn(|i| -ptb[i] - k[i]),
    };
    let h: [C; 4] = array::from_fn(|mu| {
        let gv = gamma(mu, v);
        let a = bil(&slash_row(u, &top, mass, insertion), &gv);
        let b = bil(u, &gamma(mu, &ap(&anti, v)));
        a + b
    });
    let s = 2. * dot(&p1, &p2);
    let pair = cdot(e1, e2);
    let e1p2 = cdot(e1, &real4(&p2));
    let e2p1 = cdot(e2, &real4(&p1));
    let transverse = pair - e1p2 * e2p1 * (2. / s);
    let diff: [C; 4] = array::from_fn(|i| c(p1[i] - p2[i]));
    let light = transverse * cdot(&h, &diff) / s;
    // Compton: beam a in the closed Hgg* triangle, beam b and R_a on the open line.
    let beam = [p1, p2];
    let pol = [e1, e2];
    let left = |b: usize| Prop {
        p: array::from_fn(|i| pt[i] - beam[b][i]),
    };
    let right = |b: usize| Prop {
        p: array::from_fn(|i| beam[b][i] - ptb[i]),
    };
    let compton = array::from_fn(|a| {
        let b = 1 - a;
        let p: [C; 4] = array::from_fn(|i| c(beam[a][i] / m));
        let r: [C; 4] = array::from_fn(|i| c((k[i] - beam[a][i]) / m));
        let t = (point.higgs_mass().powi(2) - 2. * dot(&k, &beam[a])) / (m * m);
        let pr = cdot(&p, &r);
        let vb = slash(pol[b], v);
        let va = slash(pol[a], v);
        let right_s = ap(&right(b), &vb);
        let left_s = ap(&left(b), &va);
        let left_metric = bil(u, &slash(pol[b], &left_s));
        let right_metric = bil(u, &slash(pol[a], &right_s));
        let er = cdot(pol[a], &r);
        let left_p = ap(&left(b), &slash(&p, v));
        let left_crossed = bil(u, &slash(pol[b], &left_p)) * er;
        let right_crossed = bil(u, &slash(&p, &right_s)) * er;
        let mut o = [zero(); 2];
        o[b] = (left_crossed - pr * left_metric) / (m * t);
        o[a] = (right_crossed - pr * right_metric) / (m * t);
        o
    });
    Currents { light, compton }
}
/// ū S(p) as a row: (ū (p̸+M))_j / D, built from the transpose action.
fn slash_row(u: &Sp, pr: &Prop, mass: f64, insertion: bool) -> Sp {
    // row·Γ·col = Σ_j row_j (Γ col)_j; get row' = row·Γ by acting on unit columns.
    let d = 1. / pr.den(mass);
    let pv = real4(&pr.p);
    let row_slash: Sp = array::from_fn(|j| {
        let mut e = [zero(); 4];
        e[j] = c(1.);
        bil(u, &slash(&pv, &e))
    });
    let sval: Sp = array::from_fn(|j| (row_slash[j] + u[j] * mass) * d);
    if insertion {
        array::from_fn(|j| u[j] * (mass * d) + sval[j] * (2. * mass * mass * d))
    } else {
        sval
    }
}

// ------------------------------------------------------------------ Feynman-parameter masters
/// Γ(1+ε)F^{−ε} = Σ ε^k P_k(l), l = −γ − ln F.
fn pk(l: C) -> [C; 4] {
    let z2 = PI * PI / 12.;
    [
        c(1.),
        l,
        l * l * 0.5 + c(z2),
        l * l * l / 6. + l * z2 - c(ZETA3 / 3.),
    ]
}
/// Real or deformed point of a one-dimensional quadratic F = 1 + lin t + quad t².
fn point_of(t: f64, lin: f64, quad: f64, scale: f64, deform: bool) -> (C, C, C, C) {
    if deform {
        integrals::deform(t, lin, quad, scale)
    } else {
        let f = 1. + lin * t + quad * t * t;
        (c(t), c(1.), c(f), c(-EULER - f.ln()))
    }
}
/// A0 raw rows ε^-1..ε²: Γ(1+ε)/(ε(1−ε)).
fn a0() -> Row {
    let z2 = PI * PI / 12.;
    let g = [
        1.,
        -EULER,
        EULER * EULER / 2. + z2,
        -EULER.powi(3) / 6. - EULER * z2 - ZETA3 / 3.,
    ];
    array::from_fn(|n| c((0..=n).map(|k| g[k]).sum()))
}
/// B0(x) raw and its scaling derivative d/dλ B0(x/λ²) at λ = 1, rows ε^-1..ε².
fn b0(x: f64, n: usize) -> (Row, Row) {
    let deform = x > 4.;
    let mut val = [zero(); 4];
    let mut der = [zero(); 4];
    val[0] = c(1.);
    if x == 0. {
        return (a0_shift(), der);
    }
    for (t, w) in integrals::gauss_rule(n) {
        let (_, dy, f, l) = point_of(t, -x, x, x.abs(), deform);
        let p = pk(l);
        let wf = dy * w;
        for k in 1..4 {
            val[k] += wf * p[k];
        }
        // d/dλ = −2 Γ(1+ε) ∫ (F^{−1−ε} − F^{−ε}).
        let g = wf * (c(1.) / f - c(1.)) * (-2.);
        for k in 0..3 {
            der[k + 1] += g * p[k];
        }
    }
    (val, der)
}
/// B0(0;1,1) = (1−ε)A0... in raw rows.
fn a0_shift() -> Row {
    let a = a0();
    array::from_fn(|n| a[n] - if n > 0 { a[n - 1] } else { zero() })
}
/// C0 with external virtualities (s, u, h) in the (r, z) chart, raw, and d/dλ.
/// F = 1 − a r + (a − h z(1−z)) r², a = (1−z)s + z u; C0 = −Γ(1+ε)∫∫ r F^{−1−ε}.
fn c0(s: f64, u: f64, h: f64, n: usize) -> (Row, Row) {
    let rule = integrals::gauss_rule(n);
    let mut val = [zero(); 4];
    let mut der = [zero(); 4];
    let threshold = s > 4. || u > 4. || h > 4.;
    for &(z, wz) in &rule {
        let a = (1. - z) * s + z * u;
        let quad = a - h * z * (1. - z);
        for &(t, wt) in &rule {
            let (r, dr, f, l) = point_of(t, -a, quad, a.abs().max(1e-300), threshold);
            let p = pk(l);
            let base = r * dr * (wt * wz);
            let v = base / f * (-1.);
            for k in 0..3 {
                val[k + 1] += v * p[k];
            }
            // d/dλ C0 = 2(1+ε)Γ(1+ε)∫∫ r (F^{−2−ε} − F^{−1−ε}).
            let g = base * (c(1.) / (f * f) - c(1.) / f) * 2.;
            for k in 0..3 {
                der[k + 1] += g * p[k];
                if k < 2 {
                    der[k + 2] += g * p[k];
                }
            }
        }
    }
    (val, der)
}
/// C0(0,0,x) from the one-dimensional representation
/// C0 = −Γ(1+ε)/(xε) ∫dy [F^{−ε}−1]/y, F = 1 − x y(1−y) (value: support contour),
/// and d/dλ C0(x/λ²) = 2 C0 + 2Γ(1+ε)∫dy (1−y) F^{−1−ε} (own derivative integrand).
fn c0_onshell(x: f64, n: usize) -> (Row, Row) {
    let v = integrals::on_shell_gluon_spectra(x, n);
    let val: Row = array::from_fn(|k| v[k + 1][2]);
    let mut der: Row = array::from_fn(|k| val[k] * 2.);
    for (t, w) in integrals::gauss_rule(n) {
        let (y, dy, f, l) = integrals::deform(t, -x, x, x);
        let p = pk(l);
        let g = dy * w * (c(1.) - y) / f * 2.;
        for k in 0..3 {
            der[k + 1] += g * p[k];
        }
    }
    (val, der)
}
fn adapt<const N: usize>(f: impl Fn(usize) -> [Row; N]) -> Result<([Row; N], f64)> {
    let mut old = f(96);
    for n in [192, 384, 768, 1536] {
        let new = f(n);
        let mut err = 0_f64;
        let mut rel = 0_f64;
        for (a, b) in new.iter().flatten().zip(old.iter().flatten()) {
            err = err.max(abs(*a - *b));
            rel = rel.max(abs(*a - *b) / (1. + abs(*a)));
        }
        if rel < 3e-12 {
            return Ok((new, err));
        }
        old = new;
    }
    if std::env::var("CONTROLS_DEBUG").is_ok() {
        let a = f(1536);
        let b = f(3072);
        for (i, (x, y)) in a.iter().zip(&b).enumerate() {
            eprintln!(
                "row {i}: {:?}",
                x.iter()
                    .zip(y)
                    .map(|(p, q)| abs(*p - *q) / (1. + abs(*q)))
                    .collect::<Vec<_>>()
            );
        }
    }
    Err("Feynman-parameter quadrature did not converge".into())
}

// ------------------------------------------------------------------ weights
/// factor(): rows n = Σ_{j+k+l=n} dim[j]·scale[k]·master[l] (rows ε^-1.., Taylor dim/scale).
fn factor<const N: usize>(dim: &[[f64; N]; 5], masters: &[Row; N], scale: &[f64; 4]) -> Row {
    array::from_fn(|n| {
        let mut v = zero();
        for j in 0..=n {
            for k in 0..=n - j {
                for i in 0..N {
                    v += masters[i][n - j - k] * (dim[j][i] * scale[k]);
                }
            }
        }
        v
    })
}
fn scale(l: f64) -> [f64; 4] {
    [LOOP, LOOP * l, LOOP * l * l / 2., LOOP * l * l * l / 6.]
}
/// λ-derivative of the scale: L = γ + ln(μ²/(λ² m²)), dL/dλ = −2.
fn dscale(l: f64) -> [f64; 4] {
    [0., -2. * LOOP, -2. * LOOP * l, -LOOP * l * l]
}
fn rich<const N: usize, const K: usize>(f: impl Fn(f64) -> [[f64; N]; K], h: f64) -> [[f64; N]; K] {
    // 5-point stencils at h and h/2, Richardson-combined (O(h⁶)).
    let d = |h: f64| -> [[f64; N]; K] {
        let (a, b, cc, d) = (f(1. + 2. * h), f(1. + h), f(1. - h), f(1. - 2. * h));
        array::from_fn(|k| array::from_fn(|i| (-a[k][i] + 8. * b[k][i] - 8. * cc[k][i] + d[k][i]) / (12. * h)))
    };
    let (x, y) = (d(h), d(h / 2.));
    array::from_fn(|k| array::from_fn(|i| (16. * y[k][i] - x[k][i]) / 15.))
}

/// Block weights at internal mass λm: open-H W_O and Compton F_a (with the m/M factor).
struct Weights {
    open: Row,
    compton: [Row; 2],
    compton_pole_before_zeroing: f64,
    master_error: f64,
}
fn weights(s: f64, t: [f64; 2], h: f64, l: f64, lam: f64) -> Result<Weights> {
    let q = lam * lam;
    let mut err = 0_f64;
    let ([b, cs], e1) = adapt(|n| [b0(s / q, n).0, c0_onshell(s / q, n).0])?;
    err = err.max(e1);
    let lnq = l - q.ln();
    let open = factor(&open_line_top_coefficients(s / q)?, &[a0(), b, cs], &scale(lnq));
    let (bh, eh) = adapt(|n| [b0(h / q, n).0])?;
    err = err.max(eh);
    let mut compton = [[zero(); 4]; 2];
    let mut pole = 0_f64;
    for a in 0..2 {
        let ([bt, ct], e) = adapt(|n| [b0(t[a] / q, n).0, c0(t[a] / q, 0., h / q, n).0])?;
        err = err.max(e);
        let w = triangle_weights(t[a] / q, h / q)?;
        let mut f = factor(&w, &[a0(), bt, bh[0], ct], &scale(lnq));
        pole = pole.max(abs(f[0]));
        f[0] = zero();
        compton[a] = f.map(|z| z / lam);
    }
    Ok(Weights {
        open,
        compton,
        compton_pole_before_zeroing: pole,
        master_error: err,
    })
}
/// Route A: analytic λ-derivative of the block weights at λ = 1.
fn weight_derivatives(s: f64, t: [f64; 2], h: f64, l: f64) -> Result<Weights> {
    let ([b, cs, db, dcs], err) = adapt(|n| {
        let (b, db) = b0(s, n);
        let (cv, dc) = c0_onshell(s, n);
        [b, cv, db, dc]
    })?;
    let m_o = [a0(), b, cs];
    let dm_o = [[zero(); 4], db, dcs];
    let dim = open_line_top_coefficients(s)?;
    let ddim = rich(|x| open_line_top_coefficients(s / (x * x)).unwrap(), 1e-3);
    let open: Row = array::from_fn(|n| {
        factor(&ddim, &m_o, &scale(l))[n]
            + factor(&dim, &dm_o, &scale(l))[n]
            + factor(&dim, &m_o, &dscale(l))[n]
    });
    let mut compton = [[zero(); 4]; 2];
    let ([bh, dbh], eh) = adapt(|n| {
        let (v, d) = b0(h, n);
        [v, d]
    })?;
    let mut master_error = err.max(eh);
    for a in 0..2 {
        let ([bt, ct, dbt, dct], error) = adapt(|n| {
            let (b, db) = b0(t[a], n);
            let (cv, dc) = c0(t[a], 0., h, n);
            [b, cv, db, dc]
        })?;
        master_error = master_error.max(error);
        let w = triangle_weights(t[a], h)?;
        let dw = rich(|x| triangle_weights(t[a] / (x * x), h / (x * x)).unwrap(), 1e-3);
        let m = [a0(), bt, bh, ct];
        let dm = [[zero(); 4], dbt, dbh, dct];
        let mut f0 = factor(&w, &m, &scale(l));
        let mut f: Row = array::from_fn(|n| {
            factor(&dw, &m, &scale(l))[n] + factor(&w, &dm, &scale(l))[n] + factor(&w, &m, &dscale(l))[n]
        });
        f0[0] = zero();
        f[0] = zero();
        // d/dλ[(1/λ) F] = F' − F.
        compton[a] = array::from_fn(|n| f[n] - f0[n]);
    }
    Ok(Weights {
        open,
        compton,
        compton_pole_before_zeroing: 0.,
        master_error,
    })
}

// ------------------------------------------------------------------ assembly
/// Ordered colour amplitudes [TaTb, TbTa, δδ] per helicity, rows ε^-1..ε², for O, C1, C2.
type Blocks = [[[Row; 3]; 3]; 16];
fn blocks(w: &Weights, cur: &[Currents; 16]) -> Blocks {
    array::from_fn(|h| {
        let j = cur[h];
        let open: [Row; 3] = [
            w.open.map(|z| z * j.light),
            w.open.map(|z| -z * j.light),
            [zero(); 4],
        ];
        let comp = |a: usize| -> [Row; 3] {
            [
                w.compton[a].map(|z| z * j.compton[a][0]),
                w.compton[a].map(|z| z * j.compton[a][1]),
                [zero(); 4],
            ]
        };
        [open, comp(0), comp(1)]
    })
}
fn add(a: &Blocks, b: &Blocks, f: f64) -> Blocks {
    array::from_fn(|h| {
        array::from_fn(|k| array::from_fn(|col| array::from_fn(|n| a[h][k][col][n] + b[h][k][col][n] * f)))
    })
}
fn interference(born: &GgBorn, x: &Blocks, k: usize) -> Row {
    let mut out = [zero(); 4];
    for (h, b) in born.helicities.iter().enumerate() {
        let tree = [b.amplitudes[0], b.amplitudes[1], zero()];
        for n in 0..4 {
            out[n] += colour_inner_product(
                &tree,
                &GG_COLOUR_GRAM,
                &[x[h][k][0][n], x[h][k][1][n], x[h][k][2][n]],
            ) * 2.;
        }
    }
    out
}
/// Symmetric {Tᵃ,Tᵇ} part of the Compton blocks.
fn symmetric(x: &Blocks) -> Blocks {
    array::from_fn(|h| {
        array::from_fn(|k| {
            if k == 0 {
                [[zero(); 4]; 3]
            } else {
                let s: Row = array::from_fn(|n| (x[h][k][0][n] + x[h][k][1][n]) * 0.5);
                [s, s, [zero(); 4]]
            }
        })
    })
}
fn rows(r: &Row) -> Value {
    json!(r.iter().map(|z| cj(*z)).collect::<Vec<_>>())
}

struct Ev {
    name: &'static str,
    point: PhaseSpacePoint,
}
fn events() -> Result<Vec<Ev>> {
    let mut out = vec![];
    for (name, file) in [
        ("authors_1tev", "squared_amplitudes_1tev.json"),
        ("archived_500gev", "squared_amplitudes_500gev.json"),
    ] {
        let doc: Value = serde_json::from_str(&fs::read_to_string(
            Path::new(ROOT).join("one_loop_squared/fixtures").join(file),
        )?)?;
        let k = &doc["kinematics"];
        let momenta: [[f64; 4]; 5] = serde_json::from_value(k["momenta"].clone())?;
        out.push(Ev {
            name,
            point: PhaseSpacePoint::new(
                momenta,
                k["top_mass"].as_f64().ok_or("mt")?,
                k["higgs_mass"].as_f64().ok_or("mh")?,
            )
            .map_err(|e| e.to_string())?,
        });
    }
    Ok(out)
}

fn run(out: &Path) -> Result<()> {
    let t0 = Instant::now();
    let mut report = serde_json::Map::new();
    for ev in events()? {
        let te = Instant::now();
        let p = &ev.point;
        let m = p.top_mass();
        let mu2 = m * m;
        let born = GgBorn::from_point(p)?;
        let states = ExternalStates::from_point(Channel::Gg, p)?;
        let ext: Vec<[&Sp; 4]> = born
            .helicities
            .iter()
            .map(|h| states.helicity(h.helicities))
            .collect::<std::result::Result<_, _>>()?;
        let s = born.s_hat / (m * m);
        let t = born.closed_higgs_gluon_virtualities();
        let h = (p.higgs_mass() / m).powi(2);
        let l = EULER + (mu2 / (m * m)).ln();
        // 1. Currents at M = m vs the library.
        let cur: [Currents; 16] = array::from_fn(|i| currents(p, ext[i], m, false));
        let lib = born.closed_higgs_compton_ordered_currents()?;
        let mut dev_light = 0_f64;
        let mut dev_compton = 0_f64;
        for i in 0..16 {
            let r = born.helicities[i].light_quark_current;
            dev_light = dev_light.max(abs(cur[i].light - r) / abs(r).max(1e-300));
            for a in 0..2 {
                for o in 0..2 {
                    let r = lib[i][a][o];
                    dev_compton = dev_compton.max(abs(cur[i].compton[a][o] - r) / abs(r).max(1e-300));
                }
            }
        }
        // Library born mass insertion vs own insertion (open-line machinery check):
        // the s-channel piece of the Born insertion = contract(dmh, V3); its light-current analogue.
        let dcur: [Currents; 16] = array::from_fn(|i| currents(p, ext[i], m, true));
        // FD check of the current insertion (M = λm).
        let fd = |lam: f64| -> [Currents; 16] { array::from_fn(|i| currents(p, ext[i], lam * m, false)) };
        let mut dev_cur_fd = 0_f64;
        {
            let hh = 1e-3;
            let (a, b, cc, d) = (fd(1. + 2. * hh), fd(1. + hh), fd(1. - hh), fd(1. - 2. * hh));
            for i in 0..16 {
                let st = |f: &dyn Fn(&Currents) -> C| {
                    (-f(&a[i]) + f(&b[i]) * 8. - f(&cc[i]) * 8. + f(&d[i])) / (12. * hh)
                };
                let x = st(&|q: &Currents| q.light);
                dev_cur_fd = dev_cur_fd.max(abs(x - dcur[i].light) / abs(dcur[i].light).max(1e-300));
                for a2 in 0..2 {
                    for o in 0..2 {
                        let x = st(&|q: &Currents| q.compton[a2][o]);
                        dev_cur_fd = dev_cur_fd
                            .max(abs(x - dcur[i].compton[a2][o]) / abs(dcur[i].compton[a2][o]).max(1e-300));
                    }
                }
            }
        }
        // 2. Masters vs the library spectra (open-H masters from the support contour).
        let lib_open = integrals::on_shell_gluon_spectra(s, 1536);
        let (own_b, _) = b0(s, 1536);
        let mut dev_masters = 0_f64;
        for n in 0..4 {
            dev_masters = dev_masters.max(abs(own_b[n] - lib_open[n + 1][1]) / (1. + abs(own_b[n])));
            dev_masters = dev_masters.max(abs(a0()[n] - lib_open[n + 1][0]));
        }
        // 3. Central blocks, route A and route B.
        let w = weights(s, t, h, l, 1.)?;
        let central = blocks(&w, &cur);
        let tw = Instant::now();
        let dw = weight_derivatives(s, t, h, l)?;
        let route_a_weights_s = tw.elapsed().as_secs_f64();
        let ins: [Currents; 16] = dcur;
        // D[W J] = (DW) J + W (DJ).
        let open_line = blocks(&w, &ins);
        let route_a = add(&blocks(&dw, &cur), &open_line, 1.);
        // Route B: complete block at λ, finite differences.
        let tb = Instant::now();
        let thr = (s / 4.).sqrt() - 1.; // λ-distance to the t t̄ threshold of W_O
        let step = (thr / 20.).min(2e-3);
        let at = |lam: f64| -> Result<Blocks> {
            let w = weights(s, t, h, l, lam)?;
            let cur: [Currents; 16] = array::from_fn(|i| currents(p, ext[i], lam * m, false));
            Ok(blocks(&w, &cur))
        };
        // Explicit Richardson combination (kept simple and transparent).
        let five = |hh: f64| -> Result<Blocks> {
            let (a, b, cc, d) = (at(1. + 2. * hh)?, at(1. + hh)?, at(1. - hh)?, at(1. - 2. * hh)?);
            Ok(array::from_fn(|i| {
                array::from_fn(|k| {
                    array::from_fn(|col| {
                        array::from_fn(|n| {
                            (-a[i][k][col][n] + b[i][k][col][n] * 8. - cc[i][k][col][n] * 8. + d[i][k][col][n])
                                / (12. * hh)
                        })
                    })
                })
            }))
        };
        let (x1, x2) = (five(step)?, five(step / 2.)?);
        let route_b: Blocks = add(&x2, &add(&x2, &x1, -1.), 1. / 15.);
        let route_b_step_difference = {
            let d = add(&x2, &x1, -1.);
            d.iter()
                .flatten()
                .flatten()
                .flatten()
                .map(|z| abs(*z))
                .fold(0., f64::max)
        };
        let route_b_s = tb.elapsed().as_secs_f64();
        // 4. Heavy-top probe of the Compton weight: D F/F at σ-scaled invariants.
        let mut probe = vec![];
        for sigma in [1e-2, 1e-3] {
            let ws = weights(s * sigma, [t[0] * sigma, t[1] * sigma], h * sigma, l, 1.)?;
            let ds = weight_derivatives(s * sigma, [t[0] * sigma, t[1] * sigma], h * sigma, l)?;
            probe.push(json!({"sigma": sigma, "DF/F+1 (beam1, beam2) at eps^0": [abs(ds.compton[0][1] / ws.compton[0][1] + c(1.)), abs(ds.compton[1][1] / ws.compton[1][1] + c(1.))],
                "DW_O/W_O at eps^0": cj(ds.open[1] / ws.open[1])}));
        }
        // 5. Interferences per block, central and D (routes A/B), with symmetric Compton.
        let names = ["open_H", "compton_R1", "compton_R2"];
        let mut blocks_json = serde_json::Map::new();
        let mut worst_ab = 0_f64;
        let mut worst_ab_rel = 0_f64;
        for k in 0..3 {
            let (c0i, ai, bi) = (
                interference(&born, &central, k),
                interference(&born, &route_a, k),
                interference(&born, &route_b, k),
            );
            for n in 0..4 {
                let d = abs(ai[n] - bi[n]);
                worst_ab = worst_ab.max(d);
                worst_ab_rel = worst_ab_rel.max(d / ai.iter().map(|z| abs(*z)).fold(0., f64::max).max(1e-300));
            }
            let mut b = json!({"rows": "eps^-1..eps^2 (2<B|.>, HV spin+colour sum, GeV^-2, mu = m_t)",
                "central": rows(&c0i), "D_route_A": rows(&ai), "D_route_B": rows(&bi),
                "D_open_line_insertion_part": rows(&interference(&born, &open_line, k)),
                "per_helicity_ordered_central": central.iter().map(|x| x[k].iter().map(|r| rows(r)).collect::<Vec<_>>()).collect::<Vec<_>>(),
                "per_helicity_ordered_D_route_A": route_a.iter().map(|x| x[k].iter().map(|r| rows(r)).collect::<Vec<_>>()).collect::<Vec<_>>()});
            if k > 0 {
                let (sc, sa, sb) = (symmetric(&central), symmetric(&route_a), symmetric(&route_b));
                b["symmetric_central"] = rows(&interference(&born, &sc, k));
                b["symmetric_D_route_A"] = rows(&interference(&born, &sa, k));
                b["symmetric_D_route_B"] = rows(&interference(&born, &sb, k));
            }
            blocks_json.insert(names[k].into(), b);
        }
        // Library open/symmetric weights at ε⁰ for orientation.
        report.insert(ev.name.into(), json!({
            "top_mass": m, "mu_squared": mu2, "s_over_m2": s, "t_over_m2": t, "h_over_m2": h,
            "born_2BB_hv": born.spin_colour_sum * 2.,
            "checks": {
                "light_current_vs_library_rel": dev_light,
                "compton_ordered_currents_vs_library_rel": dev_compton,
                "current_insertion_vs_5pt_fd_rel": dev_cur_fd,
                "open_A0_B0_vs_support_spectra": dev_masters,
                "compton_weight_pole_before_zeroing": w.compton_pole_before_zeroing,
                "master_quadrature_abs_error": w.master_error.max(dw.master_error),
                "route_A_vs_route_B_abs": worst_ab, "route_A_vs_route_B_rel_to_block_max": worst_ab_rel,
                "route_B_step": step, "route_B_lambda_distance_to_threshold": thr, "route_B_step_difference_abs": route_b_step_difference,
                "heavy_top_probe": probe,
            },
            "weights": {"W_O": rows(&w.open), "F_compton": [rows(&w.compton[0]), rows(&w.compton[1])],
                "DW_O": rows(&dw.open), "DF_compton(incl -F)": [rows(&dw.compton[0]), rows(&dw.compton[1])]},
            "blocks": blocks_json,
            "seconds": {"route_A_weights": route_a_weights_s, "route_B": route_b_s, "event": te.elapsed().as_secs_f64()},
        }));
        eprintln!("{}: done in {:.2}s", ev.name, te.elapsed().as_secs_f64());
    }
    report.insert("total_seconds".into(), json!(t0.elapsed().as_secs_f64()));
    fs::write(out, serde_json::to_string_pretty(&Value::Object(report))?)?;
    Ok(())
}

fn main() -> Result<()> {
    let out = std::env::args()
        .nth(1)
        .ok_or("usage: gg_heavy_mass_insertion_controls OUT.json")?;
    run(Path::new(&out))
}
