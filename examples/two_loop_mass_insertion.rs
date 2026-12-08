//! Native one-loop heavy-flavour mass insertion D M¹_h for q q̄ → t t̄ H and
//! the n_h C_F two-loop UV closure it completes.
//!
//! Convention (that of `renormalization::two_loop`): D = m ∂/∂m acting on the
//! internal top lines only — propagator denominators *and* numerator masses,
//! in the closed top loop and on the open top line — at fixed external
//! momenta, external spinors, fixed μ and fixed Htt coupling (Z_y = Z_m is a
//! separate factor). D is a partial derivative: the on-shell external legs
//! are handled by Z_Q, not by D.
//!
//! The bare closed-top amplitude is M¹_h = Σ_k W_k J_k with J₀ = Born,
//! J₁,₂ the two Hgg-triangle currents (fixed spinors, gluon propagators),
//! and W_k = Σ_j r_kj I_j over the five equal-mass masters
//! (A0, B0(s), B0(u), B0(h), C0). Scaling the internal mass m → λm gives
//!
//!   W_k(λ) = λ^{d_k} w_k(inv/λ², μ²/λ²),   d = (0, +1, −1),
//!   D M¹_h = Σ_k (D W_k) J_k + W₀ · D B.
//!
//! Route A (analytic insertions): D A0 = (2−2ε) A0; D B0(x) from the exact
//! IBP identity D B0 = 4[(1−2ε)B0 − (1−ε)A0/m²]m²/(4m²−x); D C0 =
//! 2(1+ε)Γ(1+ε)∫F^{−2−ε} as a dotted-propagator Feynman-parameter integral;
//! the rational r_kj are differentiated by Richardson-extrapolated stencils.
//! Route B (independent mass variation): finite differences in λ of the full
//! W_k(λ), with fresh master integrations at every rescaled point.
//!
//! The CDR projection uses the existing ε-dependent spin sums of Born and the
//! metric triangle current and the existing CDR ⟨B|DB⟩.
//!
//! Usage: no argument prints the full JSON report; `--golden` prints the
//! timing-free golden; `--check FILE` compares with it (relative 1e-7 on
//! derivative values, 1e-9 elsewhere) and prints a summary with timings.
#[allow(dead_code)]
#[path = "support/amplitude_points.rs"]
mod controls;
#[allow(dead_code)]
#[path = "support/closed_top_integrals.rs"]
mod integrals;

use controls::Result;
use pp_tth::{
    amplitude::{C64, ClosedTopScalars, QqBorn, QqHeavyQuarkProjection},
    families::Channel,
    kinematics::{Orientation, PhaseSpacePoint},
    renormalization::{
        TopCoupling,
        two_loop::{
            BornProjections, ColourFactors, IndependentSourceBound, Kind, Laurent, Monomial, MonomialAddition,
            NATIVE_LOOP, SourceResponse, TwoLoopUvScheme, UvProjection,
        },
    },
    transport::ClosedTopPoint,
};
use serde_json::{Value, json};
use std::{array, collections::BTreeMap, f64::consts::PI, time::Instant};
use symbolica::prelude::Rational;

const EULER: f64 = 0.577_215_664_901_532_9;
const ONE: &str = include_str!("../benchmarks/oracle/two_loop/agarwal_one_loop_components.csv");
const TWO: &str = include_str!("../benchmarks/oracle/two_loop/agarwal_components.csv");
const POINTS: &str = include_str!("../benchmarks/oracle/two_loop/amplitude_points.json");
const FLOOR: f64 = 1e-12;
/// Mass dimension of each weight under the internal-mass scaling.
const DIM_WEIGHT: [i32; 3] = [0, 1, -1];
/// Mass dimension of A0, B0(s), B0(u), B0(h), C0 (ε part in the μ factor).
const DIM_MASTER: [i32; 5] = [2, 0, 0, 0, -2];
const CF_ONLY: ColourFactors = ColourFactors { cf: 4. / 3., ca: 0., tf: 0.5 };
type Colours = &'static [(&'static str, f64)];
const GAUGE_CF: Colours = &[("C_F", 8. * 4. / 3.)];
const HEAVY: Colours = &[("h", 8. * 0.5)];
const HCF_TWO: Colours = &[("hC_F", 16. * 2. / 3.)];

type Row5 = [Laurent; 5];
type Table = [[Laurent; 5]; 3];
fn c(re: f64) -> C64 {
    C64::new(re, 0.)
}
fn zero() -> C64 {
    c(0.)
}
fn abs(z: C64) -> f64 {
    z.norm_squared().sqrt()
}

// ------------------------------------------------------------ masters

/// Five masters, rows ε⁻²..ε², from the independent Feynman-parameter contour.
fn masters(inv: [f64; 3]) -> Result<(Row5, f64)> {
    let point = ClosedTopPoint {
        s: Rational::try_from(inv[0])?,
        u: Rational::try_from(inv[1])?,
        h: Rational::try_from(inv[2])?,
    };
    let m = integrals::adaptive_closed_top_spectra(&point, inv).map_err(|e| format!("{e} at s,u,h = {inv:?}"))?;
    let err = m.absolute_errors.iter().flatten().fold(0_f64, |a, b| a.max(*b));
    Ok((array::from_fn(|j| Laurent::new(-2, m.coefficients.iter().map(|r| r[j]).collect())), err))
}

/// Dotted equal-mass triangle D C0 = 2(1+ε)Γ(1+ε) ∫∫ r dr dz F^{−2−ε}, ε⁰..ε²,
/// on the same simplex chart and contour as C0 itself.
fn dotted_triangle(inv: [f64; 3], n: usize) -> [C64; 3] {
    let [s, u, h] = inv;
    let rule = integrals::gauss_rule(n);
    let z2h = PI * PI / 12.;
    let mut out = [zero(); 3];
    for &(t, wt) in &rule {
        for &(z, wz) in &rule {
            let a = (1. - z) * s + z * u;
            let (r, dr, f, l) = integrals::deform(t, -a, a - h * z * (1. - z), a);
            let base = r * dr / (f * f) * (2. * wt * wz);
            out[0] += base;
            out[1] += base * (l + c(1.));
            out[2] += base * (l * l * 0.5 + c(z2h) + l);
        }
    }
    out
}

/// Dotted bubble D B0(x) = −2Γ(1+ε)∫dx F^{−1−ε}, ε⁰..ε²: control of the IBP form.
fn dotted_bubble(x: f64, n: usize) -> [C64; 3] {
    let z2h = PI * PI / 12.;
    let mut out = [zero(); 3];
    for (t, w) in integrals::gauss_rule(n) {
        let (_, dx, f, l) = integrals::deform(t, -x, x, x);
        let b = dx / f * (-2. * w);
        out[0] += b;
        out[1] += b * l;
        out[2] += b * (l * l * 0.5 + c(z2h));
    }
    out
}

fn adaptive<const N: usize>(f: impl Fn(usize) -> [C64; N]) -> Result<([C64; N], f64, usize)> {
    let mut old = f(96);
    for n in [192, 384, 768, 1536] {
        let new = f(n);
        let err = new.iter().zip(&old).map(|(a, b)| abs(*a - *b) / (1. + abs(*a))).fold(0_f64, f64::max);
        if err < 1e-11 {
            let e = new.iter().zip(&old).map(|(a, b)| abs(*a - *b)).fold(0_f64, f64::max);
            return Ok((new, e, n));
        }
        old = new;
    }
    Err("dotted Feynman-parameter integral did not converge".into())
}

struct Derivative {
    masters: Row5,
    triangle_error: f64,
    triangle_nodes: usize,
    ibp_vs_dotted_bubble: f64,
}

/// Route A master insertions D I_j at m=1 and fixed physical invariants.
fn master_insertions(inv: [f64; 3], m: &Row5) -> Result<Derivative> {
    let da0 = m[0].mul(&Laurent::exact(0, &[2., -2.]));
    let mut ibp_vs_dotted = 0_f64;
    let mut bubbles = Vec::new();
    for (i, &x) in inv.iter().enumerate() {
        let b = &m[i + 1];
        // D B0 = 4[(1−2ε)B0 − (1−ε)A0]/(4−x) (m=1), from x-integration by parts.
        let d = b
            .mul(&Laurent::exact(0, &[1., -2.]))
            .add(&m[0].mul(&Laurent::exact(0, &[-1., 1.])))
            .scale_real(4. / (4. - x));
        let (dotted, _, _) = adaptive(|n| dotted_bubble(x, n))?;
        for (k, v) in dotted.iter().enumerate() {
            let a = d.at(k as i32).ok_or("depth")?;
            ibp_vs_dotted = ibp_vs_dotted.max(abs(a - *v) / (1. + abs(*v)));
        }
        if let Some(p) = d.at(-1) {
            if abs(p) > 1e-12 {
                return Err("D B0 has a pole".into());
            }
        }
        bubbles.push(d);
    }
    let (tri, triangle_error, triangle_nodes) = adaptive(|n| dotted_triangle(inv, n))?;
    let dc0 = Laurent::new(0, tri.to_vec());
    let [b1, b2, b3]: [Laurent; 3] = bubbles.try_into().map_err(|_| "bubbles")?;
    Ok(Derivative { masters: [da0, b1, b2, b3, dc0], triangle_error, triangle_nodes, ibp_vs_dotted_bubble: ibp_vs_dotted })
}

// ------------------------------------------------------------ rational weights

/// r_kj (Taylor in ε, ε⁰..ε⁴, includes T_F/(16π²)) extracted through the public
/// projection by unit master inputs at log(μ²e^γ/m²)=0.
fn rational_table(born: &QqBorn, inv: [f64; 3]) -> Result<Table> {
    let mut b = born.clone();
    b.closed_top_invariants = inv;
    b.top_mass = 1.;
    let proj = QqHeavyQuarkProjection::prepare(inv)?;
    let mut t: [[Vec<C64>; 5]; 3] = Default::default();
    for j in 0..5 {
        let mut rows = vec![[zero(); 5]; 5];
        rows[0][j] = c(1.);
        let unit = ClosedTopScalars { invariants: inv, coefficients: rows, absolute_errors: vec![[0.; 5]; 5] };
        let v = proj.evaluate(&b, &unit, (-EULER).exp(), TopCoupling::Decoupled)?;
        for k in 0..3 {
            t[k][j] = v.bare_weights.iter().map(|w| w[k]).collect();
        }
    }
    Ok(array::from_fn(|k| array::from_fn(|j| Laurent::new(0, t[k][j].clone()))))
}

fn msbar(mu2_over_m2: f64) -> Laurent {
    let l = EULER + mu2_over_m2.ln();
    Laurent::new(0, (0..5).map(|n| c(l.powi(n) / (1..=n).product::<i32>().max(1) as f64)).collect())
}

fn weights(r: &Table, m: &Row5, mu2: f64) -> [Laurent; 3] {
    let e = msbar(mu2);
    array::from_fn(|k| (0..5).fold(Laurent::zero(), |s, j| s.add(&r[k][j].mul(&e.mul(&m[j])))))
}

/// Coefficientwise 5-point stencil derivative at λ=1 with Richardson over (h, h/2).
fn key(l: f64) -> i64 {
    ((l - 1.) * 1e12).round() as i64
}

fn stencil(values: &BTreeMap<i64, Laurent>, h: f64, from: i32, to: i32) -> (Laurent, f64) {
    let at = |l: f64, q: i32| values[&key(l)].at(q).unwrap_or(zero());
    let d = |hh: f64, q: i32| {
        (at(1. - 2. * hh, q) - at(1. + 2. * hh, q) + (at(1. + hh, q) - at(1. - hh, q)) * 8.) / (12. * hh)
    };
    let mut out = Vec::new();
    let mut err = 0_f64;
    for q in from..=to {
        let (a, b) = (d(h, q), d(h / 2., q));
        out.push((b * 16. - a) / 15.);
        err = err.max(abs(b - a));
    }
    (Laurent::new(from, out), err)
}

fn lambdas(h: f64) -> Vec<f64> {
    let mut v = Vec::new();
    for hh in [h, h / 2.] {
        for s in [-2., -1., 1., 2.] {
            v.push(1. + s * hh);
        }
    }
    v
}

// ------------------------------------------------------------ the insertion

struct Insertion {
    /// Native units (one T_F/(16π²)), MS-bar measure at μ.
    w: [Laurent; 3],
    dw_a: [Laurent; 3],
    dw_b: [Laurent; 3],
    route_b_truncation: f64,
    route_a_rational_truncation: f64,
    diagnostics: Value,
    seconds: Value,
}

/// m is the top mass of the event; invariants are in m units.
fn insertion(born: &QqBorn, mu2: f64) -> Result<Insertion> {
    let mt = born.top_mass;
    let inv = born.closed_top_invariants;
    let mu2t = mu2 / (mt * mt);
    let t0 = Instant::now();
    let (m0, master_err) = masters(inv)?;
    let master_s = t0.elapsed().as_secs_f64();
    let t0 = Instant::now();
    let r0 = rational_table(born, inv)?;
    let rational_s = t0.elapsed().as_secs_f64();
    let w = weights(&r0, &m0, mu2t);
    // Sanity: the extracted table reproduces the library projection.
    let proj = QqHeavyQuarkProjection::prepare(inv)?;
    let point = ClosedTopPoint { s: Rational::try_from(inv[0])?, u: Rational::try_from(inv[1])?, h: Rational::try_from(inv[2])? };
    let lib = proj.evaluate(born, &integrals::adaptive_closed_top_spectra(&point, inv)?, mu2, TopCoupling::Decoupled)?;
    let mut table_vs_library = 0_f64;
    for (n, row) in lib.bare_weights.iter().enumerate() {
        for k in 0..3 {
            let a = w[k].at(n as i32 - 2).ok_or("depth")?;
            table_vs_library = table_vs_library.max(abs(a - row[k]) / (1e-300 + abs(row[k]).max(1e-3 * abs(row[0]))));
        }
    }
    let t0 = Instant::now();
    let der = master_insertions(inv, &m0)?;
    let insertion_s = t0.elapsed().as_secs_f64();
    // Rescaled points λ: rational tables (route A) and full weights (route B).
    // Step: well inside the distance in λ to the nearest normal threshold x/λ²=4
    // (the paper points sit just above the t t̄ threshold).
    let threshold = inv.iter().filter(|x| **x > 4.).map(|x| (x / 4.).sqrt() - 1.).fold(f64::INFINITY, f64::min);
    let h = (threshold / 20.).min(1e-2);
    let t0 = Instant::now();
    let mut tables = BTreeMap::new();
    let mut full: [BTreeMap<i64, Laurent>; 3] = Default::default();
    let mut rho: Vec<Vec<BTreeMap<i64, Laurent>>> = vec![vec![BTreeMap::new(); 5]; 3];
    let mut rescaled_master_s = 0.;
    let mut rescaled_master_err = 0_f64;
    for l in lambdas(h) {
        let key = key(l);
        let scaled = inv.map(|x| x / (l * l));
        let r = rational_table(born, scaled)?;
        let tm = Instant::now();
        let (ml, e) = masters(scaled)?;
        rescaled_master_s += tm.elapsed().as_secs_f64();
        rescaled_master_err = rescaled_master_err.max(e);
        let wl = weights(&r, &ml, mu2t / (l * l));
        for k in 0..3 {
            full[k].insert(key, wl[k].scale_real(l.powi(DIM_WEIGHT[k])));
            for j in 0..5 {
                rho[k][j].insert(key, r[k][j].scale_real(l.powi(DIM_WEIGHT[k] - DIM_MASTER[j])));
            }
        }
        tables.insert(key, ());
    }
    let variation_s = t0.elapsed().as_secs_f64();
    let mut route_b_truncation = 0_f64;
    let dw_b: [Laurent; 3] = array::from_fn(|k| {
        let (d, e) = stencil(&full[k], h, -2, 2);
        route_b_truncation = route_b_truncation.max(e);
        d
    });
    let e = msbar(mu2t);
    let mut rational_trunc = 0_f64;
    let dw_a: [Laurent; 3] = array::from_fn(|k| {
        (0..5).fold(Laurent::zero(), |s, j| {
            let (dr, err) = stencil(&rho[k][j], h, 0, 4);
            rational_trunc = rational_trunc.max(err);
            s.add(&dr.mul(&e.mul(&m0[j]))).add(&r0[k][j].mul(&e.mul(&der.masters[j])))
        })
    });
    Ok(Insertion {
        w,
        dw_a,
        dw_b,
        route_b_truncation,
        route_a_rational_truncation: rational_trunc,
        diagnostics: json!({
            "invariants_s_u_h_over_m2": inv, "mu2_over_m2": mu2t,
            "master_quadrature_max_abs_error": master_err,
            "rescaled_master_quadrature_max_abs_error": rescaled_master_err,
            "dotted_triangle_max_abs_error": der.triangle_error, "dotted_triangle_gauss_nodes_per_axis": der.triangle_nodes,
            "ibp_D_B0_vs_dotted_bubble_max_rel": der.ibp_vs_dotted_bubble,
            "extracted_rational_table_vs_library_max_rel": table_vs_library,
            "lambda_steps": [h, h / 2.], "lambda_distance_to_threshold": threshold, "rescaled_points": tables.len()}),
        seconds: json!({"central_masters": master_s, "rational_table_central": rational_s,
            "route_a_master_insertions": insertion_s,
            "rescaled_points_total": variation_s, "rescaled_master_integrations": rescaled_master_s}),
    })
}

/// Born-side projections of the three currents: HV exact, CDR through ε¹.
fn current_projections(born: &QqBorn, cdr: bool) -> [Laurent; 3] {
    let mut hv = [zero(); 3];
    for h in &born.helicities {
        let w = h.amplitude.conj() * 4.;
        hv[0] += w * h.amplitude;
        hv[1] += w * h.heavy_triangle_currents[0];
        hv[2] += w * h.heavy_triangle_currents[1];
    }
    let eps = [2. * born.cdr_spin_colour_sum_eps, 2. * born.cdr_born_triangle_metric_eps, 0.];
    array::from_fn(|k| {
        let v = if cdr { vec![hv[k], c(eps[k])] } else { vec![hv[k]] };
        // Exact polynomials in ε (the CDR Born-side sums are linear).
        Laurent { last: 1 << 20, ..Laurent::new(0, v) }
    })
}

/// Drop exactly vanishing leading coefficients so products keep their depth.
fn trim(mut l: Laurent) -> Laurent {
    while l.lowest < l.last && l.coefficients.first().is_some_and(|z| *z == zero()) {
        l.coefficients.remove(0);
        l.lowest += 1;
    }
    l
}

fn project(w: &[Laurent; 3], p: &[Laurent; 3]) -> Laurent {
    (0..3).fold(Laurent::zero(), |s, k| s.add(&w[k].mul(&p[k])))
}

struct Projected {
    m1: Laurent,
    dm_a: Laurent,
    dm_b: Laurent,
    /// Pieces of route A: closed-loop part Σ D W_k ⟨B|J_k⟩ and open-line W₀⟨B|DB⟩.
    loop_part: Laurent,
    open_line: Laurent,
}

fn projected(ins: &Insertion, born: &QqBorn, bp: &BornProjections, cdr: bool) -> Projected {
    let p = current_projections(born, cdr);
    let bdb = if cdr { &bp.cdr_b_db } else { &bp.hv_b_db };
    let open_line = ins.w[0].mul(bdb);
    let loop_part = project(&ins.dw_a, &p);
    Projected {
        m1: project(&ins.w, &p),
        dm_a: loop_part.add(&open_line),
        dm_b: project(&ins.dw_b, &p).add(&open_line),
        loop_part,
        open_line,
    }
}

fn series(l: &Laurent, from: i32, to: i32) -> Value {
    Value::Array(
        (from..=to)
            .map(|p| l.at(p).map_or(Value::Null, |z| json!({"re": z.re, "im": z.im})))
            .collect(),
    )
}

fn route_agreement(a: &Laurent, b: &Laurent, from: i32, to: i32) -> Value {
    let scale = (from..=to).filter_map(|q| a.at(q)).map(abs).fold(0_f64, f64::max);
    let mut re = 0_f64;
    let mut im = 0_f64;
    for q in from..=to {
        let (x, y) = (a.at(q).unwrap_or(zero()), b.at(q).unwrap_or(zero()));
        re = re.max((x.re - y.re).abs() / scale);
        im = im.max((x.im - y.im).abs() / scale);
    }
    json!({"max_abs_re_difference_over_max_coefficient": re, "max_abs_im_difference_over_max_coefficient": im})
}

// ------------------------------------------------------------ published closure

struct Published(BTreeMap<(String, String, String, i32), (f64, f64)>);

impl Published {
    fn parse(csv: &str) -> Result<Self> {
        let mut rows = BTreeMap::new();
        for line in csv.lines().skip(1) {
            let r: Vec<_> = line.split(',').collect();
            rows.insert((r[0].into(), r[2].into(), r[3].into(), r[4].parse()?), (r[5].parse()?, r[6].parse()?));
        }
        Ok(Self(rows))
    }
    fn get(&self, point: &str, scheme: &str, colour: &str, power: i32) -> Result<(f64, f64)> {
        self.0
            .get(&(point.into(), scheme.into(), colour.into(), power))
            .copied()
            .ok_or_else(|| format!("missing {point} {scheme} {colour} ε^{power}").into())
    }
}

fn exp_shift(x: &[f64], l: f64) -> Vec<f64> {
    let mut e = vec![1.; x.len()];
    for i in 1..x.len() {
        e[i] = e[i - 1] * l / i as f64;
    }
    (0..x.len()).map(|i| (0..=i).map(|j| x[i - j] * e[j]).sum()).collect()
}
fn unit(n: usize, k: usize, size: f64) -> Vec<f64> {
    let mut v = vec![0.; n];
    v[k] = size;
    v
}
fn over(d: f64, a: f64) -> f64 {
    if d == 0. { 0. } else { d.abs() / a }
}
fn re(l: &Laurent, p: i32) -> f64 {
    l.at(p).map_or(f64::NAN, |z| z.re)
}
fn ratio(s: &Value) -> Result<f64> {
    let s = s.as_str().ok_or("expected a rational string")?;
    let (a, b) = s.split_once('/').unwrap_or((s, "1"));
    Ok(a.parse::<f64>()? / b.parse::<f64>()?)
}

fn paper_point(name: &str) -> Result<(PhaseSpacePoint, f64)> {
    let points: Value = serde_json::from_str(POINTS)?;
    let k = &points["points"][name];
    let chart: [f64; 5] = k["native_chart"]
        .as_array()
        .ok_or("missing chart")?
        .iter()
        .map(ratio)
        .collect::<Result<Vec<_>>>()?
        .try_into()
        .map_err(|_| "need 5 invariants")?;
    let point = PhaseSpacePoint::from_invariants(chart, 1., ratio(&k["higgs_mass_squared_over_mt_squared"])?.sqrt(), Orientation::Negative)?;
    Ok((point, ratio(&k["mu_squared_over_mt_squared"])?))
}

/// What D M¹_h is supplied to the hC_F closure.
#[derive(Clone, Copy, PartialEq)]
enum Variant {
    /// Route A, CDR (the result).
    Native,
    /// Route B, CDR.
    RouteB,
    /// Route A with the native CDR M¹_h replacing the published h column.
    NativeM1,
    /// Negative controls.
    YukawaDifferentiated,
    LoopOnly,
    MuOverMFixed,
    NoWeightDimension,
    HvProjection,
    Omitted,
}

impl Variant {
    fn label(self) -> &'static str {
        match self {
            Self::Native => "route A (analytic insertions), CDR, published one-loop h column for M¹_h",
            Self::RouteB => "route B (finite mass variation), CDR, published M¹_h",
            Self::NativeM1 => "route A, CDR, native M¹_h as well (no published one-loop h input)",
            Self::YukawaDifferentiated => "negative control: D also acts on the Htt coupling (y ∝ m), D M¹_h + M¹_h",
            Self::LoopOnly => "negative control: closed loop only, open-line W₀⟨B|DB⟩ omitted",
            Self::MuOverMFixed => "negative control: μ/m held fixed (total scaling), D M¹_h + 2ε M¹_h",
            Self::NoWeightDimension => "negative control: weight dimensions d_k dropped (d = 0,0,0)",
            Self::HvProjection => "negative control: HV projection of D M¹_h in the CDR closure",
            Self::Omitted => "D M¹_h = 0 entirely (the release supplied only its exact ε⁻¹ part, and only to the ε⁻² check)",
        }
    }
    fn is_control(self) -> bool {
        !matches!(self, Self::Native | Self::RouteB | Self::NativeM1)
    }
}

struct PaperPoint {
    name: &'static str,
    bp: BornProjections,
    mu2: f64,
    shift: f64,
    one: Published,
    two: Published,
}

impl PaperPoint {
    fn slot(&self, colours: Colours) -> Result<Laurent> {
        let mut v = vec![0.; 4];
        for (col, w) in colours {
            for (i, x) in v.iter_mut().enumerate() {
                *x += w * self.one.get(self.name, "bare", col, i as i32 - 2)?.0;
            }
        }
        Ok(Laurent::real(-2, &exp_shift(&v, self.shift)))
    }
}

fn closure(p: &PaperPoint, a_units: &BTreeMap<&str, Laurent>, variant: Variant) -> Result<Value> {
    let scheme = TwoLoopUvScheme::with_colour(Channel::Qqbar, 1., p.mu2, CF_ONLY)?;
    let m1_native = &a_units["m1_cdr"];
    let m1_pub = p.slot(HEAVY)?;
    let eps = Laurent::exact(1, &[1.]);
    let dm: Option<Laurent> = match variant {
        Variant::Native | Variant::NativeM1 => Some(a_units["dm_cdr_a"].clone()),
        Variant::RouteB => Some(a_units["dm_cdr_b"].clone()),
        Variant::YukawaDifferentiated => Some(a_units["dm_cdr_a"].add(m1_native)),
        Variant::LoopOnly => Some(a_units["dm_cdr_loop"].clone()),
        Variant::MuOverMFixed => Some(a_units["dm_cdr_a"].add(&m1_native.mul(&eps).scale_real(2.))),
        Variant::NoWeightDimension => Some(a_units["dm_cdr_nodim"].clone()),
        Variant::HvProjection => Some(a_units["dm_hv_a"].clone()),
        Variant::Omitted => Some(Laurent::zero()),
    };
    let heavy_slot = if variant == Variant::NativeM1 { m1_native.clone() } else { m1_pub.clone() };
    let proj = UvProjection {
        born: Some(p.bp.cdr_bb.clone()),
        born_mass: Some(p.bp.cdr_b_db.clone()),
        born_second_mass: None,
        one_loop: [Some(p.slot(GAUGE_CF)?), Some(Laurent::zero()), Some(heavy_slot)],
        one_loop_mass: [None, None, dm],
    };
    let map = |q: &UvProjection| -> Result<Laurent> {
        let out = scheme.addition(q, 1.);
        let a = out.iter().find(|a| a.monomial == Monomial::Heavy).ok_or("n_h")?;
        a.total.clone().ok_or_else(|| format!("{:?}", a.missing).into())
    };
    let out = scheme.addition(&proj, 1.);
    let heavy: &MonomialAddition = out.iter().find(|a| a.monomial == Monomial::Heavy).ok_or("n_h")?;
    let ct = heavy.total.clone().ok_or("total")?;
    let mass_term = heavy.term(Kind::OneLoopMassInsertion).value.clone().ok_or("mass term")?;
    // Sources: published one-loop (C_F always, h unless native), two-loop bare, finite.
    let mut sources = Vec::new();
    let mut slots: Vec<(usize, &str, f64)> = vec![(0, "C_F", GAUGE_CF[0].1)];
    if variant != Variant::NativeM1 {
        slots.push((2, "h", HEAVY[0].1));
    }
    for (slot, col, w) in slots {
        for k in -2..=1 {
            let (_, e) = p.one.get(p.name, "bare", col, k)?;
            if e == 0. {
                continue;
            }
            let mut q = UvProjection::zeros();
            q.one_loop[slot] = Some(Laurent::real(-2, &exp_shift(&unit(4, (k + 2) as usize, w * e), p.shift)));
            sources.push(SourceResponse { label: format!("one-loop {col} ε^{k}"), response: map(&q)? });
        }
    }
    let (col, w) = HCF_TWO[0];
    let mut bare = vec![0.; 5];
    for (i, b) in bare.iter_mut().enumerate() {
        let k = i as i32 - 4;
        let (v, e) = p.two.get(p.name, "bare", col, k)?;
        *b = w * v;
        if e > 0. {
            let r = exp_shift(&unit(5, i, w * e), 2. * p.shift);
            sources.push(SourceResponse { label: format!("two-loop bare {col} ε^{k}"), response: Laurent::real(-4, &r) });
        }
    }
    let bare = exp_shift(&bare, 2. * p.shift);
    let (fv, fe) = p.two.get(p.name, "five_flavour_uv_ren", col, 0)?;
    let finite = w * fv;
    sources.push(SourceResponse { label: format!("published finite {col}"), response: Laurent::real(0, &[w * fe]) });
    // Native numerical uncertainty of D M¹_h: route A − route B, through δ¹.
    if !variant.is_control() {
        let diff = a_units["dm_cdr_a"].add(&a_units["dm_cdr_b"].scale_real(-1.));
        let resp = scheme.one_loop_mass().mul(&Laurent::new(-1, (-1..=1).map(|q| c(abs(diff.at(q).unwrap_or(zero())))).collect()));
        sources.push(SourceResponse { label: "native D M¹_h route A−B".into(), response: resp });
    }
    let bound = IndependentSourceBound::new(&sources, -4, 0)?;
    let ren: Vec<f64> = (-4..=0).map(|q| bare[(q + 4) as usize] + re(&ct, q)).collect();
    let allowance = |q: i32| {
        let i = (q + 4) as usize;
        bound.bound[i] + FLOOR * (bare[i].abs() + re(&ct, q).abs() + if q == 0 { finite.abs() } else { 0. })
    };
    // ε⁻²: Z_IR prediction −2C_F M¹_{h,ren} (massless q, q̄).
    let (h_ren, h_err) = {
        let (x, e) = p.one.get(p.name, "five_flavour_uv_ren", "h", 0)?;
        (HEAVY[0].1 * x, HEAVY[0].1 * e)
    };
    let want = -2. * 4. / 3. * h_ren;
    let pole_allow = allowance(-2) + 2. * 4. / 3. * h_err + FLOOR * want.abs();
    let pole_m2 = over(ren[2] - want, pole_allow);
    let poles_m4_m3 = [over(ren[0], allowance(-4)), over(ren[1], allowance(-3))];
    let fin = over(ren[4] - finite, allowance(0));
    Ok(json!({
        "variant": variant.label(), "negative_control": variant.is_control(),
        "bare_two_loop": bare, "counterterm": (-4..=0).map(|q| re(&ct, q)).collect::<Vec<_>>(),
        "renormalized": ren, "published_renormalized_finite": finite,
        "delta1_D_M1h_eps_m2_to_1": (-2..=1).map(|q| re(&mass_term, q)).collect::<Vec<_>>(),
        "eps_m4_m3_vanish_over_allowance": poles_m4_m3,
        "eps_m2_vs_ir_prediction": {"renormalized": ren[2], "minus_2CF_M1h_ren": want, "over_allowance": pole_m2},
        "eps_m1_renormalized_not_predicted_here": ren[3],
        "finite": {"difference": ren[4] - finite, "allowance": allowance(0), "over_allowance": fin,
                   "dominant_source": bound.dominant[4]},
    }))
}

fn paper_points() -> Result<Value> {
    let mut rows = Vec::new();
    for name in ["paper1", "paper2", "paper3"] {
        let start = Instant::now();
        let (point, mu2) = paper_point(name)?;
        let born = QqBorn::from_point(&point)?;
        let bp = BornProjections::qqbar(&born);
        let ins = insertion(&born, mu2)?;
        let cdr = projected(&ins, &born, &bp, true);
        let hv = projected(&ins, &born, &bp, false);
        // Control: weight dimensions dropped (d_k = 0) — the extra d_k W_k term removed.
        let p = current_projections(&born, true);
        let nodim: [Laurent; 3] = array::from_fn(|k| ins.dw_a[k].add(&ins.w[k].scale_real(-f64::from(DIM_WEIGHT[k]))));
        let nodim_dm = project(&nodim, &p).add(&cdr.open_line);
        let a = 1. / NATIVE_LOOP;
        let mut au = BTreeMap::new();
        for (k, v) in [("m1_cdr", &cdr.m1), ("dm_cdr_a", &cdr.dm_a), ("dm_cdr_b", &cdr.dm_b),
            ("dm_cdr_loop", &cdr.loop_part), ("dm_cdr_nodim", &nodim_dm), ("dm_hv_a", &hv.dm_a)]
        {
            au.insert(k, trim(v.scale_real(a)));
        }
        let pp = PaperPoint {
            name,
            bp: bp.clone(),
            mu2,
            shift: mu2.ln() - (4. * PI).ln() + EULER,
            one: Published::parse(ONE)?,
            two: Published::parse(TWO)?,
        };
        // Input checks: native CDR M¹_h vs published h column ε⁻²..ε¹;
        // exact leading pole (D M¹_h)₋₁ = −(4/3)T_F (D B)₀.
        let published = pp.slot(HEAVY)?;
        let mut m1_rows = Vec::new();
        let mut m1_worst = 0_f64;
        for k in -2..=1 {
            let mut err = 0.;
            for j in -2..=k {
                let (_, ej) = pp.one.get(name, "bare", "h", j)?;
                err += 4. * ej * pp.shift.abs().powi(k - j) / (1..=(k - j)).map(f64::from).product::<f64>();
            }
            let (n, q) = (re(&au["m1_cdr"], k), re(&published, k));
            let r = over(n - q, err + 1e-10 * q.abs().max(1.));
            m1_worst = m1_worst.max(r);
            m1_rows.push(json!({"power": k, "native": n, "published": q, "allowance": err, "over_allowance": r}));
        }
        // a-units: D B carries no loop factor.
        let lead_want = -4. / 3. * 0.5 * re(&bp.cdr_b_db, 0);
        let lead = re(&au["dm_cdr_a"], -1);
        let lead_rel = (lead - lead_want).abs() / lead_want.abs();
        let lead_b = (re(&au["dm_cdr_b"], -1) - lead_want).abs() / lead_want.abs();
        let variants = [
            Variant::Native,
            Variant::RouteB,
            Variant::NativeM1,
            Variant::Omitted,
            Variant::YukawaDifferentiated,
            Variant::LoopOnly,
            Variant::MuOverMFixed,
            Variant::NoWeightDimension,
            Variant::HvProjection,
        ];
        let closures = variants.iter().map(|v| closure(&pp, &au, *v)).collect::<Result<Vec<_>>>()?;
        let point_s = start.elapsed().as_secs_f64();
        rows.push(json!({
            "point": name, "mu2_over_mt2": mu2,
            "D_M1h_a_units": {
                "cdr_route_a": series(&au["dm_cdr_a"], -2, 2), "cdr_route_b": series(&au["dm_cdr_b"], -2, 2),
                "hv_route_a": series(&au["dm_hv_a"], -2, 2), "hv_route_b": series(&hv.dm_b.scale_real(a), -2, 2),
                "cdr_closed_loop_part": series(&au["dm_cdr_loop"], -2, 2),
                "cdr_open_line_part_W0_BDB": series(&cdr.open_line.scale_real(a), -2, 2)},
            "M1h_cdr_a_units": series(&au["m1_cdr"], -2, 2),
            "route_agreement_cdr": route_agreement(&cdr.dm_a, &cdr.dm_b, -2, 2),
            "route_agreement_hv": route_agreement(&hv.dm_a, &hv.dm_b, -2, 2),
            "route_b_truncation_estimate_native": ins.route_b_truncation,
            "route_a_rational_truncation_estimate_native": ins.route_a_rational_truncation,
            "input_checks": {"native_M1h_vs_published_h": m1_rows, "worst_over_allowance": m1_worst,
                "leading_pole_D_M1h_minus1_rel_error": {"route_a": lead_rel, "route_b": lead_b, "exact": lead_want}},
            "closures": closures,
            "diagnostics": ins.diagnostics, "seconds": {"stages": ins.seconds, "point_total": point_s}}));
    }
    Ok(json!({"points": rows}))
}

// ------------------------------------------------------------ 500 GeV and probes

fn archived() -> Result<Value> {
    let events = controls::events()?;
    let e = events.iter().find(|e| e.name == "archived").ok_or("archived event")?;
    let mt = e.point.top_mass();
    let born = QqBorn::from_point(&e.point)?;
    let bp = BornProjections::qqbar(&born);
    let mut rows = Vec::new();
    for mu2 in [1., mt * mt] {
        let start = Instant::now();
        let ins = insertion(&born, mu2)?;
        let scheme = TwoLoopUvScheme::new(Channel::Qqbar, mt, mu2)?;
        for cdr in [false, true] {
            let pr = projected(&ins, &born, &bp, cdr);
            let proj = UvProjection {
                born: Some(if cdr { bp.cdr_bb.clone() } else { bp.hv_bb.clone() }),
                born_mass: Some(if cdr { bp.cdr_b_db.clone() } else { bp.hv_b_db.clone() }),
                born_second_mass: None,
                one_loop: [None, None, Some(trim(pr.m1.clone()))],
                one_loop_mass: [None, None, Some(trim(pr.dm_a.clone()))],
            };
            let out = scheme.addition(&proj, NATIVE_LOOP);
            let heavy = out.iter().find(|a| a.monomial == Monomial::Heavy).ok_or("n_h")?;
            let term = heavy.term(Kind::OneLoopMassInsertion).value.clone().ok_or("mass term")?;
            let lead_want = -4. / 3. * 0.5 * re(if cdr { &bp.cdr_b_db } else { &bp.hv_b_db }, 0) * NATIVE_LOOP;
            let scale = 2. * born.spin_colour_sum * NATIVE_LOOP * NATIVE_LOOP;
            rows.push(json!({"mu2_GeV2": mu2, "projection": if cdr { "CDR" } else { "HV" },
                "M1h_native": series(&pr.m1, -2, 2),
                "D_M1h_route_a": series(&pr.dm_a, -2, 2), "D_M1h_route_b": series(&pr.dm_b, -2, 2),
                "route_agreement": route_agreement(&pr.dm_a, &pr.dm_b, -2, 2),
                "leading_pole_rel_error": (re(&pr.dm_a, -1) - lead_want).abs() / lead_want.abs(),
                "delta1_D_M1h_native_units": series(&term, -2, 1),
                "delta1_D_M1h_over_2BB_loop2": (-2..=1).map(|q| term.at(q).map(|z| z.re / scale)).collect::<Vec<_>>(),
                "n_h_total_still_missing": heavy.missing}));
        }
        rows.push(json!({"mu2_GeV2": mu2, "diagnostics": ins.diagnostics,
            "seconds": {"stages": ins.seconds, "scale_total": start.elapsed().as_secs_f64()}}));
    }
    Ok(json!({"event": "archived 500 GeV", "top_mass_GeV": mt, "rows": rows,
        "normalization": "native: unaveraged 2⟨B|·⟩, unit g_s and Htt, (16π²)⁻¹ per loop, per unit n_h",
        "closure": "not applicable: no native or archived bare two-loop n_h C_F amplitude exists at this event"}))
}

/// Heavy-top probe: at invariants scaled by σ the triangle obeys the
/// low-energy theorem F ∝ 1/m at fixed Htt, so D W_{1,2}/W_{1,2} → −1 at ε⁰
/// with O(σ) corrections. (The vacuum polarization is tested by its exact pole.)
fn heavy_probe(born: &QqBorn) -> Result<Value> {
    let mut rows = Vec::new();
    for sigma in [1e-2, 1e-3] {
        let mut b = born.clone();
        b.closed_top_invariants = born.closed_top_invariants.map(|x| x * sigma);
        let ins = insertion(&b, 1.)?;
        let ratio = |w: &[Laurent; 3], k: usize| {
            let (d, v) = (w[k].at(0).unwrap_or(zero()), ins.w[k].at(0).unwrap_or(zero()));
            (d / v).re
        };
        rows.push(json!({"sigma": sigma,
            "route_a_DW1_over_W1": ratio(&ins.dw_a, 1), "route_a_DW2_over_W2": ratio(&ins.dw_a, 2),
            "route_b_DW1_over_W1": ratio(&ins.dw_b, 1), "route_b_DW2_over_W2": ratio(&ins.dw_b, 2),
            "expected_limit": -1.}));
    }
    Ok(json!(rows))
}

// ------------------------------------------------------------ report

fn golden(report: &Value) -> Value {
    let mut pts = Vec::new();
    for p in report["paper"]["points"].as_array().into_iter().flatten() {
        let closures: Vec<Value> = p["closures"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|c| json!({"variant": c["variant"], "renormalized": c["renormalized"],
                "delta1_D_M1h_eps_m2_to_1": c["delta1_D_M1h_eps_m2_to_1"], "finite_over_allowance": c["finite"]["over_allowance"],
                "eps_m2_over_allowance": c["eps_m2_vs_ir_prediction"]["over_allowance"]}))
            .collect();
        pts.push(json!({"point": p["point"], "D_M1h_cdr": p["D_M1h_a_units"]["cdr_route_a"],
            "D_M1h_hv": p["D_M1h_a_units"]["hv_route_a"], "closures": closures}));
    }
    let arch: Vec<Value> = report["archived"]["rows"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|r| r.get("projection").is_some())
        .map(|r| json!({"mu2_GeV2": r["mu2_GeV2"], "projection": r["projection"], "D_M1h": r["D_M1h_route_a"],
            "delta1_D_M1h": r["delta1_D_M1h_native_units"]}))
        .collect();
    json!({"paper": pts, "archived": arch, "summary": report["summary"]})
}

fn compare(a: &Value, b: &Value, path: &str, out: &mut Vec<String>) {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            let tol = if path.contains("over_allowance") || path.contains("summary") { 1e-3 } else { 1e-7 };
            if (x - y).abs() > tol * x.abs().max(y.abs()).max(1e-6) {
                out.push(format!("{path}: {x} vs {y}"));
            }
        }
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => {
            for (i, (u, v)) in x.iter().zip(y).enumerate() {
                compare(u, v, &format!("{path}[{i}]"), out);
            }
        }
        (Value::Object(x), Value::Object(y)) if x.len() == y.len() => {
            for (k, u) in x {
                match y.get(k) {
                    Some(v) => compare(u, v, &format!("{path}.{k}"), out),
                    None => out.push(format!("{path}.{k} missing")),
                }
            }
        }
        _ if a == b => {}
        _ => out.push(format!("{path}: {a} vs {b}")),
    }
}

fn main() -> Result<()> {
    let start = Instant::now();
    let paper = paper_points()?;
    let arch = archived()?;
    let (p1, _) = paper_point("paper1")?;
    let probe = heavy_probe(&QqBorn::from_point(&p1)?)?;
    // Summary: worst ratios over the three points.
    let mut worst: BTreeMap<String, f64> = BTreeMap::new();
    let mut route = 0_f64;
    let mut lead = 0_f64;
    let mut m1 = 0_f64;
    for p in paper["points"].as_array().into_iter().flatten() {
        for c in p["closures"].as_array().into_iter().flatten() {
            let label = c["variant"].as_str().unwrap_or("?").to_string();
            let f = c["finite"]["over_allowance"].as_f64().unwrap_or(f64::NAN);
            let e = worst.entry(format!("finite: {label}")).or_insert(0.);
            *e = e.max(f);
            let pm = c["eps_m2_vs_ir_prediction"]["over_allowance"].as_f64().unwrap_or(f64::NAN);
            let e = worst.entry(format!("eps^-2: {label}")).or_insert(0.);
            *e = e.max(pm);
        }
        for k in ["route_agreement_cdr", "route_agreement_hv"] {
            for s in ["max_abs_re_difference_over_max_coefficient", "max_abs_im_difference_over_max_coefficient"] {
                route = route.max(p[k][s].as_f64().unwrap_or(f64::NAN));
            }
        }
        let l = &p["input_checks"]["leading_pole_D_M1h_minus1_rel_error"];
        lead = lead.max(l["route_a"].as_f64().unwrap_or(f64::NAN)).max(l["route_b"].as_f64().unwrap_or(f64::NAN));
        m1 = m1.max(p["input_checks"]["worst_over_allowance"].as_f64().unwrap_or(f64::NAN));
    }
    let summary = json!({"worst_over_allowance": worst, "route_a_vs_b_max_scaled": route,
        "leading_pole_max_rel": lead, "native_M1h_vs_published_worst_over_allowance": m1});
    let report = json!({"convention": "D = m∂/∂m on internal top propagators (denominators and numerator masses, closed loop and open line), external momenta, spinors, μ and Htt fixed; a=αs/(4π) units for the paper points",
        "paper": paper, "archived": arch, "heavy_top_probe": probe, "summary": summary,
        "seconds_total": start.elapsed().as_secs_f64()});
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("--golden") => println!("{}", serde_json::to_string_pretty(&golden(&report))?),
        Some("--check") => {
            let file = args.get(1).ok_or("--check FILE")?;
            let want: Value = serde_json::from_str(&std::fs::read_to_string(file)?)?;
            let mut diffs = Vec::new();
            compare(&golden(&report), &want, "", &mut diffs);
            println!("{}", serde_json::to_string_pretty(&json!({"differences": diffs, "summary": report["summary"],
                "seconds_total": report["seconds_total"]}))?);
            if !diffs.is_empty() {
                return Err(format!("{} golden differences", diffs.len()).into());
            }
        }
        _ => println!("{}", serde_json::to_string_pretty(&report)?),
    }
    Ok(())
}
