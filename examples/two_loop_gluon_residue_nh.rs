//! The two-loop closed-top on-shell gluon residue for gg → t t̄ H and its
//! contraction with the real gg Born.
//!
//! 1. Constant. `closed_top_gluon_residue` is compared with:
//!    - the exact rationals of the independent Feynman-rule derivation
//!      (benchmarks/renormalization/closed_top_gluon_residue_derivation.py);
//!    - an independent coding of Czakon–Mitov–Moch, arXiv:0707.4139, eq. (24)
//!      (renormalized), at every scale used;
//!    - the release's own C_F T_F coupling decoupling (Agarwal et al. eqs. 40, 46),
//!      through the abelian identity Z_g = Z₃^{-1/2}.
//!    Fixed-normalization negative controls are run against eq. (24): leg
//!    multiplicity, mass counterterm, re-expansion sign, log shift and α/2π.
//!    The release's existing one-loop and n_l n_h residue slots are checked
//!    against the same equation, which fixes the leg multiplicity.
//! 2. Operator. `TwoLoopUvScheme` now carries the slot (gg, n_h, ext). Z² is
//!    recomposed from its public accessors on every monomial of both channels,
//!    and the release's gg n_h slot and Z² B are compared with the module's
//!    slot for SU(3) and a custom colour at several scales.
//! 3. Born contraction. The constant is applied to the gg Born, as
//!    2⟨B|Z B⟩ = Z · 2⟨B|B⟩, summed over all colours and helicities (HV, and
//!    CDR with the ε-dependent polarization multiplicities). Points: the
//!    archived 500 GeV event at μ = m_t and at μ² = 1 GeV², the four other
//!    MadLoop events and the three paper points. Colour sums are checked against
//!    an explicit SU(3) sum and the helicity sum against the projection. The
//!    other n_h counterterm kinds are listed separately, as computed or missing.
//!
//! Usage: no argument prints the full JSON report; `--golden` prints the
//! timing-free golden result; `--check FILE` compares it with FILE.
#[allow(dead_code)]
#[path = "support/amplitude_points.rs"]
mod controls;

use controls::Result;
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product},
    families::Channel,
    renormalization::{
        closed_top_gluon_residue::ClosedTopGluonResidue,
        two_loop::{
            BornProjections, ColourFactors, FLAVOURS, Flavour, Kind, Laurent, MONOMIALS, Monomial, NATIVE_LOOP, SU3,
            TwoLoopUvScheme, UvProjection,
        },
    },
};
use serde_json::{Value, json};
use std::{f64::consts::PI, time::Instant};

const DERIVATION: &str = include_str!("../benchmarks/renormalization/closed-top-gluon-residue-derivation.json");
const MIXED_GG: &str = include_str!("../benchmarks/two-loop-complete-mixed-gg.json");
const ZETA_3: f64 = 1.202_056_903_159_594_2;

fn frac(s: &str) -> Result<f64> {
    let (a, b) = s.split_once('/').unwrap_or((s, "1"));
    Ok(a.parse::<f64>()? / b.parse::<f64>()?)
}

fn series(l: &Laurent, from: i32, to: i32) -> Value {
    Value::Array(
        (from..=to)
            .map(|p| match l.at(p) {
                Some(v) => json!({"power": p, "re": v.re, "im": v.im}),
                None => json!({"power": p, "unknown": true}),
            })
            .collect(),
    )
}

fn max_dev(a: &Laurent, b: &Laurent, from: i32, to: i32) -> f64 {
    (from..=to)
        .map(|p| {
            let d = a.at(p).unwrap() - b.at(p).unwrap();
            (d.re * d.re + d.im * d.im).sqrt()
        })
        .fold(0., f64::max)
}

/// A = e^{γε}Γ(1+ε)(μ²/m²)^ε, independently via the release's 4-term form (through ε³).
fn release_a(l: f64) -> Laurent {
    Laurent::real(0, &[1., l, l * l / 2. + PI * PI / 12., l.powi(3) / 6. + l * PI * PI / 12. - ZETA_3 / 3.])
}

/// Czakon–Mitov–Moch eq. (24), coefficient of (αs/2π)² n_h T_F in the C_F and C_A brackets.
fn cmm_eq24(l: f64) -> (Laurent, Laurent, Laurent, Laurent, Laurent) {
    let p2 = PI * PI;
    let cf = Laurent::real(-1, &[-0.5, -l - 15. / 4.]);
    let ca = Laurent::real(-2, &[35. / 36., 13. / 18. * l - 5. / 8., -1.25 * l + l * l / 9. + 13. / 48. + 13. * p2 / 216.]);
    // One loop, coefficient of (αs/2π) n_h T_F, through ε².
    let one = Laurent::real(
        -1,
        &[-2. / 3., -2. / 3. * l, -l * l / 3. - p2 / 18., -l.powi(3) / 9. - p2 / 18. * l + 2. / 9. * ZETA_3],
    );
    // n_l T_F bracket (coefficient of (αs/2π)² n_h T_F n_l T_F).
    let nl = Laurent::real(-2, &[-4. / 9., -4. / 9. * l, -2. / 9. * l * l - p2 / 27.]);
    // n_h T_F bracket (α^(n_f) with the top active).
    let nh = Laurent::real(-1, &[4. / 9. * l, 2. / 3. * l * l + p2 / 27.]);
    (cf, ca, one, nl, nh)
}

/// Z² at monomial m: own two-loop parts plus the i<j one-loop cross products,
/// from the public accessors, with an optional external slot override.
fn z2(s: &TwoLoopUvScheme, m: Monomial, ext: Option<&Laurent>) -> Option<Laurent> {
    let mut tot = Laurent::zero();
    for i in 0..4 {
        let v = match (i, ext) {
            (0, Some(e)) => e.clone(),
            _ => s.two_loop_constant(i, m)?,
        };
        tot = tot.add(&v);
    }
    for i in 0..4 {
        for j in i + 1..4 {
            for f in FLAVOURS {
                for g in FLAVOURS {
                    if Monomial::of(f, g) == m {
                        tot = tot.add(&s.one_loop_constant(i, f).mul(&s.one_loop_constant(j, g)));
                    }
                }
            }
        }
    }
    Some(tot)
}

fn unit_born() -> UvProjection {
    UvProjection { born: Some(Laurent::exact(0, &[1.])), ..UvProjection::zeros() }
}

/// Section 1: the constant against the derivation, eq. (24), the abelian identity, and controls.
fn constant_checks() -> Result<Value> {
    let fixture: Value = serde_json::from_str(DERIVATION)?;
    let z = &fixture["Z3_two_loop_bare_a0_pole_mass_per_TF_A2"];
    let (rf, ra) = ClosedTopGluonResidue::bare_rational_series(6);
    let mut worst = 0_f64;
    let mut orders = 0;
    for (name, mine) in [("CF", &rf), ("CA", &ra)] {
        for (p, v) in z[name].as_object().ok_or("fixture")? {
            let p: i32 = p.parse()?;
            let r = frac(v.as_str().ok_or("fraction")?)?;
            let got = mine.at(p).ok_or("depth")?.re;
            worst = worst.max((got - r).abs() / r.abs().max(1.));
            orders += 1;
        }
    }
    if worst > 1e-12 {
        return Err(format!("module vs derivation: {worst:e}").into());
    }
    let derivation = json!({"coefficients_compared": orders, "max_relative_difference": worst,
        "derivation_cmm_eq22_exact_through": fixture["cmm_eq22_comparison"]["CF"]["orders_compared"],
        "xi_independence": fixture["xi_independence"], "gauge_invariance_checks": fixture["gauge_invariance_checks"]});

    // eq. (24) and the controls at the scales used below (ln μ²/m²).
    let mt: f64 = 173.3;
    let scales = [("mu=mt", 0.), ("mu2=1GeV2", -2. * mt.ln()), ("l=2.27", 2.27), ("l=+3", 3.)];
    let cf_only = ColourFactors { cf: 1., ca: 0., tf: 1. };
    let ca_only = ColourFactors { cf: 0., ca: 1., tf: 1. };
    let without_mass = &z["CF_without_mass_counterterm"];
    let mut rows = Vec::new();
    let mut worst24 = 0_f64;
    let mut control_min = f64::INFINITY;
    for (tag, l) in scales {
        let mu2 = l.exp();
        let (cf24, ca24, one24, nl24, nh24) = cmm_eq24(l);
        let (cf24, ca24) = (cf24.scale_real(4.), ca24.scale_real(4.));
        let rc = ClosedTopGluonResidue::new(cf_only, 1., mu2, 2)?;
        let ra_ = ClosedTopGluonResidue::new(ca_only, 1., mu2, 2)?;
        let d_cf = max_dev(&rc.slot, &cf24, -2, 0);
        let d_ca = max_dev(&ra_.slot, &ca24, -2, 0);
        worst24 = worst24.max(d_cf).max(d_ca);
        // Abelian identity against the release's decoupling (C_F slice).
        let s_cf = TwoLoopUvScheme::with_colour(Channel::Gg, 1., mu2, cf_only)?;
        let za_cf = s_cf.two_loop_constant(2, Monomial::Heavy).ok_or("za")?;
        let abelian = max_dev(&rc.slot, &za_cf.scale_real(-1.), -2, 0);
        worst24 = worst24.max(abelian);
        // Leg multiplicity, fixed by the release's existing slots against eq. (24).
        let s_full = TwoLoopUvScheme::with_colour(Channel::Gg, 1., mu2, ColourFactors { cf: 0., ca: 0., tf: 1. })?;
        let one_slot = s_full.one_loop_constant(0, pp_tth::renormalization::two_loop::Flavour::Heavy);
        let one_dev = max_dev(&one_slot, &one24.scale_real(2.), -1, 2);
        let lh_slot = s_full.two_loop_constant(0, Monomial::LightHeavy).ok_or("lh")?;
        let lh_dev = max_dev(&lh_slot, &nl24.scale_real(4.), -2, 0);
        // n_h²: CMM (top active in αs) must equal z_h² − z_h z_h^pole, which the
        // switch to αs^(n_l) removes; the release's decoupled slot is 0.
        let zh = s_full.one_loop_constant(2, pp_tth::renormalization::two_loop::Flavour::Heavy);
        let zh_pole = Laurent::exact(-1, &[4. / 3.]);
        let hh_conv = zh.mul(&zh).add(&zh.mul(&zh_pole).scale_real(-1.));
        let hh_dev = max_dev(&hh_conv, &nh24.scale_real(4.), -2, 0);
        let hh_slot = s_full.two_loop_constant(0, Monomial::HeavySquared).ok_or("hh")?;
        let hh_zero = max_dev(&hh_slot, &Laurent::zero(), -2, 0);
        worst24 = worst24.max(one_dev).max(lh_dev).max(hh_dev).max(hh_zero);
        // Negative controls (each must fail): max deviation from 4×eq. (24), C_F and C_A combined.
        let a = release_a(l);
        let a2 = a.mul(&a);
        let wm = Laurent::real(
            -1,
            &(-1..=2).map(|p| frac(without_mass[p.to_string()].as_str().unwrap()).unwrap()).collect::<Vec<_>>(),
        );
        let shifted_c = ClosedTopGluonResidue::new(cf_only, 1., (2. * l).exp(), 2)?;
        let shifted_a = ClosedTopGluonResidue::new(ca_only, 1., (2. * l).exp(), 2)?;
        let bare_once_c = ClosedTopGluonResidue::bare_rational_series(2).0.mul(&a);
        let both = |c: &Laurent, a_: &Laurent| max_dev(c, &cf24, -2, 0).max(max_dev(a_, &ca24, -2, 0));
        let controls = json!({
            "single_leg_sqrtZ3": both(&rc.slot.scale_real(0.5), &ra_.slot.scale_real(0.5)),
            "four_legs_Z3_squared": both(&rc.slot.scale_real(2.), &ra_.slot.scale_real(2.)),
            "no_mass_counterterm": max_dev(&wm.mul(&a2).scale_real(4.), &cf24, -2, 0),
            "no_coupling_reexpansion": max_dev(&ra_.bare_ca, &ca24, -2, 0),
            "reexpansion_sign_flipped": max_dev(&ra_.bare_ca.add(&ra_.coupling_reexpansion.scale_real(-1.)), &ca24, -2, 0),
            "alpha_over_4pi_not_2pi": both(&rc.slot.scale_real(0.25), &ra_.slot.scale_real(0.25)),
            "log_doubled_ln_mu_over_m": if l == 0. { Value::Null } else { json!(both(&shifted_c.slot, &shifted_a.slot)) },
            "single_A_on_bare_cf": if l == 0. { Value::Null } else { json!(max_dev(&bare_once_c, &cf24, -2, 0)) },
            "slot_sign_flipped": both(&rc.slot.scale_real(-1.), &ra_.slot.scale_real(-1.)),
        });
        for v in controls.as_object().unwrap().values() {
            if let Some(x) = v.as_f64() {
                control_min = control_min.min(x);
            }
        }
        rows.push(json!({"scale": tag, "ln_mu2_over_m2": l,
            "slot_minus_4x_eq24": {"CF": d_cf, "CA": d_ca},
            "CF_slot_plus_release_decoupled_Za_nh": abelian,
            "release_one_loop_slot_minus_2x_eq24": one_dev,
            "release_nl_nh_slot_minus_4x_eq24": lh_dev,
            "nh2_scheme_conversion_minus_4x_eq24": hh_dev,
            "release_decoupled_nh2_slot_abs": hh_zero,
            "negative_controls_max_deviation": controls}));
    }
    if worst24 > 1e-12 || control_min < 1e-2 {
        return Err(format!("eq. (24) checks: worst {worst24:e}, weakest control {control_min:e}").into());
    }
    Ok(json!({"derivation": derivation, "eq24": rows, "max_eq24_deviation": worst24,
              "weakest_negative_control": control_min}))
}

fn abs2(c: C64) -> f64 {
    c.re * c.re + c.im * c.im
}

/// Section 2: Z² recomposed from public accessors equals the release's Z² B on every complete slot.
fn recomposition_checks() -> Result<Value> {
    let mut worst = 0_f64;
    let mut n = 0;
    for channel in [Channel::Qqbar, Channel::Gg] {
        for (mt, mu2) in [(173.3, 173.3 * 173.3), (173.3, 1.), (1., 2.27_f64.exp())] {
            let s = TwoLoopUvScheme::new(channel, mt, mu2)?;
            let out = s.addition(&unit_born(), 1.);
            for m in MONOMIALS {
                let t = &out.iter().find(|a| a.monomial == m).ok_or("m")?.term(Kind::BornTwoLoopConstant);
                let (Some(release), Some(mine)) = (&t.value, z2(&s, m, None)) else { continue };
                worst = worst.max(max_dev(release, &mine, -4, 0));
                n += 1;
            }
        }
    }
    if worst > 1e-12 {
        return Err(format!("recomposition: {worst:e}").into());
    }
    // Production wiring: the release's gg n_h external slot is the module's
    // slot through ε⁴, and its Z²B at n_h is the recomposition with that slot,
    // for SU(3) and a custom colour at several positive scales.
    let custom = ColourFactors { cf: 0.7, ca: 2.3, tf: 0.4 };
    let mut wired = 0_f64;
    let mut wired_n = 0;
    for colour in [SU3, custom] {
        for (mt, mu2) in [(173.3, 173.3 * 173.3), (173.3, 1.), (1., 2.27_f64.exp()), (2.5, 40.)] {
            let s = TwoLoopUvScheme::with_colour(Channel::Gg, mt, mu2, colour)?;
            let slot = ClosedTopGluonResidue::new(colour, mt, mu2, 4)?.slot;
            let release = s.two_loop_constant(0, Monomial::Heavy).ok_or("release gg n_h slot missing")?;
            if release.last != 4 {
                return Err(format!("release slot depth {} (want ε⁴)", release.last).into());
            }
            wired = wired.max(max_dev(&release, &slot, -2, 4));
            let out = s.addition(&unit_born(), 1.);
            let a = out.iter().find(|a| a.monomial == Monomial::Heavy).ok_or("nh")?;
            let z2b = a.term(Kind::BornTwoLoopConstant).value.clone().ok_or("release Z²B at n_h withheld")?;
            wired = wired.max(max_dev(&z2b, &z2(&s, Monomial::Heavy, Some(&slot)).ok_or("z2")?, -4, 0));
            wired_n += 1;
        }
    }
    if wired > 1e-12 {
        return Err(format!("production wiring: {wired:e}").into());
    }
    Ok(json!({"slots_compared": n, "max_abs_difference": worst,
              "production_gg_nh_slot": {"cases": wired_n, "through_eps": 4, "max_abs_difference": wired}}))
}

/// Explicit SU(3) colour sum Σ_{a,b,k,l} |c₁(TᵃTᵇ)_kl + c₂(TᵇTᵃ)_kl|².
fn explicit_colour_sum(c: [C64; 2]) -> f64 {
    let z = C64::new(0., 0.);
    let r3 = 1. / 3_f64.sqrt();
    let i = C64::new(0., 1.);
    let o = C64::new(1., 0.);
    let gm: [[[C64; 3]; 3]; 8] = [
        [[z, o, z], [o, z, z], [z, z, z]],
        [[z, -i, z], [i, z, z], [z, z, z]],
        [[o, z, z], [z, -o, z], [z, z, z]],
        [[z, z, o], [z, z, z], [o, z, z]],
        [[z, z, -i], [z, z, z], [i, z, z]],
        [[z, z, z], [z, z, o], [z, o, z]],
        [[z, z, z], [z, z, -i], [z, i, z]],
        [[o * r3, z, z], [z, o * r3, z], [z, z, o * (-2. * r3)]],
    ];
    let t = |a: usize, k: usize, l: usize| gm[a][k][l] * 0.5;
    let mut sum = 0.;
    for a in 0..8 {
        for b in 0..8 {
            for k in 0..3 {
                for l in 0..3 {
                    let (mut ab, mut ba) = (z, z);
                    for j in 0..3 {
                        ab += t(a, k, j) * t(b, j, l);
                        ba += t(b, k, j) * t(a, j, l);
                    }
                    let m = c[0] * ab + c[1] * ba;
                    sum += abs2(m);
                }
            }
        }
    }
    sum
}

struct PointInput<'a> {
    name: &'a str,
    point: &'a pp_tth::kinematics::PhaseSpacePoint,
    scales: Vec<(&'static str, f64)>,
    heavy_one_loop: Option<&'a Value>,
}

/// Section 3: Born contraction at one point.
fn born_point(p: &PointInput, per_helicity: bool) -> Result<Value> {
    let t0 = Instant::now();
    let gg = GgBorn::from_point(p.point)?;
    let bg = BornProjections::gg(&gg)?;
    let born_seconds = t0.elapsed().as_secs_f64();
    // Colours: gram projection vs explicit SU(3), helicities: per-helicity sum vs projection.
    let mut hel_sum = C64::new(0., 0.);
    let mut colour_dev = 0_f64;
    let mut hel_rows = Vec::new();
    for h in &gg.helicities {
        let a = [h.amplitudes[0], h.amplitudes[1], C64::new(0., 0.)];
        let gram = colour_inner_product(&a, &GG_COLOUR_GRAM, &a);
        let explicit = explicit_colour_sum(h.amplitudes);
        colour_dev = colour_dev.max((gram.re - explicit).abs() / explicit.max(1e-300)).max(gram.im.abs() / explicit.max(1e-300));
        hel_sum += gram * 2.;
        if per_helicity {
            hel_rows.push(json!({"helicities": h.helicities, "two_BB": 2. * gram.re}));
        }
    }
    let hv0 = bg.hv_bb.at(0).ok_or("hv")?;
    let hel_dev = abs2(hel_sum - hv0).sqrt() / hv0.re.abs();
    if colour_dev > 1e-12 || hel_dev > 1e-12 {
        return Err(format!("{}: colour {colour_dev:e}, helicity {hel_dev:e}", p.name).into());
    }
    let mt = p.point.top_mass();
    let loop2 = NATIVE_LOOP * NATIVE_LOOP;
    let mut scales = Vec::new();
    for (tag, mu2) in &p.scales {
        let s = TwoLoopUvScheme::new(Channel::Gg, mt, *mu2)?;
        let r = ClosedTopGluonResidue::new(SU3, mt, *mu2, 2)?;
        let z2h = z2(&s, Monomial::Heavy, Some(&r.slot)).ok_or("z2h")?;
        let rest = z2h.add(&r.slot.scale_real(-1.));
        let mut projections = Vec::new();
        for cdr in [false, true] {
            let (bb, bdb) = if cdr { (&bg.cdr_bb, &bg.cdr_b_db) } else { (&bg.hv_bb, &bg.hv_b_db) };
            let scale = bb.at(0).ok_or("bb")?.re * loop2;
            let term = |z: &Laurent| z.mul(bb).scale_real(loop2);
            let scaled = |z: &Laurent| z.mul(bb).scale_real(1. / bb.at(0).unwrap().re);
            // Keep the complete operator's missing gauge input distinct from the
            // separately computable term proportional to the closed-top amplitude.
            let mut proj = UvProjection {
                born: Some(bb.clone()),
                born_mass: Some(bdb.clone()),
                ..Default::default()
            };
            if let Some(archived) = p.heavy_one_loop {
                let source_mu2 = archived["mu_squared_GeV2"].as_f64().ok_or("closed-top source scale")?;
                let log_ratio = (mu2 / source_mu2).ln();
                let src = if cdr { &archived["CDR_per_light"]["spin_sum"] } else { &archived["per_light"] };
                let read = |v: &Value| -> Result<C64> {
                    Ok(C64::new(v["re"].as_f64().ok_or("closed-top real part")?,
                                v["im"].as_f64().ok_or("closed-top imaginary part")?))
                };
                let finite = read(&src["heavy_one_loop_finite"])?;
                let eps1 = read(&src["heavy_one_loop_epsilon_one"])? + finite * log_ratio;
                proj.one_loop[2] = Some(Laurent::new(0, vec![finite, eps1]));
            }
            let closed_top_part = proj.one_loop[2].as_ref().map(|h|
                series(&s.one_loop_factor(Flavour::Gauge).mul(h).scale_real(NATIVE_LOOP / scale), -4, 0));
            let out = s.addition(&proj, NATIVE_LOOP);
            let nh = out.iter().find(|a| a.monomial == Monomial::Heavy).ok_or("nh")?;
            let kind = |k: Kind| -> Value {
                let t = nh.term(k);
                json!({"absent": t.absent, "value_scaled": t.value.as_ref().map(|v| series(&v.scale_real(1. / scale), -4, 0)),
                       "missing_in_release": t.missing})
            };
            let z2b = term(&z2h);
            // The production operator now applies the slot itself.
            let rel = nh.term(Kind::BornTwoLoopConstant).value.as_ref().ok_or("release Z²B at n_h withheld")?;
            let rel_dev = max_dev(rel, &z2b, -2, 0) / scale;
            if rel_dev > 1e-12 {
                return Err(format!("{}: release Z²B vs recomposition {rel_dev:e}", p.name).into());
            }
            projections.push(json!({
                "projection": if cdr { "CDR" } else { "HV" },
                "two_BB_eps0": bb.at(0).unwrap().re,
                "scale_note": "scaled = value / (2BB|ε⁰ (16π²)⁻²); value in GeV⁻² with unit g_s, Htt",
                "Z2B_nh_complete_scaled": series(&scaled(&z2h), -2, 0),
                "Z2B_nh_complete_GeV-2": series(&z2b, -2, 0),
                "new_external_slot_scaled": {
                    "bare_CF_TF_with_mass_counterterm": series(&scaled(&r.bare_cf), -2, 0),
                    "bare_CA_TF": series(&scaled(&r.bare_ca), -2, 0),
                    "coupling_reexpansion_minus_z0_zh": series(&scaled(&r.coupling_reexpansion), -2, 0),
                    "sum": series(&scaled(&r.slot), -2, 0)},
                "rest_of_Z2_nh_scaled (Z_Q, Z_a, Z_y and cross terms)": series(&scaled(&rest), -2, 0),
                "release_operator_other_kinds": {
                    "one_loop_coupling_and_field": kind(Kind::OneLoopCouplingAndField),
                    "one_loop_coupling_and_field_closed_top_part_scaled": closed_top_part,
                    "closed_top_one_loop_used": proj.one_loop[2].as_ref().map(|h| series(h, 0, 1)),
                    "one_loop_mass_insertion": kind(Kind::OneLoopMassInsertion),
                    "born_mass_times_one_loop_factor": kind(Kind::BornMassTimesOneLoopFactor),
                    "born_mass_two_loop": kind(Kind::BornMassTwoLoop),
                    "born_second_mass_derivative": kind(Kind::BornSecondMassDerivative),
                    "born_two_loop_constant (release)": kind(Kind::BornTwoLoopConstant)},
            }));
        }
        scales.push(json!({"scale": tag, "mu_squared_GeV2": mu2, "ln_mu2_over_mt2": (mu2 / (mt * mt)).ln(),
            "slot_a2_units": series(&r.slot, -2, 2), "Z2_nh_a2_units": series(&z2h, -2, 0),
            "projections": projections}));
    }
    let mut out = json!({"point": p.name, "top_mass": mt, "s_hat": gg.s_hat,
        "colour_gram_vs_explicit_SU3_max_rel": colour_dev, "helicity_sum_vs_projection_rel": hel_dev,
        "scales": scales, "born_seconds": born_seconds});
    if per_helicity {
        out["per_helicity_two_BB"] = Value::Array(hel_rows);
    }
    Ok(out)
}

fn born_section() -> Result<Value> {
    let events = controls::events()?;
    let mixed: Value = serde_json::from_str(MIXED_GG)?;
    let archive = |name: &str| mixed["points"].as_array().and_then(|a| a.iter().find(|p| p["point"] == name));
    let mut rows = Vec::new();
    for e in &events {
        let mt = e.point.top_mass();
        let paper = e.paper.is_some();
        let heavy = if paper { None } else { archive(&e.name) };
        if let Some(h) = heavy {
            let mu2 = h["mu_squared_GeV2"].as_f64().ok_or("mu")?;
            if (mu2 - mt * mt).abs() > 1e-9 * mu2 {
                return Err("archived closed-top one loop not at μ = m_t".into());
            }
        }
        let scales = if paper {
            vec![("mu2=s/4", e.mu_squared)]
        } else if e.name == "archived" {
            vec![("mu=mt", mt * mt), ("mu2=1GeV2", 1.)]
        } else {
            vec![("mu=mt", mt * mt)]
        };
        let p = PointInput { name: &e.name, point: &e.point, scales, heavy_one_loop: heavy };
        rows.push(born_point(&p, e.name == "archived")?);
    }
    Ok(Value::Array(rows))
}

fn golden(constant: &Value, recomposition: &Value, born: &Value) -> Value {
    let mut pts = Vec::new();
    for p in born.as_array().into_iter().flatten() {
        let mut sc = Vec::new();
        for s in p["scales"].as_array().into_iter().flatten() {
            let pr: Vec<Value> = s["projections"].as_array().into_iter().flatten().map(|x| {
                let mut row = json!({"projection": x["projection"], "two_BB_eps0": x["two_BB_eps0"],
                    "Z2B_nh_complete_scaled": x["Z2B_nh_complete_scaled"],
                    "new_external_slot_scaled": x["new_external_slot_scaled"]});
                if p["point"] == "archived" {
                    row["closed_top_one_loop_part_scaled"] =
                        x["release_operator_other_kinds"]["one_loop_coupling_and_field_closed_top_part_scaled"].clone();
                }
                row
            }).collect();
            sc.push(json!({"scale": s["scale"], "slot_a2_units": s["slot_a2_units"], "projections": pr}));
        }
        pts.push(json!({"point": p["point"], "scales": sc}));
    }
    json!({"constant": {"eq24": constant["eq24"], "derivation_max_relative_difference": constant["derivation"]["max_relative_difference"]},
           "recomposition": recomposition, "points": pts})
}

fn compare(a: &Value, b: &Value, path: &str, out: &mut Vec<String>) {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            // Deviations of controls and identities are only compared in magnitude.
            let loose = path.contains("max") || path.contains("minus") || path.contains("plus") || path.contains("difference");
            let tol = if loose { 1e-3 * x.abs().max(y.abs()) + 1e-11 } else { 1e-9 * x.abs().max(y.abs()) + 1e-12 };
            if (x - y).abs() > tol {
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
                    None => out.push(format!("{path}.{k}: missing")),
                }
            }
        }
        _ if a == b => {}
        _ => out.push(format!("{path}: {a} vs {b}")),
    }
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let t = Instant::now();
    let constant = constant_checks()?;
    let t_const = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let recomposition = recomposition_checks()?;
    let t_rec = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let born = born_section()?;
    let t_born = t.elapsed().as_secs_f64();
    let timings = json!({"constant_and_controls": t_const, "recomposition": t_rec, "born_contractions_all_points": t_born});
    let g = golden(&constant, &recomposition, &born);
    match args.first().map(String::as_str) {
        Some("--golden") => println!("{}", serde_json::to_string_pretty(&g)?),
        Some("--check") => {
            let path = args.get(1).ok_or("--check FILE")?;
            let reference: Value = serde_json::from_str(&std::fs::read_to_string(path)?)?;
            let mut bad = Vec::new();
            compare(&g, &reference, "", &mut bad);
            println!("{}", serde_json::to_string_pretty(&json!({"golden_check": if bad.is_empty() { "pass" } else { "FAIL" },
                "mismatches": bad, "timings_seconds": timings}))?);
            if !bad.is_empty() {
                return Err("golden mismatch".into());
            }
        }
        _ => println!("{}", serde_json::to_string_pretty(&json!({
            "scheme": "αs^(n_l)(μ) MS-bar, top decoupled at zero momentum; on-shell m_t; a = αs/(4π); unit n_h",
            "source": "Czakon, Mitov, Moch, arXiv:0707.4139 eqs. (22)-(24); independent derivation in benchmarks/renormalization/closed_top_gluon_residue_derivation.py",
            "constant": constant, "recomposition": recomposition, "born": born, "timings_seconds": timings}))?),
    }
    Ok(())
}
