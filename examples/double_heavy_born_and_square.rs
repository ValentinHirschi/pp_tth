//! Separate n_h² coefficient (two closed massive top traces, n_h=1) of the
//! NNLO double virtual for q q̄, gg → t t̄ H: 2Re⟨M0|M2⟩_{n_h²}, |M1_h|² and
//! their signed sum, bare and UV-renormalized, 16 HV helicities, colour
//! summed and unaveraged, unit couplings (g_s = 1, y_t/√2 = 1), native
//! MS-bar measure with one 1/(16π²) per loop. Events and scales follow the
//! complete quadratic-light release (one_loop_squared fixtures).
//!
//!   usage: double_heavy_born_and_square OUT.json [--fast]
//!
//! Every two-loop n_h² graph is a tree joining two one-loop top cycles by
//! gluon bridges with fixed momenta. q q̄: P_h(s)² B + [P_h(s)+P_h(K²)] T_H.
//! gg: P_h(s) W_h J_c (open H) + Σ_20 parents P_h(bridges) + massive
//! three-gluon vertex replacing the tree vertex in the four triangle parents.
#[path = "support/amplitude_points.rs"]
#[allow(dead_code)]
mod controls;
#[path = "support/full_comparison.rs"]
#[allow(dead_code)]
mod full_comparison;
#[path = "support/closed_top_integrals.rs"]
#[allow(dead_code)]
mod integrals;
#[path = "support/ordered_scalar_bank.rs"]
#[allow(dead_code)]
mod ordered_scalar_bank;
#[path = "double_heavy_born_and_square/vertex.rs"]
mod vertex;

use pp_tth::{
    amplitude::{
        C64, ClosedTopScalars, GG_COLOUR_GRAM, GgBorn, QqBorn, QqHeavyQuarkProjection,
        colour_inner_product, massive_vacuum_coefficients, open_line_top_coefficients,
    },
    families::{Channel, ScalarSector},
    kinematics::PhaseSpacePoint,
    master_bank::BankPoint,
    renormalization::{
        TopCoupling, closed_top_counterterm,
        two_loop::{Flavour, Laurent, Monomial, TwoLoopUvScheme, UvProjection},
    },
    transport::ClosedTopPoint,
    two_loop::{
        closed_higgs_three_gluon::{
            ClosedHiggsParents, GluonBridge, MixedDepth, ParentClass, axial_polarizations,
            massive_series, virtualities,
        },
        double_polarization::MixedFermionProjection,
    },
    two_loop_ir::full_gluon::gluon_flavour_components,
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, path::Path, time::Instant};
use symbolica::prelude::Rational;
use vertex::{V4, add, dot, mul, real, sub};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const ZERO: C64 = C64::new(0., 0.);
const EULER: f64 = 0.577_215_664_901_532_9;
/// One T_F=1/2 and one 1/(16π²).
const LOOP: f64 = 0.5 / (16. * PI * PI);
const LOOP_FACTOR: f64 = 1. / (16. * PI * PI);
/// Local UV residue of a proper fermion three-gluon vertex relative to its tree.
const VERTEX_POLE: f64 = 0.5 / (12. * PI * PI);
/// Laurent series indexed by power p ↦ p+2, p ∈ [−2, 2].
type Ser = [C64; 5];
type CH = [[C64; 3]; 16];
const CH0: CH = [[ZERO; 3]; 16];

fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
fn ser_at(s: &Ser, p: i32) -> C64 {
    if (-2..=2).contains(&p) {
        s[(p + 2) as usize]
    } else {
        ZERO
    }
}
fn conv(a: &Ser, b: &Ser, p: i32) -> C64 {
    (-2..=2).fold(ZERO, |z, i| z + ser_at(a, i) * ser_at(b, p - i))
}
fn product(a: &Ser, b: &Ser) -> Ser {
    array::from_fn(|i| conv(a, b, i as i32 - 2))
}
/// exp(ε l) with l = γ_E + ln(μ²/m²), times the loop constant.
fn scale(mt: f64, mu2: f64) -> [f64; 4] {
    let l = EULER + mu2.ln() - 2. * mt.ln();
    [LOOP, LOOP * l, LOOP * l * l / 2., LOOP * l * l * l / 6.]
}
/// Σ dims[j] masters[m] scale[k], dims Taylor rows ε^j, masters rows ε^-1..ε^2.
fn factor<const N: usize>(dims: &[[f64; N]; 5], masters: &[[C64; N]; 4], k: [f64; 4]) -> Ser {
    let mut out = [ZERO; 5];
    for n in 0..4 {
        let mut v = ZERO;
        for j in 0..=n {
            for kk in 0..=n - j {
                for i in 0..N {
                    v += masters[n - j - kk][i] * (dims[j][i] * k[kk]);
                }
            }
        }
        out[n + 1] = v; // power n−1
    }
    out
}
/// Heavy vacuum polarization P_h(x) per T_F with the loop constant.
fn polarization(x: f64, mt: f64, mu2: f64, n: usize) -> Ser {
    let a0 = vertex::tadpole();
    let b0 = vertex::bubble(x, n);
    let masters = array::from_fn(|i| [a0[i], b0[i]]);
    let d = massive_vacuum_coefficients_any(x);
    factor(&d, &masters, scale(mt, mu2))
}
/// massive_vacuum_coefficients is restricted to timelike x in the library;
/// the rational D-dependence (A0, B0 columns) is identical for any x≠0.
fn massive_vacuum_coefficients_any(x: f64) -> [[f64; 2]; 5] {
    array::from_fn(|n| {
        let inv = (2.0_f64 / 3.).powi(n as i32) / 3.;
        let ratio = if n == 0 { 2. * inv } else { -inv };
        [4. * ratio / x, -2. * ratio - 8. * inv / x]
    })
}
fn ser_json(s: &Ser, lo: i32, hi: i32) -> Value {
    json!(
        (lo..=hi)
            .map(|p| json!({"power":p,"re":ser_at(s,p).re,"im":ser_at(s,p).im}))
            .collect::<Vec<_>>()
    )
}
fn cjson(z: C64) -> Value {
    json!([z.re, z.im])
}

struct Event {
    name: &'static str,
    point: PhaseSpacePoint,
    at: BankPoint,
    mu2: f64,
    fixture_momentum_deviation: f64,
}

fn events() -> Result<Vec<Event>> {
    let fixtures = [
        (
            "archived",
            include_str!("../one_loop_squared/fixtures/squared_amplitudes_500gev.json"),
        ),
        (
            "authors",
            include_str!("../one_loop_squared/fixtures/squared_amplitudes_1tev.json"),
        ),
    ];
    let mut out = Vec::new();
    let physical = full_comparison::physical_events_with_charts()?;
    for (name, text) in fixtures {
        let data: Value = serde_json::from_str(text)?;
        let kin = &data["kinematics"];
        let p: [[f64; 4]; 5] = serde_json::from_value(kin["momenta"].clone())?;
        let mt = kin["top_mass"].as_f64().ok_or("top_mass")?;
        let mu2 = kin["mu_squared"].as_f64().ok_or("mu_squared")?;
        let (point, at) = if name == "archived" {
            let (_, point, at) = physical
                .iter()
                .find(|(n, _, _)| n == "archived")
                .ok_or("no archived bank chart")?;
            (point.clone(), at.clone())
        } else {
            let (at, point) = full_comparison::published_event()?;
            (point, at)
        };
        if (point.top_mass() - mt).abs() > 1e-9 * mt {
            return Err(format!("{name}: bank and release top masses differ").into());
        }
        let q = point.momenta();
        let dev = (0..5)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| (q[i][j] - p[i][j]).abs())
            .fold(0., f64::max);
        if dev > 1e-6 {
            return Err(
                format!("{name}: bank chart momenta differ from the release by {dev:e} GeV").into(),
            );
        }
        out.push(Event {
            name,
            point,
            at,
            mu2,
            fixture_momentum_deviation: dev,
        });
    }
    Ok(out)
}

// ---------------------------------------------------------------- q q̄ ----
fn qqbar(e: &Event, n_bubble: usize) -> Result<Value> {
    let t = Instant::now();
    let born = QqBorn::from_point(&e.point)?;
    let mt = born.top_mass;
    let [s, u, h] = born.closed_top_invariants;
    let point = ClosedTopPoint {
        s: Rational::try_from(s)?,
        u: Rational::try_from(u)?,
        h: Rational::try_from(h)?,
    };
    let heavy = integrals::adaptive_closed_top_spectra(&point, [s, u, h])?;
    let scalar_seconds = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let proj = QqHeavyQuarkProjection::prepare(born.closed_top_invariants)?;
    let one = proj.evaluate(&born, &heavy, e.mu2, TopCoupling::Decoupled)?;
    // bare_weights rows ε^-2..ε^2: [P_h(s), metric, momentum].
    let w: [[C64; 3]; 5] = array::from_fn(|i| one.bare_weights[i]);
    let ws: [Ser; 3] = array::from_fn(|k| array::from_fn(|i| w[i][k]));
    // P_h(u) from the same A0 and B0(u) cells; P_h(s) checked both ways.
    let k = scale(mt, e.mu2);
    let col = |c: usize| -> [[C64; 2]; 4] {
        array::from_fn(|i| [heavy.coefficients[i + 1][0], heavy.coefficients[i + 1][c]])
    };
    let p_s_lib = factor(&massive_vacuum_coefficients(s)?, &col(1), k);
    let p_u = factor(&massive_vacuum_coefficients(u)?, &col(2), k);
    let p_s_indep = polarization(s, mt, e.mu2, n_bubble);
    let p_u_indep = polarization(u, mt, e.mu2, n_bubble);
    let dp = (0..5)
        .map(|i| {
            norm(p_s_lib[i] - ws[0][i])
                .max(norm(p_s_lib[i] - p_s_indep[i]))
                .max(norm(p_u[i] - p_u_indep[i]))
        })
        .fold(0., f64::max);
    let mut scalar_responses = Vec::new();
    for (order, cells) in heavy.absolute_errors.iter().enumerate() {
        for (master_id, &error) in cells.iter().enumerate().filter(|(_, error)| **error > 0.) {
            let mut basis = ClosedTopScalars {
                invariants: heavy.invariants,
                coefficients: vec![[ZERO; 5]; 5],
                absolute_errors: vec![[0.; 5]; 5],
            };
            basis.coefficients[order][master_id] = C64::new(error, 0.);
            let w = proj
                .evaluate(&born, &basis, e.mu2, TopCoupling::Decoupled)?
                .bare_weights;
            let pcols =
                array::from_fn(|i| [basis.coefficients[i + 1][0], basis.coefficients[i + 1][2]]);
            let pu = factor(&massive_vacuum_coefficients(u)?, &pcols, k);
            scalar_responses.push(
                json!({"master":master_id,"power":order as i32-2,"input_error":error,
                "delta_weights":w,"delta_P_K":pu}),
            );
        }
    }
    let p_s = ws[0];
    let both: Ser = array::from_fn(|i| p_s[i] + p_u[i]);
    // Six graphs: P_h(s)² (one chain, both H placements inside B) and
    // P_h(s) or P_h(u) on the two gluons of both closed-H triangle orientations.
    let m2w = [
        product(&p_s, &p_s),
        product(&both, &ws[1]),
        product(&both, &ws[2]),
    ];
    let ct = closed_top_counterterm(Channel::Qqbar, mt, e.mu2, TopCoupling::Decoupled)?;
    let z: Ser = array::from_fn(|i| C64::new(ct[i], 0.)); // ε^-2..ε^2, z_h·ℓ
    let scheme = TwoLoopUvScheme::new(Channel::Qqbar, mt, e.mu2)?;
    let mut rows = Vec::new();
    let mut sums = json!({});
    let mut acc = [[ZERO; 5]; 14];
    for hel in &born.helicities {
        let cur = [
            hel.amplitude,
            hel.heavy_triangle_currents[0],
            hel.heavy_triangle_currents[1],
        ];
        let amp = |wt: &[Ser; 3]| -> Ser {
            array::from_fn(|i| (0..3).fold(ZERO, |a, k| a + cur[k] * wt[k][i]))
        };
        let m1 = amp(&ws);
        let m2 = amp(&m2w);
        let b: Ser = array::from_fn(|i| if i == 2 { hel.amplitude } else { ZERO });
        // Native n_h² counterterm module, amplitude level.
        let mut up = UvProjection::zeros();
        up.born = Some(Laurent {
            lowest: 0,
            last: 1 << 20,
            coefficients: vec![hel.amplitude],
        });
        up.one_loop[2] = Some(Laurent::new(-2, m1.to_vec()));
        let add_native = scheme.addition(&up, LOOP_FACTOR);
        let hh = add_native
            .iter()
            .find(|a| a.monomial == Monomial::HeavySquared)
            .ok_or("hh")?;
        let total = hh.total.as_ref().ok_or("missing n_h² counterterm input")?;
        let m2r: Ser = array::from_fn(|i| m2[i] + total.at(i as i32 - 2).unwrap_or(ZERO));
        // Independent: (P_h + z)² B + 2 z T_H  ≡ M2 + 2 z M1 + z² B.
        let m2r_alt: Ser = array::from_fn(|i| {
            m2[i] + conv(&z, &m1, i as i32 - 2) * 2. + conv(&product(&z, &z), &b, i as i32 - 2)
        });
        let m1r: Ser = array::from_fn(|i| m1[i] + z[i] * hel.amplitude);
        let ia = |m: &Ser| -> Ser { array::from_fn(|i| hel.amplitude.conj() * m[i] * 4.) };
        let sq = |m: &Ser| -> Ser {
            array::from_fn(|i| {
                (-2..=2).fold(ZERO, |a, j| {
                    a + ser_at(m, j).conj() * ser_at(m, i as i32 - 2 - j)
                }) * 2.
            })
        };
        let tri: Ser = array::from_fn(|i| cur[1] * m2w[1][i] + cur[2] * m2w[2][i]);
        let chain: Ser = array::from_fn(|i| hel.amplitude * m2w[0][i]);
        let doubled: Ser = array::from_fn(|i| m2r_alt[i] + chain[i]);
        let uv_twice: Ser = array::from_fn(|i| m2r_alt[i] * 2. - m2[i]);
        let no_closed_h: Ser = array::from_fn(|i| m2r_alt[i] - tri[i]);
        let no_conj: Ser = array::from_fn(|i| hel.amplitude * m2r_alt[i] * 4.);
        let pieces = [
            ia(&m2),
            sq(&m1),
            ia(&m2r),
            sq(&m1r),
            ia(&m2r_alt),
            ia(&m1),
            ia(&m1r),
            ia(&b),
            ia(&doubled),
            ia(&uv_twice),
            ia(&no_closed_h),
            no_conj,
            ia(&chain),
            ia(&tri),
        ];
        for (a, p) in acc.iter_mut().zip(&pieces) {
            for i in 0..5 {
                a[i] += p[i];
            }
        }
        rows.push(json!({"helicity":hel.helicities,"born_amplitude":cjson(hel.amplitude),"currents_born_metric_momentum":[cjson(cur[0]),cjson(cur[1]),cjson(cur[2])],
            "M1_bare":ser_json(&m1,-1,2),"M2_bare":ser_json(&m2,-2,0),"M2_uv":ser_json(&m2r,-2,0),"M1_uv":ser_json(&m1r,-1,2),
            "interference_bare":ser_json(&pieces[0],-2,0),"square_bare":ser_json(&pieces[1],-2,0),
            "interference_uv":ser_json(&pieces[2],-2,0),"square_uv":ser_json(&pieces[3],-2,0)}));
    }
    let uv_alt_diff = (0..3)
        .map(|i| norm(acc[2][i] - acc[4][i]))
        .fold(0., f64::max);
    let born_sum = acc[7][2].re / 2.; // 2⟨B|B⟩ = 2 × Born
    if (born_sum - born.spin_colour_sum).abs() > 1e-10 * born_sum.abs() {
        return Err("q q̄ octet normalization mismatch".into());
    }
    let comb = |a: &Ser, b: &Ser| -> Ser { array::from_fn(|i| a[i] + b[i]) };
    sums["bare"] = json!({"interference_2M0M2":ser_json(&acc[0],-2,0),"square_M1":ser_json(&acc[1],-2,0),"sum":ser_json(&comb(&acc[0],&acc[1]),-2,0)});
    sums["uv_renormalized"] = json!({"interference_2M0M2":ser_json(&acc[2],-2,0),"square_M1":ser_json(&acc[3],-2,0),"sum":ser_json(&comb(&acc[2],&acc[3]),-2,0)});
    sums["one_loop_heavy_interference_bare"] = ser_json(&acc[5], -1, 2);
    sums["bare_interference_by_class"] = json!({"two_vacuum_chain_open_H_2_graphs":ser_json(&acc[12],-2,0),"vacuum_on_closed_H_triangle_4_graphs":ser_json(&acc[13],-2,0)});
    sums["negative_controls_uv_renormalized_interference"] = json!({
        "doubled_ordered_vacuum_pair":ser_json(&acc[8],-2,0),
        "uv_counterterm_twice":ser_json(&acc[9],-2,0),
        "closed_H_dressing_dropped":ser_json(&acc[10],-2,0),
        "born_not_conjugated":ser_json(&acc[11],-2,0)});
    sums["one_loop_heavy_interference_uv"] = ser_json(&acc[6], -1, 2);
    sums["library_one_loop_bare_interference"] = json!(
        one.bare_interference
            .iter()
            .map(|z| cjson(*z))
            .collect::<Vec<_>>()
    );
    let lib_m1 = (0..5)
        .map(|i| norm(one.bare_interference[i] - acc[5][i]))
        .fold(0., f64::max);
    let seconds = t.elapsed().as_secs_f64();
    Ok(
        json!({"channel":"qqbar","graphs":6,"born_spin_colour_sum":born_sum,
        "one_loop_weights_born_metric_momentum":[ser_json(&ws[0],-2,2),ser_json(&ws[1],-2,2),ser_json(&ws[2],-2,2)],
        "uv_z_h":ser_json(&z,-2,2),
        "polarizations":{"P_h_s":ser_json(&p_s,-1,2),"P_h_u":ser_json(&p_u,-1,2),"u_over_mt2":u,"s_over_mt2":s},
        "checks":{"polarization_library_vs_independent_bubble_max_abs":dp,"native_nh2_counterterm_vs_(P+z)^2_max_abs":uv_alt_diff,
                  "one_loop_heavy_vs_library_interference_max_abs":lib_m1},
        "heavy_scalar_abs_errors":heavy.absolute_errors,"scalar_responses":scalar_responses,
        "spin_colour_sum":sums,"helicities":rows,
        "seconds":{"scalars":scalar_seconds,"contraction_and_assembly":seconds}}),
    )
}

// ------------------------------------------- Agarwal et al. q q̄ hh points ----
/// CDR n_h² interference at the published points (m_t=1, μ²=s/4), compared in
/// the normalization of the project's validated C_lh comparison.
fn agarwal(n_bubble: usize) -> Result<Value> {
    let published = controls::read_csv("oracle/two_loop/agarwal_components.csv")?;
    let mut rows = Vec::new();
    for e in controls::events()?
        .into_iter()
        .filter(|e| e.paper.is_some())
    {
        let born = QqBorn::from_point(&e.point)?;
        let mt = born.top_mass;
        let [s, u, h] = born.closed_top_invariants;
        let point = ClosedTopPoint {
            s: Rational::try_from(s)?,
            u: Rational::try_from(u)?,
            h: Rational::try_from(h)?,
        };
        let heavy = integrals::adaptive_closed_top_spectra(&point, [s, u, h])?;
        let one = QqHeavyQuarkProjection::prepare(born.closed_top_invariants)?.evaluate(
            &born,
            &heavy,
            e.mu_squared,
            TopCoupling::Decoupled,
        )?;
        let ws: [Ser; 3] = array::from_fn(|k| array::from_fn(|i| one.bare_weights[i][k]));
        let k = scale(mt, e.mu_squared);
        let col = |c: usize| -> [[C64; 2]; 4] {
            array::from_fn(|i| [heavy.coefficients[i + 1][0], heavy.coefficients[i + 1][c]])
        };
        let p_u = factor(&massive_vacuum_coefficients(u)?, &col(2), k);
        let indep = polarization(u, mt, e.mu_squared, n_bubble);
        let dpu = (0..5).map(|i| norm(p_u[i] - indep[i])).fold(0., f64::max);
        let ct = closed_top_counterterm(Channel::Qqbar, mt, e.mu_squared, TopCoupling::Decoupled)?;
        let z: Ser = array::from_fn(|i| C64::new(ct[i], 0.));
        let p_s = ws[0];
        let build = |ps: &Ser, pu: &Ser| -> [Ser; 3] {
            let both: Ser = array::from_fn(|i| ps[i] + pu[i]);
            [
                product(ps, ps),
                product(&both, &ws[1]),
                product(&both, &ws[2]),
            ]
        };
        let bare = build(&p_s, &p_u);
        let psz: Ser = array::from_fn(|i| p_s[i] + z[i]);
        let puz: Ser = array::from_fn(|i| p_u[i] + z[i]);
        let ren = build(&psz, &puz);
        // HV overlaps 4 conj(B) [B, J_metric, J_momentum] and the ε¹ CDR spin terms.
        let mut hv = [ZERO; 3];
        for hel in &born.helicities {
            let cur = [
                hel.amplitude,
                hel.heavy_triangle_currents[0],
                hel.heavy_triangle_currents[1],
            ];
            for k in 0..3 {
                hv[k] += cur[k] * hel.amplitude.conj() * 4.;
            }
        }
        let eps = [
            C64::new(2. * born.cdr_spin_colour_sum_eps, 0.),
            C64::new(2. * born.cdr_born_triangle_metric_eps, 0.),
            ZERO,
        ];
        let cdr = |w: &[Ser; 3]| -> Ser {
            array::from_fn(|i| {
                (0..3).fold(ZERO, |a, k| {
                    a + hv[k] * w[k][i] + if i > 0 { eps[k] * w[k][i - 1] } else { ZERO }
                })
            })
        };
        let (cb, cr) = (cdr(&bare), cdr(&ren));
        let l = (4. * PI).ln() - EULER - (e.mu_squared / mt.powi(2)).ln();
        let mut change = [1.; 5];
        for j in 1..5 {
            change[j] = change[j - 1] * (2. * l) / j as f64;
        }
        let normalization = (8. * PI * PI).powi(2);
        for r in published
            .iter()
            .filter(|r| r["point"] == e.name && r["structure"] == "hh")
        {
            let power: i32 = r["epsilon_power"].parse()?;
            if power < -2 {
                continue;
            }
            let b = r["scheme"] == "bare";
            let native = if b {
                (0..=(power + 2) as usize)
                    .map(|j| change[j] * ser_at(&cb, power - j as i32).re)
                    .sum::<f64>()
            } else {
                ser_at(&cr, power).re
            };
            let computed = native * normalization;
            let expected: f64 = r["value"].parse()?;
            let error: f64 = r["absolute_error"].parse()?;
            // Tables 1 and 2 print no parenthesized error on the first two
            // leading bare poles. The CSV assigns half a last-place for comparison.
            let quoted_error = if b && power == -2 && e.name != "paper3" {
                None
            } else {
                Some(error)
            };
            rows.push(json!({"point":e.name,"scheme":r["scheme"],"power":power,"calculated":computed,"published":expected,
                "published_absolute_uncertainty":quoted_error,"csv_display_tolerance":error,"difference":computed-expected,"difference_over_uncertainty":quoted_error.map(|sigma| (computed-expected)/sigma),
                "P_h_u_library_minus_independent":dpu}));
        }
    }
    Ok(
        json!({"source":"benchmarks/oracle/two_loop/agarwal_components.csv (arXiv:2402.03301), structure hh",
        "normalization":"CDR, (8 pi^2)^2 times the native unit-coupling interference, bare converted from the native exp[eps(gamma_E+ln mu^2/m^2)] measure as in examples/two_loop_double_polarization.rs C_lh",
        "rows":rows}),
    )
}

// ---------------------------------------------------------------- gg -----
struct Kernels {
    form_factors: [Ser; 2],
    s_ratio: [Ser; 16],
    s_active: [bool; 16],
    transfer: [([C64; 16], [Ser; 16], f64); 2],
    checks: Value,
}

/// Normalized massive vertex series from the raw A−B orientation sum.
fn normalize(raw: [C64; 3], c: C64, lmu: f64) -> Ser {
    let z2h = PI * PI / 12.;
    let mut out = [ZERO; 5];
    out[1] = raw[0] * c;
    out[2] = (raw[1] + raw[0] * lmu) * c;
    out[3] = (raw[2] + raw[1] * lmu + raw[0] * (lmu * lmu / 2. + z2h)) * c;
    out
}

fn kernels(born: &GgBorn, mu2: f64, n: usize, lambda: f64, w_minus_p: &Ser) -> Result<Kernels> {
    let point = born.phase_space_point();
    let mt = born.top_mass;
    let lmu = (mu2 / (mt * mt)).ln();
    let pr = point.momenta().map(|v| v.map(|x| x / mt));
    let p: [V4; 5] = pr.map(real);
    let waves = axial_polarizations(point)?;
    let pol = |h: usize| [waves[0][h >> 3], waves[1][(h >> 2) & 1]];
    let top = born.top_vector_currents()?.map(|j| j.map(|v| v / mt));
    let total = add(&p[0], &p[1]);
    let v = virtualities(born);
    // S: legs (−(p1+p2), a), (p1, ε1), (p2, ε2).
    let ks = [array::from_fn(|i| -pr[0][i] - pr[1][i]), pr[0], pr[1]];
    let vs = vertex::RawVertex::new(ks, n, lambda);
    let mut furry = 0_f64;
    let mut furry_scale = 0_f64;
    let mut s_tree = [[ZERO; 4]; 16];
    let mut s_raw = [[[ZERO; 3]; 4]; 16];
    for h in 0..16 {
        let [b, c] = pol(h);
        for mu in 0..4 {
            let unit: V4 = array::from_fn(|i| C64::new(f64::from(i == mu), 0.));
            let a = sub(&unit, &mul(&total, dot(&unit, &total) / v[1]));
            let ext = [a, b, c];
            s_tree[h][mu] = vertex::tree(&vs.kinematics, &ext);
            let (r, f, size) = vs.eval(&ext);
            furry = furry.max(f);
            furry_scale = furry_scale.max(size);
            s_raw[h][mu] = r;
        }
    }
    // Each oriented trace has local residue ±4/3 times tree. The antisymmetric
    // colour trace gives T_F/2 in front of (A−B), fixing its absolute sign.
    let (mut num, mut den) = (ZERO, 0.);
    for h in 0..16 {
        for mu in 0..4 {
            num += s_tree[h][mu].conj() * s_raw[h][mu][0];
            den += s_tree[h][mu].norm_squared();
        }
    }
    let raw_pole_ratio = num / den;
    let c = C64::new(1. / (64. * PI * PI), 0.);
    if norm(raw_pole_ratio - C64::new(8. / 3., 0.)) > 1e-10 {
        return Err(format!("massive vertex has wrong signed UV residue: {raw_pole_ratio}").into());
    }
    let mut s_ratio = [[ZERO; 5]; 16];
    let mut s_active = [false; 16];
    let (mut align, mut pole_dev, mut fit) = (0_f64, 0_f64, 0_f64);
    for h in 0..16 {
        let size: f64 = s_tree[h].iter().map(|z| z.norm_squared()).sum();
        s_active[h] = size > 1e-24;
        let ser: [Ser; 4] = array::from_fn(|mu| normalize(s_raw[h][mu], c, lmu));
        if s_active[h] {
            s_ratio[h] = array::from_fn(|i| {
                (0..4).fold(ZERO, |a, mu| a + s_tree[h][mu].conj() * ser[mu][i]) / size
            });
            for i in 1..4 {
                fit = fit.max(norm(s_ratio[h][i] - w_minus_p[i]));
            }
            pole_dev = pole_dev.max(norm(s_ratio[h][1] - C64::new(VERTEX_POLE, 0.)));
        }
        for mu in 0..4 {
            for i in 1..4 {
                align = align.max(norm(ser[mu][i] - s_tree[h][mu] * s_ratio[h][i]));
            }
        }
    }
    // Transfer vertices: legs (p_a − p_H, heavy), (p_b, ε_b), (−K, top current).
    let mut transfer_checks = Vec::new();
    let transfer: [([C64; 16], [Ser; 16], f64); 2] = {
        let mut out = Vec::new();
        for a in 0..2 {
            let b = 1 - a;
            let r = sub(&p[4], &p[a]);
            let kk = [
                array::from_fn(|i| pr[a][i] - pr[4][i]),
                pr[b],
                array::from_fn(|i| -pr[2][i] - pr[3][i]),
            ];
            let vt = vertex::RawVertex::new(kk, n, lambda);
            let mut tree = [ZERO; 16];
            let mut vert = [[ZERO; 5]; 16];
            let (mut pole, mut f2, mut f2s) = (0_f64, 0_f64, 0_f64);
            for h in 0..16 {
                let e = pol(h);
                let heavy = sub(&mul(&p[a], dot(&e[a], &r)), &mul(&e[a], dot(&p[a], &r)));
                let ext = [heavy, e[b], top[h]];
                tree[h] = vertex::tree(&vt.kinematics, &ext);
                let (raw, f, size) = vt.eval(&ext);
                f2 = f2.max(f);
                f2s = f2s.max(size);
                vert[h] = normalize(raw, c, lmu);
                pole = pole.max(
                    norm(vert[h][1] - tree[h] * VERTEX_POLE) / (1e-300 + norm(tree[h] * VERTEX_POLE)),
                );
            }
            let norm2: f64 = tree.iter().map(|z| z.norm_squared()).sum();
            let (im_max, d_min) = vt.contour_diagnostics();
            transfer_checks.push(json!({"beam":a,"contour_max_im_delta":im_max,"contour_min_abs_delta":d_min,"invariants_over_mt2":vt.invariants(),"local_uv_pole_relative":pole,"furry_relative_to_largest_orientation":f2/f2s,"tree_norm2":norm2}));
            out.push((tree, vert, norm2));
        }
        [out.remove(0), out.remove(0)]
    };
    let form_factors = array::from_fn(|a| {
        // The 1/mt factor restores the dimensionful open current and two bridge
        // propagators. Beam exchange reverses the colour commutator.
        let t = v[2 + a];
        let h = (point.higgs_mass() / mt).powi(2);
        let a01 = vertex::hgg_transfer(t, h, lmu, n.min(96));
        let sign = if a == 0 { 1. } else { -1. };
        let mut form = [ZERO; 5];
        for q in 0..2 {
            form[2 + q] = C64::new(sign * a01[q] / (mt * t * v[0]), 0.);
        }
        form
    });
    let checks = json!({"measured_raw_pole_over_tree":cjson(raw_pole_ratio),"expected_raw_pole_over_tree":8./3.,"constant":cjson(c),
        "s_vertex":{"contour_max_im_delta":vs.contour_diagnostics().0,"contour_min_abs_delta":vs.contour_diagnostics().1,"furry_relative_to_largest_orientation":furry/furry_scale,"alignment_to_tree":align,"pole_vs_local_residue":pole_dev,
                    "ratio_minus_native_open_line_W_h_minus_P_h_max_abs":fit,"native_W_minus_P":ser_json(w_minus_p,-1,1),
                    "ratio_helicity0":ser_json(&s_ratio[s_active.iter().position(|x|*x).unwrap_or(0)],-1,1)},
        "transfer":transfer_checks,"nodes_per_axis":n,"contour_scale":lambda});
    Ok(Kernels {
        form_factors,
        s_ratio,
        s_active,
        transfer,
        checks,
    })
}

fn octet(v: [C64; 3]) -> C64 {
    (v[0] - v[1]) * 0.5
}

struct GgOut {
    m1: [CH; 5],
    m2: [CH; 5],
    diagnostics: Value,
}

fn gg_amplitudes(
    e: &Event,
    born: &GgBorn,
    parents_raw: &[(ParentClass, [CH; 5])],
    n_bubble: usize,
    kern: &Kernels,
    w_h: &Ser,
    p_open: &Ser,
) -> Result<GgOut> {
    let mt = born.top_mass;
    let v = virtualities(born);
    let pol: [Ser; 4] = array::from_fn(|i| polarization(v[i], mt, e.mu2, n_bubble));
    let mut m1 = [CH0; 5];
    let mut m2 = [CH0; 5];
    // Open-H: W_h J_c and P_h(s) W_h J_c, colour [Ta,Tb] = (TaTb − TbTa).
    let open2 = product(p_open, w_h);
    for h in 0..16 {
        let j = born.helicities[h].light_quark_current;
        for i in 0..5 {
            let a = w_h[i] * j;
            m1[i][h] = [a, -a, ZERO];
            let b = open2[i] * j;
            m2[i][h] = [b, -b, ZERO];
        }
    }
    let mut fit_residual = 0_f64;
    let mut transfer_predictions = Vec::new();
    let mut class_interference = Vec::new();
    for (class, raw) in parents_raw {
        let mut c2 = [CH0; 5];
        let bridges: Vec<GluonBridge> = class.bubbles();
        let dress: Ser = bridges.iter().fold([ZERO; 5], |acc, b| {
            array::from_fn(|i| acc[i] + pol[b.index()][i])
        });
        for h in 0..16 {
            for c in 0..3 {
                let parent: Ser = array::from_fn(|i| raw[i][h][c]);
                for i in 0..5 {
                    m1[i][h][c] += parent[i];
                    c2[i][h][c] += conv(&dress, &parent, i as i32 - 2);
                }
            }
        }
        if let ParentClass::Triangle(b) = class {
            let a: [[C64; 16]; 5] = array::from_fn(|i| array::from_fn(|h| octet(raw[i][h])));
            let scale = a.iter().flatten().map(|z| norm(*z)).fold(0., f64::max);

            let resp: [[C64; 16]; 5] = match b {
                GluonBridge::S => {
                    let mut r = [[ZERO; 16]; 5];
                    for h in 0..16 {
                        if !kern.s_active[h] {
                            for i in 0..5 {
                                fit_residual = fit_residual.max(norm(a[i][h]) / scale.max(1e-300));
                            }
                        }
                        let ah: Ser = array::from_fn(|i| a[i][h]);
                        for i in 0..5 {
                            r[i][h] = conv(&ah, &kern.s_ratio[h], i as i32 - 2);
                        }
                    }
                    r
                }
                GluonBridge::R1 | GluonBridge::R2 => {
                    let (tree, vert, norm2) = &kern.transfer[if *b == GluonBridge::R1 { 0 } else { 1 }];
                    let fac: Ser = array::from_fn(|i| {
                        (0..16).fold(ZERO, |z, h| z + tree[h].conj() * a[i][h]) / *norm2
                    });
                    for i in 0..5 {
                        for h in 0..16 {
                            fit_residual =
                                fit_residual.max(norm(a[i][h] - tree[h] * fac[i]) / scale.max(1e-300));
                        }
                    }
                    let which = if *b == GluonBridge::R1 { 0 } else { 1 };
                    let predicted = &kern.form_factors[which];
                    let relative = (2..=3)
                        .map(|i| norm(fac[i] - predicted[i]) / norm(predicted[i]).max(1e-300))
                        .fold(0., f64::max);
                    transfer_predictions.push(
                        json!({"beam":which,"fitted_parent_reference":ser_json(&fac,0,1),
                        "direct_form_factor":ser_json(predicted,0,1),"relative":relative}),
                    );
                    if relative > 1e-6 {
                        return Err(format!("transfer {which}: fixed-sign Hgg* coefficient {:?} differs from projected {:?} by {relative}", predicted, fac).into());
                    }
                    array::from_fn(|i| array::from_fn(|h| conv(predicted, &vert[h], i as i32 - 2)))
                }
                GluonBridge::K => return Err("triangle parent with K bridge".into()),
            };
            for i in 0..5 {
                for h in 0..16 {
                    c2[i][h][0] += resp[i][h];
                    c2[i][h][1] -= resp[i][h];
                }
            }
        }
        let mut ci = [ZERO; 5];
        for i in 0..5 {
            for h in 0..16 {
                m2[i][h] = array::from_fn(|c| m2[i][h][c] + c2[i][h][c]);
                ci[i] += interference(born, h, &c2[i][h]);
            }
        }
        class_interference.push(json!({"class":format!("{class:?}"),"bridges":format!("{bridges:?}"),"interference_2M0M2":ser_json(&ci,-2,0)}));
    }
    Ok(GgOut {
        m1,
        m2,
        diagnostics: json!({"single_form_factor_fit_relative_residual":fit_residual,"classes":class_interference,"transfer_form_factor_comparisons":transfer_predictions,
            "polarizations":{"K2":ser_json(&pol[0],-1,1),"s":ser_json(&pol[1],-1,1),"r1":ser_json(&pol[2],-1,1),"r2":ser_json(&pol[3],-1,1)},
            "virtualities_over_mt2":v}),
    })
}

fn interference(born: &GgBorn, h: usize, m: &[C64; 3]) -> C64 {
    let [a, b] = born.helicities[h].amplitudes;
    colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, m) * 2.
}
fn spin_sum(born: &GgBorn, m: &[CH; 5]) -> Ser {
    array::from_fn(|i| (0..16).fold(ZERO, |z, h| z + interference(born, h, &m[i][h])))
}
fn square(m: &[CH; 5], last: i32) -> Ser {
    array::from_fn(|i| {
        let p = i as i32 - 2;
        if p > last {
            return ZERO;
        }
        let mut z = ZERO;
        for h in 0..16 {
            for j in -2..=2 {
                let k = p - j;
                if (-2..=2).contains(&k) {
                    z += colour_inner_product(
                        &m[(j + 2) as usize][h],
                        &GG_COLOUR_GRAM,
                        &m[(k + 2) as usize][h],
                    );
                }
            }
        }
        z
    })
}

fn gg(
    e: &Event,
    parents: &ClosedHiggsParents,
    keys: &[ScalarSector],
    banks: &(
        ordered_scalar_bank::OrderedBank,
        ordered_scalar_bank::OrderedBank,
    ),
    settings: &Settings,
) -> Result<Value> {
    let born = GgBorn::from_point(&e.point)?;
    let mt = born.top_mass;
    let s = born.s_hat / (mt * mt);
    let k = scale(mt, e.mu2);
    let t0 = Instant::now();
    // Open-line masters A0, B0(s), C0(0,0,s) through ε², independent of the bank.
    let os = integrals::on_shell_gluon_spectra(s, 1536);
    let os2 = integrals::on_shell_gluon_spectra(s, 768);
    let masters: [[C64; 3]; 4] = array::from_fn(|i| os[i + 1]);
    let open_err = (0..4)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| norm(os[i + 1][j] - os2[i + 1][j]))
        .fold(0., f64::max);
    let vac = massive_vacuum_coefficients(s)?;
    let mut w_h = factor(&open_line_top_coefficients(s)?, &masters, k);
    let open_w_pole_residual = norm(w_h[1]);
    if open_w_pole_residual > 1e-13 {
        return Err(format!("open heavy one-loop UV cancellation: {open_w_pole_residual}").into());
    }
    w_h[1] = ZERO;
    let p_lib = factor(&array::from_fn(|i| [vac[i][0], vac[i][1], 0.]), &masters, k);
    let n_bubble = settings.bubble_nodes();
    let p_open = polarization(s, mt, e.mu2, n_bubble);
    let p_open_dev = (0..5)
        .map(|i| norm(p_open[i] - p_lib[i]))
        .fold(0., f64::max);
    let w_minus_p: Ser = array::from_fn(|i| w_h[i] - p_lib[i]);
    let setup_seconds = t0.elapsed().as_secs_f64();
    // Native massive parents through ε¹.
    let t1 = Instant::now();
    let mut master = banks.0.series(e.name, "gg", keys)?;
    banks
        .1
        .supplement_elementary(e.name, "gg", keys, &mut master, 1)?;
    let beams = axial_polarizations(&e.point)?;
    let mut parents_raw = Vec::new();
    let mut parent_inputs = Vec::new();
    let mut box_weights = Vec::new();
    let mut holdout = 0_f64;
    let mut negative_power = 0_f64;
    for &class in parents.groups().keys() {
        let matrix = parents.project_with_polarizations(class, &e.point, keys, 3, beams)?;
        let check = matrix.numerator_accuracy(1e-8)?;
        if !check.meets_requested_tolerance {
            return Err(format!("numerator holdout {class:?}").into());
        }
        holdout = holdout.max(check.worst_target_residual);
        let raw = massive_series(&matrix, &master, mt, e.mu2, 1)?;
        if class == ParentClass::Box {
            if matrix.first_weight_power() != Some(0) {
                return Err("unexpected leading power in the six-box reduction".into());
            }
            // Keep the signed Born projection before scalar evaluation. An independent
            // raw master packet can then replace every input through epsilon^1.
            for col in 0..keys.len() {
                if matrix.first_power_for_master(col).is_none() {
                    continue;
                }
                let weights: [C64; 4] = array::from_fn(|p| {
                    matrix.row(p as i32, col).map_or(ZERO, |r| {
                        (0..16).fold(ZERO, |z, h| z + interference(&born, h, &r[h]))
                    })
                });
                box_weights.push(json!({"column":col,"raw_weight_eps0_to_eps3":weights}));
            }
        }
        if raw.first != -3 {
            return Err("unexpected parent series start".into());
        }
        let mut ser = [CH0; 5];
        // The individual massive closed-H parent classes are UV and IR finite.
        // Preserve their independently measured lower-order residues as diagnostics.
        for p in 0..=1 {
            ser[(p + 2) as usize] = raw.coefficients[(p + 3) as usize];
        }
        for p in [-3, -2, -1] {
            for h in raw.coefficients[(p + 3) as usize].iter().flatten() {
                negative_power = negative_power.max(norm(*h));
            }
        }
        if check.unchecked_graphs != 0 || check.held_out_sites == 0 {
            return Err(format!("missing native numerator holdout evidence for {class:?}").into());
        }
        parent_inputs.push(
            json!({"class":format!("{class:?}"),"ordered_eps0_eps1": &ser[2..4],
            "holdout":check,"bank_scalar":&raw.scalar_abs_error[3..5],
            "projection_roundoff":&raw.projection_roundoff_estimate[3..5],
            "numerator_one_ulp":&raw.numerator_roundoff_sensitivity[3..5]}),
        );
        parents_raw.push((class, ser));
    }
    let parent_seconds = t1.elapsed().as_secs_f64();
    // Massive vertex kernels at two resolutions/contours for the error.
    let t2 = Instant::now();
    let kern = kernels(
        &born,
        e.mu2,
        settings.main_nodes,
        settings.main_contour,
        &w_minus_p,
    )?;
    let vertex_seconds = t2.elapsed().as_secs_f64();
    let t_variation = Instant::now();
    let kern_b = kernels(
        &born,
        e.mu2,
        settings.variation_nodes,
        settings.variation_contour,
        &w_minus_p,
    )?;
    let variation_vertex_seconds = t_variation.elapsed().as_secs_f64();
    let t3 = Instant::now();
    let out = gg_amplitudes(e, &born, &parents_raw, n_bubble, &kern, &w_h, &p_open)?;
    let assembly_seconds = t3.elapsed().as_secs_f64();
    let t_variation_assembly = Instant::now();
    let alt = gg_amplitudes(e, &born, &parents_raw, n_bubble / 2, &kern_b, &w_h, &p_open)?;
    let variation_assembly_seconds = t_variation_assembly.elapsed().as_secs_f64();
    // Renormalization via the native n_h² module, amplitude by amplitude.
    let scheme = TwoLoopUvScheme::new(Channel::Gg, mt, e.mu2)?;
    let factor_h = scheme
        .one_loop_factor(Flavour::Heavy)
        .scale_real(LOOP_FACTOR);
    let renorm = |o: &GgOut| -> Result<[CH; 5]> {
        let mut m2r = o.m2;
        for h in 0..16 {
            for c in 0..3 {
                let mut up = UvProjection::zeros();
                up.born = Some(Laurent {
                    lowest: 0,
                    last: 1 << 20,
                    coefficients: vec![
                        [
                            born.helicities[h].amplitudes[0],
                            born.helicities[h].amplitudes[1],
                            ZERO,
                        ][c],
                    ],
                });
                up.one_loop[2] = Some(Laurent::new(-2, (0..4).map(|i| o.m1[i][h][c]).collect()));
                let add = scheme.addition(&up, LOOP_FACTOR);
                let hh = add
                    .iter()
                    .find(|a| a.monomial == Monomial::HeavySquared)
                    .ok_or("hh")?;
                let tot = hh
                    .total
                    .as_ref()
                    .ok_or("missing gg n_h² counterterm input")?;
                for i in 0..3 {
                    m2r[i][h][c] += tot.at(i as i32 - 2).unwrap_or(ZERO);
                }
            }
        }
        Ok(m2r)
    };
    let m2r = renorm(&out)?;
    let m2r_alt = renorm(&alt)?;
    // Direct form of the native gg n_h² addition: z_h ⊗ M1_h (Z¹_h = Z²_hh = 0).
    let mut direct_ct = 0_f64;
    for i in 0..3 {
        for h in 0..16 {
            for c in 0..3 {
                let p = i as i32 - 2;
                let v = (-2..=2).fold(ZERO, |z, j| {
                    let k = p - j;
                    if (-2..=2).contains(&k) {
                        z + factor_h.at(j).unwrap_or(ZERO) * out.m1[(k + 2) as usize][h][c]
                    } else {
                        z
                    }
                });
                direct_ct = direct_ct.max(norm(out.m2[i][h][c] + v - m2r[i][h][c]));
            }
        }
    }
    // Independent IR operator: predicted n_h² poles of the renormalized 2⟨B|M2⟩.
    let stripped = 16. * PI * PI;
    let closed: [C64; 16] = array::from_fn(|h| interference(&born, h, &out.m1[2][h]) * stripped);
    let ir = gluon_flavour_components(&e.point, e.mu2, None, Some(&closed))?;
    let ren_sum = spin_sum(&born, &m2r);
    let ir_rows: Vec<Value> = ir.epsilon_powers.iter().enumerate().map(|(n, &pw)| {
        let pred = ir.hv_spin_sum[5][n];
        json!({"power":pw,"ir_operator_nh2_hv":pred.map(cjson),"native_uv_renormalized_times_(16pi2)^2":cjson(ser_at(&ren_sum,pw)*stripped*stripped)})
    }).collect();
    // Negative controls on the renormalized interference.
    let open2 = product(&p_open, &w_h);
    let mut open_part = [CH0; 5];
    for h in 0..16 {
        let j = born.helicities[h].light_quark_current;
        for i in 0..5 {
            let b = open2[i] * j;
            open_part[i][h] = [b, -b, ZERO];
        }
    }
    let shift = |m: &[CH; 5], f: &dyn Fn(usize, usize, usize) -> C64| -> [CH; 5] {
        array::from_fn(|i| array::from_fn(|h| array::from_fn(|c| m[i][h][c] + f(i, h, c))))
    };
    let doubled = shift(&m2r, &|i, h, c| open_part[i][h][c]);
    let uv_twice = shift(&m2r, &|i, h, c| m2r[i][h][c] - out.m2[i][h][c]);
    let no_closed_h = shift(&m2r, &|i, h, c| -(out.m2[i][h][c] - open_part[i][h][c]));
    let v = virtualities(&born);
    let pk = polarization(v[0], mt, e.mu2, n_bubble);
    let ps = polarization(v[1], mt, e.mu2, n_bubble);
    let wrong: Ser = array::from_fn(|i| ps[i] - pk[i]);
    let boxed = parents_raw
        .iter()
        .find(|(c, _)| *c == ParentClass::Box)
        .ok_or("box")?;
    let box_at_s = shift(&m2r, &|i, h, c| {
        conv(&wrong, &array::from_fn(|k| boxed.1[k][h][c]), i as i32 - 2)
    });
    let no_conj: Ser = array::from_fn(|i| {
        (0..16).fold(ZERO, |z, h| {
            let [a, b] = born.helicities[h].amplitudes;
            z + colour_inner_product(&[a.conj(), b.conj(), ZERO], &GG_COLOUR_GRAM, &m2r[i][h]) * 2.
        })
    });
    let sq_noconj: Ser = array::from_fn(|i| {
        let p = i as i32 - 2;
        (0..16).fold(ZERO, |z, h| {
            (-2..=2).fold(z, |z, j| {
                let k = p - j;
                if (-2..=2).contains(&k) && p <= 0 {
                    let l = out.m1[(j + 2) as usize][h].map(|x| x.conj());
                    z + colour_inner_product(&l, &GG_COLOUR_GRAM, &out.m1[(k + 2) as usize][h])
                } else {
                    z
                }
            })
        })
    });
    let controls = json!({
        "doubled_open_vacuum_pair":ser_json(&spin_sum(&born,&doubled),-2,0),
        "uv_counterterm_twice":ser_json(&spin_sum(&born,&uv_twice),-2,0),
        "closed_H_two_loop_dropped":ser_json(&spin_sum(&born,&no_closed_h),-2,0),
        "box_vacuum_at_s_instead_of_K2":ser_json(&spin_sum(&born,&box_at_s),-2,0),
        "born_not_conjugated":ser_json(&no_conj,-2,0),
        "square_left_factor_not_conjugated":ser_json(&sq_noconj,-2,0),
        "reference_uv_renormalized":ser_json(&ren_sum,-2,0)});
    let report = |o: &GgOut, m2r: &[CH; 5]| -> Value {
        let ib = spin_sum(&born, &o.m2);
        let ir = spin_sum(&born, m2r);
        let sq = square(&o.m1, 0);
        let comb = |a: &Ser, b: &Ser| -> Ser { array::from_fn(|i| a[i] + b[i]) };
        json!({"bare":{"interference_2M0M2":ser_json(&ib,-2,0),"square_M1":ser_json(&sq,-2,0),"sum":ser_json(&comb(&ib,&sq),-2,0)},
               "uv_renormalized":{"interference_2M0M2":ser_json(&ir,-2,0),"square_M1":ser_json(&sq,-2,0),"sum":ser_json(&comb(&ir,&sq),-2,0)},
               "one_loop_heavy_interference":ser_json(&spin_sum(&born,&o.m1),-1,1)})
    };
    let main = report(&out, &m2r);
    let variation = report(&alt, &m2r_alt);
    // Cross-check M1_h against the native complete mixed module (n_l=1).
    let t4 = Instant::now();
    let mixed = MixedFermionProjection::prepare()?.gg_complete(
        &born,
        &e.at,
        keys,
        &master,
        parents,
        e.mu2,
        1,
        MixedDepth::AllFinite,
    )?;
    let mixed_seconds = t4.elapsed().as_secs_f64();
    let (mut d0, mut d1, mut sc) = (0_f64, 0_f64, 0_f64);
    for h in 0..16 {
        let x = &mixed.helicities[h];
        for c in 0..3 {
            d0 = d0.max(norm(x.heavy_one_loop_finite.ordered[c] - out.m1[2][h][c]));
            sc = sc.max(norm(out.m1[2][h][c]));
            if let Some(t) = &x.heavy_one_loop_epsilon_one {
                d1 = d1.max(norm(t.ordered[c] - out.m1[3][h][c]));
            }
        }
    }
    // Store the signed inputs before sewing. The portable checker reconstructs all
    // amplitudes and propagates the supplied master/rounding errors independently.
    let sewing = json!({"parents":parent_inputs,"box_spin_sum_master_weights":box_weights,
        "open_current":born.helicities.iter().map(|h| cjson(h.light_quark_current)).collect::<Vec<_>>(),
        "s_vertex_ratio":kern.s_ratio.iter().map(|r| ser_json(r,-1,1)).collect::<Vec<_>>(),
        "transfer":kern.transfer.iter().enumerate().map(|(a,(tree,proper,_))| json!({
            "tree":tree,"proper":proper.iter().map(|r| ser_json(r,-1,1)).collect::<Vec<_>>(),
            "form_factor":ser_json(&kern.form_factors[a],0,1)})).collect::<Vec<_>>()});
    // Per-helicity export.
    let rows: Vec<Value> = (0..16).map(|h| {
        let ser = |m: &[CH; 5], c: usize, lo: i32, hi: i32| -> Value { ser_json(&array::from_fn(|i| m[i][h][c]), lo, hi) };
        let ib: Ser = array::from_fn(|i| interference(&born, h, &out.m2[i][h]));
        let ir: Ser = array::from_fn(|i| interference(&born, h, &m2r[i][h]));
        json!({"helicity":born.helicities[h].helicities,"born_ordered":[cjson(born.helicities[h].amplitudes[0]),cjson(born.helicities[h].amplitudes[1])],
               "M1_ordered":[ser(&out.m1,0,0,1),ser(&out.m1,1,0,1),ser(&out.m1,2,0,1)],
               "M2_bare_ordered":[ser(&out.m2,0,-2,0),ser(&out.m2,1,-2,0),ser(&out.m2,2,-2,0)],
               "M2_uv_ordered":[ser(&m2r,0,-2,0),ser(&m2r,1,-2,0),ser(&m2r,2,-2,0)],
               "interference_bare":ser_json(&ib,-2,0),"interference_uv":ser_json(&ir,-2,0)})
    }).collect();
    let born_sum: f64 = (0..16)
        .map(|h| {
            let [a, b] = born.helicities[h].amplitudes;
            colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, &[a, b, ZERO]).re
        })
        .sum();
    Ok(
        json!({"channel":"gg","graphs":44,"born_spin_colour_sum":born_sum,"library_born":born.spin_colour_sum,
        "open_line":{"W_h":ser_json(&w_h,-1,2),"P_h_s":ser_json(&p_open,-1,2),"P_h_s_library_columns_minus_independent":p_open_dev,"open_master_quadrature_change":open_err,"open_W_pole_residual_before_finiteness_constraint":open_w_pole_residual},
        "spin_colour_sum":main,"resolution_variation":variation,
        "ir_operator_comparison":ir_rows,"sewing_inputs":sewing,"negative_controls":controls,
        "checks":{"native_addition_vs_direct_z_h_M1_h_max_abs":direct_ct,"one_loop_vs_native_mixed_module_finite_max_abs":d0,"one_loop_vs_native_mixed_module_eps1_max_abs":d1,"one_loop_amplitude_scale":sc,
                  "parent_negative_power_max_abs":negative_power,"numerator_holdout":holdout,"kernel":kern.checks,"kernel_variation":kern_b.checks,"assembly":out.diagnostics},
        "helicities":rows,
        "seconds":{"open_line_setup":setup_seconds,"native_parent_projection":parent_seconds,"vertex_production":vertex_seconds,"vertex_variation":variation_vertex_seconds,"assembly_production":assembly_seconds,"assembly_variation":variation_assembly_seconds,"native_mixed_crosscheck":mixed_seconds,"gg_total":t0.elapsed().as_secs_f64()}}),
    )
}

struct Settings {
    fast: bool,
    qq_only: bool,
    main_nodes: usize,
    variation_nodes: usize,
    main_contour: f64,
    variation_contour: f64,
}

impl Settings {
    fn parse() -> Result<(String, Self)> {
        let args: Vec<_> = std::env::args().skip(1).collect();
        let (out, flags) = args.split_first().ok_or(
            "usage: double_heavy_born_and_square OUT.json [--fast] [--qqbar-only] [--n-main N] [--n-variation N] [--lambda-main L] [--lambda-variation L]"
        )?;
        let fast = flags.iter().any(|flag| flag == "--fast");
        let mut result = Self {
            fast,
            qq_only: false,
            main_nodes: if fast { 64 } else { 360 },
            variation_nodes: if fast { 48 } else { 280 },
            main_contour: 1.,
            variation_contour: 0.7,
        };
        let mut flags = flags.iter();
        while let Some(flag) = flags.next() {
            match flag.as_str() {
                "--fast" => (),
                "--qqbar-only" => result.qq_only = true,
                "--n-main" => {
                    result.main_nodes = flags.next().ok_or("missing main grid size")?.parse()?
                }
                "--n-variation" => {
                    result.variation_nodes =
                        flags.next().ok_or("missing variation grid size")?.parse()?
                }
                "--lambda-main" => {
                    result.main_contour = flags.next().ok_or("missing main contour")?.parse()?
                }
                "--lambda-variation" => {
                    result.variation_contour =
                        flags.next().ok_or("missing variation contour")?.parse()?
                }
                _ => return Err(format!("unknown argument {flag}").into()),
            }
        }
        if result.main_nodes < 2
            || result.variation_nodes < 2
            || [result.main_contour, result.variation_contour]
                .iter()
                .any(|x| !x.is_finite() || *x <= 0.)
        {
            return Err(
                "quadrature requires at least two nodes and positive finite deformations".into(),
            );
        }
        Ok((out.clone(), result))
    }
    fn bubble_nodes(&self) -> usize {
        if self.fast { 400 } else { 1200 }
    }
}

fn main() -> Result<()> {
    let start = Instant::now();
    let (out, settings) = Settings::parse()?;
    let evs = events()?;
    let mut results = Vec::new();
    let t = Instant::now();
    let parents = if settings.qq_only {
        None
    } else {
        Some(ClosedHiggsParents::native()?)
    };
    let parent_setup = t.elapsed().as_secs_f64();
    let manifest: Value = serde_json::from_str(include_str!("../benchmarks/master-bank-keys.json"))?;
    let keys: Vec<ScalarSector> = serde_json::from_value(manifest["gg"].clone())?;
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("benchmarks/oracle");
    let banks = (
        ordered_scalar_bank::OrderedBank::load_paths(
            &dir.join("ordered_scalar_bank.csv"),
            &dir.join("ordered_scalar_errors.csv"),
            Some(
                &dir.parent()
                    .unwrap()
                    .join("closed-higgs-positive-masters.csv"),
            ),
        )?,
        ordered_scalar_bank::OrderedBank::load(&dir)?,
    );
    for e in &evs {
        let event_start = Instant::now();
        let q = qqbar(e, settings.bubble_nodes())?;
        let g = match &parents {
            Some(p) => gg(e, p, &keys, &banks, &settings)?,
            None => Value::Null,
        };
        results.push(json!({"event":e.name,"momenta_GeV":e.point.momenta(),"top_mass_GeV":e.point.top_mass(),
            "higgs_mass_GeV":e.point.higgs_mass(),"mu_squared_GeV2":e.mu2,"bank_vs_release_momenta_max_abs_GeV":e.fixture_momentum_deviation,
            "qqbar":q,"gg":g,"seconds":{"event_total":event_start.elapsed().as_secs_f64()}}));
    }
    let literature_start = Instant::now();
    let literature = agarwal(settings.bubble_nodes())?;
    let doc = json!({"schema":"pp_tth.double_heavy.hv.fixed_events.v1",
        "coverage":{"qqbar":true,"gg":!settings.qq_only,"bare_two_loop_laurent_powers":[-2,-1,0],
            "two_loop_higher_orders_available":false,"structurally_zero_two_loop_powers":[-4,-3],
            "one_loop_heavy_export":{"qqbar":[-1,2],"gg":if settings.qq_only {None} else {Some([0,1])}},
            "external_states":"HV","colour_summed":true,"initial_state_averaged":false},
        "agarwal_qqbar_hh":literature,"scope":"n_h^2 coefficient (two closed top traces, n_h=1) of 2Re<M0|M2> and |M1_h|^2 for qqbar and gg -> ttH, HV helicities, colour summed, unaveraged",
        "conventions":{"couplings":"g_s=1, y_t/sqrt2=1 (unit Htt)","measure":"one 1/(16 pi^2) per loop, raw d^Dk/(i pi^{D/2}) times exp[eps(gamma_E+ln mu^2/mt^2)] per loop; native GeV^-2; multiply by (16 pi^2)^2 for (alpha_s/4pi)^2",
            "renormalization":"alpha_s^(5) MS-bar with the top decoupled (zero-momentum subtraction), on-shell top mass, Yukawa and residues; native TwoLoopUvScheme monomial n_h^2",
            "conjugation":"coefficientwise at real eps on the +i0 sheet; the physical term is the real part"},
        "events":results,"seconds":{"parent_generation":parent_setup,"agarwal_comparison":literature_start.elapsed().as_secs_f64(),"total":start.elapsed().as_secs_f64()}});
    std::fs::write(&out, serde_json::to_vec_pretty(&doc)?)?;
    println!("wrote {out} in {:.2} s", start.elapsed().as_secs_f64());
    Ok(())
}
