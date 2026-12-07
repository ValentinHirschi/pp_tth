//! Symmetric gg colour component with a light vacuum on a spacelike
//! gluon coupling to the closed-top Hgg triangle. Set --graphs to compare
//! both beam assignments to their generated one-loop parents before
//! multiplying each by its own light vacuum.
#[path = "support/closed_higgs_compton.rs"]
mod compton_scalars;
use compton_scalars::scalar_input;
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "two_loop_closed_higgs_compton/graphs.rs"]
mod graphs;
#[path = "support/closed_top_integrals.rs"]
mod integrals;
#[path = "support/massless_bubble.rs"]
mod massless_bubble;
#[path = "support/ordered_fermion_masters.rs"]
mod ordered_fermion_masters;
use controls::{Result, Row, events, read_csv};
use pp_tth::{
    amplitude::{C64, GgBorn},
    two_loop::double_polarization::{
        MixedFermionProjection, OrderedFermionMasters, POWERS, closed_higgs::GgClosedHiggsCompton,
    },
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, time::Instant};
const EULER: f64 = 0.577_215_664_901_532_9;
const LOOP: f64 = 0.5 / (16. * PI * PI);

fn expected(
    t: [f64; 2],
    triangle: [[f64; 3]; 2],
    mu2: f64,
    mt: f64,
    counterterms: f64,
) -> [[C64; 2]; 6] {
    let log = EULER + (mu2 / mt.powi(2)).ln();
    let l = [1., log, log * log / 2.];
    let both = array::from_fn::<_, 2, _>(|a| {
        let b = massless_bubble::light_bubble(t[a]).coefficients;
        let pol = [-4. / 3., 4. / 9., 8. / 27.];
        let vacuum = array::from_fn::<_, 3, _>(|n| {
            (0..=n).fold(C64::default(), |s, j| s + b[n - j] * pol[j])
        });
        let top =
            array::from_fn::<_, 3, _>(|n| (0..=n).map(|j| triangle[a][n - j] * l[j]).sum::<f64>());
        let mut bub = array::from_fn::<_, 3, _>(|n| {
            (0..=n).fold(C64::default(), |s, j| s + vacuum[n - j] * l[j])
        });
        bub[0].re += 4. * counterterms / 3.;
        array::from_fn::<_, 6, _>(|n| {
            if n < 3 {
                C64::default()
            } else {
                (0..=n - 3).fold(C64::default(), |s, j| {
                    s + bub[n - 3 - j] * (top[j] * LOOP * LOOP)
                })
            }
        })
    });
    array::from_fn(|n| [both[0][n], both[1][n]])
}

fn compare_bank(file: &str, projection: &MixedFermionProjection) -> Result<Value> {
    let input = ordered_fermion_masters::PublishedBankSample::load(file)?;
    let b = GgBorn::from_point(&input.event)?;
    let (light, heavy) = input.bank().gg_closed_higgs_compton_masters()?;
    let public = projection.gg_closed_higgs_symmetric(&b, &light, &heavy, input.mt2, 1)?;
    let (ours, _) = scalar_input(heavy.t, heavy.h)?;
    let direct = projection.gg_closed_higgs_symmetric(
        &b,
        &massless_bubble::light_bubble(b.s_hat / input.mt2),
        &ours,
        input.mt2,
        1,
    )?;
    let mut max = 0.0_f64;
    let mut count = 0;
    let allowance = 2e-10 * b.spin_colour_sum / (16. * PI * PI).powi(2);
    for i in 0..16 {
        for n in 0..6 {
            for (got, want, bound) in [
                (
                    public.helicities[i].bare_interference[n],
                    direct.helicities[i].bare_interference[n],
                    public.bare_scalar_abs_errors.helicity_interference[i][n],
                ),
                (
                    public.uv_renormalized.helicity_interferences[i][n],
                    direct.uv_renormalized.helicity_interferences[i][n],
                    public
                        .uv_renormalized
                        .scalar_abs_errors
                        .helicity_interference[i][n],
                ),
                (
                    public.hard_ms.helicity_interferences[i][n],
                    direct.hard_ms.helicity_interferences[i][n],
                    public.hard_ms.scalar_abs_errors.helicity_interference[i][n],
                ),
            ] {
                let error = (got - want).norm_squared().sqrt();
                if !error.is_finite() || error > allowance + bound {
                    return Err(format!(
                        "public Compton masters changed helicity {i} order {} by {error:e}",
                        POWERS[n]
                    )
                    .into());
                }
                max = max.max(error);
                count += 1;
            }
        }
    }
    let source_variations = perturb_bank(&input.bank(), &b, projection, input.mt2)?;
    Ok(
        json!({"source":input.source,"source_sha256":input.hashes,"ordered_masters":input.order.len(),
            "used_raw_sectors":1+heavy.distinct_massive_sources(),"s_GeV2":b.s_hat,"t1_t2_h":[heavy.t[0],heavy.t[1],heavy.h],
        "complex_interference_comparisons":count,"max_absolute_difference":max,"correlated_source_perturbations":source_variations,
        "hv":public.bare_interference,"cdr":public.cdr_bare_interference,"uv_ren_hv":public.uv_renormalized.hv_interference,
        "uv_ren_cdr":public.uv_renormalized.cdr_interference,"hard_hv":public.hard_ms.hv_interference,"hard_cdr":public.hard_ms.cdr_interference,
        "hv_scalar_error":public.bare_scalar_abs_errors.hv_interference,"cdr_scalar_error":public.bare_scalar_abs_errors.cdr_interference}),
    )
}
fn perturb_bank(
    bank: &OrderedFermionMasters<'_>,
    b: &GgBorn,
    projection: &MixedFermionProjection,
    mu2: f64,
) -> Result<Value> {
    use symbolica::prelude::RealLike;
    let precision = symbolica_amflow::Precision::decimal(45)?;
    let mut largest = 0.0_f64;
    let mut checks = 0;
    for phase in [0.19_f64, 0.83, 2.24] {
        let mut errors = bank.absolute_errors.to_vec();
        let mut shifted = bank.coefficients.to_vec();
        for n in 1..5 {
            for (i, key) in bank.order.iter().enumerate() {
                if n == 1
                    && !key
                        .masses
                        .iter()
                        .all(|&v| v == pp_tth::families::Mass::Zero)
                {
                    continue;
                }
                let raw = &bank.coefficients[n][i];
                let bound = 3e-5 * (1. + raw.re.to_f64().hypot(raw.im.to_f64()));
                let angle = phase * (1 + 2 * i + 9 * n) as f64;
                let delta = precision.parse(
                    &(0.91 * bound * angle.cos()).to_string(),
                    &(0.91 * bound * angle.sin()).to_string(),
                )?;
                shifted[n][i] = precision.add(raw, &delta);
                errors[n][i] = precision.parse(&bound.to_string(), "0")?.re;
            }
        }
        let central = OrderedFermionMasters {
            point: bank.point,
            order: bank.order,
            coefficients: bank.coefficients,
            absolute_errors: &errors,
        };
        let changed = OrderedFermionMasters {
            point: bank.point,
            order: bank.order,
            coefficients: &shifted,
            absolute_errors: &errors,
        };
        let evaluate = |m: &OrderedFermionMasters<'_>| -> Result<_> {
            let (l, h) = m.gg_closed_higgs_compton_masters()?;
            Ok(projection.gg_closed_higgs_symmetric(b, &l, &h, mu2, 5)?)
        };
        let reference = evaluate(&central)?;
        let estimate = evaluate(&changed)?;
        let bound = &reference.bare_scalar_abs_errors;
        let mut check = |a: C64, z: C64, e: f64| -> Result<()> {
            let diff = (a - z).norm_squared().sqrt();
            if !diff.is_finite() || diff > e + f64::EPSILON * 128. * a.norm_squared().sqrt() {
                return Err(
                    format!("Compton shared scalar-cell variation {diff:e}, bound {e:e}").into(),
                );
            }
            if e > 0. {
                largest = largest.max(diff / e);
            }
            checks += 1;
            Ok(())
        };
        for n in 0..6 {
            check(
                reference.bare_interference[n],
                estimate.bare_interference[n],
                bound.hv_interference[n],
            )?;
            check(
                reference.cdr_bare_interference[n],
                estimate.cdr_bare_interference[n],
                bound.cdr_interference[n],
            )?;
            for i in 0..16 {
                let a = &reference.helicities[i];
                let z = &estimate.helicities[i];
                check(
                    a.bare_interference[n],
                    z.bare_interference[n],
                    bound.helicity_interference[i][n],
                )?;
                check(
                    a.bare_amplitudes[n][0],
                    z.bare_amplitudes[n][0],
                    bound.helicity_amplitude[i][n],
                )?;
            }
            for (r, z) in [
                (&reference.uv_renormalized, &estimate.uv_renormalized),
                (&reference.hard_ms, &estimate.hard_ms),
            ] {
                check(
                    r.hv_interference[n],
                    z.hv_interference[n],
                    r.scalar_abs_errors.hv_interference[n],
                )?;
                check(
                    r.cdr_interference[n],
                    z.cdr_interference[n],
                    r.scalar_abs_errors.cdr_interference[n],
                )?;
                for i in 0..16 {
                    check(
                        r.helicity_amplitudes[i][n],
                        z.helicity_amplitudes[i][n],
                        r.scalar_abs_errors.helicity_amplitude[i][n],
                    )?;
                    check(
                        r.helicity_interferences[i][n],
                        z.helicity_interferences[i][n],
                        r.scalar_abs_errors.helicity_interference[i][n],
                    )?;
                }
            }
        }
    }
    Ok(
        json!({"checks":checks,"largest_change_over_bound":largest,"varied":"complex independent source cells before four-triangle relation and beam interchange, n_l=5"}),
    )
}
fn madloop_single_pole(
    name: &str,
    b: &GgBorn,
    amplitude: &GgClosedHiggsCompton,
    rows: &[Row],
) -> Result<Value> {
    let mut count = 0;
    let mut maximum = 0.0_f64;
    let mut scaled = 0.0_f64;
    for r in rows.iter().filter(|r| r["point"] == name) {
        let h = &r["helicity"];
        let (got, uv, hard, norm) = if h == "sum" {
            (
                amplitude.bare_interference[3],
                amplitude.uv_renormalized.hv_interference[3],
                amplitude.hard_ms.hv_interference[3],
                b.spin_colour_sum,
            )
        } else {
            if h.len() != 4 || !h.bytes().all(|x| x == b'+' || x == b'-') {
                return Err("invalid MadLoop helicity".into());
            }
            let i = h.bytes().fold(0, |n, v| n * 2 + usize::from(v == b'+'));
            (
                amplitude.helicities[i].bare_interference[3],
                amplitude.uv_renormalized.helicity_interferences[i][3],
                amplitude.hard_ms.helicity_interferences[i][3],
                b.helicities[i].colour_sum,
            )
        };
        let want = C64::new(r["mixed_single_re"].parse()?, r["mixed_single_im"].parse()?);
        // Γ_0,n_l is scalar in colour space in the decoupled 5F scheme.
        // Its single pole equals +(4T_F/3)/(16π²) times the entire
        // one-loop heavy current H on this symmetric colour tensor.
        let loop_parent = C64::new(
            r["one_loop_symmetric_re"].parse()?,
            r["one_loop_symmetric_im"].parse()?,
        );
        let ir_prediction = loop_parent * (LOOP * 4. / 3.);
        let delta = (got - want)
            .norm_squared()
            .sqrt()
            .max((uv - ir_prediction).norm_squared().sqrt())
            .max(hard.norm_squared().sqrt());
        if !delta.is_finite() || delta > 8e-13 * norm + 2e-9 * want.norm_squared().sqrt() {
            return Err(
                format!("MadLoop symmetric {name} {h}: {got:?}, reference {want:?}").into(),
            );
        }
        maximum = maximum.max(delta);
        scaled = scaled.max(delta / b.spin_colour_sum);
        count += 1;
    }
    if count != 17 {
        return Err(format!("expected all 16 MadLoop helicities and spin sum for {name}").into());
    }
    Ok(
        json!({"complex_mixed_single_pole_comparisons":count,"bare_UV_and_minimal_IR_orders_checked":3*count,
            "maximum_difference":maximum,"maximum_difference_over_spin_summed_Born":scaled}),
    )
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let graph_checks = if args.iter().any(|x| x == "--graphs") {
        Some(graphs::ComptonGraphs::new()?)
    } else {
        None
    };
    let projection = MixedFermionProjection::prepare()?;
    let madloop = read_csv("oracle/gg_closed_higgs_compton.csv")?;
    let bank = args
        .iter()
        .find(|x| x.as_str() != "--graphs")
        .map(|p| compare_bank(p, &projection))
        .transpose()?;
    let mut rows = Vec::new();
    let mut max = 0.0_f64;
    for e in events()? {
        let born = GgBorn::from_point(&e.point)?;
        let t = born.closed_higgs_gluon_virtualities();
        let h = (e.point.higgs_mass() / born.top_mass).powi(2);
        let start = Instant::now();
        let (heavy, direct) = scalar_input(t, h)?;
        let quadrature = start.elapsed().as_secs_f64();
        let light = massless_bubble::light_bubble(born.s_hat / born.top_mass.powi(2));
        let start = Instant::now();
        let one = projection.gg_closed_higgs_symmetric(&born, &light, &heavy, e.mu_squared, 1)?;
        let five = projection.gg_closed_higgs_symmetric(&born, &light, &heavy, e.mu_squared, 5)?;
        let projection_seconds = start.elapsed().as_secs_f64() / 2.;
        for (counterterm, weights) in [
            (0., &one.bare_weights_per_light_flavour),
            (2., &one.uv_renormalized.weights_per_light_flavour),
            (1., &one.hard_ms.weights_per_light_flavour),
        ] {
            let target = expected(t, direct, e.mu_squared, born.top_mass, counterterm);
            for (row, reference) in weights.iter().zip(target) {
                for (&z, w) in row.iter().zip(reference) {
                    let delta = (z - w).norm_squared().sqrt();
                    max = max.max(delta);
                    if !delta.is_finite() || delta > 2e-12 * (1e-2 + w.norm_squared().sqrt()) {
                        return Err(format!(
                            "{} reduced mixed triangle weight {z:?}, direct Hgg numerator {w:?}",
                            e.name
                        )
                        .into());
                    }
                }
            }
        }
        for (a, b) in one.helicities.iter().zip(&five.helicities) {
            for i in 0..6 {
                if a.bare_amplitudes[i][0] != a.bare_amplitudes[i][1]
                    || (a.bare_interference[i] * 5. - b.bare_interference[i])
                        .norm_squared()
                        .sqrt()
                        > 2e-13 * born.spin_colour_sum
                {
                    return Err("symmetric-colour or five-flavour check failed".into());
                }
            }
        }
        let generated = graph_checks
            .as_ref()
            .map(|g| g.check(&born))
            .transpose()?
            .unwrap_or(Value::Null);
        rows.push(json!({"point":e.name,"born":born.spin_colour_sum,"t1_t2_h":[t[0],t[1],h],"mu_squared":e.mu_squared,
            "bare_unaveraged_2_Born_M2_per_light":one.bare_interference,"physical_five":five.bare_interference,
            "cdr_bare_per_light":one.cdr_bare_interference,"hv_scalar_bounds":one.bare_scalar_abs_errors.hv_interference,
            "uv_ren_hv_per_light":one.uv_renormalized.hv_interference,"uv_ren_cdr_per_light":one.uv_renormalized.cdr_interference,
            "hard_hv_per_light":one.hard_ms.hv_interference,"hard_cdr_per_light":one.hard_ms.cdr_interference,
            "uv_ren_hv_five":five.uv_renormalized.hv_interference,"hard_hv_five":five.hard_ms.hv_interference,
            "cdr_scalar_bounds":one.bare_scalar_abs_errors.cdr_interference,
            "native_one_loop_parent_weights":generated,"independent_MadLoop_single_pole":madloop_single_pole(&e.name,&born,&one,&madloop)?,
            "seconds":{"nested_scalar_and_direct_trace_quadrature":quadrature,"all_helicity_HV_CDR_projection":projection_seconds}}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"scope":"Colour-symmetric gg coefficient of n_l n_h from the light vacuum on the spacelike gluon connecting the heavy Hgg triangle to the open top line",
        "schemes":"Bare P_l(t)H_a, five-flavour UV (P_l(t)+2c_l)H_a, minimal IR hard (P_l(t)+c_l)H_a, summed over beam assignments. c_l=4 T_F/(3·16π² ε).",
        "diagram_multiplicity":"two beam assignments × two open-line orderings × two heavy triangle orientations",
        "historic_sign_grouped_graphs":["GL0431","GL0625","GL0836","GL1047"],"normalization":"unit g_s and Htt, n_h=1, both T_F and both (16π²)^−1 in the interference",
            "native_two_loop_graphs":["D1041","D1048","D1056","D1060","D1063","D1069","D1076","D1079"],
            "independent_single_pole_reference":"benchmarks/oracle/gg_closed_higgs_compton.csv: MadLoop with both ordered Born amplitudes projected onto their symmetric mean, bare closed top only, times the light-polarization residue",
            "epsilon_powers":POWERS,"largest_reduced_vs_direct_trace_weight_absolute_difference":max,"independent_published_scalar_bank":bank,"points":rows})
        )?
    );
    Ok(())
}
