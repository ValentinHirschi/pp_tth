//! Apply transported ordered masters at a published event. The reported full
//! amplitude is formed before the published two-loop pole is read.
use pp_tth::{
    amplitude::C64,
    families::Channel,
    kinematics::{Orientation, PhaseSpacePoint},
    ordered_solution::OrderedPhysicalSolution,
    two_loop_ir::{
        GluonHardInput,
        full_gluon::{full_gluon_poles_from_amplitude, gluon_flavour_components},
        light_poles,
    },
    virtual_amplitude::{FullVirtual, VirtualProcess},
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, error::Error, path::Path, time::Instant};
use symbolica::prelude::Rational;

type Check<T> = Result<T, Box<dyn Error>>;

/// Resolve powers of the light flavour count at fixed n_h=1. The finite
/// signed native one-loop helicities fix the linear term. Only the constant
/// term is inferred by subtracting the two resolved coefficients from the
/// complete signed inclusive simple pole.
fn light_powers(point: &PhaseSpacePoint, full: &FullVirtual, inclusive: C64) -> Check<Value> {
    let j = full
        .epsilon_powers
        .iter()
        .position(|&p| p == 0)
        .ok_or("missing native finite input")?;
    let rows = full
        .helicities
        .iter()
        .map(|h| (h.helicities, h.born, h.hard_interference[j]))
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| "sixteen physical gluon helicities required")?;
    let hard = GluonHardInput::from_five_flavour_finite(point, full.mu_squared, rows)?;
    let light = light_poles(Channel::Gg, point, full.mu_squared, Some(&hard))?
        .cdr_spin_sum
        .single
        .ok_or("missing single-light result")?;
    let components = gluon_flavour_components(point, full.mu_squared, None, None)?;
    let quadratic = components.cdr_spin_sum[3][3].ok_or("missing light-squared result")?;
    Ok(
        json!({"n_light_squared":quadratic,"n_light_linear_at_one_top":light,
        "n_light_constant_at_one_top_inferred":inclusive-light*5.-quadratic*25.,
        "physical_multiplicities":[1,5,25],"power_order_for_multiplicities":[0,1,2]}),
    )
}

fn depth_counts(
    masters: &[pp_tth::families::ScalarSector],
    powers: &[Option<i32>],
) -> BTreeMap<usize, BTreeMap<i32, usize>> {
    let mut counts: BTreeMap<usize, BTreeMap<i32, usize>> = BTreeMap::new();
    for (key, power) in masters.iter().zip(powers) {
        if let Some(power) = power {
            *counts
                .entry(key.masses.len())
                .or_default()
                .entry(*power)
                .or_default() += 1;
        }
    }
    counts
}

/// Every fixed helicity and the spin sum have independent signed MadLoop
/// interferences through the finite coefficient at the same physical event.
fn signed_lower_control(name: &str, amplitude: &FullVirtual, reflected: bool) -> Check<(usize, f64)> {
    let table = if name.starts_with("chen") {
        include_str!("../../benchmarks/oracle/two_loop/chen_gg_one_loop.csv")
    } else {
        include_str!("../../benchmarks/oracle/two_loop_gg/boosted_gg_one_loop.csv")
    };
    let mut lines = table.lines();
    let header = lines
        .next()
        .ok_or("missing lower-loop controls")?
        .split(',')
        .collect::<Vec<_>>();
    // A spatial reflection reverses every helicity and preserves the signed
    // Born-loop interference, including its absorptive part.
    let parity_sign = if reflected { -1 } else { 1 };
    let mut count = 0;
    let mut worst = 0_f64;
    for row in lines
        .map(|l| l.split(',').collect::<Vec<_>>())
        .filter(|r| r[0] == name)
    {
        let (native, born) = if row[1] == "sum" {
            (&amplitude.renormalized_interference, amplitude.born)
        } else {
            let h = amplitude
                .helicities
                .iter()
                .find(|h| {
                    h.helicities
                        .into_iter()
                        .map(|s| if parity_sign * s < 0 { '-' } else { '+' })
                        .eq(row[1].chars())
                })
                .ok_or("missing native helicity")?;
            (&h.renormalized_interference, h.born)
        };
        for kind in ["re", "im"] {
            let get = |order: &str| -> Check<f64> {
                let key = format!("five_light_one_top_{kind}_{order}");
                Ok(row[header
                    .iter()
                    .position(|s| *s == key)
                    .ok_or("missing signed control column")?]
                .parse()?)
            };
            let double = get("m2")?;
            for (power, expected) in [
                (-2, double),
                (-1, get("m1")?),
                (0, get("0")? - std::f64::consts::PI.powi(2) * double / 12.),
            ] {
                let j = amplitude
                    .epsilon_powers
                    .iter()
                    .position(|p| *p == power)
                    .ok_or("missing physical Laurent order")?;
                let x = if kind == "re" {
                    native[j].re
                } else {
                    native[j].im
                };
                worst = worst.max((x - expected).abs() / born);
                count += 1;
            }
        }
    }
    if count != 102 {
        return Err(
            "incomplete set of independently measured signed lower-loop coefficients".into(),
        );
    }
    Ok((count, worst))
}

pub fn run(path: &Path, name: &str, reflected: bool) -> Check<()> {
    let start = Instant::now();
    let bank = OrderedPhysicalSolution::load(path)?;
    if bank.event.as_deref().is_some_and(|s| s != name)
        || bank.channel.as_deref().is_some_and(|s| s != "gg")
    {
        return Err("the ordered solution declares a different event or channel".into());
    }
    let chart = &bank.point;
    let q = |s: &str| -> Check<Rational> { Ok(Rational::from(s.parse::<rug::Rational>()?)) };
    let x = chart.coordinates.each_ref().map(|v| v.to_f64());
    let h = chart.higgs_mass_squared.to_f64();
    let printed = if name.starts_with("chen") {
        let points: Value = serde_json::from_str(include_str!(
            "../../benchmarks/oracle/two_loop/amplitude_points.json"
        ))?;
        let p = &points["points"][name];
        let geometry = p["native_chart"].as_array().ok_or("unknown Chen event")?;
        let mut printed = [0.; 5];
        for (v, s) in printed.iter_mut().zip(geometry) {
            *v = q(s.as_str().ok_or("invalid Chen chart")?)?.to_f64();
        }
        (
            printed,
            q(p["higgs_mass_squared_over_mt_squared"]
                .as_str()
                .ok_or("invalid Chen mass")?)?
            .to_f64(),
        )
    } else {
        let points: Value = serde_json::from_str(include_str!(
            "../../benchmarks/oracle/two_loop_gg/boosted_born.json"
        ))?;
        let p = points["events"]
            .as_array()
            .ok_or("missing boosted kinematics")?
            .iter()
            .find(|p| p["point"] == name)
            .ok_or("unknown Wang event")?;
        let x: [f64; 5] = serde_json::from_value(p["native_chart_over_mt2"].clone())?;
        let mt = p["mt_GeV"].as_f64().ok_or("invalid boosted top mass")?;
        let mh = p["mH_GeV"].as_f64().ok_or("invalid boosted Higgs mass")?;
        (x, (mh / mt).powi(2))
    };
    if x.into_iter()
        .chain([h])
        .zip(printed.0.into_iter().chain([printed.1]))
        .any(|(a, b)| (a - b).abs() > 1e-11 * b.abs().max(1.))
    {
        return Err("the ordered solution is at a different published event".into());
    }
    let original_orientation = if name.starts_with("chen") {
        Orientation::Negative
    } else {
        Orientation::Positive
    };
    let orientation = match (original_orientation, reflected) {
        (Orientation::Positive, true) => Orientation::Negative,
        (Orientation::Negative, true) => Orientation::Positive,
        (original, false) => original,
    };
    let point = PhaseSpacePoint::from_invariants(x, 1., h.sqrt(), orientation)?;
    let source =
        "physical h-changing RustFlow continuation from the Buccioni ancillary scalar anchor";
    let physical = VirtualProcess::new(Channel::Gg)?;
    let hw = physical.project_at(&point, 1)?;
    let hv = hw.assemble_shared(chart, &bank.masters, &bank, source, 1.)?;
    let (lower_count, lower_error) = signed_lower_control(name, &hv, reflected)?;
    let ew = physical.project_cdr_at(&point, None)?;
    let hard = ew.hard_from_solution(chart, &bank.masters, &bank, source, &hv)?;
    let poles = full_gluon_poles_from_amplitude(&point, &hv, Some(hard.cdr_hard_epsilon_one))?;
    let single = poles
        .cdr_spin_sum
        .single
        .ok_or("incomplete native CDR single pole")?;
    let (csv, key, unit) = if name.starts_with("chen") {
        (
            include_str!("../../benchmarks/oracle/two_loop_gg/chen_poles.csv"),
            "five_flavour_sum_5l_1h",
            1.,
        )
    } else {
        (
            include_str!("../../benchmarks/oracle/two_loop_gg/boosted_interferences.csv"),
            "sum_5l_1h",
            0.059858,
        )
    };
    let mut lines = csv.lines();
    let columns: Vec<_> = lines
        .next()
        .ok_or("empty published poles")?
        .split(',')
        .collect();
    let ix = |k: &str| {
        columns
            .iter()
            .position(|v| *v == k)
            .ok_or("missing published column")
    };
    let row = lines
        .map(|l| l.split(',').collect::<Vec<_>>())
        .find(|r| r[0] == name && r[1] == "-1" && r[3] == "exact")
        .ok_or("no published simple pole")?;
    let active_to_decoupled = if name.starts_with("chen") {
        0.
    } else {
        -(4. / 3.) * std::f64::consts::PI.powi(2) * hv.born
    };
    let expected = unit * row[ix(key)?].parse::<f64>()? + active_to_decoupled;
    let last_digit = unit * row[ix("rounding_sum_5l_1h")?].parse::<f64>()?;
    let mixing = &poles
        .native_one_loop_source
        .as_ref()
        .ok_or("missing native colour diagnostics")?
        .single_finite_colour_mixing
        .spin_sum;
    let u = hard.single_uncertainty(mixing);
    let scalar_error = u.master_abs_error;
    let roundoff = u.projection_roundoff_estimate;
    let sensitivity = u.numerator_roundoff_sensitivity;
    let one_loop = |power: i32| -> Check<pp_tth::amplitude::C64> {
        let j = hv
            .epsilon_powers
            .iter()
            .position(|x| *x == power)
            .ok_or("missing central UV-renormalized pole")?;
        let i = (power + 2) as usize;
        Ok(
            hv.renormalized_interference[j] * (16. * std::f64::consts::PI.powi(2))
                + hard.bare.signed[i]
                + hard.ultraviolet_shift[i],
        )
    };
    let one_double = one_loop(-2)?;
    let one_single = one_loop(-1)?;
    let central = &poles.cdr_spin_sum;
    // Hold the fitted integrand and scalar vector fixed. At each new scale
    // assemble exp(ε log μ²), the UV terms, the minimal IR subtraction
    // and the colour mixing independently from the central-scale result.
    let mut scale_checks = Vec::new();
    for mu_over_mt in [0.5, 2.0] {
        let mu_squared = mu_over_mt * mu_over_mt;
        let a = hw.assemble_shared(chart, &bank.masters, &bank, source, mu_squared)?;
        let h = ew.hard_from_solution(chart, &bank.masters, &bank, source, &a)?;
        let p = full_gluon_poles_from_amplitude(&point, &a, Some(h.cdr_hard_epsilon_one))?;
        let s = p
            .cdr_spin_sum
            .single
            .ok_or("missing the off-scale CDR single")?;
        let log = mu_squared.ln();
        let beta0 = 23. / 3.;
        // Coefficient of ε^-1 in the 5F RG identity e^(2εL)V₂(0)
        // + 2β₀(e^(2εL)−e^(εL))V₁(0)/ε. Check the absorptive change
        // alongside the published real pole, with all coefficients in CDR.
        let transported_rg = single
            + central.double.ok_or("missing native double")? * (2. * log)
            + central.third * (2. * log.powi(2))
            + central.fourth * (4. * log.powi(3) / 3.)
            + one_single * (2. * beta0 * log)
            + one_double * (3. * beta0 * log.powi(2));
        let rg_delta = s - transported_rg;
        let rg_residual = rg_delta.re.hypot(rg_delta.im) / hv.born.max(s.re.hypot(s.im));
        let m = &p
            .native_one_loop_source
            .as_ref()
            .ok_or("missing mixing errors")?
            .single_finite_colour_mixing
            .spin_sum;
        let u = h.single_uncertainty(m);
        let scalar_error = u.master_abs_error;
        let roundoff = u.projection_roundoff_estimate;
        let fit_sensitivity = u.numerator_roundoff_sensitivity;
        let mut expected_scale = None;
        for line in include_str!("../../benchmarks/oracle/two_loop_gg/cdr_scale_poles.csv")
            .lines()
            .skip(1)
        {
            let r = line.split(',').collect::<Vec<_>>();
            if r[0] == name && r[1].parse::<f64>()? == mu_over_mt && r[2] == "-1" {
                expected_scale = Some((r[4].parse::<f64>()?, r[5].parse::<f64>()?));
            }
        }
        let (expected, allowance) = expected_scale.ok_or("missing an independent scale control")?;
        let allowed = allowance + scalar_error + roundoff;
        scale_checks.push(json!({"mu_over_mt":mu_over_mt,"mu_squared":mu_squared,"signed":s,
            "signed_simple_light_flavour_coefficients":light_powers(&point,&a,s)?,
            "reference_real":expected,"source_and_geometry_allowance":allowance,"real_difference":s.re-expected,
            "scalar_abs_error":scalar_error,"projection_roundoff_estimate":roundoff,"numerator_roundoff_sensitivity":fit_sensitivity,
            "within_allowance":(s.re-expected).abs()<=allowed,
            "complex_rg_change_difference":rg_delta,"scaled_complex_rg_change_difference":rg_residual}));
    }
    let geometry_error = if name.starts_with("chen") {
        64. * f64::EPSILON
    } else {
        2e-6
    } * expected.abs().max(hv.born);
    let allowed = last_digit + scalar_error + roundoff + geometry_error;
    let mut report = json!({"point":name,"seconds":start.elapsed().as_secs_f64(),
        "scalar_source":{"h":chart.higgs_mass_squared.to_string(),"coordinates":chart.coordinates.each_ref().map(ToString::to_string),
            "masters":bank.masters.len(),"epsilon_range":[bank.first_power,bank.last_power],"accepted_charts":bank.accepted_charts,
            "working_bits":bank.working_bits,"verified_digits":bank.verified_digits,
            "hv_master_counts_by_propagators_and_highest_power":depth_counts(hw.master_order(),&hw.required_master_orders()),
            "extra_spin_master_counts_by_propagators_and_highest_power":depth_counts(ew.master_order(),&ew.required_master_orders())},
        "hard":hard,"hv":poles.hv_spin_sum,"cdr":poles.cdr_spin_sum,"paper_5F":expected,"printed_rounding":last_digit,"off_scale_direct_assemblies":scale_checks,
        "signed_simple_light_flavour_coefficients":light_powers(&point,&hv,single)?,
        "real_difference":single.re-expected,"difference_over_born":(single.re-expected)/hv.born,
        "independent_signed_lower_loop_coefficients":lower_count,"lower_loop_max_component_difference_over_its_born":lower_error,
        "scalar_abs_error":scalar_error,"projection_roundoff_estimate":roundoff,"numerator_roundoff_sensitivity":sensitivity,
        "published_geometry_allowance":geometry_error,"within_numerical_and_printing_allowance":(single.re-expected).abs()<=allowed,
        "scheme":"five light, one decoupled massive top; central mu=mt=1; 2<B|M2> unaveraged, a^2 stripped; publication supplies the real interference"});
    if reflected {
        report["parity_reflection"] = json!({
            "signed_four_volume_over_mt4": point.invariants().signed_volume,
            "heldout_helicities_reversed": true
        });
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    if lower_error > 1e-6 {
        return Err("a signed lower-loop control exceeds the comparison tolerance of 10^-6 times its helicity Born".into());
    }
    if (single.re - expected).abs() > allowed
        || scale_checks.iter().any(|x| {
            x["within_allowance"] == false
                || x["scaled_complex_rg_change_difference"]
                    .as_f64()
                    .unwrap_or(f64::INFINITY)
                    > 1e-8
        })
    {
        return Err(
            "the CDR simple pole failed a publication or signed scale-change comparison".into(),
        );
    }
    Ok(())
}
