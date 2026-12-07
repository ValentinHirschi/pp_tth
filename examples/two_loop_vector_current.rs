//! Single closed massless quark with a gluon exchanged inside its loop.
//! An optional native two_loop_propagator JSON supplies measured kite orders.
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "two_loop_vector_current/native_witness.rs"]
mod native_witness;
#[path = "two_loop_vector_current/references.rs"]
mod references;
use controls::{Result, events};
use pp_tth::{
    amplitude::{C64, QqBorn},
    two_loop::abelian_vector_current::{MasslessKiteSpectrum, POWERS, bare_form_factor, evaluate},
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, time::Instant};

fn measured_anchor(path: Option<&str>) -> Result<(MasslessKiteSpectrum, Vec<String>, Value)> {
    let mut source = vec!["triangle IBP and gamma functions".to_string(); 3];
    let mut anchor = MasslessKiteSpectrum::from_gamma(-1.)?;
    let Some(path) = path else {
        return Ok((anchor, source, Value::Null));
    };
    let j: Value = serde_json::from_reader(std::io::BufReader::new(std::fs::File::open(path)?))?;
    if j["source"] != "amf" || j["anchor_s"] != -1 {
        return Err("expected a native AMF report at s=−1".into());
    }
    let row = j["results"]
        .as_array()
        .ok_or("missing source rows")?
        .iter()
        .find(|r| r["s_over_mt_squared"] == "-1")
        .ok_or("missing Euclidean anchor")?;
    let mut checked = Vec::new();
    for value in row["coefficients"]
        .as_array()
        .ok_or("missing scalar orders")?
    {
        let n = value["epsilon"].as_i64().ok_or("missing Laurent index")?;
        if !(0..=2).contains(&n) {
            continue;
        }
        let parse = |i: usize| -> Result<f64> {
            Ok(value["value"][i]
                .as_str()
                .ok_or("invalid numeric source")?
                .parse()?)
        };
        let v = C64::new(parse(0)?, parse(1)?);
        let error = value["reported_scalar_uncertainty"]
            .as_f64()
            .ok_or("missing scalar uncertainty")?;
        let discrepancy = (v - anchor.coefficients[n as usize]).norm_squared().sqrt();
        if !v.re.is_finite()
            || !v.im.is_finite()
            || !error.is_finite()
            || error < 0.
            || discrepancy > 4. * error + 4e-14 * (1. + v.norm_squared().sqrt())
        {
            return Err("invalid or inconsistent native scalar anchor".into());
        }
        anchor.coefficients[n as usize] = v;
        source[n as usize] = "native direct auxiliary-mass flow".into();
        checked.push(json!({"power":n,"value":v,"quoted_native_error":error,"difference_from_gamma_after_conversion_to_f64":discrepancy,"source_MP_absolute_discrepancy":value["absolute_discrepancy"]}));
    }
    if checked.is_empty() {
        return Err("source report contained no finite or positive orders".into());
    }
    Ok((
        anchor,
        source,
        json!({"s":-1,"native_coefficients":checked,"amf_seconds":j["amf_seconds"],"fit_samples":j["fit_samples"],"verified_digits":row["verified_digits"]}),
    ))
}
fn check_complex(v: C64, w: C64, tol: f64) -> Result<f64> {
    let d = (v - w).norm_squared().sqrt();
    if !d.is_finite() || d > tol * (1. + w.norm_squared().sqrt()) {
        return Err(format!("{v:?} versus {w:?}, residual {d:e}").into());
    }
    Ok(d)
}
fn main() -> Result<()> {
    let input = std::env::args().nth(1);
    let (anchor, source, amf) = measured_anchor(input.as_deref())?;
    let trace = references::trace_check()?;
    let points = events()?;
    let integrand = native_witness::compare(
        &points
            .iter()
            .find(|e| e.name == "archived")
            .ok_or("missing archived D9 event")?
            .point,
    )?;
    let reconstructed = references::ReconstructedCurrent::load()?;
    let colour_wards = reconstructed.colour_wards()?;
    let fine = references::fit(384, 9, &reconstructed);
    let coarse = references::fit(320, 8, &reconstructed);
    for (a, b) in fine.iter().zip(&coarse) {
        check_complex(C64::new(*a, 0.), C64::new(*b, 0.), 5e-13)?;
    }
    let paper_finite = 16. * 1.202_056_903_159_594_2 - 55. / 3.;
    check_complex(C64::new(fine[0], 0.), C64::new(-2., 0.), 1e-13)?;
    check_complex(C64::new(fine[1], 0.), C64::new(paper_finite, 0.), 1e-13)?;
    let mut rows = Vec::new();
    let mut worst = 0.0_f64;
    let tol = amf["native_coefficients"]
        .as_array()
        .map(|v| {
            v.iter()
                .map(|j| j["quoted_native_error"].as_f64().unwrap_or(0.))
                .fold(0.0_f64, f64::max)
        })
        .unwrap_or(0.)
        * 200.
        + 2e-11;
    for e in points {
        let born = QqBorn::from_point(&e.point)?;
        let s = born.s_hat / born.top_mass.powi(2);
        let start = Instant::now();
        let kite = anchor.at_virtuality(s)?;
        let transport_seconds = start.elapsed().as_secs_f64();
        let scale = e.mu_squared / born.top_mass.powi(2);
        let raw = bare_form_factor(&kite, scale)?;
        let l = C64::new((scale / s).ln(), PI) * 2.;
        let mut exp = [C64::new(1., 0.); 4];
        for n in 1..4 {
            exp[n] = exp[n - 1] * l / n as f64;
        }
        let reference: [C64; 4] =
            array::from_fn(|n| (0..=n).fold(C64::default(), |v, k| v + exp[k] * fine[n - k]));
        for i in 0..7 {
            let w = if i < 3 {
                C64::default()
            } else {
                reference[i - 3]
            };
            worst = worst.max(check_complex(raw[i], w, tol)?);
        }
        let measured_adler = raw[4].im / (-4. * PI);
        check_complex(C64::new(measured_adler, 0.), C64::new(1., 0.), tol)?;
        let start = Instant::now();
        let one = evaluate(&born, &kite, e.mu_squared, 1)?;
        let physics = evaluate(&born, &kite, e.mu_squared, 5)?;
        let projection_seconds = start.elapsed().as_secs_f64() / 2.;
        let mut helicity_checks = 0;
        for (h, five) in one.helicities.iter().zip(&physics.helicities) {
            for n in 0..7 {
                check_complex(h.bare_amplitude[n] * 5., five.bare_amplitude[n], 2e-14)?;
                check_complex(
                    h.renormalized_interference[n] * 5.,
                    five.renormalized_interference[n],
                    2e-14,
                )?;
                if n < 4 {
                    check_complex(h.renormalized_amplitude[n], C64::default(), 2e-13)?;
                }
                helicity_checks += 1;
            }
        }
        rows.push(json!({"point":e.name,"s_over_mt_squared":s,"mu_squared":e.mu_squared,"born":born.spin_colour_sum,
            "stripped_form_factor":raw,"timelike_cut_over_minus_4pi":measured_adler,
            "qq_bare_2_Born_M2_per_light":one.bare_interference,"qq_ren_2_Born_M2_per_light":one.renormalized_interference,
            "qq_ren_2_Born_M2_physical_five":physics.renormalized_interference,"helicity_orders_checked":helicity_checks,
            "seconds":{"exact_connected_kite_transport":transport_seconds,"all_16_helicities_bare_and_ren":projection_seconds}}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"scope":"qqbar Abelian C_F T_F n_l two-loop s-channel vector vacuum polarization: vertex and two self energies in one massless fermion loop, with H on the open top line",
        "observable":"unaveraged complex 2<Born|M2>, g_s=|Htt|=1; colour factor C_F T_F=2/3 and (16π²)^−2 in physical interferences",
        "generated_graph_match":"benchmarks/two-loop-current-graphs.json","native_ibp_evidence":"reduction/fixtures/two-loop-abelian-current.json",
        "native_graph_colour_projection":{"D091_D092_D099_D100":"full self-energy colour C_F T_F",
            "D093_D101":"C_F T_F projection of physical (C_F−C_A/2) T_F vertex",
            "residual_D093_D101":"−C_A T_F/2 times the vertex kinematics. Its longitudinal component joins the remaining non-Abelian graphs.",
            "Ward_reduction":colour_wards},
        "connected_kite_source_by_order_0_1_2":source,"native_kite_anchor":amf,"pinches":"exact gamma subintegration of the bubble product and massless sunrise",
        "published_reference":"https://arxiv.org/abs/1206.1284, Eqs. (2.4), (2.10), (3.3), (3.11)",
        "euclidean_reference":{"source":"nine finite-D evaluations of the two transverse weights fitted from native signed RustRed reductions in each 320-/384-bit fit",
            "powers":[-1,0,1,2],"values":fine,"second_fit":coarse,"published_finite":paper_finite},
        "comparison":{"max_complex_residual_against_continued_finite_D_fit":worst,"maximum_normed_Clifford_trace_residual_D4_D6_D8":trace,
            "native_unintegrated_D9_current":integrand,
            "ward_longitudinal_vertex_in_sS_units":"4(2-D)/3","ward_longitudinal_each_self_in_sS_units":"-2(2-D)/3"},
        "epsilon_powers":POWERS, "points":rows})
        )?
    );
    Ok(())
}
