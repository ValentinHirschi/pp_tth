//! n_l² coefficient of the NNLO double virtual, 2 Re⟨M₀|M₂⟩ + |M₁|², for
//! qq̄ and gg → tt̄H at the archived 500 GeV and the authors' 1 TeV events.
//! Kinematics, top mass and scale are read from the one_loop_squared fixtures
//! so that both NNLO pieces use the same external momenta.
//!
//!   light_squared_double_virtual OUT.json [TIMINGS.json]
//!
//! OUT.json is deterministic for a given binary. Timings go to TIMINGS.json.
#[path = "support/massless_bubble.rs"]
mod massless_bubble;

use pp_tth::{
    amplitude::{C64, GgBorn, QqBorn},
    kinematics::PhaseSpacePoint,
    two_loop::double_polarization::{
        MasslessBubbleSpectrum, light_squared::LightSquaredProjection,
        light_squared_double_virtual::LightSquaredDoubleVirtual,
    },
    two_loop_ir::full_gluon::gluon_flavour_components,
};
use serde_json::{Value, json};
use std::{f64::consts::PI, time::Instant};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

const EVENTS: [(&str, &str); 2] = [
    (
        "archived_500gev",
        include_str!("../one_loop_squared/fixtures/squared_amplitudes_500gev.json"),
    ),
    (
        "authors_1tev",
        include_str!("../one_loop_squared/fixtures/squared_amplitudes_1tev.json"),
    ),
];
const BUBBLE: &str = include_str!("../benchmarks/transport/bubble.json");

fn rational(v: &Value) -> Result<f64> {
    Ok(v.as_str()
        .ok_or("expected a rational string")?
        .parse::<rug::Rational>()?
        .to_f64())
}

/// The archived RustFlow massless-bubble measurement at x=63/4.
fn measured_bubble() -> Result<MasslessBubbleSpectrum> {
    let data: Value = serde_json::from_str(BUBBLE)?;
    let row = &data["warm"]["cases"][0];
    let x = rational(&row["x"])?;
    let mut coefficients = [C64::new(0., 0.); 4];
    let mut errors = [0.; 4];
    let mut found = [false; 5];
    for q in row["coefficients"].as_array().ok_or("missing spectrum")? {
        let n = q["power"].as_i64().ok_or("missing power")?;
        if !(-2..=2).contains(&n) {
            return Err("unexpected power".into());
        }
        let value = C64::new(
            q["re"].as_str().ok_or("re")?.parse()?,
            q["im"].as_str().ok_or("im")?.parse()?,
        );
        let bound = q["absolute_error_bound"].as_f64().ok_or("error")?;
        found[(n + 2) as usize] = true;
        if n == -2 {
            if value.norm_squared().sqrt() > bound {
                return Err("unresolved double pole".into());
            }
        } else {
            coefficients[(n + 1) as usize] = value;
            errors[(n + 1) as usize] = bound;
        }
    }
    if found.contains(&false) {
        return Err("incomplete spectrum".into());
    }
    Ok(MasslessBubbleSpectrum::from_coefficients(
        x,
        coefficients,
        errors,
    )?)
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

fn time<T>(reps: usize, mut f: impl FnMut() -> Result<T>) -> Result<f64> {
    let mut t = Vec::with_capacity(reps);
    for _ in 0..reps {
        let s = Instant::now();
        std::hint::black_box(f()?);
        t.push(s.elapsed().as_secs_f64());
    }
    Ok(median(t))
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let out = args.get(1).ok_or("usage: OUT.json [TIMINGS.json]")?;
    let process = Instant::now();
    let s = Instant::now();
    let dv = LightSquaredDoubleVirtual::prepare()?;
    let prepare_seconds = s.elapsed().as_secs_f64();
    let s = Instant::now();
    let source = measured_bubble()?;
    let source_seconds = s.elapsed().as_secs_f64();
    let m2_only = LightSquaredProjection::prepare()?;
    let stripped = (16. * PI * PI).powi(2);
    let mut rows = Vec::new();
    let mut timings = Vec::new();
    for (name, text) in EVENTS {
        let data: Value = serde_json::from_str(text)?;
        let kin = &data["kinematics"];
        let p: [[f64; 4]; 5] = serde_json::from_value(kin["momenta"].clone())?;
        let mt = kin["top_mass"].as_f64().ok_or("top_mass")?;
        let mh = kin["higgs_mass"].as_f64().ok_or("higgs_mass")?;
        let mu2 = kin["mu_squared"].as_f64().ok_or("mu_squared")?;
        let s0 = Instant::now();
        let point = PhaseSpacePoint::new(p, mt, mh)?;
        let bq = QqBorn::from_point(&point)?;
        let bg = GgBorn::from_point(&point)?;
        let first_born_seconds = s0.elapsed().as_secs_f64();
        let x = bq.s_hat / mt.powi(2);
        let s0 = Instant::now();
        let bubble = source.at_virtuality(x)?;
        let first_transport_seconds = s0.elapsed().as_secs_f64();
        let analytic = massless_bubble::light_bubble(x);
        let bubble_vs_analytic = bubble
            .coefficients
            .iter()
            .zip(analytic.coefficients)
            .map(|(a, b)| (*a - b).norm_squared().sqrt())
            .fold(0_f64, f64::max);
        if bubble_vs_analytic > 3e-12 {
            return Err("transported bubble disagrees with the analytic bubble".into());
        }
        let s0 = Instant::now();
        let q = dv.qqbar(&bq, &bubble, mu2)?;
        let g = dv.gg(&bg, &bubble, mu2)?;
        let first_projection_seconds = s0.elapsed().as_secs_f64();
        // Project IR operator: poles of 2<B|M2> for the n_l² monomial (gg).
        let ir = gluon_flavour_components(&point, mu2, None, None)?;
        let mut ir_residual = 0_f64;
        for n in 0..4 {
            let r = ir.cdr_spin_sum[3][n].ok_or("missing IR nl2 CDR pole")?;
            ir_residual = ir_residual.max(
                (g.renormalized.born_two_loop_complex.cdr[n] * stripped - r)
                    .norm_squared()
                    .sqrt(),
            );
            let mut hv = C64::new(0., 0.);
            for (_, h) in &ir.hv_helicities {
                hv += h[3][n].ok_or("missing IR nl2 HV pole")?;
            }
            ir_residual = ir_residual.max(
                (g.renormalized.born_two_loop_complex.hv[n] * stripped - hv)
                    .norm_squared()
                    .sqrt(),
            );
        }
        let ir_residual = ir_residual / (bg.spin_colour_sum * stripped);
        if ir_residual > 1e-12 {
            return Err(format!("{name}: IR operator residual {ir_residual:e}").into());
        }
        let reps = 200;
        let t_born = time(reps, || {
            let point = PhaseSpacePoint::new(p, mt, mh)?;
            Ok((QqBorn::from_point(&point)?, GgBorn::from_point(&point)?))
        })?;
        let t_transport = time(reps, || Ok(source.at_virtuality(x)?))?;
        let t_qq = time(reps, || Ok(dv.qqbar(&bq, &bubble, mu2)?))?;
        let t_gg = time(reps, || Ok(dv.gg(&bg, &bubble, mu2)?))?;
        let t_qq_m2 = time(reps, || Ok(m2_only.qqbar(&bq, &bubble, mu2, 1)?))?;
        let t_gg_m2 = time(reps, || Ok(m2_only.gg(&bg, &bubble, mu2, 1)?))?;
        let t_end = time(20, || {
            let point = PhaseSpacePoint::new(p, mt, mh)?;
            let bq = QqBorn::from_point(&point)?;
            let bg = GgBorn::from_point(&point)?;
            let b = source.at_virtuality(bq.s_hat / mt.powi(2))?;
            Ok((dv.qqbar(&bq, &b, mu2)?, dv.gg(&bg, &b, mu2)?))
        })?;
        timings.push(json!({"event":name,"first_call_seconds":{"born":first_born_seconds,"bubble_transport":first_transport_seconds,"both_projections":first_projection_seconds},
            "median_warm_seconds":{"born_construction_both_channels":t_born,"bubble_transport":t_transport,
            "qqbar_double_virtual_projection":t_qq,"gg_double_virtual_projection":t_gg,
            "qqbar_two_loop_only":t_qq_m2,"gg_two_loop_only":t_gg_m2,"end_to_end_both_channels_from_momenta":t_end},"repetitions":reps}));
        rows.push(json!({"event":name,"description":data["description"],"momenta":p,"top_mass":mt,"higgs_mass":mh,"mu_squared":mu2,
            "s_over_mt_squared":x,"bubble":bubble.coefficients,"bubble_abs_errors":bubble.absolute_errors(),
            "max_abs_transported_minus_analytic_bubble":bubble_vs_analytic,
            "gg_ir_operator_nl2_max_residual_over_born":ir_residual,
            "ir_operator_nl2_hv_cdr_stripped":{"hv":ir.hv_spin_sum[3],"cdr":ir.cdr_spin_sum[3]},
            "qqbar":q,"gg":g}));
    }
    let doc = json!({
        "schema":"pp_tth.light_squared_double_virtual/1",
        "component":"n_l^2 coefficient of the NNLO double virtual (alpha_s/4pi)^2 [2Re<M0|M2> + |M1|^2], with each piece separately",
        "epsilon_powers":[-4,-3,-2,-1,0,1],
        "real_encoding":"Laurent coefficients at epsilon_powers; complex values are [re, im]",
        "bubble_source":"benchmarks/transport/bubble.json (RustFlow, x=63/4), causally evolved",
        "bubble_source_s_over_mt_squared":source.s_over_mt_squared,
        "events":rows,
    });
    std::fs::write(out, serde_json::to_string_pretty(&doc)? + "\n")?;
    if let Some(t) = args.get(2) {
        let doc = json!({"weights_prepare_seconds":prepare_seconds,"bubble_source_parse_seconds":source_seconds,
            "process_wall_seconds":process.elapsed().as_secs_f64(),"events":timings});
        std::fs::write(t, serde_json::to_string_pretty(&doc)? + "\n")?;
    }
    Ok(())
}
