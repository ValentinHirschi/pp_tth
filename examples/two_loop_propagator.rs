//! Check the connected two-loop massless propagator through the physical cut.
use pp_tth::{
    transport::TransportRoute,
    two_loop::massless_propagator::{KiteSource, MasslessKite, gamma_coefficients},
};
use serde_json::json;
use std::{path::Path, time::Instant};
use symbolica::prelude::*;
use symbolica_amflow::{FlowOptions, Precision, Progress, RunContext};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let mode = args.first().map(String::as_str).unwrap_or("gamma");
    let source = match mode {
        "gamma" => KiteSource::GammaFunctions,
        "amf" => KiteSource::NativeAmf {
            checkpoints: Some(Path::new(
                args.get(1).ok_or("amf requires a checkpoint directory")?,
            )),
        },
        _ => return Err("expected gamma or amf".into()),
    };
    let last: i32 = args.get(2).map(|s| s.parse()).transpose()?.unwrap_or(2);
    let digits: u32 = args.get(3).map(|s| s.parse()).transpose()?.unwrap_or(12);
    let source_options = FlowOptions {
        digits,
        workers: 1,
        ..Default::default()
    };
    let warm = FlowOptions {
        digits: digits.saturating_sub(2).max(1),
        guard_digits: 8,
        workers: 1,
        ..Default::default()
    };
    let context = RunContext {
        progress: Some(std::sync::Arc::new(|event| match event {
            Progress::Stage { name } => eprintln!("{name}"),
            Progress::Sample { index, total } => eprintln!("AMF sample {}/{total}", index + 1),
            _ => {}
        })),
        ..Default::default()
    };
    let start = Instant::now();
    let kite = MasslessKite::prepare((-1).into(), last, source, &source_options, &context)?;
    let setup = start.elapsed();
    let accuracy = Precision::decimal(digits + 24)?;
    let mut rows = vec![];
    for (s, route) in [
        (Rational::from(-1), TransportRoute::Real),
        (Rational::from((-5, 4)), TransportRoute::Real),
        (
            Rational::from(1),
            TransportRoute::UpperHalfPlane { height: 1.into() },
        ),
        (
            Rational::from((25_000_000, 3_003_289)),
            TransportRoute::UpperHalfPlane { height: 2.into() },
        ),
    ] {
        let start = Instant::now();
        let values = kite.evaluate(&s, route.clone(), &warm, &context)?;
        let transport = start.elapsed();
        let reference = gamma_coefficients(&s, accuracy)?;
        let mut powers = vec![];
        for k in -4..=last {
            let idx = (k + 4) as usize;
            let expected = if k < 0 {
                accuracy.zero()
            } else {
                reference[k as usize].clone()
            };
            let v = &values.coefficients[idx][0];
            let error = accuracy.norm(&accuracy.sub(v, &expected)).to_f64();
            let scaled = error / accuracy.norm(&expected).to_f64().max(1.);
            let reported = values.errors[idx][0].to_f64();
            if !scaled.is_finite() || scaled > 10f64.powf(-f64::from(warm.digits)) {
                return Err(format!(
                    "two-loop propagator at s={s}, ε^{k}, scaled error={scaled:.4e}"
                )
                .into());
            }
            powers.push(json!({"epsilon":k,"value":[v.re.to_string(),v.im.to_string()],
                "gamma_function_reference":[expected.re.to_string(),expected.im.to_string()],
                "absolute_discrepancy":error,"scaled_discrepancy":scaled,"reported_scalar_uncertainty":reported}));
        }
        rows.push(json!({"s_over_mt_squared":s.to_string(),"route":format!("{route:?}"),"coefficients":powers,
            "verified_digits":values.verified_digits,"charts":values.diagnostics.steps,"transport_seconds":transport.as_secs_f64()}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"scope":"connected five-line scalar self-energy; no spin, colour or flavour prefactor",
        "normalization":"raw [d^Dk/(i*pi^(D/2))]^2, D=4-2epsilon, timelike s+i0, mt=1",
        "source":mode,"anchor_s":-1,"last_epsilon":last,"source_digits_requested":digits,
        "warm_digits_requested":warm.digits,"setup_seconds":setup.as_secs_f64(),
        "amf_seconds":kite.preparation().amf.as_secs_f64(),"kernel_seconds":kite.preparation().physical_connection.as_secs_f64(),
        "fit_samples":kite.preparation().fit_samples,"validation_samples":kite.preparation().validation_samples,"results":rows})
        )?
    );
    Ok(())
}
