//! Timelike all-heavy controls. Deform one Feynman parameter into the complex
//! plane through Im(F)≤0, independently of AMF and of the reconstructed DE.
use super::{counting_context, gauss_rule, stages};
use super::parameter_integrals::closed_top_parameter_spectra;
use pp_tth::transport::{ClosedTopFlow, ClosedTopMaster, ClosedTopPoint, TransportRoute};
use serde_json::json;
use std::path::PathBuf;
use std::time::Instant;
use symbolica::prelude::*;
use symbolica::domains::float::Complex as C;
use symbolica_amflow::{Error, FlowOptions, Result, RunContext, stage_timing};
// From 1/(F−i0)=PV(1/F)+iπδ(F), both real roots of F(r,z) lie in (0,1).
// Including the minus sign from three propagators fixes the sign of Im C0.
fn triangle_finite_cut(point: &ClosedTopPoint) -> f64 {
    let (s, u, h) = (point.s.to_f64(), point.u.to_f64(), point.h.to_f64());
    -std::f64::consts::PI
        * gauss_rule(48)
            .into_iter()
            .map(|(z, w)| {
                let a = (1. - z) * s + z * u;
                let b = a - h * z * (1. - z);
                w * a / (b * (a * a - 4. * b).sqrt())
            })
            .sum::<f64>()
}

pub(super) fn benchmark() -> Result<()> {
    let cache = std::env::args_os()
        .nth(2)
        .map(PathBuf::from)
        .ok_or_else(|| {
            Error::InvalidInput("closed-top requires a boundary cache directory".into())
        })?;
    let h = Rational::from((1_562_500, 3_003_289));
    let make = |s: Rational, u: Rational| ClosedTopPoint { s, u, h: h.clone() };
    let anchor = make(Rational::from(16), Rational::from(8));
    let options = FlowOptions {
        digits: 20,
        workers: 1,
        ..Default::default()
    };
    let warm = FlowOptions {
        digits: 12,
        guard_digits: 5,
        workers: 1,
        series_order: 80,
        ..Default::default()
    };
    let (ctx, _) = counting_context();
    let start = Instant::now();
    let (original, cache_hit) =
        ClosedTopFlow::prepare_cached(anchor.clone(), &cache, &options, &ctx)?;
    let offline = start.elapsed();
    let source = original.preparation().clone();
    drop(original);
    let start = Instant::now();
    let (flow, hit) = ClosedTopFlow::prepare_cached(anchor, &cache, &options, &ctx)?;
    if !hit || flow.preparation().source_verified_digits != source.source_verified_digits {
        return Err(Error::Cache(
            "closed-top AMF snapshot failed to reopen".into(),
        ));
    }
    let reopen = start.elapsed();
    let bases = [
        ClosedTopMaster::Triangle,
        ClosedTopMaster::BubbleS,
        ClosedTopMaster::BubbleU,
        ClosedTopMaster::BubbleH,
        ClosedTopMaster::Tadpole,
    ];
    let mut rows = Vec::new();
    for target in [
        make(Rational::from((65, 4)), Rational::from((33, 4))),
        make(Rational::from(19), Rational::from(9)),
    ] {
        let coarse = closed_top_parameter_spectra(&target, 80);
        let reference = closed_top_parameter_spectra(&target, 128);
        let cut = triangle_finite_cut(&target);
        if (reference[0][2].im - cut).abs() > 2e-12 {
            return Err(Error::Accuracy(
                "closed-top parameter contour disagrees with independent delta-function cut".into(),
            ));
        }
        for (j, virtuality) in [target.s.to_f64(), target.u.to_f64()]
            .into_iter()
            .enumerate()
        {
            let imag = std::f64::consts::PI * (1. - 4. / virtuality).sqrt();
            if (reference[j + 1][2].im - imag).abs() > 2e-12 {
                return Err(Error::Accuracy(
                    "heavy two-point contour disagrees with its +i0 cut".into(),
                ));
            }
        }
        for (route, name) in [
            (TransportRoute::Real, "real"),
            (
                TransportRoute::UpperHalfPlane {
                    height: Rational::from((1, 8)),
                },
                "complex",
            ),
        ] {
            let (values, timing) = stage_timing::collect(|| {
                flow.evaluate(&target, &route, &warm, &RunContext::default())
            });
            let values = values?;
            let mut coeffs = Vec::new();
            let mut max_diff: f64 = 0.;
            for (j, m) in bases.iter().enumerate() {
                for (i, power) in (-2..=2).enumerate() {
                    let got = values.coefficient(*m, power).unwrap();
                    let v = C::new(got.re.to_f64(), got.im.to_f64());
                    let want = reference[j][i];
                    let d = v - want;
                    let quad_delta = want - coarse[j][i];
                    let diff = d.re.hypot(d.im);
                    let bound = values.error(*m, power).unwrap().to_f64();
                    let tolerance = bound
                        + quad_delta.re.hypot(quad_delta.im)
                        + 2e-12 * want.re.hypot(want.im).max(1.);
                    if diff > tolerance {
                        return Err(Error::Accuracy(format!(
                            "timelike closed-top {m:?} ε^{power}: difference from independent contour {diff:e} (tolerance {tolerance:e})"
                        )));
                    }
                    max_diff = max_diff.max(diff);
                    coeffs.push(json!({"master":format!("{m:?}"),"power":power,"re":v.re,"im":v.im,"difference_from_parameter_contour":diff,"reported_absolute_error":bound}));
                }
            }
            rows.push(json!({
                "s":target.s.to_string(),"u":target.u.to_string(),"route":name,
                "stages":stages(&timing),"charts":values.solution.diagnostics.steps,
                "working_bits":values.solution.working_bits,"verified_digits":values.solution.verified_digits,
                "maximum_contour_difference":max_diff,"independent_triangle_finite_absorptive_part":cut,"coefficients":coeffs
            }));
        }
    }
    let report = json!({
        "process":"q qbar -> ttH, closed-top all-heavy five-master source",
        "measure":"d^D l/(i pi^(D/2)), internal mt=1, no MS-bar factors, Feynman +i0",
        "basis":["111","110","101","011","010"],"h":h.to_string(),"anchor_s":16,"anchor_u":8,
        "cold":{"cache_hit":cache_hit,"total_seconds":offline.as_secs_f64(),"amf_seconds":source.amf.as_secs_f64(),"kernel_compile_seconds":source.physical_connection.as_secs_f64(),"source_digits":source.source_verified_digits,"fit_samples":source.fit_samples,"validation_samples":source.validation_samples,"cache_reopen_seconds":reopen.as_secs_f64()},
        "warm":{"requested_digits":12,"complex_midpoint_height":"1/8","cases":rows}
    });
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
    Ok(())
}
