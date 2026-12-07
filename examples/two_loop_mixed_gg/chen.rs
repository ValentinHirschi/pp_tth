//! Direct native evaluation at Chen et al.'s physical point, m_t=μ=1.
use super::*;
use pp_tth::{
    families::{Mass, ScalarSector},
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::BankPoint,
    two_loop::closed_higgs_three_gluon::{ClosedHiggsParents, MixedDepth},
};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, time::Instant};
use symbolica::prelude::Rational;
use symbolica_amflow::{LaurentExpansion, Precision};

fn massive_bubble(q2: f64, n: usize) -> [C64; 2] {
    let mut result = [C64::default(); 2];
    for (t, w) in integrals::gauss_rule(n) {
        let (_, jac, _, log) = integrals::deform(t, -q2, q2, q2.abs().max(1.));
        result[0] += jac * log * w;
        result[1] += jac * (log * log * 0.5 + PI * PI / 12.) * w;
    }
    result
}

pub(super) fn run(
    p: &MixedFermionProjection,
    parents: &ClosedHiggsParents,
    keys: &[ScalarSector],
) -> Result<Value> {
    const ZERO: C64 = C64 { re: 0., im: 0. };
    const EULER: f64 = 0.577_215_664_901_532_9;
    let at = BankPoint {
        coordinates: [
            (10, 1),
            (-1339, 920),
            (-2269, 465),
            (-1951, 620),
            (-1803, 1810),
        ]
        .map(Rational::from),
        higgs_mass_squared: Rational::from((8085251, 15486360)),
    };
    let coordinates = at.coordinates.each_ref().map(|r| r.to_f64());
    let h = at.higgs_mass_squared.to_f64();
    let point = PhaseSpacePoint::from_invariants(coordinates, 1., h.sqrt(), Orientation::Negative)?;
    let born = GgBorn::from_point(&point)?;
    let [s, t13, t14, t23, t24] = coordinates;
    let chart = [1., h, s, t13, t14, t23, t24];
    let contour = read_csv("closed-higgs-positive-masters-chen1.csv")?;
    let precision = Precision::decimal(40)?;
    let mut series = Vec::with_capacity(keys.len());
    let mut supplied = 0;
    for (i, key) in keys.iter().enumerate() {
        let mut m = LaurentExpansion {
            coefficients: BTreeMap::new(),
            comparison_errors: BTreeMap::new(),
            verified_digits: None,
            working_bits: precision.bits,
            samples: 0,
            validation_samples: 0,
            refinements: 1,
        };
        let mut store = |n: i32, z: C64, e: f64| -> Result<()> {
            m.coefficients
                .insert(n, precision.parse(&z.re.to_string(), &z.im.to_string())?);
            m.comparison_errors
                .insert(n, precision.parse(&e.to_string(), "0")?.re);
            Ok(())
        };
        let q2 = || {
            key.intervals[0]
                .iter()
                .zip(chart)
                .map(|(a, x)| f64::from(*a) * x)
                .sum::<f64>()
        };
        let known = match key.masses.as_slice() {
            [Mass::Top] => {
                let finite = 1. - EULER;
                Some((
                    1.,
                    [
                        C64::new(finite, 0.),
                        C64::new(finite + EULER * EULER * 0.5 + PI * PI / 12., 0.),
                    ],
                    [2e-15; 2],
                ))
            }
            [Mass::Top, Mass::Top] => {
                let a = massive_bubble(q2(), 128);
                let b = massive_bubble(q2(), 224);
                let error = std::array::from_fn(|j| (a[j] - b[j]).norm_squared().sqrt().max(3e-14));
                if error.iter().any(|&e| e > 1e-11) {
                    return Err("heavy B0 contour failed its refinement".into());
                }
                Some((1., b, error))
            }
            [Mass::Zero, Mass::Zero] if q2() != 0. => {
                let b = massless_bubble::light_bubble(q2());
                Some((1., [b.coefficients[1], b.coefficients[2]], [3e-14; 2]))
            }
            masses if (3..=4).contains(&masses.len()) && masses.iter().all(|m| *m == Mass::Top) => {
                let r = contour
                    .iter()
                    .find(|r| r["column"].parse::<usize>().ok() == Some(i))
                    .ok_or("missing closed-top simplex")?;
                let key_json = serde_json::to_value(key)?;
                let hash = format!("{:x}", Sha256::digest(serde_json::to_vec(&key_json)?));
                if r["point"] != "chen1" || r["key_sha256"] != hash {
                    return Err("wrong raw scalar or point".into());
                }
                let val = |k: &str| -> Result<f64> { Ok(r[k].parse()?) };
                Some((
                    0.,
                    [
                        C64::new(val("raw_0_re")?, val("raw_0_im")?),
                        C64::new(val("raw_p1_re")?, val("raw_p1_im")?),
                    ],
                    [val("err_p1")?; 2],
                ))
            }
            _ => None,
        };
        if let Some((pole, values, errors)) = known {
            store(-2, ZERO, 0.)?;
            store(-1, C64::new(pole, 0.), 0.)?;
            for (j, v) in values.iter().enumerate() {
                store(j as i32, *v, errors[j])?;
            }
            supplied += 1;
        }
        series.push(m);
    }
    let timer = Instant::now();
    let two = p.gg_complete(
        &born,
        &at,
        keys,
        &series,
        parents,
        1.,
        1,
        MixedDepth::AllFinite,
    )?;
    let seconds = timer.elapsed().as_secs_f64();
    let oracle: Vec<_> = read_csv("oracle/two_loop_gg/chen_closed_top_one_loop.csv")?
        .into_iter()
        .filter(|r| r["point"] == "chen1")
        .collect();
    let mut worst = 0.0f64;
    for r in &oracle {
        let spin = &r["helicity"];
        let actual = if spin == "sum" {
            two.spin_colour_sum.heavy_one_loop_finite
        } else {
            let h = two
                .helicities
                .iter()
                .find(|h| {
                    h.helicities
                        .iter()
                        .map(|v| if *v < 0 { '-' } else { '+' })
                        .eq(spin.chars())
                })
                .ok_or("Chen helicity")?;
            h.heavy_one_loop_finite.interference
        };
        let expected = C64::new(r["ren_re_0"].parse()?, r["ren_im_0"].parse()?);
        worst = worst.max(assert_close(
            actual,
            expected,
            born.spin_colour_sum,
            "Chen direct HEPKit heavy one-loop and MadLoop",
        )?);
    }
    if oracle.len() != 17 {
        return Err("incomplete Chen signed-helicity phase check".into());
    }
    let mut publication = published_pole()?;
    let stripped = two.spin_colour_sum.uv_renormalized_single / LOOP.powi(2);
    let listed = publication["published"]
        .as_f64()
        .ok_or("invalid published number")?;
    let tolerance = publication["published_rounding"]
        .as_f64()
        .ok_or("invalid published precision")?;
    if (stripped.re - listed).abs() > tolerance {
        return Err(format!(
            "native mixed Chen single {stripped:?}, expected {listed} ± {tolerance}"
        )
        .into());
    }
    publication["alpha_s_over_4pi_stripped_complete_native"] = json!(stripped);
    publication["published_rounding_units"] = json!((stripped.re - listed).abs() / tolerance);
    Ok(
        json!({"point":"chen1","momenta":point.momenta(),"mt":1.,"mu_squared":1.,"raw_master_rows":supplied,"quadrature":"benchmarks/closed-higgs-positive-masters-chen1.csv",
        "physical_phase_checks":oracle.len(),"max_MadLoop_difference":worst,"all_finite_evaluation_seconds":seconds,
        "born":born.spin_colour_sum,"published_single_pole":publication,
        "per_light":two.spin_colour_sum,"per_light_scalar_bounds":two.spin_sum_scalar_error,"CDR_scalar_bounds_before_extra_commutator":two.cdr_scalar_error(0.)?,"one_loop_CDR_minus_HV_external_spin_ingredients":two.evanescent,"CDR_per_light":cdr_projection("chen1",1.,&two)?,"helicities":two.helicities}),
    )
}
