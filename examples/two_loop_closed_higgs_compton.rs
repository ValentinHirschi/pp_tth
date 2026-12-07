//! Symmetric gg colour component with a light vacuum on a spacelike
//! gluon coupling to the closed-top Hgg triangle. Set --graphs to compare
//! both beam assignments to their generated one-loop parents before
//! multiplying each by its own light vacuum.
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
        MixedFermionProjection, POWERS,
        closed_higgs::{ClosedHiggsComptonMasters, GgClosedHiggsCompton},
    },
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, time::Instant};
const EULER: f64 = 0.577_215_664_901_532_9;
const ZETA3: f64 = 1.202_056_903_159_594_2;
const LOOP: f64 = 0.5 / (16. * PI * PI);

// The off-shell triangle is below all massive thresholds. The second
// integration supplies a direct unprojected Hgg numerator in addition
// to the scalar corner. x0+x1+x2=1 and F=1−t x1 x2−h x0 x2.
fn integrate(t: [f64; 2], h: f64, n: usize) -> ([[f64; 6]; 4], [[f64; 3]; 2]) {
    let rule = integrals::gauss_rule(n);
    let mut cells = [[0.; 6]; 4];
    let mut f = [[0.; 3]; 2];
    let z2 = PI * PI / 12.;
    let gamma = [
        1.,
        -EULER,
        EULER * EULER / 2. + z2,
        -EULER.powi(3) / 6. - EULER * z2 - ZETA3 / 3.,
    ];
    for n in 0..4 {
        cells[n][0] = gamma[..=n].iter().sum();
    }
    for (col, v) in [(1, h), (2, t[0]), (4, t[1])] {
        cells[0][col] = 1.;
        for &(x, w) in &rule {
            let l = -EULER - (-v * x * (1. - x)).ln_1p();
            for (i, value) in [l, l * l / 2. + z2, l.powi(3) / 6. + l * z2 - ZETA3 / 3.]
                .into_iter()
                .enumerate()
            {
                cells[i + 1][col] += w * value;
            }
        }
    }
    for a in 0..2 {
        for &(x0, w0) in &rule {
            for &(y, w1) in &rule {
                let x2 = (1. - x0) * y;
                let x1 = (1. - x0) * (1. - y);
                let delta = -t[a] * x1 * x2 - h * x0 * x2;
                let l = -EULER - delta.ln_1p();
                let weight = w0 * w1 * (1. - x0) / (1. + delta);
                for (i, value) in [1., l, l * l / 2. + z2].into_iter().enumerate() {
                    cells[i + 1][3 + 2 * a] -= weight * value;
                    // Shifting l→k−(x1+x2)p−x2 r in the unreduced trace
                    // leaves 1−4x0x2 on r^μ p^ν. The two colour traces
                    // contribute equally and the closed-loop sign reverses C0.
                    f[a][i] += weight * 8. * (1. - 4. * x0 * x2) * value;
                }
            }
        }
    }
    (cells, f)
}

fn scalar_input(t: [f64; 2], h: f64) -> Result<(ClosedHiggsComptonMasters, [[f64; 3]; 2])> {
    let mut old = integrate(t, h, 24);
    for n in [48, 96, 192, 384] {
        let (v, f) = integrate(t, h, n);
        let err = array::from_fn(|i| array::from_fn(|j| (v[i][j] - old.0[i][j]).abs()));
        if v.iter()
            .flatten()
            .zip(err.iter().flatten())
            .all(|(z, e)| *e < 2e-12 * (1. + z.abs()))
            && f.iter()
                .flatten()
                .zip(old.1.iter().flatten())
                .all(|(v, w)| (v - w).abs() < 2e-12 * (1. + v.abs()))
        {
            return Ok((
                ClosedHiggsComptonMasters::independent(
                    t,
                    h,
                    v.map(|r| r.map(|x| C64::new(x, 0.))),
                    err,
                ),
                f,
            ));
        }
        old = (v, f);
    }
    Err("below-threshold Compton quadrature failed convergence".into())
}

fn expected(t: [f64; 2], triangle: [[f64; 3]; 2], mu2: f64, mt: f64) -> [[C64; 2]; 6] {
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
        let bub = array::from_fn::<_, 3, _>(|n| {
            (0..=n).fold(C64::default(), |s, j| s + vacuum[n - j] * l[j])
        });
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
            let error = (public.helicities[i].bare_interference[n]
                - direct.helicities[i].bare_interference[n])
                .norm_squared()
                .sqrt();
            if !error.is_finite()
                || error > allowance + public.bare_scalar_abs_errors.helicity_interference[i][n]
            {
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
    Ok(
        json!({"source":input.source,"source_sha256":input.hashes,"ordered_masters":input.order.len(),
            "used_raw_sectors":1+heavy.distinct_massive_sources(),"s_GeV2":b.s_hat,"t1_t2_h":[heavy.t[0],heavy.t[1],heavy.h],
        "complex_interference_comparisons":count,"max_absolute_difference":max,
        "hv":public.bare_interference,"cdr":public.cdr_bare_interference,
        "hv_scalar_error":public.bare_scalar_abs_errors.hv_interference,"cdr_scalar_error":public.bare_scalar_abs_errors.cdr_interference}),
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
        let (got, norm) = if h == "sum" {
            (amplitude.bare_interference[3], b.spin_colour_sum)
        } else {
            if h.len() != 4 || !h.bytes().all(|x| x == b'+' || x == b'-') {
                return Err("invalid MadLoop helicity".into());
            }
            let i = h.bytes().fold(0, |n, v| n * 2 + usize::from(v == b'+'));
            (
                amplitude.helicities[i].bare_interference[3],
                b.helicities[i].colour_sum,
            )
        };
        let want = C64::new(r["mixed_single_re"].parse()?, r["mixed_single_im"].parse()?);
        let delta = (got - want).norm_squared().sqrt();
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
        json!({"complex_mixed_single_pole_comparisons":count,"maximum_difference":maximum,"maximum_difference_over_spin_summed_Born":scaled}),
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
        let direct = expected(t, direct, e.mu_squared, born.top_mass);
        for (row, reference) in one.bare_weights_per_light_flavour.iter().zip(direct) {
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
            "cdr_scalar_bounds":one.bare_scalar_abs_errors.cdr_interference,
            "native_one_loop_parent_weights":generated,"independent_MadLoop_single_pole":madloop_single_pole(&e.name,&born,&one,&madloop)?,
            "seconds":{"nested_scalar_and_direct_trace_quadrature":quadrature,"all_helicity_HV_CDR_projection":projection_seconds}}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"scope":"gg closed-H symmetric Compton term in bare n_l n_h; a light vacuum on the spacelike gluon between the heavy Hgg triangle and the open top line",
        "diagram_multiplicity":"two beam assignments × two open-line orderings × two heavy triangle orientations",
        "historic_sign_grouped_graphs":["GL0431","GL0625","GL0836","GL1047"],"normalization":"unit g_s and Htt, n_h=1, both T_F and both (16π²)^−1 in the interference",
            "native_two_loop_graphs":["D1041","D1048","D1056","D1060","D1063","D1069","D1076","D1079"],
            "independent_single_pole_reference":"benchmarks/oracle/gg_closed_higgs_compton.csv: MadLoop with both ordered Born amplitudes projected onto their symmetric mean, bare closed top only, times the light-polarization residue",
            "epsilon_powers":POWERS,"largest_reduced_vs_direct_trace_weight_absolute_difference":max,"independent_published_scalar_bank":bank,"points":rows})
        )?
    );
    Ok(())
}
