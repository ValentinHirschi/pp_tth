//! End-to-end application of the complete 50-parent mixed coefficient.
use super::*;
use pp_tth::{
    families::ScalarSector,
    two_loop::closed_higgs_three_gluon::{ClosedHiggsParents, MixedDepth},
};
use std::{path::Path, time::Instant};

fn discrepancy(a: C64, b: C64, scale: f64, label: &str) -> Result<f64> {
    let delta = (a - b).norm_squared().sqrt();
    if !delta.is_finite() || delta > 1e-8 * scale + 2e-20 {
        return Err(format!("{label} signed values {a:?}, {b:?} at scale {scale:e}").into());
    }
    Ok(delta)
}

// Independent reconstruction uses the cut solution of B0(s), two measured
// one-loop currents, and separately projected closed-H colour classes.
fn independent_hard(
    name: &str,
    spin: &str,
    born: &GgBorn,
    madloop: &[Row],
    light: &[Row],
    classes: &[Row],
    comm: &[Row],
) -> Result<C64> {
    let light = light
        .iter()
        .find(|r| r["point"] == name && r["helicity"] == spin)
        .ok_or("missing MadLoop light loop")?;
    let wl = C64::new(
        light["light_bare_re_eps_0"].parse()?,
        light["light_bare_im_eps_0"].parse()?,
    );
    let wh = reference(madloop, name, spin, "finite_open_higgs")?;
    let s = born.s_hat / born.top_mass.powi(2);
    let beta = (1. - 4. / s).sqrt();
    let bs = C64::new(2. + beta * ((1. - beta) / (1. + beta)).ln(), beta * PI);
    let ph = -(bs * (1. + 2. / s) - 1. / 3.) * C_LIGHT;
    let pl = C64::new(5. / 3. - s.ln(), PI) * (-C_LIGHT);
    let open = wl * ph + wh * pl;
    let mut sym = C64::default();
    for (t, mask) in born
        .closed_higgs_gluon_virtualities()
        .into_iter()
        .zip(["ComptonR1", "ComptonR2"])
    {
        let r = classes
            .iter()
            .find(|r| r["point"] == name && r["helicity"] == spin && r["class"] == mask)
            .ok_or("missing masked MadLoop current")?;
        let val = |k: &str| -> Result<f64> { Ok(r[k].parse()?) };
        let current = C64::new(
            val("full_re")? - val("antisymmetric_re")?,
            val("full_im")? - val("antisymmetric_im")?,
        );
        sym += current * (-C_LIGHT * (5. / 3. - t.abs().ln()));
    }
    Ok(open + sym + reference(comm, name, spin, "hard_finite")?)
}
pub(super) fn run() -> Result<()> {
    let graph_manifest = verify_parents()?;
    let p = MixedFermionProjection::prepare()?;
    let start = Instant::now();
    let parents = ClosedHiggsParents::native()?;
    let setup = start.elapsed().as_secs_f64();
    let madloop = read_csv("oracle/two_loop_gg/closed_higgs_colours.csv")?;
    let light_ref = read_csv("oracle/gg_light.csv")?;
    let closed_classes = read_csv("oracle/two_loop_gg/closed_higgs_classes.csv")?;
    let comm_ref = read_csv("closed-higgs-three-gluon-masked-hard.csv")?;
    let direct_scale = read_csv("oracle/two_loop_gg/physical_closed_top_mu_mt.csv")?;
    let manifest: Value =
        serde_json::from_str(include_str!("../../benchmarks/master-bank-keys.json"))?;
    let keys: Vec<ScalarSector> = serde_json::from_value(manifest["gg"].clone())?;
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("benchmarks/oracle");
    let positive = dir
        .parent()
        .unwrap()
        .join("closed-higgs-positive-masters.csv");
    let finite = ordered_scalar_bank::OrderedBank::load_paths(
        &dir.join("ordered_scalar_bank.csv"),
        &dir.join("ordered_scalar_errors.csv"),
        Some(&positive),
    )?;
    let elementary = ordered_scalar_bank::OrderedBank::load(&dir)?;
    let mut points = full_comparison::physical_events_with_charts()?;
    let (chart, point) = full_comparison::published_event()?;
    points.push(("authors".into(), point, chart));
    let mut report = Vec::new();
    let mut count = 0;
    let mut full_madloop = 0;
    let mut ratio = 0.0_f64;
    for (name, point, at) in points {
        let born = GgBorn::from_point(&point)?;
        let mu = point.top_mass().powi(2);
        let mut master = finite.series(&name, "gg", &keys)?;
        elementary.supplement_elementary(&name, "gg", &keys, &mut master, 1)?;
        let start = Instant::now();
        let two = p.gg_complete(
            &born,
            &at,
            &keys,
            &master,
            &parents,
            mu,
            1,
            MixedDepth::AllFinite,
        )?;
        let seconds = start.elapsed().as_secs_f64();
        let mut maximum = 0.0_f64;
        let mut worst_uv = 0.0_f64;
        let mut worst_ir = 0.0_f64;
        let mut finite_only_checks = 0;
        let mut maximum_hard_reference = 0.0_f64;
        let mut physical_scale_check = None;
        if name == "archived" {
            let shifted = p.gg_complete(
                &born,
                &at,
                &keys,
                &master,
                &parents,
                1.,
                5,
                MixedDepth::AllFinite,
            )?;
            let log = (1. / mu).ln();
            let mut worst = 0.0_f64;
            let mut checks = 0;
            for (a, b) in two.helicities.iter().zip(&shifted.helicities) {
                for j in 0..3 {
                    let h0 = a.heavy_one_loop_finite.ordered[j];
                    let b1 = a.bare_single.ordered[j];
                    let expected = [
                        (
                            b.bare_finite.unwrap().ordered[j],
                            (a.bare_finite.unwrap().ordered[j] + b1 * (2. * log)) * 5.,
                        ),
                        (
                            b.uv_renormalized_finite.unwrap().ordered[j],
                            a.uv_renormalized_finite.unwrap().ordered[j] * 5.,
                        ),
                        (
                            b.hard_finite.ordered[j],
                            (a.hard_finite.ordered[j] - h0 * (C_LIGHT * log)) * 5.,
                        ),
                        (
                            b.uv_renormalized_single.ordered[j],
                            a.uv_renormalized_single.ordered[j] * 5.,
                        ),
                    ];
                    for (actual, reference) in expected {
                        worst = worst.max(discrepancy(
                            actual,
                            reference,
                            1. / point.top_mass(),
                            "ordered fixed-helicity scale evolution",
                        )?);
                        checks += 1;
                    }
                }
            }
            physical_scale_check = Some(
                json!({"mu_squared_GeV2":1.,"n_light":5,"tests":checks,"max_ordered_absolute":worst,"five_flavour_spin_sum":shifted.spin_colour_sum}),
            );
        }
        if name == "archived" || name == "authors" {
            let mut truncated = master.clone();
            for m in &mut truncated {
                m.coefficients.retain(|&k, _| k <= 0);
                m.comparison_errors.retain(|&k, _| k <= 0);
            }
            let other = p.gg_complete(
                &born,
                &at,
                &keys,
                &truncated,
                &parents,
                mu,
                5,
                MixedDepth::HardFinite,
            )?;
            if other.spin_colour_sum.bare_finite.is_some()
                || other.spin_colour_sum.uv_renormalized_finite.is_some()
            {
                return Err("missing ε¹ unexpectedly supplied a UV finite".into());
            }
            for (a, b) in two.helicities.iter().zip(&other.helicities) {
                for i in 0..3 {
                    for (x, y) in [
                        (a.hard_finite, b.hard_finite),
                        (a.bare_single, b.bare_single),
                        (a.uv_renormalized_single, b.uv_renormalized_single),
                    ] {
                        discrepancy(
                            x.ordered[i] * 5.,
                            y.ordered[i],
                            1. / point.top_mass(),
                            "ordered five-flavour finite-only",
                        )?;
                        finite_only_checks += 1;
                    }
                }
            }
        }
        for (h, b) in two.helicities.iter().zip(&born.helicities) {
            let label: String = h
                .helicities
                .iter()
                .map(|&v| if v < 0 { '-' } else { '+' })
                .collect();
            let one_ref = reference(&madloop, &name, &label, "finite_all_closed_top")?;
            maximum = maximum.max(assert_close(
                one_ref,
                h.heavy_one_loop_finite.interference,
                born.spin_colour_sum,
                "full one-loop top, direct MadLoop",
            )?);
            maximum = maximum.max(assert_close(
                one_ref * C_LIGHT,
                h.uv_renormalized_single.interference,
                born.spin_colour_sum,
                "full mixed UV simple, MadLoop",
            )?);
            full_madloop += 2;
            if name != "authors" {
                let external = independent_hard(
                    &name,
                    &label,
                    &born,
                    &madloop,
                    &light_ref,
                    &closed_classes,
                    &comm_ref,
                )?;
                maximum_hard_reference = maximum_hard_reference.max(assert_close(
                    external,
                    h.hard_finite.interference,
                    born.spin_colour_sum,
                    "independent hard fixed helicity",
                )?);
            }
            let bare = h.bare_finite.ok_or("missing bare finite")?;
            let uv = h
                .uv_renormalized_finite
                .ok_or("missing five-flavour finite")?;
            let h1 = h.heavy_one_loop_epsilon_one.ok_or("missing heavy ε¹")?;
            // Independently expand W_l/P_l=ε/[2(1−ε)²]. One massless
            // flavour supplies −C_LIGHT/2 at ε⁰ and this logarithm at ε¹.
            let wl0 = b.light_quark_current * (-0.5 * C_LIGHT);
            let wl1 = wl0 * C64::new(11. / 3. + (mu / born.s_hat).ln(), PI);
            for i in 0..3 {
                let sign = [1., -1., 0.][i];
                for (v, expected) in [
                    (
                        h.uv_renormalized_single.ordered[i],
                        h.heavy_one_loop_finite.ordered[i] * C_LIGHT,
                    ),
                    (
                        h.bare_single.ordered[i],
                        -(h.heavy_one_loop_finite.ordered[i] + wl0 * sign) * C_LIGHT,
                    ),
                ] {
                    worst_uv = worst_uv.max(discrepancy(
                        v,
                        expected,
                        1. / point.top_mass(),
                        "mixed single, ordered colour",
                    )?);
                }
                // At μ=m_t the heavy zero-momentum decoupling factor
                // has vanishing finite term. Its residue is C_LIGHT.
                worst_uv = worst_uv.max(discrepancy(
                    uv.ordered[i] - bare.ordered[i],
                    (h1.ordered[i] * 2. + wl1 * sign) * C_LIGHT,
                    1. / point.top_mass(),
                    "full mixed UV counterterm",
                )?);
                worst_ir = worst_ir.max(discrepancy(
                    h.hard_finite.ordered[i],
                    uv.ordered[i] - h1.ordered[i] * C_LIGHT,
                    1. / point.top_mass(),
                    "full mixed minimal IR subtraction",
                )?);
                count += 4;
            }
        }
        let sum = &two.spin_colour_sum;
        let full = reference(&madloop, &name, "sum", "finite_all_closed_top")?;
        maximum = maximum.max(assert_close(
            full,
            sum.heavy_one_loop_finite,
            born.spin_colour_sum,
            "summed MadLoop heavy",
        )?);
        maximum = maximum.max(assert_close(
            full * C_LIGHT,
            sum.uv_renormalized_single,
            born.spin_colour_sum,
            "summed MadLoop residue",
        )?);
        full_madloop += 2;
        let mut direct_uv_checks = 0;
        for r in direct_scale.iter().filter(|r| r["point"] == name) {
            let mu_direct = r["mu_GeV"].parse::<f64>()?;
            if (mu_direct * mu_direct - mu).abs() > 1e-12 * mu {
                return Err("separate MadLoop UV run used a different scale".into());
            }
            let single = if r["helicity"] == "sum" {
                sum.uv_renormalized_single
            } else {
                two.helicities
                    .iter()
                    .find(|h| {
                        h.helicities
                            .iter()
                            .map(|&v| if v < 0 { '-' } else { '+' })
                            .eq(r["helicity"].chars())
                    })
                    .ok_or("missing physical spin")?
                    .uv_renormalized_single
                    .interference
            };
            for scheme in ["bare", "ren"] {
                let heavy = C64::new(
                    r[&format!("{scheme}_re_0")].parse()?,
                    r[&format!("{scheme}_im_0")].parse()?,
                );
                maximum = maximum.max(assert_close(
                    single,
                    heavy * C_LIGHT,
                    born.spin_colour_sum,
                    "same-scale closed-heavy residue",
                )?);
                direct_uv_checks += 1;
            }
        }
        if name != "authors" && direct_uv_checks != 34 {
            return Err("incomplete independent fixed-scale poles".into());
        }
        ratio = ratio.max(maximum / born.spin_colour_sum);
        let physical = json!({"bare_single":sum.bare_single*5.,"bare_finite":sum.bare_finite.unwrap()*5.,"uv_single":sum.uv_renormalized_single*5.,"uv_finite":sum.uv_renormalized_finite.unwrap()*5.,"hard_finite":sum.hard_finite*5.});
        let alternate = if name == "authors" {
            None
        } else {
            Some(independent_hard(
                &name,
                "sum",
                &born,
                &madloop,
                &light_ref,
                &closed_classes,
                &comm_ref,
            )?)
        };
        let difference = alternate
            .map(|w| {
                assert_close(
                    w,
                    sum.hard_finite,
                    born.spin_colour_sum,
                    "full independent hard reconstruction",
                )
            })
            .transpose()?;
        report.push(json!({"point":name,"momenta_GeV":point.momenta(),"mt_GeV":point.top_mass(),"mh_GeV":point.higgs_mass(),"mu_squared_GeV2":mu,
            "s_over_mt_squared":at.coordinates[0].to_f64(),"born":born.spin_colour_sum,"per_light":two.spin_colour_sum,"physical_five":physical,
            "per_light_scalar_bounds":two.spin_sum_scalar_error,"CDR_scalar_bounds_before_extra_commutator":two.cdr_scalar_error(0.)?,"one_loop_CDR_minus_HV_external_spin_ingredients":two.evanescent,"CDR_per_light":cdr_projection(&name,point.top_mass(),&two)?,"helicities":two.helicities,"all_finite_evaluation_seconds":seconds,
            "maximum_signed_MadLoop_difference":maximum,"maximum_ordered_UV_identity_difference":worst_uv,"maximum_ordered_IR_identity_difference":worst_ir,
            "independent_hard_from_MadLoop_cut_bubble_and_projected_closed_H":alternate,"independent_hard_difference":difference,"maximum_fixed_helicity_hard_reference_difference":maximum_hard_reference,
            "independent_same_scale_5F_residue_checks":direct_uv_checks,"finite_only_five_flavour_checks":finite_only_checks,"alternate_renormalization_scale":physical_scale_check}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"scope":"complete n_l n_h gg contribution through finite from all 50 parents, including both colour structures and the signed complex phase",
        "normalization":"g_s=|Htt|=1, T_F=1/2, 2<Born|M2>, unaveraged over spin and colour, (16π²)^−2 included. Per-light multiplies n_l=n_h=1. Physical five has n_l=5,n_h=1.",
        "scheme":"HV helicities in the bare and top-decoupled five-flavour UV results. The minimal infrared-subtracted spin sum is finite and agrees with its CDR ε⁰ projection. All mixed poles above the simple are zero.",
        "kinematics":"The Born, all 50 native diagrams and complete scalar source share the same exact endpoint for every event. The evaluation uses μ=m_t throughout.",
        "parents":graph_manifest,"preparation_seconds":setup,"ordered_uv_and_ir_checks":count,"signed_full_MadLoop_heavy_and_residue_checks":full_madloop,"worst_MadLoop_difference_over_born":ratio,
        "scalar_sources":["benchmarks/oracle/ordered_scalar_bank.csv","benchmarks/oracle/ordered_scalar_errors.csv","benchmarks/oracle/ordered_elementary_positive.csv","benchmarks/closed-higgs-positive-masters.csv"],
        "published_single_pole":published_pole()?,"separate_native_published_point":"two_loop_mixed_gg --chen1","points":report})
        )?
    );
    // An optional second output keeps the independently checked published
    // point separate from the six already verified and flushed events.
    if let Some(path) = std::env::args_os().nth(2) {
        use std::io::Write;
        std::io::stdout().flush()?;
        let chen = super::chen::run(&p, &parents, &keys)?;
        std::fs::write(path, serde_json::to_vec_pretty(&chen)?)?;
    }
    Ok(())
}
