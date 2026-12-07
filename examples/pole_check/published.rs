use pp_tth::{
    amplitude::{C64, QqBorn},
    families::Channel,
    kinematics::{Orientation, PhaseSpacePoint},
    renormalization::{
        TopCoupling, VirtualProjector, born_and_poles, closed_top_counterterm, gluon_publication,
        madloop_to_msbar,
    },
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{array, collections::BTreeMap, f64::consts::PI};

const QUARK_POINTS: &str = include_str!("../../benchmarks/oracle/published.csv");
const QUARK_TARGETS: &str = include_str!("../../benchmarks/renormalization/agarwal-one-loop.csv");
const FULL_ORACLE: &str = include_str!("../../benchmarks/oracle/literature_madloop.csv");
const TOP_ORACLE: &str = include_str!("../../benchmarks/oracle/qq_heavy.csv");

type Row = BTreeMap<&'static str, &'static str>;
fn rows(table: &'static str) -> impl Iterator<Item = Row> {
    let mut ls = table.lines();
    let head: Vec<_> = ls
        .next()
        .expect("header in embedded CSV")
        .split(',')
        .collect();
    ls.map(move |line| head.iter().copied().zip(line.split(',')).collect())
}
fn number(s: &str) -> f64 {
    if s.contains('/') {
        s.parse::<rug::Rational>()
            .expect("rational coefficient")
            .to_f64()
    } else {
        s.parse().expect("numeric coefficient")
    }
}
fn measured(
    table: &'static str,
    channel: &str,
    point: &str,
    prefix: &str,
) -> Result<([C64; 3], [C64; 3]), String> {
    let row = rows(table)
        .find(|r| {
            r.get("channel").is_none_or(|c| *c == channel)
                && r["point"] == point
                && r["helicity"] == "sum"
        })
        .ok_or_else(|| format!("missing {channel} reference at {point}"))?;
    let get = |stage| {
        ["m2", "m1", "0"].map(|k| {
            let value = |part| number(row[format!("{prefix}_{stage}_{part}_eps_{k}").as_str()]);
            C64::new(value("re"), value("im"))
        })
    };
    Ok((get("bare"), get("ren")))
}
fn check(name: &str, value: f64, target: f64, tolerance: f64) -> Result<(), String> {
    if (value - target).abs() <= tolerance {
        Ok(())
    } else {
        Err(format!(
            "{name}: {value:.16e}, expected {target:.16e} ± {tolerance:e}"
        ))
    }
}
fn cm_point(mt: f64, [s12, s13, s14, s23, s24, s34]: [f64; 6]) -> Result<PhaseSpacePoint, String> {
    let mh = (s12 + s13 + s14 + s23 + s24 + s34 - 4. * mt.powi(2)).sqrt();
    let coords = [s12, s13, s14, s23, s24].map(|s| s / mt.powi(2));
    PhaseSpacePoint::from_invariants(coords, mt, mh, Orientation::Negative)
        .map_err(|e| e.to_string())
}

fn quark_point(row: &Row) -> Result<PhaseSpacePoint, String> {
    let value = |k| number(row[k]);
    let s = value("x12");
    let (x23, x14, x45, x35) = (value("x23"), value("x14"), value("x45"), value("x35"));
    cm_point(
        1.,
        [
            s,
            1. - s + x45 - x23,
            1. + x14,
            1. + x23,
            1. - s + x35 - x14,
            12. / 23. + s - x35 - x45,
        ],
    )
}

#[derive(Deserialize)]
struct Ancillary {
    #[serde(rename = "TTHAmplitudeTreeTree_GeV_minus2")]
    tree_reference: f64,
    #[serde(rename = "TTHUVCounter_bare_minus_ren_GeV_minus2")]
    counter_reference: [f64; 5],
}

#[derive(Deserialize)]
struct Buccioni {
    #[serde(rename = "mt_GeV")]
    mt: f64,
    #[serde(rename = "mu_GeV")]
    mu: f64,
    #[serde(rename = "s12_s13_s14_s23_s24_s34_GeV2")]
    sij: [String; 6],
    #[serde(rename = "renormalized_real_interference_GeV_minus2")]
    target: [f64; 5],
    #[serde(flatten)]
    ancillary: Ancillary,
    second_gluon_point: Ancillary,
    yt: String,
    alpha_s: String,
    benchmark_options: String,
}

fn compare_ancillary(
    p: &pp_tth::renormalization::PoleInterference,
    reference: &Ancillary,
    scale: f64,
    alpha_s: f64,
    mu_squared: f64,
    mt: f64,
) -> Result<Value, String> {
    let tree = p.born * scale / (4. * PI * alpha_s);
    // TTHAmplitudeTreeTree returns twice the physical colour- and spin-averaged Born.
    check(
        "authors' TTHAmplitudeTreeTree",
        2. * tree,
        reference.tree_reference,
        3e-13 * reference.tree_reference,
    )?;
    // The public tutorial subtracts TTHUVCounter from the bare loop.
    let counter =
        gluon_publication(p.uv_counterterm, p.born, 5, mu_squared, mt)?.map(|v| -v.re * scale);
    for (a, b) in counter.iter().zip(reference.counter_reference) {
        check(
            "authors' TTHUVCounter through epsilon squared",
            *a,
            b,
            3e-13 * reference.tree_reference,
        )?;
    }
    Ok(
        json!({"native_physical_born":tree,"authors_TTHAmplitudeTreeTree":reference.tree_reference,
        "native_bare_minus_ren_counterterm":counter,"authors_TTHUVCounter":reference.counter_reference}),
    )
}

pub fn gluon() -> Result<Value, String> {
    let g: Buccioni = serde_json::from_str(include_str!(
        "../../benchmarks/renormalization/buccioni-one-loop.json"
    ))
    .map_err(|e| e.to_string())?;
    let point = cm_point(g.mt, g.sij.each_ref().map(|s| number(s)))?;
    let p = born_and_poles(Channel::Gg, &point, g.mu.powi(2), 5)?.sum;
    let scale = (4. * PI * number(&g.alpha_s)).powi(3) * number(&g.yt).powi(2) / 256.;
    let native = p.ir_poles.map(|c| c.re * scale);
    let (_, mg) = measured(FULL_ORACLE, "gg", "buccioni", "full")?;
    let [d, s, f] = madloop_to_msbar(mg);
    // Only these first three coefficients are available from MadLoop.
    let converted = gluon_publication(
        [d, s, f, C64::default(), C64::default()],
        p.born,
        5,
        g.mu.powi(2),
        point.top_mass(),
    )?;
    let madloop: [f64; 3] = array::from_fn(|k| converted[k].re * scale);
    let ancillary = compare_ancillary(
        &p,
        &g.ancillary,
        scale,
        number(&g.alpha_s),
        g.mu.powi(2),
        point.top_mass(),
    )?;
    let alternate = quark_point(
        &rows(QUARK_POINTS)
            .find(|r| r["point"] == "paper1")
            .ok_or("missing second ancillary point")?,
    )?;
    let alternate_poles = born_and_poles(Channel::Gg, &alternate, 1., 5)?.sum;
    let alternate_ancillary = compare_ancillary(
        &alternate_poles,
        &g.second_gluon_point,
        scale,
        number(&g.alpha_s),
        1.,
        alternate.top_mass(),
    )?;
    let tolerance = [5.01e-16, 5.01e-15, 5.01e-16];
    for k in 0..3 {
        check(
            "Buccioni Eq. (8.2), normalized MadLoop",
            madloop[k],
            g.target[k],
            tolerance[k],
        )?;
        if k < 2 {
            check(
                "Buccioni Eq. (8.2), calculated pole",
                native[k],
                g.target[k],
                tolerance[k],
            )?;
        }
    }
    Ok(
        json!({"source":"https://arxiv.org/abs/2312.10015","benchmark_options":g.benchmark_options,
        "yt":g.yt,"alpha_s":g.alpha_s,"mt_GeV":g.mt,"mu_GeV":g.mu,
        "native_real_poles":native,"independent_madloop_through_finite":madloop,
        "ancillary_Eq8_1":ancillary,"ancillary_gg_at_agarwal_point1":alternate_ancillary,
        "published_orders_minus2_through_plus2":g.target}),
    )
}

#[derive(Default)]
struct Target {
    bare: [f64; 4],
    ren: f64,
    bare_error: f64,
    ren_error: f64,
}

fn combined_quark(point: &str) -> Result<Target, String> {
    let mut sum = Target::default();
    let mut count = 0;
    for r in rows(QUARK_TARGETS).filter(|r| r["point"] == point) {
        let w = match r["component"] {
            "light" => 2.5,
            "heavy" => 0.5,
            "CF" => 4. / 3.,
            "CA" => 3.,
            "d33" => 5. / 12.,
            key => return Err(format!("unknown paper colour component {key}")),
        };
        for (k, name) in ["bare_eps_m2", "bare_eps_m1", "bare_eps_0", "bare_eps_1"]
            .into_iter()
            .enumerate()
        {
            sum.bare[k] += w * number(r[name]);
        }
        sum.ren += w * number(r["ren_eps_0"]);
        sum.bare_error += w * number(r["bare_eps_0_abs_uncertainty"]);
        sum.ren_error += w * number(r["ren_eps_0_abs_uncertainty"]);
        count += 1;
    }
    if count != 5 {
        return Err(format!(
            "expected five colour/flavour structures at {point}"
        ));
    }
    Ok(sum)
}

fn raw_bare(v: [C64; 3], l: f64) -> [C64; 3] {
    [v[0], v[1] + v[0] * l, v[2] + v[1] * l + v[0] * (l * l / 2.)]
}

pub fn quark() -> Result<Value, String> {
    let mut checks = Vec::new();
    for row in rows(QUARK_POINTS) {
        let name = row["point"];
        let value = |k| number(row[k]);
        let point = quark_point(&row)?;
        let mu2 = value("x12") / 4.;
        let b = QqBorn::from_point(&point)?;
        let p = born_and_poles(Channel::Qqbar, &point, mu2, 5)?.sum;
        let project = VirtualProjector::new(&point, mu2, 5, TopCoupling::Decoupled)?;
        let (mg_bare, mg_ren) = measured(FULL_ORACLE, "qqbar", name, "full")?;
        let hv_ren = madloop_to_msbar(mg_ren);
        let cdr_ren = project
            .infrared
            .qqbar_hv_to_cdr(hv_ren, b.cdr_spin_colour_sum_eps);
        let hard = project.infrared.qqbar_cdr_hard(cdr_ren, &b);
        let cdr_bare = project.qqbar_bare_hv_to_cdr(madloop_to_msbar(mg_bare), &b);
        // Sε (m²/μ²)^ε restores the raw, scale-free bare amplitudes of Table 2.
        let l = (4. * PI).ln() - 0.577_215_664_901_532_9 - mu2.ln();
        let factor = 2. * PI * PI;
        let bare = raw_bare(cdr_bare, l).map(|x| x.re * factor);
        let unit_poles = [
            p.ir_poles[0] - p.uv_counterterm[0],
            p.ir_poles[1] - p.uv_counterterm[1],
            C64::default(),
        ];
        let native_poles = raw_bare(project.qqbar_bare_hv_to_cdr(unit_poles, &b), l);
        let target = combined_quark(name)?;
        for k in 0..2 {
            check(
                "native full CDR bare pole",
                factor * native_poles[k].re,
                target.bare[k],
                4e-10,
            )?;
            check(
                "converted MadLoop CDR bare pole",
                bare[k],
                target.bare[k],
                4e-10,
            )?;
            check(
                "CDR hard pole residual",
                hard[k].norm_squared().sqrt(),
                0.,
                2e-10,
            )?;
        }
        check(
            "full bare finite CDR",
            bare[2],
            target.bare[2],
            target.bare_error + 2e-9,
        )?;
        check(
            "full UV-renormalized finite CDR",
            cdr_ren[2].re * factor,
            target.ren,
            target.ren_error + 2e-9,
        )?;
        check(
            "HV/CDR subtracted hard finite",
            (hard[2] - hv_ren[2]).norm_squared().sqrt(),
            0.,
            2e-10,
        )?;

        // There are no renormalized poles proportional to n_h in qqbar at
        // one loop. The bare heavy pole multiplies the D-dimensional tree.
        let (heavy_bare, heavy_ren) = measured(TOP_ORACLE, "qqbar", name, "heavy")?;
        let ct = closed_top_counterterm(Channel::Qqbar, 1., mu2, TopCoupling::Decoupled)?;
        for k in 0..3 {
            check(
                "isolated heavy decoupling counterterm",
                (heavy_ren[k] - heavy_bare[k] - C64::new(2. * b.spin_colour_sum * ct[k], 0.))
                    .norm_squared()
                    .sqrt(),
                0.,
                2e-10,
            )?;
        }
        let mut hb = madloop_to_msbar(heavy_bare);
        hb[2].re -= 2. * ct[1] * b.cdr_spin_colour_sum_eps;
        let heavy = raw_bare(hb, l).map(|x| x.re * factor / 0.5);
        let heavy_finite = madloop_to_msbar(heavy_ren)[2].re * factor / 0.5;
        check("bare heavy CDR pole", heavy[1], value("B_h_m1"), 6e-10)?;
        check("bare heavy CDR finite", heavy[2], value("B_h_0"), 6e-10)?;
        check(
            "renormalized heavy CDR finite",
            heavy_finite,
            value("ren_B_h_0"),
            6e-10,
        )?;
        checks.push(json!({"point":name,"native_bare_cdr_poles":[factor*native_poles[0].re,factor*native_poles[1].re],
          "madloop_bare_cdr_through_finite":bare,"published_bare_cdr_orders_minus2_through_plus1":target.bare,
          "madloop_ren_cdr_finite":cdr_ren[2].re*factor,"published_ren_cdr_finite":target.ren,
          "madloop_msbar_hard_real":hard[2].re*factor,"madloop_msbar_hard_imaginary":hard[2].im*factor,
          "isolated_heavy_madloop_bare_cdr_through_finite":heavy,"isolated_heavy_madloop_ren_cdr_finite":heavy_finite}));
    }
    if checks.len() != 3 {
        return Err("expected three quark paper points".into());
    }
    Ok(json!({"source":"https://arxiv.org/abs/2402.03301","tables":[1,2],"points":checks}))
}
