use pp_tth::{
    amplitude::QqBorn, families::Channel, kinematics::PhaseSpacePoint,
    renormalization::born_and_poles,
};
use serde_json::{Value, json};
use std::f64::consts::PI;

// A centre-of-mass representative of the six all-incoming Mandelstams.
fn cm_point(mt: f64, [s12, s13, s14, s23, s24, s34]: [f64; 6]) -> Result<PhaseSpacePoint, String> {
    let mh = (s12 + s13 + s14 + s23 + s24 + s34 - 4. * mt.powi(2)).sqrt();
    let e = s12.sqrt() / 2.;
    let longitudinal = |a: f64, b: f64| ((2. * mt.powi(2) - a - b) / (4. * e), (a - b) / (4. * e));
    let (et, zt) = longitudinal(s13, s23);
    let (eu, zu) = longitudinal(s14, s24);
    let xt = (et * et - zt * zt - mt * mt).sqrt();
    let xu = (et * eu - zt * zu - (s34 / 2. - mt * mt)) / xt;
    let yu = (eu * eu - zu * zu - xu * xu - mt * mt).sqrt();
    PhaseSpacePoint::new(
        [
            [e, 0., 0., e],
            [e, 0., 0., -e],
            [et, xt, 0., zt],
            [eu, xu, yu, zu],
            [2. * e - et - eu, -xt - xu, -yu, -zt - zu],
        ],
        mt,
        mh,
    )
    .map_err(|e| e.to_string())
}

// Buccioni et al., arXiv:2312.10015, Eqs. (8.1) and (8.2). Reconstruct a
// physical representative of the rational invariants with pt in the xz plane.
pub fn gluon() -> Result<Value, String> {
    let mt: f64 = 175.;
    let s12: f64 = 1_000_000.;
    let s13 = -15_393_705_013. / 47_152.;
    let s14 = -39_849_685_741. / 932_940.;
    let s23 = -21_485_226_445. / 77_264.;
    let s24 = -48_342_263_815. / 112_029.;
    let s34 = 83_218_910_153. / 383_674.;
    let point = cm_point(mt, [s12, s13, s14, s23, s24, s34])?;
    let result = born_and_poles(Channel::Gg, &point, mt * mt, 5)?;
    // The published sum is averaged over initial colour and helicity. The
    // native virtual already contains 1/(16π²) at unit gs and Htt.
    // The text rounds yt to 0.6914. The authors' tutorial.wl specifies
    // 82979727/120018599 and αs=59/500 for this numerical comparison.
    let yt: f64 = 82_979_727. / 120_018_599.;
    let scale = (4. * PI * (59./500.)).powi(3) * yt.powi(2) / 256.;
    let native = result.sum.ir_poles.map(|c| c.re * scale);
    let published = [-0.75348873e-7, 1.3691456e-7];
    // Half an ULP of each last printed decimal, rounded upwards for binary64.
    if (native[0] - published[0]).abs() > 5.01e-16 || (native[1] - published[1]).abs() > 5.01e-15 {
        return Err(format!(
            "published Eq. (8.2) poles differ: {native:?}, reference {published:?}"
        ));
    }
    Ok(
        json!({"source":"https://arxiv.org/abs/2312.10015","equations":["8.1","8.2"],
        "benchmark_options":"https://github.com/Philipp-Alexander-Kreer/TTH/blob/13118efec74c5bfc81fba7c3df6194fea185f748/tutorial.wl",
        "yt":"82979727/120018599","alpha_s":"59/500","mt_GeV":mt,"mu_GeV":mt,
        "native_real_poles":native,"published_real_poles":published}),
    )
}

/// Agarwal et al., Table 2. Undo UV renormalization, restore the bare loop
/// measure, and include the O(ε) CDR Born projector multiplying the double
/// pole. The listed colour components use αs/(2π), Re⟨M0|M1⟩, and divide
/// by C_F N_c T_F. Here d33/(C_F N_c T_F)=5/12 for SU(3).
pub fn quark() -> Result<Value, String> {
    let table = include_str!("../../benchmarks/oracle/published.csv");
    let mut lines = table.lines();
    let columns: Vec<_> = lines.next().unwrap().split(',').collect();
    let cf = 4. / 3.;
    let gamma = 0.577_215_664_901_532_9;
    let zeta = 12. / 23.;
    // Table 2 columns B_CF[-2], B_CF[-1], B_CA[-1], B_d33[-1].
    let colour_coefficients = [
        [
            -6.035834626752,
            47.50645250594,
            6.38676000270,
            12.49071290385,
        ],
        [
            -5.245314383988,
            36.76901095667,
            6.29876756710,
            -2.49052049845,
        ],
        [
            -4.787293854651,
            28.96795514643,
            5.90321310713,
            -4.40305429926,
        ],
    ];
    let mut checks = Vec::new();
    for (line, c) in lines.zip(colour_coefficients) {
        let row: Vec<_> = line.split(',').collect();
        let value = |name| -> Result<f64, String> {
            let text = row[columns.iter().position(|x| *x == name).unwrap()];
            if text.contains('/') {
                return text
                    .parse::<rug::Rational>()
                    .map(|v| v.to_f64())
                    .map_err(|e| e.to_string());
            }
            text.parse::<f64>().map_err(|e| e.to_string())
        };
        let s = value("x12")?;
        let x23 = value("x23")?;
        let x14 = value("x14")?;
        let x45 = value("x45")?;
        let x35 = value("x35")?;
        let invariants = [
            s,
            1. - s + x45 - x23,
            1. + x14,
            1. + x23,
            1. - s + x35 - x14,
            zeta + s - x35 - x45,
        ];
        let point = cm_point(1., invariants)?;
        let mu2 = s / 4.;
        let p = born_and_poles(Channel::Qqbar, &point, mu2, 5)?.sum;
        let cdr_born_eps = QqBorn::from_point(&point)?.cdr_spin_colour_sum_eps;
        let double = p.ir_poles[0].re - p.uv_counterterm[0].re;
        let single =
            p.ir_poles[1].re - p.uv_counterterm[1].re - 4. * cf * cdr_born_eps / (16. * PI * PI)
                + double * ((4. * PI).ln() - gamma - mu2.ln());
        let native = [double * 2. * PI * PI, single * 2. * PI * PI];
        // The heavy and each of the five light quarks give equal bare poles.
        let target = [
            cf * c[0],
            6. * 0.5 * value("B_l_m1")? + cf * c[1] + 3. * c[2] + 5. / 12. * c[3],
        ];
        if native
            .iter()
            .zip(&target)
            .any(|(n, r)| (n - r).abs() > 4e-10)
        {
            return Err(format!(
                "published quark CDR bare poles at {}: {native:?}, reference {target:?}",
                row[0]
            ));
        }
        checks.push(json!({"point":row[0], "native_bare_cdr_poles":native, "published_bare_cdr_poles":target}));
    }
    if checks.len() != 3 {
        return Err("expected three quark paper points".into());
    }
    Ok(json!({"source":"https://arxiv.org/abs/2402.03301","table":2,"points":checks}))
}
