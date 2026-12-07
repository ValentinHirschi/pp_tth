//! The closed-light bubble dressing of the massless incoming current.
#[allow(dead_code)]
#[path = "support/amplitude_points.rs"]
mod controls;
use controls::{Result, events};
use pp_tth::{
    amplitude::{C64, QqBorn, colour_generator},
    two_loop::{
        bubble_insertion::dressed_gluon,
        incoming_quark_vertex::{POWERS, VertexColour, evaluate, stripped},
    },
};
use serde_json::{Value, json};
use std::{array, f64::consts::PI, time::Instant};

// Independent published spacelike α_s/(2π) coefficients, translated to
// α_s/(4π), per C_F at one loop and per C_F T_F n_l at two loops.
// Gehrmann, Huber & Maitre, hep-ph/0507061v3, Eqs. (15) and (17).
fn published() -> ([f64; 6], [f64; 6]) {
    let z3 = 1.202_056_903_159_594_2;
    let z5 = 1.036_927_755_143_37;
    let p2 = PI * PI;
    let p4 = p2 * p2;
    let one = [
        -0.5,
        -0.75,
        -2. + p2 / 24.,
        -4. + p2 / 16. + 7. * z3 / 6.,
        -8. + p2 / 6. + 7. * z3 / 4. + 47. * p4 / 2880.,
        -16. - 7. * p2 * z3 / 72. + 14. * z3 / 3. + 31. * z5 / 10. + p2 / 3. + 47. * p4 / 1920.,
    ]
    .map(|v| v * 4.);
    let ren = [
        -1. / 8.,
        -1. / 18.,
        65. / 432. + p2 / 48.,
        4085. / 2592. + 23. * p2 / 432. + z3 / 36.,
        108653. / 15552. - 119. * z3 / 108. + 497. * p2 / 2592. + p4 / 1440.,
        2379989. / 93312. - 5. * p2 * z3 / 54. - 3581. * z3 / 648. - 59. * z5 / 60.
            + 9269. * p2 / 15552.
            - 145. * p4 / 10368.,
    ]
    .map(|v| v * 16.);
    (one, ren)
}
fn close(z: C64, w: C64) -> Result<f64> {
    let r = (z - w).norm_squared().sqrt();
    let rel = r / (1. + w.norm_squared().sqrt());
    if !rel.is_finite() || rel > 3e-12 {
        return Err(format!("incoming vector-current mismatch {z:?} vs {w:?}").into());
    }
    Ok(rel)
}
fn colour() -> Result<f64> {
    let mut worst = 0.0_f64;
    for a in 0..8 {
        for i in 0..3 {
            for j in 0..3 {
                let mut v = C64::default();
                for b in 0..8 {
                    for k in 0..3 {
                        for l in 0..3 {
                            v += colour_generator(b, i, k)
                                * colour_generator(a, k, l)
                                * colour_generator(b, l, j);
                        }
                    }
                }
                worst = worst.max(close(v, colour_generator(a, i, j) * (-1. / 6.))?);
            }
        }
    }
    Ok(worst)
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a[0] * b[0] - a[1..].iter().zip(&b[1..]).map(|(x, y)| x * y).sum::<f64>()
}
// Clifford anticommutation recurrence, in the requested Minkowski dimension.
fn tr(g: &[&[f64]]) -> f64 {
    if g.is_empty() {
        return 4.;
    }
    (1..g.len())
        .map(|j| {
            let rest = g[1..j]
                .iter()
                .chain(&g[j + 1..])
                .copied()
                .collect::<Vec<_>>();
            (if j % 2 == 1 { 1. } else { -1. }) * dot(g[0], g[j]) * tr(&rest)
        })
        .sum()
}
fn traces() -> Result<f64> {
    let mut worst = 0.0_f64;
    for dim in [4usize, 6, 8] {
        let d = dim as f64;
        let basis = (0..dim)
            .map(|j| (0..dim).map(|i| f64::from(i == j)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let metric = |i: usize| if i == 0 { 1. } else { -1. };
        let (mut p1, mut p2) = (vec![0.; dim], vec![0.; dim]);
        p1[0] = 2.;
        p1[dim - 1] = 2.;
        p2[0] = 3.;
        p2[dim - 1] = -3.;
        let k = (0..dim)
            .map(|i| ((2 * i + 3) as f64).sin())
            .collect::<Vec<_>>();
        let x = p1.iter().zip(&k).map(|(p, k)| p - k).collect::<Vec<_>>();
        let y = p2.iter().zip(&k).map(|(p, k)| -p - k).collect::<Vec<_>>();
        let (a, b, c, s) = (dot(&k, &k), dot(&x, &x), dot(&y, &y), 2. * dot(&p1, &p2));
        let (mut born, mut g, mut kk) = (0., 0., 0.);
        for (m, mu) in basis.iter().enumerate() {
            born += metric(m) * tr(&[&p1, mu, &p2, mu]);
            kk += metric(m) * tr(&[&p1, &k, &x, mu, &y, &k, &p2, mu]);
            for (i, al) in basis.iter().enumerate() {
                g += metric(m) * metric(i) * tr(&[&p1, al, &x, mu, &y, al, &p2, mu]);
            }
        }
        let metric_poly = ((d - 4.) * ((a - c) * (b - a) + s * (b + c - s))
            + (d - 8.) * (s + a - b) * (s + a - c))
            / (2. * s);
        worst = worst.max(close(C64::new(g / born, 0.), C64::new(metric_poly, 0.))?);
        worst = worst.max(close(C64::new(kk / born, 0.), C64::new(b * c, 0.))?);
    }
    Ok(worst)
}

// All-D comparison without a Laurent expansion. On the left the existing
// general transverse-bubble kernel feeds three fractional triangles. On
// the right are the publication's distinct scalar master A4, Eq. (4),
// and its IBP coefficient, Eq. (10). The two current factors in A4's
// convention and T_F=1/2 give the factor four.
fn fixed(e: f64) -> Result<Value> {
    let gamma = |x: f64| rug::Float::with_val(140, x).gamma().to_f64();
    let d = 4. - 2. * e;
    let inserted = dressed_gluon(e, -1., 1)?.metric.re * (-2.);
    let outer =
        |j: f64| gamma(1. + 2. * e - j) * gamma(j - 2. * e).powi(2) / gamma(1. + j - 3. * e);
    let raw = inserted * (-2. * outer(0.) + (d - 8.) * outer(1.) - 2. * outer(2.));
    let c = (3. * d.powi(3) - 31. * d * d + 110. * d - 128.) * (d - 2.)
        / (2. * (d - 1.) * (d - 4.) * (3. * d - 8.));
    let a4 = -gamma(1. - 2. * e) * gamma(1. + e) * gamma(1. - e).powi(2) * gamma(1. + 2. * e)
        / (2. * (1. - 2. * e) * e * e * gamma(2. - 3. * e));
    let paper = 4. * c * a4;
    let relative = close(C64::new(raw, 0.), C64::new(paper, 0.))?;
    Ok(
        json!({"epsilon":e,"fractional_triangle_with_dressed_gluon":raw,"published_A4":paper,"scaled_residual":relative}),
    )
}
fn main() -> Result<()> {
    let colour_residual = colour()?;
    let trace_residual = traces()?;
    let finite_d = [-0.17, -0.08, 0.031, 0.09, 0.14]
        .into_iter()
        .map(fixed)
        .collect::<Result<Vec<_>>>()?;
    let (one, paper_ren) = published();
    let paper_bare: [f64; 6] = array::from_fn(|n| paper_ren[n] - 4. * one[n] / 3.);
    let (eu_bare, eu_sub) = stripped(-1., 1.)?;
    for n in 0..6 {
        close(eu_bare[n + 1], C64::new(paper_bare[n], 0.))?;
        close(eu_sub[n + 1], C64::new(paper_ren[n], 0.))?;
    }
    let mut results = Vec::new();
    let mut maximum = 0.0_f64;
    for e in events()? {
        let b = QqBorn::from_point(&e.point)?;
        let start = Instant::now();
        let octet = evaluate(&b, e.mu_squared, 1, VertexColour::PhysicalOctet)?;
        let time = start.elapsed().as_secs_f64();
        let five = evaluate(&b, e.mu_squared, 5, VertexColour::PhysicalOctet)?;
        let abelian = evaluate(&b, e.mu_squared, 1, VertexColour::AbelianComponent)?;
        let (raw, sub) = stripped(b.s_hat, e.mu_squared)?;
        let l = C64::new((e.mu_squared / b.s_hat).ln(), PI);
        let exp = |factor: f64| {
            let mut x = [C64::new(1., 0.); 6];
            for n in 1..6 {
                x[n] = x[n - 1] * l * factor / n as f64;
            }
            x
        };
        let (x1, x2) = (exp(1.), exp(2.));
        for n in 0..6 {
            let want = (0..=n).fold(C64::default(), |v, k| v + x2[k] * paper_bare[n - k]);
            let ct = (0..=n).fold(C64::default(), |v, k| v + x1[k] * (4. * one[n - k] / 3.));
            maximum = maximum
                .max(close(raw[n + 1], want)?)
                .max(close(sub[n + 1], want + ct)?);
        }
        for i in 0..16 {
            for n in 0..7 {
                let o = &octet.helicities[i];
                let a = &abelian.helicities[i];
                let f = &five.helicities[i];
                close(a.bare_amplitude[n], o.bare_amplitude[n] * (-8.))?;
                close(
                    f.bubble_subtracted_interference[n],
                    o.bubble_subtracted_interference[n] * 5.,
                )?;
            }
        }
        results.push(json!({"point":e.name,"s_hat_GeV2":b.s_hat,"mu_squared_GeV2":e.mu_squared,"born":b.spin_colour_sum,
            "octet_bare_per_light":octet.bare_interference,"octet_bubble_subtracted_per_light":octet.bubble_subtracted_interference,
            "octet_bare_physical_five":five.bare_interference,"abelian_bare_per_light":abelian.bare_interference,"projection_seconds":time}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"scope":"single light-quark bubble in the gluon exchanged between incoming q,qbar, both Born Higgs attachments",
        "colour":"physical (C_F−C_A/2)T_F=−1/12, separately C_F T_F=2/3. Other C_A and C_F topologies are evaluated separately",
        "observable":"g_s=|Htt|=1, complex 2<Born|M2>, no averages; subtracted means the one-loop light-polarization UV counterterm alone",
        "published_source":"https://arxiv.org/abs/hep-ph/0507061, Eqs. (4), (10), (15), (17)",
        "generated_graph_match":"benchmarks/two-loop-current-graphs.json","fixed_D_controls":finite_d,"spacelike_stripped_bare":eu_bare,"spacelike_bubble_subtracted":eu_sub,"published_spacelike_subtracted":paper_ren,
        "largest_published_Laurent_scaled_difference":maximum,"metric_and_longitudinal_trace_residual_D4_D6_D8":trace_residual,
        "explicit_SU3_product_residual":colour_residual,"epsilon_powers":POWERS,"points":results})
        )?
    );
    Ok(())
}
