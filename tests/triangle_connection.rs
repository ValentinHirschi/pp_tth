//! Independent finite-dimension check of both complete physical triangle DEs.
//! Differentiate the Feynman parameter integrals before numerical integration.
use serde::Deserialize;

#[derive(Deserialize)]
struct Map {
    coefficients: Vec<Weight>,
}
#[derive(Deserialize)]
struct Weight {
    label: String,
    numerator: Vec<Term>,
    denominator: Vec<Term>,
}
#[derive(Deserialize)]
struct Term {
    coefficient: String,
    powers: [i32; 3],
}

fn polynomial(terms: &[Term], point: [f64; 3]) -> f64 {
    terms
        .iter()
        .map(|term| {
            let c = term.coefficient.parse::<rug::Rational>().unwrap().to_f64();
            point
                .iter()
                .zip(term.powers)
                .fold(c, |v, (x, q)| v * x.powi(q))
        })
        .sum()
}

// Composite Gauss–Legendre quadrature with the exact degree-seven, four-node
// rule repeated on 256 equal subintervals of the [0,1] Feynman simplex.
fn rule() -> Vec<(f64, f64)> {
    let inner = (6. / 5.0_f64).sqrt();
    let nodes = [
        ((3. - 2. * inner) / 7.).sqrt(),
        ((3. + 2. * inner) / 7.).sqrt(),
    ];
    let weights = [(18. + 30.0_f64.sqrt()) / 36., (18. - 30.0_f64.sqrt()) / 36.];
    let mut out = Vec::new();
    const PANELS: usize = 256;
    let span = 2.0 * PANELS as f64;
    for j in 0..PANELS {
        for (node, weight) in nodes.into_iter().zip(weights) {
            for sign in [-1., 1.] {
                out.push(((2. * j as f64 + 1. + sign * node) / span, weight / span));
            }
        }
    }
    out
}

fn check_point(map: &Map, a: f64, b: f64, eps: f64) {
    let h = 1_562_500. / 3_003_289.;
    let gamma = rug::Float::with_val(150, eps).gamma().to_f64();
    let rule = rule();
    let mut m = [0.; 5];
    let mut gradient = [[0.; 5]; 2];
    for &(y, wy) in &rule {
        // x1=r(1−z), x2=r z, x0=1−r. r=y^8 suppresses the endpoint r^(−ε).
        let r = y.powi(8);
        let dr = wy * 8. * y.powi(7);
        for &(z, wz) in &rule {
            let g = 1. - (1. - r) * ((1. - z) * a + z * b) - h * r * z * (1. - z);
            let scalar = -eps * gamma * dr * wz * r.powf(-eps) * g.powf(-1. - eps);
            m[0] += scalar;
            let derivative = scalar * (1. + eps) * (1. - r) / g;
            gradient[0][0] += derivative * (1. - z);
            gradient[1][0] += derivative * z;
        }
        for (axis, s) in [a, b].into_iter().enumerate() {
            let f = r * (1. - s * (1. - r));
            let bubble = gamma * dr * f.powf(-eps);
            m[axis + 1] += bubble;
            gradient[axis][axis + 1] += bubble * eps * r * (1. - r) / f;
        }
        m[3] += gamma * wy * (1. - h * y * (1. - y)).powf(-eps);
    }
    m[4] = gamma / (1. - eps);
    let labels = ["111", "110", "101", "011", "010"];
    for (axis, x) in ["a", "b"].iter().enumerate() {
        for (i, row) in labels.iter().enumerate() {
            let rhs: f64 = labels
                .iter()
                .zip(m)
                .map(|(col, value)| {
                    let label = format!("d{row}_d{x}_from_{col}");
                    let w = map
                        .coefficients
                        .iter()
                        .find(|weight| weight.label == label)
                        .unwrap();
                    let args = [4. - 2. * eps, a, b];
                    value * polynomial(&w.numerator, args) / polynomial(&w.denominator, args)
                })
                .sum();
            let delta = (gradient[axis][i] - rhs).abs();
            assert!(
                delta < 2e-11,
                "a={a}, b={b}, ε={eps}, d{row}/d{x}: {delta:e}"
            );
        }
    }
}

#[test]
fn fitted_triangle_matrices_obey_parameter_derivatives() {
    let map: Map = serde_json::from_str(include_str!(
        "../reduction/fixtures/triangle-de-reconstruction.json"
    ))
    .unwrap();
    for (a, b, eps) in [
        (-1.37, -1.84, 0.13),
        (-2.9, -1.11, 0.21),
        (-0.74, -1.53, 0.07),
    ] {
        check_point(&map, a, b, eps);
    }
}
