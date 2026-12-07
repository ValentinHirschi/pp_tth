//! Differentiate the Feynman-parameter representation independently of all IBP machinery.
use serde::Deserialize;
use serde_json::json;
use std::{error::Error, f64::consts::PI, fs};

#[derive(Deserialize)]
struct Term {
    coefficient: String,
    powers: [i32; 3],
}
#[derive(Deserialize)]
struct Entry {
    numerator: Vec<Term>,
    denominator: Vec<Term>,
}
#[derive(Deserialize)]
struct Map {
    coefficients: Vec<Entry>,
}

fn polynomial(terms: &[Term], x: [f64; 3]) -> Result<f64, Box<dyn Error>> {
    let mut sum = 0.;
    for t in terms {
        let (n, d) = t
            .coefficient
            .split_once('/')
            .unwrap_or((&t.coefficient, "1"));
        sum += n.parse::<f64>()? / d.parse::<f64>()?
            * x.into_iter()
                .zip(t.powers)
                .map(|(v, p)| v.powi(p))
                .product::<f64>();
    }
    Ok(sum)
}

/// Newton iteration on the Legendre polynomial. Return nodes and weights directly on [0,1].
fn gauss_legendre(order: usize) -> Vec<(f64, f64)> {
    (1..=order)
        .map(|i| {
            let mut x = (PI * (i as f64 - 0.25) / (order as f64 + 0.5)).cos();
            let derivative = loop {
                let (mut prev, mut cur) = (1., x);
                for k in 2..=order {
                    (prev, cur) = (
                        cur,
                        ((2 * k - 1) as f64 * x * cur - (k - 1) as f64 * prev) / k as f64,
                    );
                }
                let slope = order as f64 * (prev - x * cur) / (1. - x * x);
                let next = x - cur / slope;
                if (next - x).abs() < 1e-15 {
                    x = next;
                    break slope;
                }
                x = next;
            };
            ((1. + x) / 2., 1. / ((1. - x * x) * derivative * derivative))
        })
        .collect()
}

fn check(
    entries: &[Entry],
    nodes: &[(f64, f64)],
    point: [f64; 3],
    closed_top: bool,
) -> Result<serde_json::Value, Box<dyn Error>> {
    let [d, a, b] = point;
    let nu = d / 2.;
    let h = 1562500. / 3003289.;
    let mut masters = [0.; 5];
    let mut direct = [0.; 2];
    for &(z, wz) in nodes {
        let (y, wy) = if closed_top {
            (z, wz * z)
        } else {
            (z.powi(4), 4. * wz * z.powf(4. * nu - 5.))
        };
        for (j, t) in [a, b].into_iter().enumerate() {
            let (mass, weight) = if closed_top {
                (1. - z * (1. - z) * t, wz)
            } else {
                (1. - (1. - y) * t, wy)
            };
            masters[j + 1] += libm::tgamma(2. - nu) * weight * mass.powf(nu - 2.);
        }
        masters[3] += libm::tgamma(2. - nu) * wz * (1. - h * z * (1. - z)).powf(nu - 2.);
        for &(u, wu) in nodes {
            // x0=1-y, x1=yu, x2=y(1-u); factor F=yG only for the massless-origin family.
            let scale = if closed_top { y } else { 1. };
            let longitudinal = scale * (1. - y);
            let g = 1. - longitudinal * (a * u + b * (1. - u)) - h * scale * y * u * (1. - u);
            let measure = wy * wu * libm::tgamma(3. - nu);
            masters[0] -= measure * g.powf(nu - 3.);
            let derivative = measure * (nu - 3.) * g.powf(nu - 4.) * longitudinal;
            direct[0] += derivative * u;
            direct[1] += derivative * (1. - u);
        }
    }
    masters[4] = -libm::tgamma(1. - nu);
    let mut predicted = [0.; 2];
    for (i, pred) in predicted.iter_mut().enumerate() {
        for (j, master) in masters.iter().enumerate() {
            let e = &entries[i * 25 + j];
            *pred += master * polynomial(&e.numerator, point)? / polynomial(&e.denominator, point)?;
        }
    }
    let error = (direct[0] - predicted[0])
        .abs()
        .max((direct[1] - predicted[1]).abs());
    if error > 1e-11 || !error.is_finite() {
        return Err(format!("quadrature mismatch {error} at {point:?}").into());
    }
    Ok(
        json!({"d_a_b":point,"direct_integral_derivatives":direct,"connection_times_masters":predicted,"max_abs":error}),
    )
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args_os().skip(1).peekable();
    let closed_top = args.peek().is_some_and(|s| s == "--closed-top");
    if closed_top {
        args.next();
    }
    let input = args.next().ok_or(
        "expected optional --closed-top, fitted triangle DE input and optional report path",
    )?;
    let map: Map = serde_json::from_slice(&fs::read(input)?)?;
    if map.coefficients.len() != 50 {
        return Err("expected 2x5x5 derivative matrices".into());
    }
    let n = 64;
    let nodes = gauss_legendre(n);
    let mut results = Vec::new();
    for d in [2.5, 3.5] {
        for (a, b) in [(-7., -5.), (-2.5, -3.), (-3. / 7., -2.5)] {
            results.push(check(&map.coefficients, &nodes, [d, a, b], closed_top)?);
        }
    }
    let report = serde_json::to_string_pretty(
        &json!({"quadrature_order_per_axis":n,"origin_mass_squared":u8::from(closed_top),"checks":results}),
    )?;
    if let Some(output) = args.next() {
        fs::write(output, format!("{report}\n"))?;
    } else {
        println!("{report}");
    }
    Ok(())
}
