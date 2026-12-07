//! Subtract the three analytic soft triangles and the two collinear residues
//! from the Laurent fit of the ordinary unpinched physical qqbar pentagons.
use pp_tth::{
    amplitude::C64,
    two_loop::bubble_insertion::physical_pentagon::{
        IntegrationOrder, OrdinaryPoles, fractional::ordinary_scalar, ordinary_poles,
        scalar_at_minus_third,
    },
};
use serde::Serialize;
use serde_json::json;
use std::time::Instant;

const S2: [f64; 7] = [
    124. / 3.,
    34. / 3.,
    -100. / 13.,
    518. / 5.,
    -36. / 5.,
    176. / 255.,
    37. / 9.,
];
const SAMPLES: [f64; 29] = [
    -0.21, -0.192, -0.177, -0.161, -0.15, -0.142, -0.133, -0.123, -0.113, -0.105, -0.098, -0.092,
    -0.086, -0.080, -0.075, -0.070, -0.065, -0.061, -0.057, -0.054, -0.051, -0.048, -0.045, -0.042,
    -0.040, -0.038, -0.036, -0.034, -0.032,
];

#[derive(Serialize)]
struct Sample {
    epsilon: f64,
    value: C64,
    evaluations: u64,
}

fn magnitude(z: C64) -> f64 {
    z.re.hypot(z.im)
}

// Use a QR least-squares solve on Chebyshev samples. The two desired
// coefficients are the value and derivative of the smooth prefactor at 0.
struct Fit {
    coefficients: Vec<C64>,
    mid: f64,
    half: f64,
}
impl Fit {
    fn new(points: &[(f64, C64)], degree: usize) -> Result<Self, String> {
        if points.len() <= degree {
            return Err("not enough independent finite-dimension samples".into());
        }
        let lo = points.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
        let hi = points.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max);
        let mid = (hi + lo) * 0.5;
        let half = (hi - lo) * 0.5;
        let cols = degree + 1;
        let mut columns = vec![vec![0.; points.len()]; cols];
        for (i, &(e, _)) in points.iter().enumerate() {
            let x = (e - mid) / half;
            columns[0][i] = 1.;
            columns[1][i] = x;
            for j in 2..cols {
                columns[j][i] = 2. * x * columns[j - 1][i] - columns[j - 2][i];
            }
        }
        let mut matrix = vec![vec![0.; cols]; cols];
        let mut rhs = vec![C64::new(0., 0.); cols];
        for i in 0..cols {
            let norm = columns[i].iter().map(|v| v * v).sum::<f64>().sqrt();
            if norm < 1e-13 {
                return Err("rank-deficient regulator fit".into());
            }
            matrix[i][i] = norm;
            for (q, (_, y)) in columns[i].iter_mut().zip(points) {
                *q /= norm;
                rhs[i] += *y * *q;
            }
            let (previous, following) = columns.split_at_mut(i + 1);
            let q = &previous[i];
            for (j, col) in following.iter_mut().enumerate() {
                let projection = col.iter().zip(q).map(|(x, y)| x * y).sum::<f64>();
                matrix[i][j + i + 1] = projection;
                for (v, b) in col.iter_mut().zip(q) {
                    *v -= projection * b;
                }
            }
        }
        for i in (0..cols).rev() {
            let mut y = rhs[i];
            for j in i + 1..cols {
                y -= rhs[j] * matrix[i][j];
            }
            rhs[i] = y * (1. / matrix[i][i]);
        }
        Ok(Self {
            coefficients: rhs,
            mid,
            half,
        })
    }
    fn evaluate(&self, epsilon: f64) -> (C64, C64) {
        let x = (epsilon - self.mid) / self.half;
        let (mut aa, mut a, mut dda, mut da) = (1., x, 0., 1.);
        let mut value = self.coefficients[0] + self.coefficients[1] * x;
        let mut derivative = self.coefficients[1];
        for &c in &self.coefficients[2..] {
            let b = 2. * x * a - aa;
            let db = 2. * a + 2. * x * da - dda;
            value += c * b;
            derivative += c * db;
            aa = a;
            a = b;
            dda = da;
            da = db;
        }
        (value, derivative * (1. / self.half))
    }
}

fn subtracted(s: &Sample, p: &OrdinaryPoles) -> C64 {
    let e = s.epsilon;
    (s.value * e.powi(3) - p.epsilon_minus3 - p.epsilon_minus2 * e) * (1. / e.powi(2))
}

fn main() -> Result<(), String> {
    let quick = std::env::args().nth(1).as_deref() == Some("--quick");
    let grids = if quick {
        vec![(48, 8)]
    } else {
        vec![(112, 10), (152, 14), (216, 17), (256, 19)]
    };
    let mut graphs = vec![];
    for (graph, slot) in [
        ("D108", IntegrationOrder::FourthMassless),
        ("D109", IntegrationOrder::FirstMassless),
    ] {
        let poles = ordinary_poles(S2, slot)?;
        let mut runs = vec![];
        for &(order, power) in &grids {
            let start = Instant::now();
            let mut samples = vec![];
            for e in SAMPLES {
                let raw = ordinary_scalar(S2, e, order, power, slot)?;
                samples.push(Sample {
                    epsilon: e,
                    value: raw.value,
                    evaluations: raw.evaluations,
                });
            }
            let mut fits = vec![];
            for (lo, hi) in [
                (-0.21, -0.060),
                (-0.18, -0.060),
                (-0.18, -0.050),
                (-0.16, -0.050),
                (-0.15, -0.041),
            ] {
                for degree in [4, 5, 6, 7] {
                    let usable = samples
                        .iter()
                        .filter(|s| s.epsilon >= lo && s.epsilon <= hi)
                        .collect::<Vec<_>>();
                    let training = usable
                        .iter()
                        .map(|s| (s.epsilon, subtracted(s, &poles)))
                        .collect::<Vec<_>>();
                    let fit = Fit::new(&training, degree)?;
                    let (single, finite) = fit.evaluate(0.);
                    let held = usable.len() / 2;
                    let training2 = training
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| *i != held)
                        .map(|(_, x)| *x)
                        .collect::<Vec<_>>();
                    let replay = Fit::new(&training2, degree)?;
                    let (e, y) = training[held];
                    let withheld = magnitude(replay.evaluate(e).0 - y);
                    fits.push(
                        json!({"epsilon_window":[lo,hi],"degree":degree,"samples":training.len(),
                        "epsilon_minus1":single,"epsilon_zero":finite,"holdout_epsilon":e,
                        "held_out_subtracted_absolute_difference":withheld}),
                    );
                }
            }
            let blind_data = samples
                .iter()
                .filter(|r| r.epsilon >= -0.18 && r.epsilon <= -0.05)
                .map(|s| (s.epsilon, s.value * s.epsilon.powi(3)))
                .collect::<Vec<_>>();
            let blind = Fit::new(&blind_data, 7)?;
            let (lead, sub) = blind.evaluate(0.);
            let check = scalar_at_minus_third(S2, 96, slot, true)?;
            let near = ordinary_scalar(S2, -1. / 3. + 1e-6, order, power, slot)?;
            runs.push(json!({"quadrature_order":order,"endpoint_power":power,"wall_seconds":start.elapsed().as_secs_f64(),
                "blind_degree7_leading_poles":[lead,sub],"samples":samples,"pole_subtracted_fits":fits,
                "independent_minus_third_check":check.value,"general_epsilon_near_minus_third":near.value,
                "near_minus_third_relative_difference":magnitude(near.value-check.value)/magnitude(check.value)}));
        }
        graphs.push(json!({"graph":graph,"physical_analytic_leading_poles":poles,"grids":runs}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({"published_physical_point":"s2","chart":S2,
        "target":"unit numerator, A=B=X=all four T_i=1; seven distinct denominators",
        "loop_measure":"d^Dk/(i*pi^(D/2)) for each loop","graphs":graphs}))
        .unwrap()
    );
    Ok(())
}
