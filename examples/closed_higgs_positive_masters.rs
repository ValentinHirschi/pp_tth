//! Equal-mass top triangle and box integrals through ε¹ at physical kinematics.
//! Input lines contain label, number of corners, upper-triangular invariants,
//! then real and imaginary parts of an independent finite master (whitespace).
use std::io::{self, BufRead};
const EULER: f64 = 0.577_215_664_901_532_9;
fn gauss(n: usize) -> Vec<(f64, f64)> {
    let mut result = Vec::with_capacity(n);
    for i in 0..n {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        loop {
            let (mut a, mut b) = (1., z);
            for j in 2..=n {
                (a, b) = (
                    b,
                    ((2 * j - 1) as f64 * z * b - (j - 1) as f64 * a) / (j as f64),
                );
            }
            let deriv = n as f64 * (a - z * b) / (1. - z * z);
            let dz = b / deriv;
            if dz.abs() < 8e-16 {
                result.push(((1. + z) * 0.5, 1. / ((1. - z * z) * deriv * deriv)));
                break;
            }
            z -= dz;
        }
    }
    result
}
#[derive(Clone)]
struct Scalar {
    n: usize,
    a: [[f64; 4]; 4],
    strength: f64,
}
impl Scalar {
    fn new(n: usize, intervals: &[f64], contour: f64) -> Self {
        let mut a = [[0.; 4]; 4];
        let mut k = 0;
        for i in 0..n {
            for j in i + 1..n {
                a[i][j] = intervals[k];
                a[j][i] = intervals[k];
                k += 1;
            }
        }
        let scale = intervals.iter().map(|x| x.abs()).fold(1., f64::max);
        Self {
            n,
            a,
            strength: contour / scale,
        }
    }
    // z_i=x_i−iλ x_i(∂_iF−Σx_j∂_jF), F=1−xᵀAx/2. This preserves
    // every simplex face and gives ImF(z)=−λ Var_x(∂F) exactly.
    fn sample(&self, x: [f64; 4]) -> [f64; 4] {
        let n = self.n;
        let last = n - 1;
        let a = &self.a;
        let l = self.strength;
        let mut gradient = [0.; 4];
        let mut avg = 0.;
        for i in 0..n {
            for j in 0..n {
                gradient[i] -= a[i][j] * x[j];
            }
            avg += x[i] * gradient[i];
        }
        let mut v = [0.; 4];
        let mut im = 0.;
        for i in 0..n {
            v[i] = x[i] * (gradient[i] - avg);
            im -= l * v[i] * (gradient[i] - avg);
        }
        let mut shift = 0.;
        for i in 0..n {
            for j in i + 1..n {
                shift += v[i] * v[j] * a[i][j];
            }
        }
        let re = 1. + 0.5 * avg + l * l * shift;
        let mut m = [[0.; 3]; 3];
        for i in 0..last {
            for j in 0..last {
                m[i][j] = l
                    * (x[i] * (a[i][last] - a[i][j] - 2. * (gradient[j] - gradient[last]))
                        + if i == j { gradient[i] - avg } else { 0. });
            }
        }
        let mut det_re = 1. - (m[0][0] * m[1][1] - m[0][1] * m[1][0]);
        let mut det_im = -m[0][0] - m[1][1];
        if n == 4 {
            det_re -= m[0][0] * m[2][2] - m[0][2] * m[2][0] + m[1][1] * m[2][2] - m[1][2] * m[2][1];
            let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
            det_im += det - m[2][2];
        }
        let radius = re * re + im * im;
        let mut z = [
            (det_re * re + det_im * im) / radius,
            (det_im * re - det_re * im) / radius,
        ];
        if n == 4 {
            z = [
                (z[0] * re + z[1] * im) / radius,
                (z[1] * re - z[0] * im) / radius,
            ];
        } else {
            z = z.map(|x| -x);
        }
        // (−1)^N Γ(N−2+ε) F^(2−N−ε) in the raw iπ^(D/2) measure.
        let log = [(n - 3) as f64 - EULER - 0.5 * radius.ln(), -im.atan2(re)];
        [
            z[0],
            z[1],
            z[0] * log[0] - z[1] * log[1],
            z[0] * log[1] + z[1] * log[0],
        ]
    }
    fn integral(&self, nodes: usize) -> [f64; 4] {
        let rule = gauss(nodes);
        let mut sum = [0.; 4];
        let mut lost = [0.; 4];
        let mut add = |v: [f64; 4], w: f64| {
            for i in 0..4 {
                let d = v[i] * w - lost[i];
                let t = sum[i] + d;
                lost[i] = (t - sum[i]) - d;
                sum[i] = t;
            }
        };
        for &(x, wx) in &rule {
            for &(t, wt) in &rule {
                let y = (1. - x) * t;
                let r = (1. - x) * (1. - t);
                let w = wx * wt * (1. - x);
                if self.n == 3 {
                    add(self.sample([x, y, r, 0.]), w);
                } else {
                    for &(u, wu) in &rule {
                        add(self.sample([x, y, r * u, r * (1. - u)]), w * r * wu);
                    }
                }
            }
        }
        sum
    }
}
fn dist(x: &[f64], y: &[f64]) -> f64 {
    (x[0] - y[0]).hypot(x[1] - y[1])
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for line in io::stdin().lock().lines() {
        let line = line?;
        let mut fields = line.split_whitespace();
        let label = fields.next().ok_or("missing integral label")?;
        let n: usize = fields.next().ok_or("missing dimension")?.parse()?;
        if !matches!(n, 3 | 4) {
            return Err("expected three or four equal mass lines".into());
        }
        let values = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let ni = n * (n - 1) / 2;
        if values.len() != ni && values.len() != ni + 2 {
            return Err("incorrect number of invariants".into());
        }
        let reference = values.get(ni..ni + 2);
        let intervals = &values[..ni];
        let on_cut = intervals.iter().any(|&x| x > 4.);
        let contour = if on_cut { 2.2 } else { 0. };
        let first = Scalar::new(n, intervals, contour);
        let second = Scalar::new(n, intervals, contour * 1.32);
        let mut old = first.integral(12);
        let mut levels = 0;
        let start = std::time::Instant::now();
        for nodes in [20, 32, 48, 72, 104, 144, 200, 272, 368] {
            let current = if levels % 2 == 0 { &second } else { &first };
            let value = current.integral(nodes);
            let pos_error = dist(&value[2..], &old[2..]);
            let finite_error = reference.map_or(0., |r| dist(&value[..2], r));
            let finite_change = dist(&value[..2], &old[..2]);
            let scale = value[0]
                .hypot(value[1])
                .max(value[2].hypot(value[3]))
                .max(0.02);
            if pos_error.max(finite_error).max(finite_change) < 2e-11 * scale {
                println!(
                    "{label} {nodes} {:.17e} {:.17e} {:.17e} {:.17e} {:.5e} {:.5e} {:.6}",
                    value[0],
                    value[1],
                    value[2],
                    value[3],
                    pos_error
                        .max(finite_change)
                        .max(finite_error)
                        .max(3e-14 * scale),
                    finite_error,
                    start.elapsed().as_secs_f64()
                );
                break;
            }
            if nodes == 368 {
                return Err(format!("{label} did not converge: +1 change {pos_error:e}, finite difference {finite_error:e}").into());
            }
            old = value;
            levels += 1;
        }
    }
    Ok(())
}
