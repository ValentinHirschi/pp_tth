use pp_tth::two_loop::bubble_insertion::EuclideanOuter;
use serde::Serialize;
use std::time::Instant;

pub type Vector = [f64; 4];
pub const EXTERNAL: [Vector; 4] = [
    [1.1, 0.0, 0.0, 0.0],
    [0.1, 1.25, 0.0, 0.0],
    [-0.2, 0.15, 0.95, 0.0],
    [0.15, 0.15, -0.1, 1.05],
];
pub const V: Vector = [0.8, -0.4, 0.7, 0.1];
pub const W: Vector = [-0.1, 0.6, 0.2, 0.7];

pub fn dot(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
pub fn gamma(x: f64) -> f64 {
    rug::Float::with_val(100, x).gamma().to_f64()
}

/// Interior Gauss-Legendre nodes on [0,1].
pub fn gauss(order: usize) -> Vec<(f64, f64)> {
    (0..order)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (order as f64 + 0.5)).cos();
            let mut derivative;
            loop {
                let (mut a, mut b) = (1., x);
                for k in 2..=order {
                    let c = ((2 * k - 1) as f64 * x * b - (k - 1) as f64 * a) / (k as f64);
                    a = b;
                    b = c;
                }
                derivative = order as f64 * (a - x * b) / (1. - x * x);
                let change = b / derivative;
                x -= change;
                if change.abs() < 2.0e-16 {
                    break;
                }
            }
            (
                (1. + x) * 0.5,
                1. / ((1. - x * x) * derivative * derivative),
            )
        })
        .collect()
}

// x(t), 1-x(t), and dx/dt for a symmetric endpoint power map.
fn power_map(t: f64, k: f64) -> (f64, f64, f64) {
    let a = t.powf(k);
    let b = (1. - t).powf(k);
    let (x, c) = (a / (a + b), b / (a + b));
    (x, c, k * x * c / (t * (1. - t)))
}

fn simplex<F: FnMut(&[f64], f64)>(tail: usize, nodes: &[(f64, f64)], visit: &mut F) {
    fn rec<F: FnMut(&[f64], f64)>(
        i: usize,
        remaining: f64,
        weight: f64,
        xi: &mut [f64],
        nodes: &[(f64, f64)],
        visit: &mut F,
    ) {
        if i + 1 == xi.len() {
            xi[i] = remaining;
            visit(xi, weight);
            return;
        }
        for &(t, w) in nodes {
            let (x, c, j) = power_map(t, 2.);
            xi[i] = remaining * x;
            rec(
                i + 1,
                remaining * c,
                weight * w * j * remaining,
                xi,
                nodes,
                visit,
            );
        }
    }
    rec(0, 1., 1., &mut vec![0.; tail], nodes, visit);
}

/// Accumulate both tensor projections without losing small quadrature weights.
#[derive(Default)]
struct Sum {
    total: [f64; 2],
    correction: [f64; 2],
}
impl Sum {
    fn add(&mut self, w: f64, values: [f64; 2]) {
        for (i, value) in values.iter().enumerate() {
            let y = w * value - self.correction[i];
            let t = self.total[i] + y;
            self.correction[i] = (t - self.total[i]) - y;
            self.total[i] = t;
        }
    }
}

#[derive(Serialize)]
pub struct Measurement {
    pub outer_order: usize,
    pub inner_order: usize,
    pub evaluations: u64,
    pub wall_seconds: f64,
    pub metric: f64,
    pub longitudinal: f64,
    pub transverse_contraction: f64,
}

fn measured(t: Instant, order: usize, inner: usize, calls: u64, sum: Sum) -> Measurement {
    Measurement {
        outer_order: order,
        inner_order: inner,
        evaluations: calls,
        wall_seconds: t.elapsed().as_secs_f64(),
        metric: sum.total[0],
        longitudinal: sum.total[1],
        transverse_contraction: dot(V, W) * sum.total[0] - sum.total[1],
    }
}

pub fn reduced(r: &[Vector], m2: &[f64], eps: f64, order: usize) -> Result<Measurement, String> {
    let t = Instant::now();
    let geometry = EuclideanOuter::new(r.to_vec(), m2.to_vec(), V, W, eps)?;
    let nodes = gauss(order);
    let ys: Vec<_> = nodes
        .iter()
        .map(|&(t, w)| {
            let (y, c, j) = power_map(t, 4.);
            (y, c, j * w)
        })
        .collect();
    let mut sum = Sum::default();
    simplex(r.len(), &nodes, &mut |xi, weight| {
        let slice = geometry.at_simplex(xi).unwrap();
        for &(y, c, w) in &ys {
            sum.add(weight * w, slice.densities(y, c));
        }
    });
    Ok(measured(
        t,
        order,
        0,
        (order as u64).pow(r.len() as u32),
        sum,
    ))
}

// Direct two-loop Symanzik polynomials, built from minors of the full
// propagator matrix in the (q,l) basis. The three unconstrained Schwinger
// parameters A, B, X each occur at most once in every monomial, hence 8 slots.
struct Minor {
    mask: usize,
    tail: Vec<usize>,
    coefficient: f64,
}
struct Symanzik {
    u: Vec<Minor>,
    f: Vec<Minor>,
}

fn minor(indices: &[usize], coefficient: f64) -> Minor {
    Minor {
        mask: indices
            .iter()
            .filter(|&&i| i < 3)
            .map(|i| 1usize << i)
            .sum(),
        tail: indices.iter().filter(|&&i| i >= 3).map(|i| i - 3).collect(),
        coefficient,
    }
}

impl Symanzik {
    fn new(r: &[Vector]) -> Self {
        let mut loops = vec![[0., 1.], [-1., 1.], [1., 0.]];
        loops.extend(vec![[1., 0.]; r.len()]);
        let mut shifts = vec![[0.; 4]; 3];
        shifts.extend_from_slice(r);
        let det = |i: usize, j: usize| loops[i][0] * loops[j][1] - loops[i][1] * loops[j][0];
        let mut u = vec![];
        let mut f = vec![];
        for i in 0..loops.len() {
            for j in i + 1..loops.len() {
                let d = det(i, j);
                if d != 0. {
                    u.push(minor(&[i, j], d * d));
                }
                for k in j + 1..loops.len() {
                    let s = std::array::from_fn(|a| {
                        d * shifts[k][a] + det(j, k) * shifts[i][a] + det(k, i) * shifts[j][a]
                    });
                    let coefficient = dot(s, s);
                    if coefficient != 0. {
                        f.push(minor(&[i, j, k], coefficient));
                    }
                }
            }
        }
        Self { u, f }
    }

    fn fixed_tail(&self, xi: &[f64], m2: &[f64]) -> ([f64; 8], [f64; 8]) {
        let coefficients = |minors: &[Minor]| {
            let mut c = [0.; 8];
            for term in minors {
                c[term.mask] += term.tail.iter().fold(term.coefficient, |a, i| a * xi[*i]);
            }
            c
        };
        let u = coefficients(&self.u);
        let mut f = coefficients(&self.f);
        let mass: f64 = xi.iter().zip(m2).map(|(x, m)| x * m).sum();
        for i in 0..8 {
            f[i] += u[i] * mass;
        }
        (u, f)
    }
}

struct Node {
    monomials: [f64; 8],
    ab_sum: f64,
    x: f64,
    jacobian: f64,
}

pub fn direct(r: &[Vector], m2: &[f64], eps: f64, order: usize, inner: usize) -> Measurement {
    let t = Instant::now();
    let d = 4. - 2. * eps;
    let n = (r.len() + 3) as f64;
    let p = n - d;
    let normalization = gamma(p);
    let geometrical = Symanzik::new(r);
    let nodes = gauss(order);
    let inner_nodes = gauss(inner);
    let mut transformed = Vec::with_capacity(order * inner * inner);
    // This sector map resolves the UV bubble corner. No Schwinger coordinate
    // is integrated analytically in this direct seven-line reference.
    for &(ty, wy) in &nodes {
        for &(tz, wz) in &inner_nodes {
            for &(tb, wb) in &inner_nodes {
                let (y, cy, jy) = power_map(ty, 4.);
                let x = y / cy;
                let cz = tz.powf(1. / eps);
                let z = 1. - cz;
                let jz = cz / (eps * tz);
                // The independent graph integral is invariant under swapping
                // its two equal-mass inner lines (A,B). Integrate either half.
                let b = 0.5 * tb.powf(1. / eps);
                let cb = 1. - b;
                let jb = 2. * b / (eps * tb);
                let total = cz * x / (b * cb);
                let a = total * b;
                let beta = total * cb;
                let w = z * x;
                let jacobian = wy * wz * wb * jy * jz * jb * total * x / (b * cb * cy * cy);
                transformed.push(Node {
                    monomials: [1., a, beta, a * beta, w, a * w, beta * w, a * beta * w],
                    ab_sum: total,
                    x: w,
                    jacobian,
                });
            }
        }
    }
    let mut sum = Sum::default();
    simplex(r.len(), &nodes, &mut |xi, weight| {
        let (u, f) = geometrical.fixed_tail(xi, m2);
        let mean: Vector = std::array::from_fn(|i| xi.iter().zip(r).map(|(x, r)| x * r[i]).sum());
        let rv_rw = dot(mean, V) * dot(mean, W);
        for node in &transformed {
            let eval = |coeffs: [f64; 8]| {
                coeffs
                    .iter()
                    .zip(&node.monomials)
                    .map(|(x, y)| x * y)
                    .sum::<f64>()
            };
            let (u, f) = (eval(u), eval(f));
            let scalar = normalization * u.powf(n - 1.5 * d) * f.powf(-p);
            // q-mean and qq covariance from the inverse of the full 2×2
            // Gaussian. Raising the separate X index inserts its Schwinger w.
            let longitudinal = scalar
                * node.x
                * (node.ab_sum / u)
                * (p * node.ab_sum * rv_rw / f + 0.5 * dot(V, W));
            sum.add(weight * node.jacobian, [scalar, longitudinal]);
        }
    });
    measured(
        t,
        order,
        inner,
        (order as u64).pow(r.len() as u32) * (inner * inner) as u64,
        sum,
    )
}
