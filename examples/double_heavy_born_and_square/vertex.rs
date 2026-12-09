//! Independent one-loop massive (equal mass m=1) fermion three-gluon vertex
//! and scalar bubble, evaluated from Feynman parameters with a complex
//! contour deformation (−i0 prescription) and HV Dirac algebra.
//!
//! Orientation A uses N = tr[e1 (l+m) e2 (l+k2+m) e3 (l+k2+k3+m)] over
//! D(l) D(l+k2) D(l+k2+k3), raw measure d^Dl/(iπ^{D/2}), incoming k1+k2+k3=0.
//! After the Feynman shift, l^μ l^ν → g^{μν} l²/D with D-dimensional
//! γ_α a̸ γ^α = −(D−2) a̸, so the l² numerator is −(D−2) X with
//! X = tr[e1e2e3a3] + tr[e1a0e2e3] + tr[e1e2a2e3]. Then (per orientation)
//!   raw = Γ(1+ε) ∫_simplex [ −X/ε + X + X L − N0/Δ
//!                            + ε (−X L − X L²/2 + N0 L/Δ) ] + O(ε²),
//! with Δ = 1 − Σ_{i<j} x_i x_j (Q_i−Q_j)² − i0 and L = ln Δ.
use pp_tth::amplitude::C64;

pub type V4 = [C64; 4];
const ZERO: C64 = C64::new(0., 0.);

pub fn dot(a: &V4, b: &V4) -> C64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
pub fn add(a: &V4, b: &V4) -> V4 {
    std::array::from_fn(|i| a[i] + b[i])
}
pub fn sub(a: &V4, b: &V4) -> V4 {
    std::array::from_fn(|i| a[i] - b[i])
}
pub fn mul(a: &V4, z: C64) -> V4 {
    std::array::from_fn(|i| a[i] * z)
}
pub fn real(v: [f64; 4]) -> V4 {
    v.map(|x| C64::new(x, 0.))
}
pub fn clog(z: C64) -> C64 {
    C64::new(z.re.hypot(z.im).ln(), z.im.atan2(z.re))
}
fn cabs(z: C64) -> f64 {
    z.re.hypot(z.im)
}

/// Trace of slashed four-vectors (even count), tr[1]=4, bilinear dots.
pub fn trace(v: &[&V4]) -> C64 {
    match v.len() {
        0 => C64::new(4., 0.),
        n if n % 2 == 1 => ZERO,
        _ => {
            let mut sum = ZERO;
            for j in 1..v.len() {
                let rest: Vec<&V4> = v[1..]
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| *i + 1 != j)
                    .map(|(_, x)| *x)
                    .collect();
                let sign = if j % 2 == 1 { 1. } else { -1. };
                sum += dot(v[0], v[j]) * trace(&rest) * sign;
            }
            sum
        }
    }
}

/// Tree three-gluon Lorentz structure for incoming momenta k1,k2,k3.
pub fn tree(k: &[V4; 3], e: &[V4; 3]) -> C64 {
    dot(&e[0], &e[1]) * dot(&sub(&k[0], &k[1]), &e[2])
        + dot(&e[1], &e[2]) * dot(&sub(&k[1], &k[2]), &e[0])
        + dot(&e[2], &e[0]) * dot(&sub(&k[2], &k[0]), &e[1])
}

pub fn gauss(n: usize) -> Vec<(f64, f64)> {
    let mut rule = Vec::with_capacity(n);
    for root in 0..n {
        let mut x = (std::f64::consts::PI * (root as f64 + 0.75) / (n as f64 + 0.5)).cos();
        loop {
            let (mut prev, mut curr) = (1.0, x);
            for j in 2..=n {
                let next = ((2 * j - 1) as f64 * x * curr - (j - 1) as f64 * prev) / j as f64;
                (prev, curr) = (curr, next);
            }
            let deriv = n as f64 * (prev - x * curr) / (1. - x * x);
            let step = curr / deriv;
            if step.abs() < 4. * f64::EPSILON {
                rule.push(((1. + x) * 0.5, 1. / ((1. - x * x) * deriv * deriv)));
                break;
            }
            x -= step;
        }
    }
    rule
}

/// A deformed simplex point: complex Feynman parameters (z0,z2,z3) and the
/// complex measure (including the Duffy Jacobian and quadrature weight).
pub struct Node {
    pub z: [C64; 3],
    pub weight: C64,
}

/// Quadrature nodes on the simplex x0+x2+x3=1 for invariants
/// s02=Q2², s03=Q3², s23=(Q3−Q2)², contour scale lambda.
pub fn nodes(s: [f64; 3], n: usize, lambda: f64) -> Vec<Node> {
    let [s02, s03, s23] = s;
    // H_ij = ∂²(−Σ x_i x_j s_ij) = −s_ij.
    let hm = [[0., -s02, -s03], [-s02, 0., -s23], [-s03, -s23, 0.]];
    let rule = gauss(n);
    let mut out = Vec::with_capacity(n * n);
    for &(u, wu) in &rule {
        for &(v, wv) in &rule {
            let x = [1. - u, u * (1. - v), u * v];
            let g: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| hm[i][j] * x[j]).sum::<f64>());
            let mean: f64 = (0..3).map(|i| x[i] * g[i]).sum();
            let z: [C64; 3] = std::array::from_fn(|i| C64::new(x[i], -lambda * x[i] * (g[i] - mean)));
            // ∂h_i/∂x_j for h_i = x_i (g_i − mean), independent x's.
            let dh = |i: usize, j: usize| -> f64 {
                let d = if i == j { g[i] - mean } else { 0. };
                d + x[i] * (hm[i][j] - 2. * g[j])
            };
            // Reduced variables (x2,x3) with x0 = 1−x2−x3.
            let jz = |i: usize, j: usize| -> C64 {
                let delta = f64::from(i == j) - f64::from(i == 0);
                C64::new(delta, -lambda * (dh(i, j) - dh(i, 0)))
            };
            let det = jz(1, 1) * jz(2, 2) - jz(1, 2) * jz(2, 1);
            out.push(Node {
                z,
                weight: det * (u * wu * wv),
            });
        }
    }
    out
}

pub fn delta(z: &[C64; 3], s: [f64; 3]) -> C64 {
    C64::new(1., 0.) - z[0] * z[1] * s[0] - z[0] * z[2] * s[1] - z[1] * z[2] * s[2]
}

/// Raw series [ε^-1, ε^0, ε^1] of orientation A, excluding the overall Γ(1+ε).
pub fn orientation(k2: &V4, k3: &V4, e: &[V4; 3], nodes: &[Node], s: [f64; 3]) -> [C64; 3] {
    let q2 = *k2;
    let q3 = add(k2, k3);
    let mut acc = [ZERO; 3];
    for node in nodes {
        let p = add(&mul(&q2, node.z[1]), &mul(&q3, node.z[2]));
        let a0 = mul(&p, C64::new(-1., 0.));
        let a2 = sub(&q2, &p);
        let a3 = sub(&q3, &p);
        let [e1, e2, e3] = e;
        let x = trace(&[e1, e2, e3, &a3]) + trace(&[e1, &a0, e2, e3]) + trace(&[e1, e2, &a2, e3]);
        let n0 = trace(&[e1, &a0, e2, &a2, e3, &a3]) + x;
        let d = delta(&node.z, s);
        let l = clog(d);
        let w = node.weight;
        acc[0] += -x * w;
        acc[1] += (x + x * l - n0 / d) * w;
        acc[2] += (-x * l - x * l * l * 0.5 + n0 * l / d) * w;
    }
    acc
}

/// Colour-antisymmetric vertex A − B (B: legs 2↔3), and the Furry residual
/// max|A + B| relative to max|A|, raw without Γ(1+ε).
pub struct RawVertex {
    pub kinematics: [V4; 3],
    s: [f64; 3],
    nodes: Vec<Node>,
    nodes_b: Vec<Node>,
}
impl RawVertex {
    pub fn new(k: [[f64; 4]; 3], n: usize, lambda_scale: f64) -> Self {
        let kk = k.map(real);
        let sq = |v: &V4| dot(v, v).re;
        let s = [sq(&kk[1]), sq(&add(&kk[1], &kk[2])), sq(&kk[2])];
        let sb = [sq(&kk[2]), sq(&add(&kk[1], &kk[2])), sq(&kk[1])];
        let big = s.iter().map(|x| x.abs()).fold(1.0_f64, f64::max);
        let lambda = lambda_scale / big;
        Self {
            kinematics: kk,
            s,
            nodes: nodes(s, n, lambda),
            nodes_b: nodes(sb, n, lambda),
        }
    }
    pub fn invariants(&self) -> [f64; 3] {
        self.s
    }
    /// Largest Im Δ on the deformed contour (must be ≤ 0) and smallest |Δ|.
    pub fn contour_diagnostics(&self) -> (f64, f64) {
        let [_, k2, k3] = &self.kinematics;
        let sb = [
            dot(k3, k3).re,
            dot(&add(k2, k3), &add(k2, k3)).re,
            dot(k2, k2).re,
        ];
        let mut im = f64::MIN;
        let mut small = f64::MAX;
        for (nodes, s) in [(&self.nodes, self.s), (&self.nodes_b, sb)] {
            for n in nodes.iter() {
                let d = delta(&n.z, s);
                im = im.max(d.im);
                small = small.min(cabs(d));
            }
        }
        (im, small)
    }
    /// Returns (A − B series, max|A + B|, max|A|) over the three orders.
    pub fn eval(&self, e: &[V4; 3]) -> ([C64; 3], f64, f64) {
        let [_, k2, k3] = &self.kinematics;
        let a = orientation(k2, k3, e, &self.nodes, self.s);
        let sb = [
            dot(k3, k3).re,
            dot(&add(k2, k3), &add(k2, k3)).re,
            dot(k2, k2).re,
        ];
        let b = orientation(k3, k2, &[e[0], e[2], e[1]], &self.nodes_b, sb);
        let size = a.iter().map(|z| cabs(*z)).fold(0., f64::max);
        let furry = (0..3).map(|i| cabs(a[i] + b[i])).fold(0., f64::max);
        (std::array::from_fn(|i| a[i] - b[i]), furry, size)
    }
}

/// Raw equal-mass bubble B0(x;1,1) = Γ(ε) ∫ Δ^{-ε}, Δ = 1 − x t(1−t) − i0,
/// as [ε^-1, ε^0, ε^1, ε^2] including Γ(ε)'s expansion. Independent of the bank.
pub fn bubble(x: f64, n: usize) -> [C64; 4] {
    const EULER: f64 = 0.577_215_664_901_532_9;
    const Z3: f64 = 1.202_056_903_159_594_2;
    let z2 = std::f64::consts::PI.powi(2) / 6.;
    // ∫ L^k for k=0..3 with complex deformation t → t − iλ t(1−t)(∂Δ/∂t).
    let lam = 0.5 / x.abs().max(1.);
    let mut m = [ZERO; 4];
    for (t, w) in gauss(n) {
        let slope = -x * (1. - 2. * t);
        let im = -lam * t * (1. - t) * slope;
        let z = C64::new(t, im);
        let dz = C64::new(1., -lam * ((1. - 2. * t) * slope + t * (1. - t) * 2. * x));
        let d = C64::new(1., 0.) - z * (C64::new(1., 0.) - z) * x;
        let l = clog(d);
        let ww = dz * w;
        m[0] += ww;
        m[1] += ww * l;
        m[2] += ww * l * l;
        m[3] += ww * l * l * l;
    }
    // Γ(ε) = (1/ε)[1 − γε + (γ²/2+ζ2/2)ε² − (γ³/6 + γζ2/2 + ζ3/3)ε³]
    let g = [
        1.,
        -EULER,
        EULER * EULER / 2. + z2 / 2.,
        -(EULER.powi(3) / 6. + EULER * z2 / 2. + Z3 / 3.),
    ];
    // ∫Δ^{-ε} = Σ (−ε)^k/k! ∫L^k
    let f = [m[0], -m[1], m[2] * 0.5, -m[3] / 6.];
    std::array::from_fn(|n| (0..=n).fold(ZERO, |s, k| s + f[n - k] * g[k]))
}

/// Raw A0(1) = Γ(1+ε)/(ε(1−ε)) as [ε^-1..ε^2].
pub fn tadpole() -> [C64; 4] {
    const EULER: f64 = 0.577_215_664_901_532_9;
    const Z3: f64 = 1.202_056_903_159_594_2;
    let z2 = std::f64::consts::PI.powi(2) / 6.;
    let g = [
        1.,
        -EULER,
        EULER * EULER / 2. + z2 / 2.,
        -(EULER.powi(3) / 6. + EULER * z2 / 2. + Z3 / 3.),
    ];
    // Γ(1+ε)/ε · 1/(1−ε)
    std::array::from_fn(|n| C64::new((0..=n).map(|k| g[k]).sum::<f64>(), 0.))
}

/// Hgg* scalar coefficient with one on-shell gluon, t spacelike, h<4, in units of mt².
/// The two oriented traces give 8 T_F/(16π²). The open current supplies 1/mt.
pub fn hgg_transfer(t: f64, h: f64, log_scale: f64, nodes: usize) -> [f64; 2] {
    let rule = gauss(nodes);
    let mut value = [0.; 2];
    for &(x3, w3) in &rule {
        for &(u, wu) in &rule {
            let x2 = (1. - x3) * u;
            let delta = 1. - x3 * ((1. - x3) * t + x2 * (h - t));
            let weight = w3 * wu * (1. - x3) * (1. - 4. * x2 * x3) / delta;
            value[0] += weight;
            value[1] += weight * (log_scale - delta.ln());
        }
    }
    value.map(|x| x * 4. / (16. * std::f64::consts::PI.powi(2)))
}
