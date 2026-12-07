//! One massless quark triangle contracted with three four-dimensional vectors.
//! The internal trace and transverse tensor averages are in D=4−2ε.
use crate::amplitude::C64;
const ZERO: C64 = C64::new(0., 0.);
fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
use std::{array, f64::consts::PI};

pub type Vector = [C64; 4];
pub fn dot(a: &Vector, b: &Vector) -> C64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
pub fn diff(a: &Vector, b: &Vector) -> Vector {
    array::from_fn(|i| a[i] - b[i])
}
pub fn scale(a: &Vector, x: C64) -> Vector {
    a.map(|v| v * x)
}
pub fn add(a: &Vector, b: &Vector) -> Vector {
    array::from_fn(|i| a[i] + b[i])
}
fn real(x: f64) -> C64 {
    C64::new(x, 0.)
}
type Pair = [C64; 2]; // a+b/(D−2)
type Series = [C64; 3];
fn powers([a, b]: Pair) -> Series {
    [a + b * 0.5, b * 0.5, b * 0.5]
}
fn mul(a: Series, b: Series) -> Series {
    array::from_fn(|n| (0..=n).fold(ZERO, |z, k| z + a[k] * b[n - k]))
}
fn bubble(x: f64) -> Series {
    if x == 0. {
        return [ZERO; 3];
    } // scaleless massless propagator integral
    let l = C64::new(2. - x.abs().ln(), if x > 0. { PI } else { 0. });
    [C64::new(1., 0.), l, l * l / 2. + (2. - PI * PI / 12.)]
}

pub struct MasslessTriangle {
    shift: [Vector; 3],
    distance: [[f64; 3]; 3],
    g: f64,
    t: f64,
    step: f64,
}
impl MasslessTriangle {
    /// Incoming vertex momenta are −q, p and q−p on currents A,B,C.
    /// p²=0. Both remaining virtualities are on the Feynman +i0 sheet.
    pub fn new(p: Vector, q: Vector, t: f64, s: f64) -> Result<Self, String> {
        let g = (t - s) / 2.;
        let step = s.abs().max(t.abs()).max(1.);
        if !s.is_finite()
            || !t.is_finite()
            || p.iter()
                .chain(&q)
                .any(|z| !z.re.is_finite() || !z.im.is_finite())
            || norm(dot(&p, &p)) > 1e-12 * step
            || g.abs() < 1e-14 * step
            || norm(dot(&q, &q) - t) > 1e-12 * step
            || norm(dot(&diff(&q, &p), &diff(&q, &p)) - s) > 1e-12 * step
        {
            return Err("degenerate or non-lightlike triangle momentum".into());
        }
        Ok(Self {
            shift: [[ZERO; 4], p, q],
            distance: [[0., 0., t], [0., 0., s], [t, s, 0.]],
            g,
            t,
            step,
        })
    }
    fn perpendicular(&self, a: &Vector, b: &Vector) -> C64 {
        let p = &self.shift[1];
        let q = &self.shift[2];
        let (ap, aq, bp, bq) = (dot(a, p), dot(a, q), dot(b, p), dot(b, q));
        dot(a, b) + ap * bp * (self.t / (self.g * self.g)) - (ap * bq + aq * bp) / self.g
    }
    /// The colour-stripped all-incoming Yang–Mills tree tensor, in the
    /// cyclic order (A,B,C) used by the fermion trace.
    pub fn tree(&self, ext: &[Vector; 3]) -> C64 {
        let [a, b, c] = ext;
        let qa = scale(&self.shift[2], real(-1.));
        let qb = self.shift[1];
        let qc = diff(&self.shift[2], &qb);
        dot(a, b) * dot(c, &diff(&qa, &qb))
            + dot(b, c) * dot(a, &diff(&qb, &qc))
            + dot(c, a) * dot(b, &diff(&qc, &qa))
    }
    /// Contract p slash = (l+p) slash − l slash. The resulting difference
    /// of transverse two-point functions tests both phases and all tensor
    /// components independently of the cubic interpolation.
    pub fn ward_check(&self, a: &Vector, c: &Vector) -> Result<f64, String> {
        let q = self.shift[2];
        let k = diff(&q, &self.shift[1]);
        let polarization = |x: f64, v: &Vector| -> Series {
            if x == 0. {
                return [ZERO; 3];
            }
            let tensor = dot(a, c) * x - dot(a, v) * dot(c, v);
            let pole = -0.5 / (12. * PI * PI);
            [
                ZERO,
                tensor * pole,
                tensor * C64::new(5. / 3. - x.abs().ln(), if x > 0. { PI } else { 0. }) * pole,
            ]
        };
        let left = polarization(self.distance[1][2], &k);
        let right = polarization(self.t, &q);
        let got = self.integrated(&[*a, self.shift[1], *c]);
        let mut largest = 0_f64;
        for n in 0..3 {
            let diff = norm(got[n] - left[n] + right[n]);
            largest = largest.max(diff / (1. + norm(left[n]) + norm(right[n])));
        }
        if largest > 1e-10 {
            return Err(format!("contracted light-vertex Ward identity {largest:e}"));
        }
        Ok(largest)
    }
    fn trace(&self, ext: &[Vector; 3], d: [f64; 3]) -> Pair {
        let xp = (d[1] - d[0]) * 0.5;
        let xq = (d[2] - d[0] - self.t) * 0.5;
        let u = xq / self.g - self.t * xp / (self.g * self.g);
        let v = xp / self.g;
        let parallel = add(
            &scale(&self.shift[1], real(u)),
            &scale(&self.shift[2], real(v)),
        );
        let transverse_squared = d[0] - xp * u - xq * v;
        // Each scalar product is its part in span(p,q), plus zero or one
        // unresolved l_perp·external. A pair of these residuals contributes
        // l_perp² g_perp/(D−2). Odd transverse moments vanish.
        let pair = |a: usize, b: usize| -> (C64, Option<usize>) {
            match (a % 2, b % 2) {
                (0, 0) => (dot(&ext[a / 2], &ext[b / 2]), None),
                (1, 1) => (
                    real((d[a / 2] + d[b / 2] - self.distance[a / 2][b / 2]) * 0.5),
                    None,
                ),
                _ => {
                    let (e, l) = if a % 2 == 0 {
                        (a / 2, b / 2)
                    } else {
                        (b / 2, a / 2)
                    };
                    (dot(&ext[e], &add(&parallel, &self.shift[l])), Some(e))
                }
            }
        };
        let mut out = [ZERO; 2];
        for j in 1..6 {
            let left: Vec<_> = (1..6).filter(|&i| i != j).collect();
            let [a, b, c, f] = left[..] else {
                unreachable!()
            };
            let parity = if j % 2 == 1 { 4. } else { -4. };
            for (pairs, sign) in [
                ([(0, j), (a, b), (c, f)], parity),
                ([(0, j), (a, c), (b, f)], -parity),
                ([(0, j), (a, f), (b, c)], parity),
            ] {
                let z = pairs.map(|(a, b)| pair(a, b));
                out[0] += z[0].0 * z[1].0 * z[2].0 * sign;
                for i in 0..3 {
                    let k = (i + 1) % 3;
                    let l = (i + 2) % 3;
                    if let (Some(e), Some(f)) = (z[i].1, z[k].1) {
                        out[1] += self.perpendicular(&ext[e], &ext[f])
                            * z[l].0
                            * (sign * transverse_squared);
                    }
                }
            }
        }
        out
    }
    /// The single-bridge quark-vertex correction including T_F/(16π²).
    /// Return ε^-2, ε^-1, ε^0. The universal two-on-shell fit fixes the
    /// relative orientation of the trace and the tree vertex.
    pub fn integrated(&self, ext: &[Vector; 3]) -> Series {
        let s = self.distance[1][2];
        let bt = bubble(self.t);
        let bs = bubble(s);
        let diff: Series = array::from_fn(|k| (bt[k] - bs[k]) / (self.t - s));
        let scalar_triangle = [diff[0], diff[1] - diff[0] * 2., diff[2] - diff[1] * 2.];
        let origin = self.trace(ext, [0.; 3]);
        let mut total = mul(powers(origin), scalar_triangle);
        // Mixed powers cancel at least two lines and integrate to a
        // scaleless one-point function. Interpolate the three pure axes of
        // the exact cubic numerator. Bubble moments of D_i and D_i² are
        // a and a²−x w_perp²/(D−1), for a=w²−w·v and x=v².
        for i in 0..3 {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            let x = self.distance[j][k];
            if x == 0. {
                continue;
            }
            let w2 = self.distance[i][j];
            let wv = (w2 + x - self.distance[i][k]) * 0.5;
            let a = w2 - wv;
            let variance = x * w2 - wv * wv;
            let evaluate = |u: f64| {
                let mut d = [0.; 3];
                d[i] = u * self.step;
                self.trace(ext, d)
            };
            let [p, m, p2, m2] = [1., -1., 2., -2.].map(evaluate);
            let cubic: Pair = array::from_fn(|n| {
                (p2[n] - m2[n] - (p[n] - m[n]) * 2.) / (12. * self.step.powi(3))
            });
            let quad: Pair =
                array::from_fn(|n| (p[n] + m[n] - origin[n] * 2.) / (2. * self.step.powi(2)));
            let lin: Pair =
                array::from_fn(|n| (p[n] - m[n]) / (2. * self.step) - cubic[n] * self.step.powi(2));
            let moment = [
                real(a * a - variance / 3.),
                real(-2. * variance / 9.),
                real(-4. * variance / 27.),
            ];
            let squared = mul(powers(cubic), moment);
            let lo = powers(lin);
            let hi = powers(quad);
            let coeff = array::from_fn(|n| lo[n] + hi[n] * a + squared[n]);
            let b = bubble(x);
            let contribution = mul(coeff, [ZERO, b[0], b[1]]);
            for n in 0..3 {
                total[n] += contribution[n];
            }
        }
        total.map(|z| z * (0.5 / (16. * PI * PI)))
    }
}
