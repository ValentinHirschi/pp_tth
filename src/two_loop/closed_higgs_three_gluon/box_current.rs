//! Transverse Hggg* vector defined by j_top dot H_perp/K^2 = A_commutator.
use crate::{
    amplitude::{C64, GgBorn},
    contraction::ColourHelicities,
};
use serde::Serialize;
use std::array;
const ZERO: C64 = C64::new(0., 0.);
fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
fn octet(v: [C64; 3]) -> C64 {
    (v[0] - v[1]) * 0.5
}
fn solve(mut a: [[C64; 4]; 3]) -> Result<[C64; 3], String> {
    let scale = a
        .iter()
        .map(|r| r[..3].iter().map(|&z| norm(z)).fold(0., f64::max))
        .fold(0., f64::max);
    for j in 0..3 {
        let row = (j..3)
            .max_by(|&i, &k| norm(a[i][j]).total_cmp(&norm(a[k][j])))
            .unwrap();
        if norm(a[row][j]) <= 128. * f64::EPSILON * scale {
            return Err("open top spin currents do not resolve the transverse vector".into());
        }
        a.swap(row, j);
        let pivot = a[j][j];
        for k in j..4 {
            a[j][k] /= pivot;
        }
        let source = a[j];
        for (k, r) in a.iter_mut().enumerate() {
            if k != j {
                let c = r[j];
                for i in j..4 {
                    r[i] -= c * source[i];
                }
            }
        }
    }
    Ok(a.map(|r| r[3]))
}

/// Ordered pairs of incoming helicities are --, -+, +-, ++. Components are
/// contravariant (E,x,y,z) in the supplied event frame. A phase-space point
/// and one physically normalized native amplitude coefficient fix this current.
#[derive(Clone, Debug, Serialize)]
pub struct TransverseBoxCurrent {
    pub momentum_gev: [f64; 4],
    pub virtuality_gev2: f64,
    pub currents: [[C64; 4]; 4],
    /// Maximum mismatch in GeV^-1 when sewn back to the four top spins.
    pub maximum_spin_residual: f64,
    pub maximum_longitudinal_residual: f64,
}
impl TransverseBoxCurrent {
    pub fn from_colour_helicities(born: &GgBorn, rows: &ColourHelicities) -> Result<Self, String> {
        if rows
            .iter()
            .flatten()
            .any(|z| !z.re.is_finite() || !z.im.is_finite())
        {
            return Err("box amplitudes must have finite complex coefficients".into());
        }
        let p = born.phase_space_point().momenta();
        let k: [f64; 4] = array::from_fn(|i| p[2][i] + p[3][i]);
        let k2 = k[0] * k[0] - k[1..].iter().map(|v| v * v).sum::<f64>();
        if k2 <= 0. {
            return Err("the box projection requires a timelike top pair".into());
        }
        let spin = born.top_vector_currents()?;
        let mut currents = [[ZERO; 4]; 4];
        let (mut spread, mut longitudinal) = (0_f64, 0_f64);
        for b in 0..4 {
            let a: [[C64; 3]; 4] = array::from_fn(|j| {
                array::from_fn(|m| spin[4 * b + j][0] * (k[m + 1] / k[0]) - spin[4 * b + j][m + 1])
            });
            let right: [C64; 4] = array::from_fn(|j| octet(rows[4 * b + j]) * k2);
            let matrix = array::from_fn(|m| {
                array::from_fn(|n| {
                    (0..4).fold(ZERO, |sum, j| {
                        sum + a[j][m].conj() * if n == 3 { right[j] } else { a[j][n] }
                    })
                })
            });
            let spatial = solve(matrix)?;
            let h0 = (0..3).fold(ZERO, |z, j| z + spatial[j] * (k[j + 1] / k[0]));
            let vector = [h0, spatial[0], spatial[1], spatial[2]];
            for j in 0..4 {
                let reconstructed = (0..3).fold(ZERO, |z, n| z + a[j][n] * spatial[n]);
                spread = spread.max(norm(reconstructed - right[j]) / k2);
            }
            longitudinal = longitudinal.max(norm(
                vector[0] * k[0] - vector[1] * k[1] - vector[2] * k[2] - vector[3] * k[3],
            ));
            currents[b] = vector;
        }
        let size = rows.iter().map(|v| norm(octet(*v))).fold(0., f64::max);
        if spread > 2e-8 * size + 1e-16 {
            return Err(format!(
                "transverse box spin reconstruction residual {spread:e}/{size:e}"
            ));
        }
        Ok(Self {
            momentum_gev: k,
            virtuality_gev2: k2,
            currents,
            maximum_spin_residual: spread,
            maximum_longitudinal_residual: longitudinal,
        })
    }
}
