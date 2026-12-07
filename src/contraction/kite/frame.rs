use super::{BTreeMap, F};
use crate::kinematics::PhaseSpacePoint;

/// Proper boost from the incoming centre-of-mass frame to the event's Cartesian frame.
/// The extra-dimensional Gram components are invariant under this four-dimensional boost.
#[derive(Clone, Copy)]
pub struct KiteFrame {
    pub rest_energy: f64,
    matrix: [[f64; 4]; 4],
    pub(super) at_rest: bool,
}
impl KiteFrame {
    pub fn from_point(point: &PhaseSpacePoint) -> Result<Self, String> {
        let p = point.momenta();
        Self::from_momentum(std::array::from_fn(|i| {
            (p[0][i] + p[1][i]) / point.top_mass()
        }))
    }

    fn from_momentum(q: [f64; 4]) -> Result<Self, String> {
        let at_rest = q[1..].iter().all(|v| *v == 0.);
        let magnitude = q[1].hypot(q[2]).hypot(q[3]);
        if !(q[0] > magnitude && q.iter().all(|v| v.is_finite())) {
            return Err("a future timelike gluon virtuality is required".into());
        }
        let rest_energy = if at_rest {
            q[0]
        } else {
            ((q[0] - magnitude) * (q[0] + magnitude)).sqrt()
        };
        let matrix = std::array::from_fn(|i| {
            std::array::from_fn(|j| match (i, j) {
                (0, j) => q[j] / rest_energy,
                (i, 0) => q[i] / rest_energy,
                _ => f64::from(i == j) + (q[i] / rest_energy) * (q[j] / (q[0] + rest_energy)),
            })
        });
        Ok(Self {
            rest_energy,
            matrix,
            at_rest,
        })
    }

    pub fn to_event(self, rest: [f64; 4]) -> [f64; 4] {
        if self.at_rest {
            return rest;
        }
        self.matrix
            .map(|row| row.into_iter().zip(rest).map(|(a, b)| a * b).sum())
    }

    /// Expand k_lab^a l_lab^b into rest-frame Cartesian monomials.
    pub(super) fn monomials(self, powers: [u8; 11]) -> BTreeMap<[u8; 11], F> {
        let mut scalar = powers;
        scalar[..8].fill(0);
        let mut out = BTreeMap::from([(scalar, F::from(1.))]);
        for (i, &power) in powers[..8].iter().enumerate() {
            for _ in 0..power {
                let mut next = BTreeMap::<[u8; 11], F>::new();
                for (key, weight) in out {
                    for (j, c) in self.matrix[i % 4]
                        .into_iter()
                        .enumerate()
                        .filter(|(_, c)| *c != 0.)
                    {
                        let mut p = key;
                        p[i / 4 * 4 + j] += 1;
                        *next.entry(p).or_default() += weight * F::from(c);
                    }
                }
                out = next;
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::RealLike;
    #[test]
    fn mixed_tensor_and_transverse_coordinates_in_a_moving_frame() {
        let q = [2.5, 0.3, 0.4, -1.1];
        let frame = KiteFrame::from_momentum(q).unwrap();
        for (actual, expected) in frame
            .to_event([frame.rest_energy, 0., 0., 0.])
            .into_iter()
            .zip(q)
        {
            assert!((actual - expected).abs() < 5e-16);
        }
        let k: [f64; 4] = [-0.4, 0.29, 0.73, -0.14];
        let l: [f64; 4] = [1.05, -0.62, 0.33, 0.79];
        let (kb, lb) = (frame.to_event(k), frame.to_event(l));
        let coords = [
            k[0], k[1], k[2], k[3], l[0], l[1], l[2], l[3], 0.41, -0.17, 0.56,
        ];
        let powers = [0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 0];
        let value: f64 = frame
            .monomials(powers)
            .into_iter()
            .map(|(p, w)| {
                coords
                    .into_iter()
                    .zip(p)
                    .fold(w.to_f64(), |v, (z, n)| v * z.powi(i32::from(n)))
            })
            .sum();
        assert!((value - kb[1] * lb[2] * coords[9]).abs() < 2e-16);
    }
}
