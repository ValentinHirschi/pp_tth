use super::network::Inputs;
use crate::amplitude::{C64, colour_generator};
use std::sync::{Arc, LazyLock};

pub(super) struct Clifford {
    pub dim: usize,
    pub spin: usize,
    pub copies: usize,
    gamma: Vec<C64>,
}

impl Clifford {
    pub fn new(dim: usize) -> Result<Self, String> {
        if !(4..=10).contains(&dim) {
            return Err(format!("unsupported spin dimension {dim}"));
        }
        // Embed odd numbers of extra directions in the next even Clifford
        // algebra. This makes traces of every nontrivial antisymmetric blade zero.
        let copies = 1 << (dim - 4).div_ceil(2);
        let spin = 4 * copies;
        let mut gamma = vec![C64::default(); dim * spin * spin];
        let one = C64::new(1., 0.);
        let i = C64::new(0., 1.);
        for x in 0..copies {
            for (mu, entries) in [
                [(0, 2, one), (1, 3, one), (2, 0, one), (3, 1, one)],
                [(0, 3, one), (1, 2, one), (2, 1, -one), (3, 0, -one)],
                [(0, 3, -i), (1, 2, i), (2, 1, i), (3, 0, -i)],
                [(0, 2, one), (1, 3, -one), (2, 0, -one), (3, 1, one)],
            ]
            .into_iter()
            .enumerate()
            {
                for (r, c, v) in entries {
                    gamma[(mu * spin + x * 4 + r) * spin + x * 4 + c] = v;
                }
            }
        }
        for j in 0..dim - 4 {
            let bit = 1 << (j / 2);
            for c in 0..copies {
                let r = c ^ bit;
                let prefix = if (c & (bit - 1)).count_ones() % 2 == 0 {
                    one
                } else {
                    -one
                };
                let sigma = if j % 2 == 0 {
                    one
                } else if c & bit == 0 {
                    i
                } else {
                    -i
                };
                for a in 0..4 {
                    let chirality = if a < 2 { -1. } else { 1. };
                    gamma[((4 + j) * spin + r * 4 + a) * spin + c * 4 + a] =
                        i * prefix * sigma * chirality;
                }
            }
        }
        Ok(Self {
            dim,
            spin,
            copies,
            gamma,
        })
    }
    pub fn element(&self, mu: usize, r: usize, c: usize) -> C64 {
        self.gamma[(mu * self.spin + r) * self.spin + c]
    }
}

static STRUCTURE: LazyLock<[[[C64; 8]; 8]; 8]> = LazyLock::new(|| {
    std::array::from_fn(|a| {
        std::array::from_fn(|b| {
            std::array::from_fn(|c| {
                let mut trace = C64::default();
                for r in 0..3 {
                    for s in 0..3 {
                        for t in 0..3 {
                            trace += (colour_generator(a, r, s) * colour_generator(b, s, t)
                                - colour_generator(b, r, s) * colour_generator(a, s, t))
                                * colour_generator(c, t, r);
                        }
                    }
                }
                trace * C64::new(0., -2.) // [T^a,T^b] = i f^{abc} T^c.
            })
        })
    })
});

#[derive(Clone)]
pub(super) enum TensorLeaf {
    Number(C64),
    TopMass,
    Edge(usize),
    Momentum(usize),
    Metric(bool),
    Gamma,
    Generator,
    Structure,
    FermionPair(usize, usize),
    Polarization(usize),
    EvanescentBorn(Arc<super::evanescent::EvanescentDensity>),
    ColourState,
    /// Exact Born spin density on the four external ports; only the exact
    /// evaluator (`network::exact`) supplies its values.
    Density,
}

impl TensorLeaf {
    pub fn value(&self, index: &[usize], c: &Clifford, input: &Inputs<'_>) -> C64 {
        let real = |x| C64::new(x, 0.);
        match self {
            Self::Number(x) => *x,
            Self::TopMass => real(input.top_mass),
            Self::Momentum(k) => real(input.momenta[*k].get(index[0]).copied().unwrap_or(0.)),
            Self::Edge(k) => real(input.edges[*k][index[0]]),
            Self::Metric(lorentz) => real(if index[0] != index[1] {
                0.
            } else if *lorentz && index[0] > 0 {
                -1.
            } else {
                1.
            }),
            Self::Gamma => c.element(index[2], index[0], index[1]),
            // HEPKit orders the matrix as (adjoint,fundamental,dual).
            // Our amplitudes use the external antifermion as the column,
            // which transposes the colour generators relative to that table.
            Self::Generator => colour_generator(index[0], index[2], index[1]),
            // Transposition reverses the commutator:
            // [Tᵃᵀ,Tᵇᵀ] = −i fᵃᵇᶜ Tᶜᵀ. Both tables must use the same basis.
            Self::Structure => -STRUCTURE[index[0]][index[1]][index[2]],
            Self::FermionPair(a, b) => {
                if index[0] / 4 != index[1] / 4 {
                    return C64::default();
                }
                input.states[*a][index[2]][index[0] % 4] * input.states[*b][index[3]][index[1] % 4]
                    / c.copies as f64
            }
            Self::Polarization(a) => input.states[*a][index[1]]
                .get(index[0])
                .copied()
                .unwrap_or_default(),
            Self::EvanescentBorn(density) => density.element(index, input.colours),
            Self::ColourState => real(1.),
            Self::Density => C64::default(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn higher_dimensional_gamma_matrices_have_the_minkowski_clifford_algebra() {
        for d in 4..=8 {
            let c = Clifford::new(d).unwrap();
            for mu in 0..d {
                for nu in mu..d {
                    for r in 0..c.spin {
                        for s in 0..c.spin {
                            let anti = (0..c.spin)
                                .map(|j| {
                                    c.element(mu, r, j) * c.element(nu, j, s)
                                        + c.element(nu, r, j) * c.element(mu, j, s)
                                })
                                .fold(C64::default(), |a, b| a + b);
                            assert_eq!(
                                anti,
                                C64::new(
                                    if mu == nu && r == s {
                                        if mu == 0 { 2. } else { -2. }
                                    } else {
                                        0.
                                    },
                                    0.
                                )
                            );
                        }
                    }
                }
            }
        }
    }
}
