use feynkit_kinematics::{FourMomentum, Helicity, WavefunctionKind};
use symbolica::domains::float::Complex;

use crate::{families::Channel, kinematics::PhaseSpacePoint};

pub type C64 = Complex<f64>;
pub(super) const SPINS: [Helicity; 2] = [Helicity::MINUS, Helicity::PLUS];

/// Physical external HEPKit wavefunctions, in fixed order (minus, plus).
/// Lorentz components are contravariant. Barred spinors already include γ⁰.
#[derive(Clone, Debug)]
pub struct ExternalStates {
    pub beam1: [[C64; 4]; 2],
    pub beam2: [[C64; 4]; 2],
    pub top_bar: [[C64; 4]; 2],
    pub antitop: [[C64; 4]; 2],
}

pub(super) fn external_states(
    p: [f64; 4],
    kind: WavefunctionKind,
) -> Result<[[C64; 4]; 2], String> {
    let momentum = FourMomentum::from(p);
    let state = |helicity| {
        let wf = momentum
            .wavefunction(kind, helicity)
            .map_err(|e| e.to_string())?;
        wf.components()
            .try_into()
            .map_err(|_| format!("expected four components for {kind:?}"))
    };
    Ok([state(SPINS[0])?, state(SPINS[1])?])
}

impl ExternalStates {
    pub fn from_point(channel: Channel, point: &PhaseSpacePoint) -> Result<Self, String> {
        use WavefunctionKind::*;
        let (left, right) = match channel {
            Channel::Qqbar => (U, VBar),
            Channel::Gg => (Epsilon, Epsilon),
        };
        let [p1, p2, pt, ptbar, _] = point.momenta();
        Ok(Self {
            beam1: external_states(*p1, left)?,
            beam2: external_states(*p2, right)?,
            top_bar: external_states(*pt, UBar)?,
            antitop: external_states(*ptbar, V)?,
        })
    }

    /// Return the four external wavefunctions for this signed helicity tuple.
    pub fn helicity(&self, helicities: [i8; 4]) -> Result<[&[C64; 4]; 4], String> {
        let index = |h| match h {
            -1 => Ok(0),
            1 => Ok(1),
            other => Err(format!("invalid external helicity {other}")),
        };
        let [a, b, c, d] = helicities;
        Ok([
            &self.beam1[index(a)?],
            &self.beam2[index(b)?],
            &self.top_bar[index(c)?],
            &self.antitop[index(d)?],
        ])
    }
}

/// Colour basis [Tᵃ_ji Tᵃ_kl, δji δkl]. The Born occupies the first slot.
pub const QQBAR_COLOUR_GRAM: [[f64; 2]; 2] = [[2., 0.], [0., 9.]];
/// Colour basis [(TᵃTᵇ)_kl, (TᵇTᵃ)_kl, δab δkl]. The Born
/// occupies the first two slots. Tr(TᵃTᵇ) = δab/2.
pub const GG_COLOUR_GRAM: [[f64; 3]; 3] = [
    [16. / 3., -2. / 3., 4.],
    [-2. / 3., 16. / 3., 4.],
    [4., 4., 24.],
];

/// Sum of the conjugate left amplitude times the right amplitude over colours.
pub fn colour_inner_product<const N: usize>(
    left: &[C64; N],
    gram: &[[f64; N]; N],
    right: &[C64; N],
) -> C64 {
    let mut product = C64::default();
    for (l, weights) in left.iter().zip(gram) {
        for (weight, r) in weights.iter().zip(right) {
            product += l.conj() * r * weight;
        }
    }
    product
}

/// Basis values at fixed zero-based external colour indices (q, q̄, t, t̄).
pub fn qqbar_colour_components([i, j, k, l]: [usize; 4]) -> Result<[C64; 2], String> {
    if [i, j, k, l].into_iter().any(|a| a >= 3) {
        return Err("fundamental colour index outside 0..3".into());
    }
    let singlet = f64::from(i == j && k == l);
    let exchange = f64::from(k == i && j == l);
    Ok([
        C64::new((exchange - singlet / 3.0) / 2.0, 0.),
        C64::new(singlet, 0.),
    ])
}

/// Fundamental T^a=λ^a/2 in the standard Gell-Mann basis, a=0,...,7.
/// External row and column indices run from zero through two.
pub fn colour_generator(a: usize, i: usize, j: usize) -> C64 {
    let (real, imag) = match (a, i, j) {
        (0, 0, 1) | (0, 1, 0) | (3, 0, 2) | (3, 2, 0) | (5, 1, 2) | (5, 2, 1) | (2, 0, 0) => {
            (0.5, 0.)
        }
        (2, 1, 1) => (-0.5, 0.),
        (1, 0, 1) | (4, 0, 2) | (6, 1, 2) => (0., -0.5),
        (1, 1, 0) | (4, 2, 0) | (6, 2, 1) => (0., 0.5),
        (7, 0, 0) | (7, 1, 1) => (0.5 / 3.0_f64.sqrt(), 0.),
        (7, 2, 2) => (-1.0 / 3.0_f64.sqrt(), 0.),
        _ => (0., 0.),
    };
    C64::new(real, imag)
}

/// Basis values at fixed zero-based external colour indices (g1, g2, t, t̄).
pub fn gg_colour_components([a, b, k, l]: [usize; 4]) -> Result<[C64; 3], String> {
    if a >= 8 || b >= 8 || k >= 3 || l >= 3 {
        return Err("gg colour index outside its representation".into());
    }
    let ordered = |a, b| {
        (0..3).fold(C64::default(), |v, m| {
            v + colour_generator(a, k, m) * colour_generator(b, m, l)
        })
    };
    Ok([
        ordered(a, b),
        ordered(b, a),
        C64::new(f64::from(a == b && k == l), 0.),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    fn check_gram<const N: usize>(
        incoming_colours: usize,
        components: fn([usize; 4]) -> Result<[C64; N], String>,
        target: [[f64; N]; N],
    ) {
        let mut gram = [[C64::default(); N]; N];
        for a in 0..incoming_colours {
            for b in 0..incoming_colours {
                for k in 0..3 {
                    for l in 0..3 {
                        let basis = components([a, b, k, l]).unwrap();
                        for i in 0..N {
                            for j in 0..N {
                                gram[i][j] += basis[i].conj() * basis[j];
                            }
                        }
                    }
                }
            }
        }
        for i in 0..N {
            for j in 0..N {
                assert!(
                    (gram[i][j] - C64::new(target[i][j], 0.))
                        .norm_squared()
                        .sqrt()
                        < 2e-13
                );
            }
        }
    }

    #[test]
    fn fundamental_and_adjoint_colour_sums() {
        check_gram(3, qqbar_colour_components, QQBAR_COLOUR_GRAM);
        check_gram(8, gg_colour_components, GG_COLOUR_GRAM);
    }
}
