use std::array;

use serde::Serialize;

use super::{C64, ExternalStates, QQBAR_COLOUR_GRAM, external::SPINS};
use crate::{families::Channel, kinematics::PhaseSpacePoint};

pub(super) type Spinor = [C64; 4];
pub(super) type Current = [C64; 4];

// Sum of |T^a_ji T^a_kl|² over all four colours, Tr(T^a T^b)=δab/2.
const COLOUR_NORM: f64 = QQBAR_COLOUR_GRAM[0][0];

#[derive(Clone, Debug, Serialize)]
pub struct BornHelicity {
    pub helicities: [i8; 4],
    /// Coefficient of the sole octet colour tensor, in HEPKit spinor phases.
    pub amplitude: C64,
    /// m∂/∂m on the internal top propagators, keeping external states,
    /// momenta and the Htt vertex fixed.
    pub internal_mass_insertion: C64,
    /// Two colour-stripped currents for the g*(p) g*(r) H triangle, with
    /// r=−pt−ptbar. Dot products use momenta and fermion currents in mt units.
    /// Includes the gluon propagators and the common physical factor 1/mt.
    pub heavy_triangle_currents: [C64; 2],
    /// Sum over external colours at fixed external helicities.
    pub colour_sum: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct QqBorn {
    pub s_hat: f64,
    pub top_mass: f64,
    /// Dimensionless s, tt̄ invariant u, and Higgs mass squared.
    pub closed_top_invariants: [f64; 3],
    pub helicities: [BornHelicity; 16],
    pub spin_colour_sum: f64,
    /// Coefficient of ε in the CDR spin- and colour-summed Born. The
    /// four-dimensional helicity rows themselves are in the HV scheme.
    pub cdr_spin_colour_sum_eps: f64,
    /// Coefficient of ε in Re⟨Born|m ∂_internal Born⟩ (spin/colour sum).
    pub cdr_mass_interference_eps: f64,
    /// Coefficient of ε in the CDR spin/colour sum ⟨Born|triangle metric current⟩.
    pub cdr_born_triangle_metric_eps: f64,
}

pub(super) fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

pub(super) fn contract(a: &Current, b: &Current) -> C64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

/// Acts with the contravariant chiral-basis gamma matrix on a column spinor.
pub(super) fn gamma(mu: usize, x: &Spinor) -> Spinor {
    let i = C64::new(0.0, 1.0);
    match mu {
        0 => [x[2], x[3], x[0], x[1]],
        1 => [x[3], x[2], -x[1], -x[0]],
        2 => [-i * x[3], i * x[2], i * x[1], -i * x[0]],
        3 => [x[2], -x[3], -x[0], x[1]],
        _ => unreachable!("four-dimensional external Dirac algebra"),
    }
}

pub(super) fn slash(p: &[f64; 4], x: &Spinor) -> Spinor {
    let g: [Spinor; 4] = array::from_fn(|mu| gamma(mu, x));
    array::from_fn(|j| g[0][j] * p[0] - g[1][j] * p[1] - g[2][j] * p[2] - g[3][j] * p[3])
}

/// The adjoint is already provided by HEPKit.
pub(super) fn bilinear(row: &Spinor, column: &Spinor) -> C64 {
    row[0] * column[0] + row[1] * column[1] + row[2] * column[2] + row[3] * column[3]
}

pub(super) fn heavy_currents(
    top_bar: &Spinor,
    antitop: &Spinor,
    k: &[f64; 4],
    mass: f64,
    top_propagator: f64,
    antitop_propagator: f64,
) -> (Current, Current) {
    let k_v = slash(k, antitop);
    let right = array::from_fn(|j| antitop[j] * (2.0 * mass) - k_v[j]);
    let scalar = bilinear(top_bar, antitop);
    // The two Higgs emissions give A (2m+k/) γ^μ + B γ^μ (2m−k/).
    // Moving k/ to the right leaves 2 A k^μ and a common vector current.
    let vector = array::from_fn::<_, 4, _>(|mu| bilinear(top_bar, &gamma(mu, &right)));
    let emit = |a: f64, b: f64| {
        array::from_fn::<_, 4, _>(|mu| vector[mu] * (a + b) + scalar * (2.0 * a * k[mu]))
    };
    let current = emit(top_propagator, antitop_propagator);
    // In each original numerator only the explicit internal mass changes.
    // m ∂(1/D)/∂m = 2m²/D² for either denominator at fixed four-momentum.
    let denominator_ct = emit(
        2.0 * mass.powi(2) * top_propagator.powi(2),
        2.0 * mass.powi(2) * antitop_propagator.powi(2),
    );
    let mass_insertion = array::from_fn(|mu| {
        denominator_ct[mu]
            + bilinear(top_bar, &gamma(mu, antitop))
                * (mass * (top_propagator + antitop_propagator))
    });
    (current, mass_insertion)
}

impl QqBorn {
    pub fn at(momenta: [[f64; 4]; 5], mt: f64, mh: f64) -> Result<Self, String> {
        let point = PhaseSpacePoint::new(momenta, mt, mh).map_err(|e| e.to_string())?;
        Self::from_point(&point)
    }

    pub fn from_point(point: &PhaseSpacePoint) -> Result<Self, String> {
        let [p1, p2, pt, ptbar, k] = point.momenta();
        let mt = point.top_mass();
        let k2 = point.higgs_mass().powi(2);
        let s_hat = 2.0 * dot(p1, p2);
        let mt2 = mt * mt;
        let q = array::from_fn(|i| C64::new((p1[i] + p2[i]) / mt, 0.));
        let recoil = array::from_fn(|i| C64::new(-(pt[i] + ptbar[i]) / mt, 0.));
        let s = point.invariants().s12;
        let tt = dot(pt, ptbar);
        let pair_s = 2.0 + 2.0 * tt / mt2;
        let triangle_factor = 1.0 / (mt * mt2 * s * pair_s);
        let tk = dot(pt, k);
        let tbk = dot(ptbar, k);
        let a = 1.0 / (2.0 * tk + k2);
        let b = 1.0 / (2.0 * tbk + k2);
        let ExternalStates {
            beam1: u,
            beam2: vbar,
            top_bar: ubar,
            antitop: v,
        } = ExternalStates::from_point(Channel::Qqbar, point)?;
        let zero = C64::new(0.0, 0.0);
        let light: [[Current; 2]; 2] = array::from_fn(|i| {
            array::from_fn(|j| {
                if i == j {
                    // Exact chirality selection for the massless initial current.
                    [zero; 4]
                } else {
                    array::from_fn(|mu| bilinear(&vbar[j], &gamma(mu, &u[i])))
                }
            })
        });
        let heavy = array::from_fn::<_, 2, _>(|i| {
            array::from_fn::<_, 2, _>(|j| heavy_currents(&ubar[i], &v[j], k, mt, a, b))
        });
        let top_vector = array::from_fn::<_, 2, _>(|i| {
            array::from_fn::<_, 2, _>(|j| {
                array::from_fn::<_, 4, _>(|mu| bilinear(&ubar[i], &gamma(mu, &v[j])))
            })
        });
        let helicities = array::from_fn(|index| {
            let spins = [index >> 3, (index >> 2) & 1, (index >> 1) & 1, index & 1];
            let (h, dm) = &heavy[spins[2]][spins[3]];
            let j = &light[spins[0]][spins[1]];
            let amplitude = contract(j, h) / s_hat;
            let l = &top_vector[spins[2]][spins[3]];
            BornHelicity {
                helicities: spins.map(|i| SPINS[i].integer()),
                amplitude,
                internal_mass_insertion: contract(j, dm) / s_hat,
                heavy_triangle_currents: [
                    contract(j, l) * triangle_factor,
                    contract(j, &recoil) * contract(l, &q) * triangle_factor,
                ],
                colour_sum: COLOUR_NORM * amplitude.norm_squared(),
            }
        });
        let spin_colour_sum = helicities.iter().map(|h| h.colour_sum).sum();

        // CDR contributes D−4 = −2ε additional exchanged-gluon directions.
        // For each such a, L_aa=4p1·p2 and H_aa is the single Dirac trace
        // (A+B)^2 Tr[(pt/−m)(2m−k/)(ptbar/−m)(2m−k/)].
        let trace = 4.0 * mt2 * (tt + mt2 + tk + tbk) + 2.0 * tk * tbk - (tt - mt2) * k2;
        let heavy_aa = 4.0 * (a + b).powi(2) * trace;
        let cdr_spin_colour_sum_eps = -2.0 * COLOUR_NORM * (2.0 * s_hat) * heavy_aa / s_hat.powi(2);
        // Half the internal-mass derivative of the extra-dimensional square:
        // the propagator denominators vary with M² and its Dirac numerator
        // contains (m_external + M_internal − k/) at fixed external spinors.
        let cdr_mass_interference_eps = -16. * COLOUR_NORM * (a + b).powi(2) / s_hat
            * (2. * mt2 * (a * a + b * b) / (a + b) * trace + mt2 * (2. * (tt + mt2) + tk + tbk));
        let mixed_aa = (a + b) * 4.0 * mt * (2.0 * (tt + mt2) + tk + tbk);
        let cdr_born_triangle_metric_eps = -4.0 * COLOUR_NORM * mixed_aa * triangle_factor;
        if ![
            s_hat,
            spin_colour_sum,
            cdr_spin_colour_sum_eps,
            cdr_mass_interference_eps,
        ]
        .into_iter()
        .all(f64::is_finite)
        {
            return Err("non-finite q qbar Born at supplied physical kinematics".into());
        }
        Ok(Self {
            s_hat,
            top_mass: mt,
            closed_top_invariants: [s, pair_s, k2 / mt2],
            helicities,
            spin_colour_sum,
            cdr_spin_colour_sum_eps,
            cdr_mass_interference_eps,
            cdr_born_triangle_metric_eps,
        })
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::super::external::external_states;
    use super::*;
    use feynkit_kinematics::WavefunctionKind;

    // Non-coplanar with the beam. Give both heavy particles independent
    // three-momenta; the recoil fixes the Higgs and the beam energies.
    pub(in crate::amplitude) fn event() -> [[f64; 4]; 5] {
        let on_shell = |m: f64, x: f64, y: f64, z: f64| [m.hypot(x).hypot(y).hypot(z), x, y, z];
        let top = on_shell(1.0, 0.7, 0.3, 0.4);
        let antitop = on_shell(1.0, -0.35, 0.60, -0.18);
        let higgs = on_shell(
            0.75,
            -top[1] - antitop[1],
            -top[2] - antitop[2],
            -top[3] - antitop[3],
        );
        let e = 0.5 * (top[0] + antitop[0] + higgs[0]);
        [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], top, antitop, higgs]
    }

    #[test]
    fn conserved_currents_for_all_spins() {
        let [p1, p2, pt, ptbar, k] = event();
        let q = array::from_fn(|i| C64::new(p1[i] + p2[i], 0.0));
        let a = 1.0 / (2.0 * dot(&pt, &k) + dot(&k, &k));
        let b = 1.0 / (2.0 * dot(&ptbar, &k) + dot(&k, &k));
        for ubar in external_states(pt, WavefunctionKind::UBar).unwrap() {
            for v in external_states(ptbar, WavefunctionKind::V).unwrap() {
                let h = heavy_currents(&ubar, &v, &k, 1.0, a, b).0;
                assert!(contract(&q, &h).norm_squared().sqrt() < 2e-13);
            }
        }
        for vbar in external_states(p2, WavefunctionKind::VBar).unwrap() {
            for u in external_states(p1, WavefunctionKind::U).unwrap() {
                let j = array::from_fn(|mu| bilinear(&vbar, &gamma(mu, &u)));
                assert!(contract(&q, &j).norm_squared().sqrt() < 2e-13);
            }
        }
    }

    #[test]
    fn external_parity_chirality_and_mass_dimension() {
        let p = event();
        let mirror = p.map(|[e, x, y, z]| [e, -x, -y, -z]);
        let scale = 7.0;
        let scaled = p.map(|q| q.map(|v| v * scale));
        let b = QqBorn::at(p, 1.0, 0.75).unwrap();
        let parity = QqBorn::at(mirror, 1.0, 0.75).unwrap();
        let dilated = QqBorn::at(scaled, scale, 0.75 * scale).unwrap();
        for (i, row) in b.helicities.iter().enumerate() {
            for other in [
                parity.helicities[15 - i].colour_sum,
                dilated.helicities[i].colour_sum * scale * scale,
            ] {
                assert!((row.colour_sum - other).abs() < 2e-13 * b.spin_colour_sum);
            }
            if row.helicities[0] == row.helicities[1] {
                assert_eq!(row.colour_sum, 0.0);
            }
        }
    }
}
