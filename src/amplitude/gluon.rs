use std::array;

use serde::Serialize;

use super::{
    C64, ExternalStates, GG_COLOUR_GRAM,
    born::{Current, Spinor, bilinear, contract, dot, gamma, heavy_currents, slash},
    external::SPINS,
};
use crate::{families::Channel, kinematics::PhaseSpacePoint};

mod compton;
mod evanescent;
pub(crate) use evanescent::{evanescent_spin_states, visit_evanescent_external};
pub use evanescent::gg_cdr_commutator_interference;

#[derive(Clone, Debug, Serialize)]
pub struct GgBornHelicity {
    pub helicities: [i8; 4],
    /// Coefficients of (T^a T^b)_kl and (T^b T^a)_kl respectively.
    pub amplitudes: [C64; 2],
    /// m∂/∂m on internal top propagators at fixed external wavefunctions,
    /// momenta and Htt coupling, in the same ordered colour basis.
    pub internal_mass_insertion: [C64; 2],
    /// Coefficient of [Tᵃ,Tᵇ] for the quark contribution to the gluon
    /// self-energy and three-gluon vertex with H on the open top line.
    /// It applies at any loop-quark mass and is invariant under either
    /// incoming polarization's gauge shift.
    pub light_quark_current: C64,
    /// The s-channel three-gluon Born graph, including the heavy current from
    /// both Higgs placements, in the supplied external polarization gauge.
    pub three_gluon_current: C64,
    pub colour_sum: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct GgBorn {
    #[serde(skip)]
    point: PhaseSpacePoint,
    pub s_hat: f64,
    pub top_mass: f64,
    pub helicities: [GgBornHelicity; 16],
    pub spin_colour_sum: f64,
}

fn slash_vector(e: &Current, x: &Spinor) -> Spinor {
    let g: [Spinor; 4] = array::from_fn(|mu| gamma(mu, x));
    array::from_fn(|j| g[0][j] * e[0] - g[1][j] * e[1] - g[2][j] * e[2] - g[3][j] * e[3])
}

#[derive(Clone, Copy)]
struct Propagator {
    momentum: [f64; 4],
    inverse_denominator: f64,
}

impl Propagator {
    fn apply(&self, x: &Spinor, mass: f64) -> Spinor {
        let px = slash(&self.momentum, x);
        array::from_fn(|i| (px[i] + x[i] * mass) * self.inverse_denominator)
    }

    fn insertion(&self, x: &Spinor, propagated: &Spinor, mass: f64) -> Spinor {
        array::from_fn(|i| {
            (x[i] * mass + propagated[i] * (2.0 * mass * mass)) * self.inverse_denominator
        })
    }
}

struct Tree<'a> {
    point: &'a PhaseSpacePoint,
    left: [Propagator; 3],
    right: [Propagator; 3],
}

impl<'a> Tree<'a> {
    fn new(point: &'a PhaseSpacePoint) -> Self {
        let [p1, p2, pt, ptbar, k] = point.momenta();
        // Momenta entering the line at a gluon 1, gluon 2 or Higgs vertex.
        let incoming = [*p1, *p2, k.map(|v| -v)];
        let squared = [0.0, 0.0, point.higgs_mass().powi(2)];
        let left = array::from_fn(|i| Propagator {
            momentum: array::from_fn(|mu| pt[mu] - incoming[i][mu]),
            inverse_denominator: 1.0 / (squared[i] - 2.0 * dot(pt, &incoming[i])),
        });
        let right = array::from_fn(|i| Propagator {
            momentum: array::from_fn(|mu| incoming[i][mu] - ptbar[mu]),
            inverse_denominator: 1.0 / (squared[i] - 2.0 * dot(ptbar, &incoming[i])),
        });
        Self { point, left, right }
    }

    fn ordered_line(
        &self,
        [a, b, c]: [usize; 3],
        ubar: &Spinor,
        v: &Spinor,
        vertex: impl Fn(usize, &Spinor) -> Spinor,
    ) -> (C64, C64) {
        let m = self.point.top_mass();
        let last = vertex(c, v);
        let right = self.right[c].apply(&last, m);
        let dm_right = self.right[c].insertion(&last, &right, m);
        let middle = vertex(b, &right);
        let left = self.left[a].apply(&middle, m);
        let dm_left = self.left[a].insertion(&middle, &left, m);
        let right_ct = self.left[a].apply(&vertex(b, &dm_right), m);
        let mass_insertion = array::from_fn(|i| dm_left[i] + right_ct[i]);
        (
            bilinear(ubar, &vertex(a, &left)),
            bilinear(ubar, &vertex(a, &mass_insertion)),
        )
    }

    fn ordered_amplitudes(&self, ext: [&Spinor; 4]) -> ([C64; 2], [C64; 2], C64, C64) {
        let [e1, e2, ubar, v] = ext;
        let [p1, p2, _, _, k] = self.point.momenta();
        let (h, dmh) = heavy_currents(
            ubar,
            v,
            k,
            self.point.top_mass(),
            self.left[2].inverse_denominator,
            self.right[2].inverse_denominator,
        );
        let pair = contract(e1, e2);
        let e1_p2 = contract(e1, &p2.map(|x| C64::new(x, 0.)));
        let e2_p1 = contract(e2, &p1.map(|x| C64::new(x, 0.)));
        let s = 2.0 * dot(p1, p2);
        // All-incoming three-gluon vertex contracted on physical external
        // polarizations. Contracting e1→p1 leaves s e2 up to q=p1+p2.
        let three_gluon = array::from_fn(|mu| {
            (pair * (p1[mu] - p2[mu]) + e2[mu] * e1_p2 * 2.0 - e1[mu] * e2_p1 * 2.0) / s
        });
        let s_channel = contract(&h, &three_gluon);
        let s_channel_dm = contract(&dmh, &three_gluon);
        let transverse_polarizations = pair - e1_p2 * e2_p1 * (2.0 / s);
        let beam_difference = array::from_fn(|mu| C64::new(p1[mu] - p2[mu], 0.0));
        let light_quark_current = transverse_polarizations * contract(&h, &beam_difference) / s;
        // The s-channel colour commutator contributes opposite signs. Each
        // primitive contains all three placements of H on the heavy line.
        let mut amplitude = [s_channel, -s_channel];
        let mut insertion = [s_channel_dm, -s_channel_dm];
        for (order, [first, second]) in [[0, 1], [1, 0]].into_iter().enumerate() {
            for vertices in [[2, first, second], [first, 2, second], [first, second, 2]] {
                let (v, dm) = self.ordered_line(vertices, ubar, v, |i, x| match i {
                    0 => slash_vector(e1, x),
                    1 => slash_vector(e2, x),
                    _ => *x,
                });
                amplitude[order] += v;
                insertion[order] += dm;
            }
        }
        (amplitude, insertion, light_quark_current, s_channel)
    }
}

impl GgBorn {
    pub fn phase_space_point(&self) -> &PhaseSpacePoint { &self.point }
    /// Contravariant J^μ=ū(p_t)γ^μv(p_tbar) for all 16 physical helicity
    /// rows, in the momentum units of this event and the native Born phase.
    pub fn top_vector_currents(&self) -> Result<[[C64; 4]; 16], String> {
        let states = ExternalStates::from_point(Channel::Gg, &self.point)?;
        let top: [[C64; 4]; 4] = array::from_fn(|i| {
            array::from_fn(|mu| bilinear(&states.top_bar[i >> 1], &gamma(mu, &states.antitop[i & 1])))
        });
        Ok(array::from_fn(|i| top[i & 3]))
    }
    pub fn at(momenta: [[f64; 4]; 5], mt: f64, mh: f64) -> Result<Self, String> {
        Self::from_point(&PhaseSpacePoint::new(momenta, mt, mh).map_err(|e| e.to_string())?)
    }

    pub fn from_point(point: &PhaseSpacePoint) -> Result<Self, String> {
        let tree = Tree::new(point);
        let states = ExternalStates::from_point(Channel::Gg, point)?;
        let helicities = array::from_fn(|index| {
            let [a, b, c, d] = [index >> 3, (index >> 2) & 1, (index >> 1) & 1, index & 1];
            let ext = [
                &states.beam1[a],
                &states.beam2[b],
                &states.top_bar[c],
                &states.antitop[d],
            ];
            let (amplitudes, internal_mass_insertion, light_quark_current, three_gluon_current) =
                tree.ordered_amplitudes(ext);
            let [v, w] = amplitudes;
            let colour_sum = GG_COLOUR_GRAM[0][0] * (v.norm_squared() + w.norm_squared())
                + 2.0 * GG_COLOUR_GRAM[0][1] * (v.conj() * w).re;
            GgBornHelicity {
                helicities: [a, b, c, d].map(|i| SPINS[i].integer()),
                amplitudes,
                internal_mass_insertion,
                light_quark_current,
                three_gluon_current,
                colour_sum,
            }
        });
        let spin_colour_sum: f64 = helicities.iter().map(|h| h.colour_sum).sum();
        if !spin_colour_sum.is_finite() {
            return Err("non-finite gg Born".into());
        }
        Ok(Self {
            point: point.clone(),
            s_hat: 2.0 * dot(&point.momenta()[0], &point.momenta()[1]),
            top_mass: point.top_mass(),
            helicities,
            spin_colour_sum,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::amplitude::{QqBorn, born::tests::event};

    #[test]
    fn both_gluon_wards_and_bose_exchange_per_ordered_primitive() {
        let p = event();
        let point = PhaseSpacePoint::new(p, 1., 0.75).unwrap();
        let tree = Tree::new(&point);
        let states = ExternalStates::from_point(Channel::Gg, &point).unwrap();
        let p1 = p[0].map(|x| C64::new(x, 0.));
        let p2 = p[1].map(|x| C64::new(x, 0.));
        let mut swapped = p;
        swapped.swap(0, 1);
        let other = GgBorn::at(swapped, 1., 0.75).unwrap();
        for (index, h) in GgBorn::from_point(&point)
            .unwrap()
            .helicities
            .into_iter()
            .enumerate()
        {
            let [e1, e2, u, v] = states.helicity(h.helicities).unwrap();
            for ward in [[&p1, e2, u, v], [e1, &p2, u, v]] {
                let (amplitudes, _, light, _) = tree.ordered_amplitudes(ward);
                for value in [amplitudes[0], amplitudes[1], light] {
                    assert!(
                        value.norm_squared().sqrt() < 2e-13,
                        "Ward residual {value:?}"
                    );
                }
            }
            let exchange = (index & 3) | ((index & 4) << 1) | ((index & 8) >> 1);
            for j in 0..2 {
                let residual = h.amplitudes[j] - other.helicities[exchange].amplitudes[1 - j];
                assert!(residual.norm_squared().sqrt() < 2e-13);
            }
        }
    }

    #[test]
    fn spin_sums_and_transverse_triangle_are_lorentz_invariant() {
        let p = event();
        let beta = 0.37_f64;
        let boost = 1.0 / (1. - beta * beta).sqrt();
        let moving = p.map(|[e, x, y, z]| [boost * (e + beta * x), boost * (x + beta * e), y, z]);
        let states = |p| {
            let qq = QqBorn::at(p, 1., 0.75).unwrap();
            let gg = GgBorn::at(p, 1., 0.75).unwrap();
            let overlap = gg.helicities.iter().fold(C64::default(), |a, h| {
                a + (h.amplitudes[0] - h.amplitudes[1]).conj() * h.light_quark_current
            });
            [
                qq.spin_colour_sum,
                gg.spin_colour_sum,
                overlap.re,
                overlap.im,
            ]
        };
        for (a, b) in states(p).into_iter().zip(states(moving)) {
            assert!((a - b).abs() < 2e-12);
        }
    }

    // Uncontracted Feynman-rule propagators allow the internal mass to vary
    // independently of the fixed external spinors and momenta.
    fn propagator(p: [f64; 4], m: f64, v: &Spinor) -> Spinor {
        let pv = slash(&p, v);
        let den = dot(&p, &p) - m * m;
        array::from_fn(|i| (pv[i] + v[i] * m) / den)
    }

    fn direct_heavy(p: &[[f64; 4]; 5], m: f64, u: &Spinor, v: &Spinor) -> Current {
        let [_, _, pt, tb, k] = p;
        let rt = array::from_fn(|i| pt[i] + k[i]);
        let rb = array::from_fn(|i| -tb[i] - k[i]);
        let right = propagator(rb, m, v);
        array::from_fn(|mu| {
            bilinear(u, &propagator(rt, m, &gamma(mu, v))) + bilinear(u, &gamma(mu, &right))
        })
    }

    fn direct_gg(p: &[[f64; 4]; 5], m: f64, [e1, e2, u, v]: [&Spinor; 4]) -> [C64; 2] {
        let [p1, p2, pt, _, k] = p;
        let inp = [*p1, *p2, k.map(|x| -x)];
        let e = [e1, e2];
        let vertex = |i: usize, col: &Spinor| {
            if i == 2 {
                *col
            } else {
                slash_vector(e[i], col)
            }
        };
        let chain = |a: usize, b: usize, c: usize| {
            let r = array::from_fn(|mu| pt[mu] - inp[a][mu]);
            let t = array::from_fn(|mu| r[mu] - inp[b][mu]);
            let right = vertex(b, &propagator(t, m, &vertex(c, v)));
            bilinear(u, &vertex(a, &propagator(r, m, &right)))
        };
        let three = array::from_fn(|mu| {
            (contract(e1, e2) * (p1[mu] - p2[mu])
                + e2[mu] * contract(e1, &p2.map(|x| C64::new(x, 0.))) * 2.
                - e1[mu] * contract(e2, &p1.map(|x| C64::new(x, 0.))) * 2.)
                / (2. * dot(p1, p2))
        });
        let s = contract(&three, &direct_heavy(p, m, u, v));
        [
            s + chain(0, 1, 2) + chain(0, 2, 1) + chain(2, 0, 1),
            -s + chain(1, 0, 2) + chain(1, 2, 0) + chain(2, 1, 0),
        ]
    }

    #[test]
    fn all_internal_mass_insertions_match_finite_differences() {
        let p = event();
        let m = 1.;
        let step = 2e-5;
        let point = PhaseSpacePoint::new(p, m, 0.75).unwrap();
        let gs = ExternalStates::from_point(Channel::Gg, &point).unwrap();
        let qs = ExternalStates::from_point(Channel::Qqbar, &point).unwrap();
        let qq = QqBorn::from_point(&point).unwrap();
        let s = 2. * dot(&p[0], &p[1]);
        for (i, h) in GgBorn::from_point(&point)
            .unwrap()
            .helicities
            .into_iter()
            .enumerate()
        {
            let g = gs.helicity(h.helicities).unwrap();
            let plus = direct_gg(&p, m + step, g);
            let minus = direct_gg(&p, m - step, g);
            let tree = direct_gg(&p, m, g);
            for j in 0..2 {
                assert!((tree[j] - h.amplitudes[j]).norm_squared().sqrt() < 2e-13);
                let dm = (plus[j] - minus[j]) * (m / (2. * step));
                assert!((dm - h.internal_mass_insertion[j]).norm_squared().sqrt() < 2e-8);
            }
            let [q, qb, u, v] = qs.helicity(h.helicities).unwrap();
            let current = array::from_fn(|mu| bilinear(qb, &gamma(mu, q)));
            let fixed = |mass| contract(&current, &direct_heavy(&p, mass, u, v)) / s;
            let dm = (fixed(m + step) - fixed(m - step)) * (m / (2. * step));
            assert!(
                (fixed(m) - qq.helicities[i].amplitude)
                    .norm_squared()
                    .sqrt()
                    < 2e-13
            );
            assert!(
                (dm - qq.helicities[i].internal_mass_insertion)
                    .norm_squared()
                    .sqrt()
                    < 2e-8
            );
        }
    }
}
