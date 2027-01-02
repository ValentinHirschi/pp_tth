//! Infrared poles of massive amplitudes through two loops, for any N and n_l.
//!
//! Anomalous dimensions: Becher, Neubert, arXiv:0904.1021; Ferroglia, Neubert, Pecjak, Yang,
//! arXiv:0907.4791 and 0908.3676.
use crate::colour::{pair, quark_pairs, triple};
use crate::constants::{ca, cf};
use crate::series::*;
use oneloop_live::amplitude::dipoles;
use oneloop_live::kinematics::{Channel, Event, mdot};
use oneloop_live::num::{Constants, Real};
use oneloop_live::poles::functions;

/// Anomalous dimensions as operators on the colour basis, and the part of them that runs with mu.
pub struct Soft<T> {
    gamma0: Operator<T>,
    gamma1: Operator<T>,
    beta0: Ser<T>,
    prime0: Ser<T>,
    prime1: Ser<T>,
}

impl<T: Real> Soft<T> {
    /// `l = ln(mu^2/m_t^2)`.
    pub fn new(event: &Event<T>, l: T, k: &Constants<T>) -> Self {
        let q = T::ratio;
        let gluons = event.channel == Channel::Gg;
        let (cf, ca) = (cf::<T>(), ca::<T>());
        let nl = Ser::real((0, 0, 1), 0, &[T::one()]);
        let (p2, z3) = (k.pi * k.pi, k.zeta3);
        let beta0 = ca.scale(q(11, 3)).add(&nl.scale(q(-2, 3)));
        let cusp1 = ca.scale(q(268, 9) - q(4, 3) * p2).add(&nl.scale(q(-40, 9)));
        let (cff, cfa, cfl) = (cf.mul(&cf), cf.mul(&ca), cf.mul(&nl));
        let top1 = cfa.scale(q(2, 3) * p2 - q(98, 9) - T::int(4) * z3).add(&cfl.scale(q(20, 9)));
        let (beam, beam0, beam1) = if gluons {
            let g = ca.mul(&ca).scale(q(-692, 27) + q(11, 18) * p2 + T::int(2) * z3);
            let g = g.add(&ca.mul(&nl).scale(q(128, 27) - q(1, 9) * p2)).add(&cfl.scale(T::int(2)));
            (&ca, beta0.scale(-T::one()), g)
        } else {
            let g = cff.scale(q(-3, 2) + T::int(2) * p2 - T::int(24) * z3);
            let g = g.add(&cfa.scale(q(-961, 54) - q(11, 6) * p2 + T::int(26) * z3));
            (&cf, cf.scale(T::int(-3)), g.add(&cfl.scale(q(65, 27) + q(1, 3) * p2)))
        };
        let rest0 = beam0.sub(&cf.scale(T::int(2))).scale(T::int(2));
        let rest1 = beam1.add(&top1).scale(T::int(2));

        let w = dipoles(event, l, k.pi, false);
        let leg = |i: usize| &event.sum[1usize << i];
        let c = mdot(leg(2), leg(3));
        let eta = (c + (c * c - T::one()).sqrt()).ln();
        let fun = functions(eta, k, false);
        let pairs: Vec<Operator<T>> = if gluons {
            [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)].iter().map(|(i, j)| operator(&pair(*i, *j))).collect()
        } else {
            quark_pairs().iter().map(operator).collect()
        };
        let mut sum: Operator<T> = std::array::from_fn(|_| vzero());
        for (m, w) in pairs.iter().zip(&w) {
            sum = oadd(&sum, &oscale(m, &Ser::constant(*w)));
        }
        let unit = |f: &Ser<T>| -> Operator<T> {
            std::array::from_fn(|r| std::array::from_fn(|c| if r == c { f.clone() } else { Ser::zero() }))
        };
        let four = Ser::real((0, 0, 0), 0, &[T::int(4)]);
        let gamma0 = oadd(&oscale(&sum, &four), &unit(&rest0));
        let mut gamma1 = oadd(&oscale(&sum, &cusp1), &unit(&rest1));
        gamma1 = oadd(&gamma1, &oscale(&pairs[5], &ca.cscale(fun.f.scale(T::int(-8)))));
        if gluons {
            // Three partons. For quarks this term leads from the octet to the singlet only, which
            // has no interference with the tree at this order.
            let l = (w[2] + w[3] - w[1] - w[4]).re;
            let t = fun.g.scale(T::int(8) * l);
            gamma1 = oadd(&gamma1, &oscale(&operator(&triple()), &Ser::constant(t)));
        }
        let (prime0, prime1) = (beam.scale(T::int(-8)), beam.mul(&cusp1).scale(T::int(-2)));
        Soft { gamma0, gamma1, beta0, prime0, prime1 }
    }

    /// One-loop poles on the tree.
    pub fn one_loop(&self, b: &Vect<T>) -> Vect<T> {
        let double = vmul(b, &self.prime0.scale(T::ratio(1, 4)).shift(-2));
        vadd(&double, &vscale(&apply(&self.gamma0, b), T::ratio(1, 2)).map(|x| x.shift(-1)))
    }

    /// What minimal subtraction takes from the renormalised two-loop amplitude: the poles from
    /// `eps^-4` on, and at `eps^0` the product of one-loop poles with higher orders of `h`, the
    /// one-loop amplitude after subtraction.
    pub fn two_loops(&self, b: &Vect<T>, h: &Vect<T>) -> Vect<T> {
        let q = T::ratio;
        let g = apply(&self.gamma0, b);
        let gg = apply(&self.gamma0, &g);
        let h = [0, 1, 2].map(|k| vorder(h, k));
        let quarter = self.prime0.scale(q(1, 4));
        let p4 = vmul(b, &self.prime0.mul(&self.prime0).scale(q(1, 32)));
        let p3 = vmul(&vsub(&g, &vmul(b, &self.beta0.scale(q(3, 2)))), &self.prime0.scale(q(1, 8)));
        let p2 = vsub(&vscale(&gg, q(1, 8)), &vmul(&g, &self.beta0.scale(q(1, 4))));
        let p2 = vadd(&p2, &vadd(&vmul(b, &self.prime1.scale(q(1, 16))), &vmul(&h[0], &quarter)));
        let mixed = |k: usize| {
            vadd(&vscale(&apply(&self.gamma0, &h[k]), q(1, 2)), &vmul(&h[k + 1], &quarter))
        };
        let p1 = vadd(&vscale(&apply(&self.gamma1, b), q(1, 4)), &mixed(0));
        let mut sum = mixed(1);
        for (p, e) in [(p4, -4), (p3, -3), (p2, -2), (p1, -1)] {
            sum = vadd(&sum, &p.map(|x| x.shift(e)));
        }
        sum
    }
}
