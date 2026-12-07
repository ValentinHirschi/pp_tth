//! Symmetric-colour Compton current of an incoming gluon and a virtual
//! gluon on the open top line. The other incoming gluon enters the
//! closed-top Hgg triangle directly.
use super::*;

impl Tree<'_> {
    fn closed_higgs_currents(&self, [e1, e2, u, v]: [&Spinor; 4]) -> [[C64; 2]; 2] {
        self.closed_higgs_axes(u, v, [Some(e1), Some(e2)], false)
    }
    fn closed_higgs_axes(
        &self,
        u: &Spinor,
        v: &Spinor,
        axes: [Option<&Spinor>; 2],
        unequal: bool,
    ) -> [[C64; 2]; 2] {
        let [p1, p2, _, _, h] = self.point.momenta();
        let beam = [p1, p2];
        let m = self.point.top_mass();
        let vertex = |i: usize, x: &Spinor| {
            axes[i].map_or_else(|| evanescent::extra_slash(x), |e| slash_vector(e, x))
        };
        array::from_fn(|a| {
            let b = 1 - a;
            let p = beam[a].map(|q| C64::new(q / m, 0.));
            let r: Current = array::from_fn(|i| C64::new((h[i] - beam[a][i]) / m, 0.));
            let t = (self.point.higgs_mass().powi(2) - 2. * dot(h, beam[a])) / m.powi(2);
            let pr = contract(&p, &r);
            let right = self.right[b].apply(&vertex(b, v), m);
            let left = self.left[b].apply(&vertex(a, v), m);
            // Distinct extra axes anticommute. In the common τ₁τ₂
            // ordering their sign is fixed by the order on the open line.
            let sign = |left: usize| if unequal && left == 1 { -1. } else { 1. };
            let left_metric = bilinear(u, &vertex(b, &left)) * sign(b);
            let right_metric = bilinear(u, &vertex(a, &right)) * sign(a);
            let [left_crossed, right_crossed] = axes[a].map_or([C64::default(); 2], |e| {
                let left_p = self.left[b].apply(&slash_vector(&p, v), m);
                [
                    bilinear(u, &vertex(b, &left_p)),
                    bilinear(u, &slash_vector(&p, &right)),
                ]
                .map(|z| z * contract(e, &r))
            });
            // Contract the triangle r^μ p^ν − p·r g^μν in the same phase
            // convention as the two ordered Born amplitudes. The first
            // generator on the outgoing top fixes the ordered-colour slot.
            let mut ordered = [C64::default(); 2];
            ordered[b] = (left_crossed - pr * left_metric) / (m * t);
            ordered[a] = (right_crossed - pr * right_metric) / (m * t);
            ordered
        })
    }
}

impl GgBorn {
    /// In units of m_t², (p_H−p_1)² and (p_H−p_2)².
    pub fn closed_higgs_gluon_virtualities(&self) -> [f64; 2] {
        let p = self.point.momenta();
        array::from_fn(|i| {
            (self.point.higgs_mass().powi(2) - 2. * dot(&p[4], &p[i])) / self.top_mass.powi(2)
        })
    }

    /// Coefficient of {Tᵃ,Tᵇ} for each beam entering a closed Hgg
    /// triangle. Multiply each column by its crossed-momentum triangle
    /// form factor, including T_F/(16π²), to obtain the one-loop result.
    pub fn closed_higgs_compton_currents(&self) -> Result<[[C64; 2]; 16], String> {
        Ok(self
            .closed_higgs_compton_ordered_currents()?
            .map(|rows| rows.map(|[x, y]| (x + y) * 0.5)))
    }

    /// Two open-line attachments before colour symmetrization, ordered as
    /// [helicity][beam entering Hgg][T¹T², T²T¹]. The commutator needs
    /// the non-Abelian diagrams to satisfy the second gluon Ward identity.
    pub fn closed_higgs_compton_ordered_currents(&self) -> Result<[[[C64; 2]; 2]; 16], String> {
        let t = self.closed_higgs_gluon_virtualities();
        if t.iter().any(|t| !t.is_finite() || *t >= 0.) {
            return Err(
                "the closed-H Compton currents require two spacelike virtual gluons".into(),
            );
        }
        let tree = Tree::new(&self.point);
        let states = ExternalStates::from_point(Channel::Gg, &self.point)?;
        let mut currents = [[[C64::default(); 2]; 2]; 16];
        for (row, h) in currents.iter_mut().zip(&self.helicities) {
            *row = tree.closed_higgs_currents(states.helicity(h.helicities)?);
        }
        Ok(currents)
    }
    /// ε¹ and ε² coefficients of the CDR spin sum of 2⟨Born|Compton⟩
    /// for each of the two beam assignments. The constant is the HV sum.
    pub fn closed_higgs_compton_evanescent(&self) -> Result<[[C64; 2]; 2], String> {
        let mut result = [[C64::default(); 2]; 2];
        evanescent::visit_evanescent(&self.point, |state, tree, u, v, axes, unequal| {
            let j = tree.closed_higgs_axes(u, v, axes, unequal);
            let tree_colour = [state.amplitudes[0], state.amplitudes[1], C64::default()];
            for (beam, [x, y]) in j.into_iter().enumerate() {
                let value = (x + y) * 0.5;
                let overlap = crate::amplitude::colour_inner_product(
                    &tree_colour,
                    &GG_COLOUR_GRAM,
                    &[value, value, C64::default()],
                ) * 2.;
                for n in 0..2 {
                    result[n][beam] += overlap * state.weights[n];
                }
            }
        })?;
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn symmetric_closed_higgs_compton_ward_identities_and_bose_exchange() {
        let mut p = crate::amplitude::born::tests::event();
        let point = PhaseSpacePoint::new(p, 1., 0.75).unwrap();
        let tree = Tree::new(&point);
        let states = ExternalStates::from_point(Channel::Gg, &point).unwrap();
        let born = GgBorn::from_point(&point).unwrap();
        let j = born.closed_higgs_compton_currents().unwrap();
        let gauge = [p[0], p[1]].map(|p| p.map(|x| C64::new(x, 0.)));
        p.swap(0, 1);
        let crossed = GgBorn::at(p, 1., 0.75)
            .unwrap()
            .closed_higgs_compton_currents()
            .unwrap();
        for (i, h) in born.helicities.iter().enumerate() {
            let [e1, e2, u, v] = states.helicity(h.helicities).unwrap();
            for ext in [[&gauge[0], e2, u, v], [e1, &gauge[1], u, v]] {
                for [x, y] in tree.closed_higgs_currents(ext) {
                    let z = (x + y) * 0.5;
                    assert!(z.norm_squared().sqrt() < 2e-13, "{z:?}");
                }
            }
            let swap = (i & 3) | ((i & 4) << 1) | ((i & 8) >> 1);
            for a in 0..2 {
                assert!((j[i][a] - crossed[swap][1 - a]).norm_squared().sqrt() < 2e-13);
            }
        }
    }
}
