use super::*;
use crate::contraction::evanescent::{EvanescentColour, EvanescentDensity};
use std::sync::Arc;

/// Absolute and relative interpolation errors for one signed spin contraction.
/// The positive colour norm is the sum of absolute ordered colour-pivot terms.
#[derive(Clone, Debug, serde::Serialize)]
pub struct EvanescentGraphCheck {
    pub graph: String,
    pub maximum_training_signed_value: f64,
    pub maximum_signed_reference: f64,
    pub maximum_colour_term_sum: f64,
    pub maximum_absolute_target_difference: f64,
    pub maximum_absolute_cartesian_difference: f64,
    pub maximum_relative_to_signed_reference: f64,
}

/// One physical event's inclusive CDR−HV external Born/loop density.
/// The numerator and the Born in this contraction both use units of mt.
/// Its signed scalar interference occupies row 0, colour 0 of HelicityTargets.
pub struct EvanescentProjector {
    point: PhaseSpacePoint,
    densities: Vec<Arc<EvanescentDensity>>,
    colour: EvanescentColour,
}

impl EvanescentProjector {
    pub fn new(point: &PhaseSpacePoint, colour: EvanescentColour) -> Result<Self, String> {
        let point = top_units(point)?;
        let densities = (5..=8)
            .map(|d| EvanescentDensity::new(&point, d, colour).map(Arc::new))
            .collect::<Result<_, _>>()?;
        Ok(Self {
            point,
            densities,
            colour,
        })
    }

    pub fn graph(&self, diagram: &FeynmanDiagram) -> Result<HelicityTargets, String> {
        self.audited_graph(diagram).map(|(targets, _)| targets)
    }

    pub fn audited_graph(
        &self,
        diagram: &FeynmanDiagram,
    ) -> Result<(HelicityTargets, EvanescentGraphCheck), String> {
        self.audited_graph_with_cartesian(diagram, |_, _| {})
    }

    /// Visit the polynomial *before* changing to inverse propagators or
    /// reducing to scalar masters. Its Cartesian variables are the four
    /// contravariant components of the canonical loop momentum and μ²,
    /// with μ² the positive Euclidean norm of its extra components. The
    /// four complex coefficients multiply ε⁰, ε¹, ε² and ε³. Tree
    /// denominators, graph weights and the joint external-spin sum are
    /// included, in the same phase convention as the returned targets.
    pub fn audited_graph_with_cartesian(
        &self,
        diagram: &FeynmanDiagram,
        mut visit: impl FnMut([u8; 5], [C64; 4]),
    ) -> Result<(HelicityTargets, EvanescentGraphCheck), String> {
        let graphs = self
            .densities
            .iter()
            .enumerate()
            .map(|(i, density)| {
                GraphContraction::with_density(diagram, Channel::Gg, 5 + i, Some(density.clone()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let prepared = graphs
            .iter()
            .map(|g| g.prepare(&self.point))
            .collect::<Result<Vec<_>, _>>()?;
        let low = &graphs[0];
        let sites = bounded(low.rank());
        let mut fitted = BTreeMap::new();
        let mut maximum_training_signed_value = 0_f64;
        for site in &sites {
            let x = std::array::from_fn(|i| node(i, site[i]));
            let mut y = [C64::default(); 4];
            for (d, graph) in prepared.iter().enumerate() {
                y[d] = graph.evanescent(&loop_vector(x, 5 + d))?;
                maximum_training_signed_value =
                    maximum_training_signed_value.max(y[d].re.hypot(y[d].im));
            }
            // Two external polarization sums and at most one free spin
            // trace in a one-loop numerator give degree at most three in
            // n=Ds−4. Keep μ² independent; it belongs to the integration
            // dimension. In particular the constant term can contain μ².
            let a = y[1] - y[0];
            let b = y[2] - y[1] - a;
            let c = y[3] - y[2] - (y[2] - y[1]) - b;
            let epsilon = [
                y[0] - a + b - c,
                a * (-2.) + b * 3. - c * (11. / 3.),
                b * 2. - c * 4.,
                c * (-4. / 3.),
            ];
            let mut packed = ZERO;
            for (i, z) in epsilon.into_iter().enumerate() {
                packed[i][0] = z;
            }
            fitted.insert(*site, packed);
        }
        divided_differences(&mut fitted, &sites);
        for (powers, coefficients) in &fitted {
            visit(*powers, std::array::from_fn(|i| coefficients[i][0]));
        }
        let (coordinates, slots, scalar_slots) = ProjectionFrame::coordinate_layout(&low.family)?;
        let mut result = signed_targets(
            low,
            &self.point,
            &sites,
            coordinates,
            slots,
            scalar_slots,
            |site| {
                let mut pairs = [ZERO; 2];
                for i in 0..4 {
                    pairs[i % 2][i / 2][0] = fitted[&site][i][0];
                }
                pairs
            },
        )?;
        // Restore a single scalar coefficient at each ε power *before*
        // reduction/accumulation, including correlations between the powers.
        for term in result.terms.values_mut() {
            for i in 0..2 {
                let mut extra = WideRows::default();
                extra[0][0] = term.extended[i][1][0];
                term.higher.push(extra);
                term.extended[i][1][0] = Default::default();
            }
            term.at_four = narrow_rows(&term.extended[0]);
            term.epsilon = narrow_rows(&term.extended[1]);
        }
        // New momenta and new orientations for the extra loop vector check
        // the signed-power transformation as well as spectator rotational invariance.
        let mut error = 0_f64;
        let mut magnitude = f64::MIN_POSITIVE;
        let mut colour_magnitude = f64::MIN_POSITIVE;
        let mut cartesian_error = 0_f64;
        for (x, i) in [
            ([0.37, -0.12, 0.73, -0.51, 0.38], 1),
            ([-0.82, 0.69, 0.31, 0.17, 1.27], 3),
        ] {
            let dim = 5 + i;
            let mut k = loop_vector(x, dim);
            k[4] *= 0.6;
            k[5] = x[4].sqrt() * 0.8;
            let terms = prepared[i].evanescent_colours(&k)?;
            let reference = (terms[0] + terms[1]) + terms[2];
            colour_magnitude = colour_magnitude.max(terms.iter().map(|z| z.re.hypot(z.im)).sum());
            let predicted = result.at_numerator(&self.point, &k, dim)?[0][0];
            let eps = -0.5 * (dim - 4) as f64;
            let mut cartesian = C64::default();
            for site in &sites {
                let monomial = site
                    .iter()
                    .zip(x)
                    .map(|(&j, t)| t.powi(i32::from(j)))
                    .product::<f64>();
                let row = &fitted[site];
                let value = (0..4)
                    .rev()
                    .fold(C64::default(), |v, j| v * eps + row[j][0]);
                cartesian += value * monomial;
            }
            let err = |z: C64| z.re.hypot(z.im);
            cartesian_error = cartesian_error.max(err(reference - cartesian));
            error = error.max(err(reference - predicted));
            magnitude = magnitude.max(err(reference));
        }
        // At D_s=4 with a four-dimensional loop vector there are no extra
        // polarizations at all. This also tests a spin dimension outside the
        // interpolation data without assuming that μ² terms vanish at D_s=4.
        let four = result.at_numerator(&self.point, &[0.31, -0.28, 0.63, 0.46], 4)?[0][0];
        error = error.max(four.re.hypot(four.im));
        result.check.held_out_points = 3;
        result.check.largest_cartesian_error = cartesian_error / colour_magnitude;
        result.check.largest_scaled_error = error / colour_magnitude;
        if !result.check.largest_scaled_error.is_finite() {
            return Err(format!(
                "non-finite joint gluon-spin holdout in {}",
                diagram.name()
            ));
        }
        Ok((
            result,
            EvanescentGraphCheck {
                graph: diagram.name().into(),
                maximum_training_signed_value,
                maximum_signed_reference: magnitude,
                maximum_colour_term_sum: colour_magnitude,
                maximum_absolute_target_difference: error,
                maximum_absolute_cartesian_difference: cartesian_error,
                maximum_relative_to_signed_reference: error / magnitude,
            },
        ))
    }

    /// Check the cubic continuation at a new spin dimension and at two
    /// nonzero, rotated extra loop momenta. This optional check builds only
    /// the specified graph at D_s=9 and is independent of all training data.
    pub fn ninth_dimension_check(
        &self,
        diagram: &FeynmanDiagram,
        targets: &HelicityTargets,
    ) -> Result<f64, String> {
        if targets.graph != diagram.name() || targets.momenta_top_units != *self.point.momenta() {
            return Err(
                "the held-out graph and physical event must match the fitted weights".into(),
            );
        }
        let d = 9;
        let density = Arc::new(EvanescentDensity::new(&self.point, d, self.colour)?);
        let graph = GraphContraction::with_density(diagram, Channel::Gg, d, Some(density))?;
        let prepared = graph.prepare(&self.point)?;
        let mut max_err = 0_f64;
        let mut scale = f64::MIN_POSITIVE;
        for x in [
            [0.41, -0.1, -0.37, 0.68, 0.63],
            [-0.14, 0.53, 0.29, -0.62, 0.41],
        ] {
            let mut k = loop_vector(x, d);
            k[4] = 0.;
            k[6] = 0.6 * x[4].sqrt();
            k[8] = 0.8 * x[4].sqrt();
            let actual = prepared.evanescent(&k)?;
            let fit = targets.at_numerator(&self.point, &k, d)?[0][0];
            let delta = actual - fit;
            max_err = max_err.max(delta.re.hypot(delta.im));
            scale = scale.max(actual.re.hypot(actual.im));
        }
        Ok(max_err / scale)
    }
}
