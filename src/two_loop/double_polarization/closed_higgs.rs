//! Bare mixed contribution in gg with H on a closed top triangle, one
//! on-shell beam on that triangle, and a light vacuum insertion on its
//! spacelike virtual gluon. The other beam attaches to either end of the
//! open top line. Projection onto {T^a,T^b} completes both Abelian Ward
//! identities. Each beam assignment includes both top-trace orientations.
use super::*;

/// Dimensionless raw scalar spectra. Columns are shared A0, B(h), then
/// B(t1), C(0,t1,h), B(t2), C(0,t2,h) with a top mass on every line.
/// Rows are ε^-1 through ε². Both t_i=(p_H−p_i)²/m_t² are spacelike.
pub struct ClosedHiggsComptonMasters {
    pub t: [f64; 2],
    pub h: f64,
    pub coefficients: [[C64; 6]; 4],
    pub absolute_errors: [[f64; 6]; 4],
    // Basis column in each physical master, then raw ε^-1..2 absolute
    // errors. A missing C(0,h,t) can depend on the other beam's triangle.
    pub(super) source_columns: Option<Vec<([f64; 6], [f64; 4])>>,
}

impl ClosedHiggsComptonMasters {
    pub fn independent(
        t: [f64; 2],
        h: f64,
        coefficients: [[C64; 6]; 4],
        absolute_errors: [[f64; 6]; 4],
    ) -> Self {
        Self {
            t,
            h,
            coefficients,
            absolute_errors,
            source_columns: None,
        }
    }
    pub fn distinct_massive_sources(&self) -> usize {
        self.source_columns.as_ref().map_or(6, Vec::len)
    }
}

/// Crossed-momentum form factor F_V, per T_F, without the loop measure.
/// Its tensor is F_V [r^μ p^ν − p·r g^μν] between conserved currents.
/// Columns A0, B(t), B(h), C(0,t,h) and Taylor powers ε⁰ through ε⁴.
pub fn triangle_weights(t: f64, h: f64) -> Result<[[f64; 4]; 5], String> {
    if !t.is_finite() || t >= 0. || !h.is_finite() || h <= 0. {
        return Err(
            "the Compton triangle requires a spacelike t and a positive Higgs mass squared".into(),
        );
    }
    let tensors = QqHeavyQuarkProjection::triangle_coefficients([0., t, h])?;
    Ok(array::from_fn(|n| {
        let [a, b0, bt, bh, c] = tensors[n][1];
        // For a lightlike external leg, B0(0;1,1)=(1−ε) A0(1).
        [
            a + b0 - if n > 0 { tensors[n - 1][1][1] } else { 0. },
            bt,
            bh,
            c,
        ]
    }))
}

#[derive(Debug, Serialize)]
pub struct GgClosedHiggsCompton {
    pub epsilon_powers: [i32; 6],
    pub n_light: u32,
    /// Coefficients multiplying the two conserved physical currents before
    /// multiplication by n_light. Includes one T_F and loop factor per loop.
    pub bare_weights_per_light_flavour: [[C64; 2]; 6],
    pub bare_interference: [C64; 6],
    pub cdr_bare_interference: [C64; 6],
    pub bare_scalar_abs_errors: ScalarErrorBounds,
    pub helicities: [GgHelicity; 16],
}

impl MixedFermionProjection {
    pub fn gg_closed_higgs_symmetric(
        &self,
        born: &GgBorn,
        light: &MasslessBubbleSpectrum,
        heavy: &ClosedHiggsComptonMasters,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<GgClosedHiggsCompton, String> {
        let t = born.closed_higgs_gluon_virtualities();
        let h = (born.phase_space_point().higgs_mass() / born.top_mass).powi(2);
        if !same(h, heavy.h) || !(0..2).all(|i| same(t[i], heavy.t[i])) {
            return Err("closed-H triangle scalar virtualities do not match the event".into());
        }
        if !heavy.coefficients.iter().flatten().all(finite)
            || !heavy
                .absolute_errors
                .iter()
                .flatten()
                .all(|e| e.is_finite() && *e >= 0.)
        {
            return Err("invalid massive Compton scalar value or uncertainty".into());
        }
        let mut values = heavy.coefficients;
        let mut errors = heavy.absolute_errors;
        for (j, pole) in [1., 1., 1., 0., 1., 0.].into_iter().enumerate() {
            let expected = C64::new(pole, 0.);
            if (values[0][j] - expected).norm_squared().sqrt()
                > errors[0][j] * (1. + 8. * f64::EPSILON)
            {
                return Err(format!(
                    "unresolved known simple pole of massive Compton master {j}"
                ));
            }
            values[0][j] = expected;
            errors[0][j] = 0.;
        }
        let k = scale(born.top_mass, mu_squared)?;
        let light_inputs = [light.at_virtuality(t[0])?, light.at_virtuality(t[1])?];
        let light_central = [
            bubble_factor(&self.light, &light_inputs[0], t[0], k)?,
            bubble_factor(&self.light, &light_inputs[1], t[1], k)?,
        ];
        let forms = [triangle_weights(t[0], h)?, triangle_weights(t[1], h)?];
        let columns = [[0, 2, 1, 3], [0, 4, 1, 5]];
        let dimensional: [[[f64; 6]; 2]; 4] = array::from_fn(|n| {
            array::from_fn(|a| {
                let mut row = [0.; 6];
                for (i, &j) in columns[a].iter().enumerate() {
                    row[j] = forms[a][n][i];
                }
                row
            })
        });
        let top_central: [Simple; 2] = array::from_fn(|a| {
            let mut w = factor(&array::from_fn(|n| dimensional[n][a]), &values, k);
            w[0] = ZERO; // The Hgg triangle is UV finite in any dimensionally continued polarization.
            w
        });
        let light_directions =
            light_variations([&light_inputs[0], &light_inputs[1]], [&self.light; 2], k);
        let top_directions = if let Some(sources) = &heavy.source_columns {
            let mut directions = Vec::new();
            for (map, errors) in sources {
                let dim: [[[f64; 1]; 2]; 4] = array::from_fn(|n| {
                    array::from_fn(|a| {
                        [dimensional[n][a].iter().zip(map).map(|(c, v)| c * v).sum()]
                    })
                });
                directions.extend(heavy_variations(
                    &dim,
                    &array::from_fn(|n| [if n == 0 { 0. } else { errors[n] }]),
                    k,
                ));
            }
            directions
        } else {
            heavy_variations(&dimensional, &errors, k)
        };
        let combine = |l: [Simple; 2], h: [Simple; 2]| {
            let w = [product(l[0], h[0]), product(l[1], h[1])];
            array::from_fn(|n| [w[0][n], w[1][n]])
        };
        let weights = combine(light_central, top_central);
        let currents = born.closed_higgs_compton_currents()?;
        let spins = SpinBasis::gg_compton(born, currents)?;
        let n = f64::from(n_light);
        let helicities = array::from_fn(|i| {
            let b = &born.helicities[i];
            let [x, y] = b.amplitudes;
            let bare_amplitudes = weights.map(|w| {
                let scalar = (w[0] * currents[i][0] + w[1] * currents[i][1]) * n;
                [scalar, scalar]
            });
            GgHelicity {
                helicities: b.helicities,
                bare_amplitudes,
                bare_interference: bare_amplitudes.map(|[a, c]| {
                    colour_inner_product(&[x, y, ZERO], &GG_COLOUR_GRAM, &[a, c, ZERO]) * 2.
                }),
            }
        });
        let bare_interference = array::from_fn(|i| {
            helicities
                .iter()
                .fold(ZERO, |z, h| z + h.bare_interference[i])
        });
        Ok(GgClosedHiggsCompton {
            epsilon_powers: POWERS,
            n_light,
            bare_weights_per_light_flavour: weights,
            bare_interference,
            cdr_bare_interference: spins.cdr_sum(&weights, n),
            bare_scalar_abs_errors: spins.bounds(
                light_central,
                top_central,
                &light_directions,
                &top_directions,
                n,
                combine,
            ),
            helicities,
        })
    }
}
