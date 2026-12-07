//! Mixed light–heavy contribution in the symmetric gluon colour channel,
//! before and after five-flavour UV renormalization and minimal IR subtraction.
//! One beam couples to the closed top triangle carrying H. A light vacuum
//! polarization dresses its spacelike gluon, which couples to the open top
//! line. Summing both positions of the other beam and both heavy triangle
//! orientations gives a conserved coefficient of {T^a,T^b}.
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
pub struct ComptonProjection {
    pub weights_per_light_flavour: [[C64; 2]; 6],
    pub hv_interference: [C64; 6],
    pub cdr_interference: [C64; 6],
    pub scalar_abs_errors: ScalarErrorBounds,
    /// A single coefficient multiplying {Tᵃ,Tᵇ}, per helicity and ε order.
    pub helicity_amplitudes: [[C64; 6]; 16],
    pub helicity_interferences: [[C64; 6]; 16],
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
    /// Complete symmetric one-loop closed-top coefficients of the two
    /// ordered beam currents at ε powers −1,0,1,2, before the light insertion.
    pub one_loop_heavy_weights_per_beam: [[C64; 2]; 4],
    /// Five-flavour coupling with the top decoupled, on-shell external
    /// fields. At mixed flavour order the UV shift in this colour channel
    /// is twice the one-loop light coupling counterterm times H_h^(1).
    pub uv_renormalized: ComptonProjection,
    /// Minimal IR subtraction in the same native measure. The only
    /// mixed pole is (4 T_F/3)/(16π² ε) times the one-loop heavy current.
    pub hard_ms: ComptonProjection,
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
        let currents = born.closed_higgs_compton_currents()?;
        let spins = SpinBasis::gg_compton(born, currents)?;
        let n = f64::from(n_light);
        let project = |counterterms: f64| {
            let light = light_central.map(|mut z| {
                z[0].re += counterterms * LOOP * 4. / 3.;
                z
            });
            let weights = combine(light, top_central);
            let amplitudes: [[C64; 6]; 16] = array::from_fn(|i| {
                weights.map(|w| (w[0] * currents[i][0] + w[1] * currents[i][1]) * n)
            });
            let interference: [[C64; 6]; 16] = array::from_fn(|i| {
                let [x, y] = born.helicities[i].amplitudes;
                amplitudes[i].map(|a| {
                    colour_inner_product(&[x, y, ZERO], &GG_COLOUR_GRAM, &[a, a, ZERO]) * 2.
                })
            });
            ComptonProjection {
                weights_per_light_flavour: weights,
                hv_interference: array::from_fn(|i| {
                    interference.iter().fold(ZERO, |z, h| z + h[i])
                }),
                cdr_interference: spins.cdr_sum(&weights, n),
                scalar_abs_errors: spins.bounds(
                    light,
                    top_central,
                    &light_directions,
                    &top_directions,
                    n,
                    combine,
                ),
                helicity_amplitudes: amplitudes,
                helicity_interferences: interference,
            }
        };
        let bare = project(0.);
        let helicities = array::from_fn(|i| GgHelicity {
            helicities: born.helicities[i].helicities,
            bare_amplitudes: bare.helicity_amplitudes[i].map(|z| [z, z]),
            bare_interference: bare.helicity_interferences[i],
        });
        // Z_alpha^(1)|l multiplies a one-loop amplitude with four strong
        // vertices. The five-flavour mixed Z_gluon cancels the mixed Born
        // term. The surviving IR operator is Γ_0,l/(2ε) with Γ_0,l=8T_F/3.
        Ok(GgClosedHiggsCompton {
            epsilon_powers: POWERS,
            n_light,
            bare_weights_per_light_flavour: bare.weights_per_light_flavour,
            bare_interference: bare.hv_interference,
            cdr_bare_interference: bare.cdr_interference,
            bare_scalar_abs_errors: bare.scalar_abs_errors,
            helicities,
            one_loop_heavy_weights_per_beam: array::from_fn(|n| {
                [top_central[0][n], top_central[1][n]]
            }),
            uv_renormalized: project(2.),
            hard_ms: project(1.),
        })
    }
}
