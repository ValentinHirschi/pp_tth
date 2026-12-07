//! Coefficients of the closed-flavour counting polynomial. Open massive
//! top lines and their on-shell counterterms belong to the constant term.
use super::*;
use crate::families::Channel;

type Powers = [Option<C64>; 4];
type Components = [Powers; 6];
const LABELS: [&str; 6] = ["nf0", "nl", "nh", "nl2", "nl_nh", "nh2"];

#[derive(Serialize)]
pub struct GluonFlavourComponents {
    pub epsilon_powers: [i32; 4],
    pub monomials: [&'static str; 6],
    /// Rows follow GgBorn helicities, then monomials and Laurent powers.
    pub hv_helicities: Vec<([i8; 4], Components)>,
    pub hv_spin_sum: Components,
    pub cdr_spin_sum: Components,
    pub mu_squared: f64,
    pub scheme: &'static str,
}

/// Separate all six flavour monomials of the upper gg poles. Each coefficient
/// carries unit flavour multiplicity. The physical sum sets n_l=5, n_h=1.
/// `closed_top_finite` is 2⟨B|H¹[0]⟩ for one closed, decoupled massive top
/// (all closed-H and closed vacuum-polarization contributions), a stripped,
/// in GgBorn helicity order at this event and scale. The isolated pure and
/// one-heavy double poles require this input. The pure light, light²,
/// light×heavy and heavy² single poles are also determined at most by the
/// finite one-loop data. The constant and one-heavy simple poles separately
/// require order-ε¹ hard inputs, and are left empty. The external top is present
/// also when the closed-loop count is zero.
pub fn gluon_flavour_components(
    p: &PhaseSpacePoint,
    mu_squared: f64,
    hard: Option<&ProjectedGluonHard>,
    closed_top_finite: Option<&[C64; 16]>,
) -> Result<GluonFlavourComponents, String> {
    let soft = SoftMatrix::new(p, mu_squared)?;
    if let Some(h) = hard {
        h.check(p, mu_squared)?;
    }
    if closed_top_finite
        .is_some_and(|rows| rows.iter().any(|z| !z.re.is_finite() || !z.im.is_finite()))
    {
        return Err(
            "one closed-top finite input must contain 16 finite complex HV hard interferences"
                .into(),
        );
    }
    let born = GgBorn::from_point(p)?;
    let a = GAMMA_PRIME / 4.;
    let bl = super::super::BETA0_LIGHT;
    let b = super::super::BETA0_PURE;
    let g = -2. * bl;
    let c1l = super::super::CUSP1_LIGHT;
    let c10 = CUSP1 - N_LIGHT * c1l;
    let light = super::super::light_hard(Channel::Gg, born.s_hat, mu_squared)[0];
    let hl = array::from_fn::<_, 16, _>(|i| {
        let h = &born.helicities[i];
        let [x, y] = h.amplitudes;
        let j = h.light_quark_current;
        dot(&[x, y, ZERO], &[j, -j, ZERO]) * light
    });
    // The validated pure-light result uses the one-loop hard input after
    // removing all closed-light and closed-top diagrams and counterterms.
    let h0 = hard
        .zip(closed_top_finite)
        .map(|(f, heavy)| {
            super::super::GluonHardInput::new(
                p,
                mu_squared,
                false,
                array::from_fn(|i| f.finite[i] - hl[i] * N_LIGHT - heavy[i]),
            )
        })
        .transpose()?;
    let linear = super::super::light_poles(Channel::Gg, p, mu_squared, h0.as_ref())?;
    let upper = |tree: Vector| -> [[C64; 3]; 6] {
        let g0 = |v: Vector| {
            let gg = soft.gamma0(v);
            array::from_fn::<_, 3, _>(|j| gg[j] - v[j] * (N_LIGHT * g))
        };
        let t = dot(&tree, &tree);
        let gamma = g0(tree);
        let z = dot(&tree, &gamma);
        let zz = dot(&tree, &g0(gamma));
        let mut parts = [[ZERO; 3]; 6];
        parts[0] = [
            t * (GAMMA_PRIME.powi(2) / 32.),
            (z - t * (1.5 * b)) * (GAMMA_PRIME / 8.),
            (zz - z * (2. * b)) / 8. - t * (2. * CA * c10 / 16.),
        ];
        parts[1] = [
            ZERO,
            t * ((g - 1.5 * bl) * GAMMA_PRIME / 8.),
            z * ((2. * g - 2. * bl) / 8.) - t * (2. * b * g / 8. + 2. * CA * c1l / 16.),
        ];
        parts[3][2] = t * ((g * g - 2. * bl * g) / 8.);
        parts
    };
    let mut hv = [[Some(ZERO); 4]; 6];
    let mut helicities = Vec::with_capacity(16);
    for (i, h) in born.helicities.iter().enumerate() {
        let [x, y] = h.amplitudes;
        let t = [x, y, ZERO];
        let mut parts = upper(t).map(|[x, y, z]| [Some(x), Some(y), Some(z), Some(ZERO)]);
        parts[1][2] = parts[1][2].map(|z| z + hl[i] * a);
        parts[2][2] = closed_top_finite.map(|r| r[i] * a);
        parts[0][2] = hard.zip(closed_top_finite).and_then(|(f, heavy)| {
            Some(parts[0][2]? + (f.finite[i] - hl[i] * N_LIGHT - heavy[i]) * a)
        });
        parts[0][3] = None;
        parts[1][3] = linear.helicities[i].interference.single;
        parts[2][3] = None;
        // Γ₀(n_l)H¹(n_l,n_h)/2 supplies the flavour-quadratic simple poles.
        parts[3][3] = Some(hl[i] * (g / 2.));
        parts[4][3] = closed_top_finite.map(|r| r[i] * (g / 2.));
        for (sum, row) in hv.iter_mut().zip(parts) {
            for (s, v) in sum.iter_mut().zip(row) {
                *s = s.zip(v).map(|(s, v)| s + v);
            }
        }
        helicities.push((h.helicities, parts));
    }
    let mut cdr = hv;
    for state in evanescent_spin_states(p)? {
        let [x, y] = state.amplitudes;
        let parts = upper([x, y, ZERO]);
        for (row, u) in cdr.iter_mut().zip(parts) {
            row[1] = row[1].map(|v| v + u[0] * state.weights[0]);
            row[2] = row[2].map(|v| v + u[1] * state.weights[0] + u[0] * state.weights[1]);
            row[3] = row[3].map(|v| v + u[2] * state.weights[0] + u[1] * state.weights[1]);
        }
    }
    // This inclusive projection also includes the evanescent light hard current.
    cdr[1][3] = linear.cdr_spin_sum.single;
    Ok(GluonFlavourComponents {
        epsilon_powers: [-4, -3, -2, -1],
        monomials: LABELS,
        hv_helicities: helicities,
        hv_spin_sum: hv,
        cdr_spin_sum: cdr,
        mu_squared,
        scheme: "5F MS-bar decoupling, on-shell top; unaveraged 2<B|M2>, alpha_s/(4pi) squared stripped; coefficient per monomial",
    })
}
