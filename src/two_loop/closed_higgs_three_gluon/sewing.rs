//! Sew the native massive Hgg currents to the integrated massless three-gluon vertex.
use super::mixed::{ZERO, norm, octet};
use super::{
    GluonBridge as Bridge, ParentClass as Class,
    massless_triangle::{MasslessTriangle as LightTriangle, Vector, add, diff, dot, scale},
};
use crate::{
    amplitude::{C64, ExternalStates, GgBorn, GgLightQuarkProjection, LightQuarkProjection},
    contraction::ColourHelicities,
    families::Channel,
    kinematics::PhaseSpacePoint,
};
use serde::Serialize;
use std::{array, f64::consts::PI};

#[derive(Clone, Debug, Serialize)]
pub struct VertexChecks {
    pub two_on_shell_fit: Option<f64>,
    pub vector_alignment: Option<f64>,
    pub ward_identity: f64,
    /// Residual from an independent evaluator supplied by the caller.
    pub independent_tensor: Option<f64>,
    pub local_uv_pole: f64,
}

const VERTEX_POLE: f64 = 0.5 / (12. * PI * PI);

/// Native helicity polarizations in mutual axial gauge. The gauge shift on each
/// external gluon sets epsilon_i dot p_(other)=0 in any Lorentz frame.
pub fn axial_polarizations(point: &PhaseSpacePoint) -> Result<[[Vector; 2]; 2], String> {
    let states = ExternalStates::from_point(Channel::Gg, point)?;
    let p = point
        .momenta()
        .map(|v| v.map(|x| C64::new(x / point.top_mass(), 0.)));
    let divisor = dot(&p[0], &p[1]);
    if divisor.re <= 0. || !divisor.re.is_finite() {
        return Err("degenerate incoming gluon reference momenta".into());
    }
    let waves = [states.beam1, states.beam2];
    Ok(array::from_fn(|i| {
        waves[i].map(|e| diff(&e, &scale(&p[i], dot(&e, &p[1 - i]) / divisor)))
    }))
}

pub fn virtualities(born: &GgBorn) -> [f64; 4] {
    let point = born.phase_space_point();
    let g = point.invariants().gram();
    let [r1, r2] = born.closed_higgs_gluon_virtualities();
    [
        g[2][2] + 2. * g[2][3] + g[3][3],
        point.invariants().s12,
        r1,
        r2,
    ]
}
enum Kernel {
    // A conserved Hgg off-shell current contracts two transverse on-shell
    // gluons. The integrated light tensor is parallel to the tree vector.
    S {
        ratios: [[C64; 2]; 16],
        active: [bool; 16],
    },
    // There is one physical massive Hgg form factor for an on-shell gluon.
    // All 16 tree contractions determine its complex normalisation.
    Transfer {
        tree: [C64; 16],
        vertex: [[C64; 3]; 16],
        norm2: f64,
    },
    TransverseHeavyLeg,
}
struct Vertex {
    kernel: Kernel,
    diagnostics: VertexChecks,
}
impl Vertex {
    fn apply(
        &self,
        heavy: &ColourHelicities,
        order: usize,
    ) -> Result<(ColourHelicities, f64), String> {
        let a = heavy.map(octet);
        let scale = a.iter().map(|&z| norm(z)).fold(0., f64::max);
        let mut residual = 0_f64;
        let response: [C64; 16] = match &self.kernel {
            Kernel::S { ratios, active } => array::from_fn(|h| {
                if !active[h] {
                    residual = residual.max(norm(a[h]));
                }
                a[h] * ratios[h][order]
            }),
            Kernel::TransverseHeavyLeg => {
                residual = scale;
                [ZERO; 16]
            }
            Kernel::Transfer {
                tree,
                vertex,
                norm2,
            } => {
                let factor = (0..16)
                    .map(|h| tree[h].conj() * a[h])
                    .fold(ZERO, |x, y| x + y)
                    / *norm2;
                array::from_fn(|h| {
                    residual = residual.max(norm(a[h] - tree[h] * factor));
                    factor * vertex[h][order + 1]
                })
            }
        };
        // The absolute test at a Ward zero uses the native GeV^-1 loop scale.
        if residual > 1e-7 * scale + 2e-15 {
            return Err(format!(
                "native heavy triangle form-factor fit failed: abs {residual:e}, largest {scale:e}"
            ));
        }
        Ok((response.map(|v| [v, -v, ZERO]), residual))
    }
}
pub struct MixedSewing {
    vertices: [Vertex; 3],
}
impl MixedSewing {
    /// Physical polarization states, or a Ward replacement for beam 0 or 1.
    pub fn new(born: &GgBorn, ward: Option<usize>) -> Result<Self, String> {
        let mut result = Self::with_validator(born, ward, |_, _, _, _, _, _, _| Ok(0.))?;
        for v in &mut result.vertices {
            v.diagnostics.independent_tensor = None;
        }
        Ok(result)
    }

    /// Evaluate each native vertex contraction against an optional independent tensor.
    /// The callback receives its bridge, two virtualities, external currents, p, q
    /// and the normalized double pole, single pole and finite coefficient.
    pub fn with_validator(
        born: &GgBorn,
        ward: Option<usize>,
        compare: impl Fn(
            Bridge,
            f64,
            f64,
            &[Vector; 3],
            Vector,
            Vector,
            [C64; 3],
        ) -> Result<f64, String>,
    ) -> Result<Self, String> {
        if ward.is_some_and(|b| b >= 2) {
            return Err("a gluon Ward index must be 0 or 1".into());
        }
        let point = born.phase_space_point();
        let mt = born.top_mass;
        let p = point.momenta().map(|v| v.map(|x| C64::new(x / mt, 0.)));
        let mut waves = axial_polarizations(point)?;
        if let Some(b) = ward {
            waves[b] = [p[b].map(|x| x / p[b][0].re); 2];
        }
        let top = born.top_vector_currents()?.map(|j| j.map(|v| v / mt));
        let v = virtualities(born);
        let combined = GgLightQuarkProjection::prepare()?;
        let vacuum = LightQuarkProjection::prepare()?;
        let fit = array::from_fn::<_, 2, _>(|n| {
            combined.dimensional_coefficients()[n] - vacuum.dimensional_coefficients()[n]
        });
        let bubble_finite = C64::new(2. - v[1].abs().ln(), if v[1] > 0. { PI } else { 0. });
        let f = 0.5 / (16. * PI * PI);
        let expected = [
            C64::new(fit[0] * f, 0.),
            (bubble_finite * fit[0] + fit[1]) * f,
        ];
        let polarization = |h: usize| [waves[0][h >> 3], waves[1][(h >> 2) & 1]];
        let total = add(&p[0], &p[1]);
        let tensor = LightTriangle::new(p[0], total, v[1], 0.)?;
        let mut ratios = [[ZERO; 2]; 16];
        let mut active = [false; 16];
        let (mut align, mut fit_error, mut ward_error, mut direct, mut pole) =
            (0_f64, 0_f64, 0_f64, 0_f64, 0_f64);
        for h in 0..16 {
            let [b, c] = polarization(h);
            let mut tree = [ZERO; 4];
            let mut light = [[ZERO; 3]; 4];
            for mu in 0..4 {
                let unit = array::from_fn(|i| C64::new(f64::from(i == mu), 0.));
                let a = diff(&unit, &scale(&total, dot(&unit, &total) / v[1]));
                let ext = [a, b, c];
                tree[mu] = tensor.tree(&ext);
                light[mu] = tensor.integrated(&ext);
                ward_error = ward_error.max(tensor.ward_check(&a, &c)?);
                direct = direct.max(compare(Bridge::S, v[1], 0., &ext, p[0], total, light[mu])?);
                pole = pole
                    .max(norm(light[mu][0]))
                    .max(norm(light[mu][1] - tree[mu] * VERTEX_POLE));
            }
            let size = tree.iter().map(|z| z.norm_squared()).sum::<f64>();
            active[h] = size > 1e-24;
            if active[h] {
                ratios[h] = array::from_fn(|n| {
                    (0..4)
                        .map(|u| tree[u].conj() * light[u][n + 1])
                        .fold(ZERO, |a, b| a + b)
                        / size
                });
                if ward.is_none() {
                    for n in 0..2 {
                        fit_error = fit_error.max(norm(ratios[h][n] - expected[n]));
                    }
                }
            }
            for u in 0..4 {
                for n in 0..2 {
                    align = align.max(norm(light[u][n + 1] - tree[u] * ratios[h][n]));
                }
            }
        }
        if fit_error > 1e-11 || align > 1e-10 || pole > 1e-10 {
            return Err(format!(
                "two-on-shell triangle scalar fit {fit_error:e}, vector alignment {align:e}, local UV pole {pole:e}"
            ));
        }
        let s = Vertex {
            kernel: Kernel::S { ratios, active },
            diagnostics: VertexChecks {
                two_on_shell_fit: Some(fit_error),
                vector_alignment: Some(align),
                ward_identity: ward_error,
                independent_tensor: Some(direct),
                local_uv_pole: pole,
            },
        };
        let transfer = |a: usize| -> Result<Vertex, String> {
            let b = 1 - a;
            let r = diff(&p[4], &p[a]);
            let tensor = LightTriangle::new(p[b], r, v[2 + a], v[0])?;
            let bridge = [Bridge::R1, Bridge::R2][a];
            let mut tree = [ZERO; 16];
            let mut vertex = [[ZERO; 3]; 16];
            let (mut ward_error, mut direct, mut pole) = (0_f64, 0_f64, 0_f64);
            for h in 0..16 {
                let e = polarization(h);
                let heavy = diff(&scale(&p[a], dot(&e[a], &r)), &scale(&e[a], dot(&p[a], &r)));
                let ext = [heavy, e[b], top[h]];
                tree[h] = tensor.tree(&ext);
                vertex[h] = tensor.integrated(&ext);
                ward_error = ward_error.max(tensor.ward_check(&heavy, &top[h])?);
                direct = direct.max(compare(bridge, v[2 + a], v[0], &ext, p[b], r, vertex[h])?);
                let size = 1. + norm(tree[h] * VERTEX_POLE);
                pole = pole
                    .max(norm(vertex[h][0]) / size)
                    .max(norm(vertex[h][1] - tree[h] * VERTEX_POLE) / size);
            }
            if pole > 1e-10 {
                return Err(format!("transfer {a} lacks the local UV residue: {pole:e}"));
            }
            let norm2 = tree.iter().map(|z| z.norm_squared()).sum::<f64>();
            let kernel = if ward == Some(a) {
                let scale = vertex.iter().flatten().map(|&z| norm(z)).fold(0., f64::max);
                if norm2 > 1e-18 || scale > 1e-11 {
                    return Err(format!(
                        "on-shell Hgg Ward failure at transfer {a}: {norm2:e}/{scale:e}"
                    ));
                }
                Kernel::TransverseHeavyLeg
            } else {
                if norm2 < 1e-18 {
                    return Err("undetermined massive Hgg form factor".into());
                }
                Kernel::Transfer {
                    tree,
                    vertex,
                    norm2,
                }
            };
            Ok(Vertex {
                kernel,
                diagnostics: VertexChecks {
                    two_on_shell_fit: None,
                    vector_alignment: None,
                    ward_identity: ward_error,
                    independent_tensor: Some(direct),
                    local_uv_pole: pole,
                },
            })
        };
        Ok(Self {
            vertices: [s, transfer(0)?, transfer(1)?],
        })
    }
    fn vertex(&self, b: Bridge) -> Result<&Vertex, String> {
        match b {
            Bridge::S => Ok(&self.vertices[0]),
            Bridge::R1 => Ok(&self.vertices[1]),
            Bridge::R2 => Ok(&self.vertices[2]),
            Bridge::K => Err("K ends on the top pair".into()),
        }
    }
    /// Finite light vertex applied to the finite heavy parent. Its local UV pole
    /// cancels before this operation in the minimally subtracted hard amplitude.
    fn finite(&self, b: Bridge, leading: &ColourHelicities) -> Result<ColourHelicities, String> {
        Ok(self.vertex(b)?.apply(leading, 1)?.0)
    }
    /// Every vacuum insertion has residue P, and every proper vertex has
    /// residue -P times the tree. A 3g parent has two vacuum insertions
    /// and one proper vertex. Every other parent has one vacuum insertion.
    /// Thus UV minus IR subtraction removes P M_heavy(ε)/ε parent by parent.
    pub fn hard_parent(
        &self,
        class: Class,
        heavy: &ColourHelicities,
        finite_bubbles: &[C64; 4],
    ) -> Result<ColourHelicities, String> {
        let finite = class
            .bubbles()
            .into_iter()
            .fold(ZERO, |z, b| z + finite_bubbles[b.index()]);
        let mut result = heavy.map(|row| {
            let v = octet(row) * finite;
            [v, -v, ZERO]
        });
        if let Class::Triangle(b) = class {
            let vertex = self.finite(b, heavy)?;
            for (v, w) in result.iter_mut().flatten().zip(vertex.iter().flatten()) {
                *v += *w;
            }
        }
        Ok(result)
    }
    /// Apply the proper vertex pole (0) or finite term (1) to one massive parent order.
    pub fn apply(
        &self,
        b: Bridge,
        current: &ColourHelicities,
        order: usize,
    ) -> Result<(ColourHelicities, f64), String> {
        if order > 1 {
            return Err("the integrated vertex supplies its single pole and finite term".into());
        }
        self.vertex(b)?.apply(current, order)
    }

    pub fn checks(&self, b: Bridge) -> Result<&VertexChecks, String> {
        Ok(&self.vertex(b)?.diagnostics)
    }

    /// Propagate independent absolute component bounds through the same finite
    /// linear operator. No cancellation between separate parent estimates is assumed.
    pub(super) fn hard_parent_error(
        &self,
        class: Class,
        heavy: [f64; 16],
        finite_bubbles: &[C64; 4],
    ) -> Result<[f64; 16], String> {
        let vacuum = norm(
            class
                .bubbles()
                .into_iter()
                .map(|b| finite_bubbles[b.index()])
                .fold(ZERO, |a, b| a + b),
        );
        let mut error = heavy.map(|v| v * vacuum);
        if let Class::Triangle(b) = class {
            match &self.vertex(b)?.kernel {
                Kernel::S { ratios, .. } => {
                    for h in 0..16 {
                        error[h] += heavy[h] * norm(ratios[h][1]);
                    }
                }
                Kernel::Transfer {
                    tree,
                    vertex,
                    norm2,
                } => {
                    let coefficient =
                        (0..16).map(|h| norm(tree[h]) * heavy[h]).sum::<f64>() / *norm2;
                    for h in 0..16 {
                        error[h] += coefficient * norm(vertex[h][2]);
                    }
                }
                Kernel::TransverseHeavyLeg => (),
            }
        }
        Ok(error)
    }
}
