use super::{
    KiteProjection, SelfEnergyKind,
    assembly::{IntegratedKite, KiteMasterTable},
    gluon_self_energy_kind, vacuum_translation,
};
use crate::{
    amplitude::C64,
    contraction::{ColourHelicities, TwoLoopGraphInfo, TwoLoopNumerator},
    families::Channel,
    kinematics::PhaseSpacePoint,
};
use feynkit_graph::FeynmanDiagram;
use std::collections::{BTreeMap, BTreeSet};
type GluonBases = [[[C64; 4]; 2]; 2];

/// The complete pure-glue and ghost two-loop insertion in the s-channel gluon.
/// The proper and serial insertions have separate graph sets and propagator factors.
pub struct NativeGluonSelfEnergy<'a> {
    pub kind: SelfEnergyKind,
    graphs: Vec<(&'a FeynmanDiagram, TwoLoopGraphInfo)>,
}

#[derive(Debug, serde::Serialize)]
pub struct SelfEnergyGraphCheck {
    pub id: String,
    pub scaleless_translation: Option<[i32; 3]>,
    pub signed_targets: usize,
    pub max_heldout_momentum: f64,
    pub max_heldout_colour: f64,
    pub max_coherent_spin: f64,
}

pub struct SelfEnergyProjection {
    pub checks: Vec<SelfEnergyGraphCheck>,
    pub unique_targets: usize,
    pub masters: IntegratedKite,
    s_over_mt_squared: f64,
    top_mass: f64,
}
impl SelfEnergyProjection {
    /// Physical HV gg helicities in [T^a T^b, T^b T^a, δ^ab 1], at each
    /// Laurent order through ε⁰, with g_s=|Htt|=1. The returned quantities
    /// have the same units and phase convention as GgBorn.
    pub fn amplitudes(&self, mu_squared: f64) -> Result<BTreeMap<i32, ColourHelicities>, String> {
        let mut out = self
            .masters
            .laurent(self.s_over_mt_squared, mu_squared / self.top_mass.powi(2))?;
        let factor =
            C64::new(0., -1.) / ((16. * std::f64::consts::PI.powi(2)).powi(2) * self.top_mass);
        for row in out.values_mut() {
            for z in row.iter_mut().flatten() {
                *z *= factor;
            }
        }
        Ok(out)
    }
}

impl<'a> NativeGluonSelfEnergy<'a> {
    /// Accept the complete HEPKit labelled two-loop gg catalogue returned by
    /// two_loop::inventory::generate_full_gg. Flavour copies give the same graph set.
    pub fn from_diagrams(
        diagrams: &'a [FeynmanDiagram],
        kind: SelfEnergyKind,
    ) -> Result<Self, String> {
        let mut graphs = Vec::new();
        let mut identities = BTreeSet::new();
        for g in diagrams {
            let info = TwoLoopGraphInfo::from_diagram(g)?;
            if gluon_self_energy_kind(&info) == Some(kind) {
                if !identities.insert(info.id.clone()) {
                    return Err("duplicate labelled gluon self-energy graph".into());
                }
                graphs.push((g, info));
            }
        }
        let count = if kind == SelfEnergyKind::Proper {
            28
        } else {
            8
        };
        if graphs.len() != count {
            return Err(format!(
                "expected {count} labelled {kind:?} gluon self-energy graphs, found {}",
                graphs.len()
            ));
        }
        Ok(Self { kind, graphs })
    }

    /// Reconstruct the signed HEPKit graphs at the specified event, then use
    /// the supplied Q(d) reduction. Every nonzero graph is checked at
    /// independent D=9 loop momenta, colour and coherent external spin states.
    pub fn project(
        &self,
        point: &PhaseSpacePoint,
        table: &KiteMasterTable,
    ) -> Result<SelfEnergyProjection, String> {
        self.project_states(point, table, None, None)
            .map(|(p, _)| p)
    }

    /// Probe the off-shell longitudinal form factor with just one heavy-line
    /// Higgs placement. The unphysical beam configurations (p1,p1) and
    /// (p2,p2) generate the s-channel currents s p1 and -s p2, respectively.
    /// Their difference selects q=p1+p2. A single heavy-line placement has
    /// nonzero q·H and therefore independently detects a longitudinal tensor.
    pub fn longitudinal(
        &self,
        point: &PhaseSpacePoint,
        table: &KiteMasterTable,
        next_to_top: bool,
        mu_squared: f64,
    ) -> Result<BTreeMap<i32, LongitudinalResidual>, String> {
        let p = point.momenta();
        let a = p[0].map(|z| C64::new(z / point.top_mass(), 0.));
        let b = p[1].map(|z| C64::new(z / point.top_mass(), 0.));
        let scale = mu_squared / point.top_mass().powi(2);
        if !(scale.is_finite() && scale > 0.) {
            return Err("expected finite positive mu squared in GeV squared".into());
        }
        let (projected, individual) =
            self.project_states(point, table, Some([[a, b]; 2]), Some((next_to_top, scale)))?;
        let sum = projected.masters.laurent(point.invariants().s12, scale)?;
        let mut rows = BTreeMap::new();
        for (power, w) in sum {
            let components = longitudinal_components(&w);
            let largest_absolute = components
                .iter()
                .flatten()
                .map(|z| z.re.hypot(z.im))
                .fold(0., f64::max);
            let individual_norm = individual.get(&power).copied().unwrap_or_default();
            rows.insert(
                power,
                LongitudinalResidual {
                    components,
                    largest_absolute,
                    individual_norm,
                    scaled: if individual_norm > 0. {
                        Some(largest_absolute / individual_norm)
                    } else {
                        None
                    },
                },
            );
        }
        Ok(rows)
    }

    fn project_states(
        &self,
        point: &PhaseSpacePoint,
        table: &KiteMasterTable,
        beams: Option<GluonBases>,
        placement: Option<(bool, f64)>,
    ) -> Result<(SelfEnergyProjection, BTreeMap<i32, f64>), String> {
        let s = point.invariants().s12;
        let mut masters = IntegratedKite::default();
        let mut checks = Vec::with_capacity(self.graphs.len());
        let mut targets = BTreeSet::new();
        let mut individual = BTreeMap::<i32, f64>::new();
        for (diagram, info) in &self.graphs {
            if let Some((requested, _)) = placement {
                let vertex = |leg| {
                    info.edges
                        .iter()
                        .find(|e| e.external_index == Some(leg))
                        .and_then(|e| e.source.or(e.target))
                };
                if (vertex(2) == vertex(4)) != requested {
                    continue;
                }
            }
            let translation = vacuum_translation(info);
            let mut check = SelfEnergyGraphCheck {
                id: info.id.clone(),
                scaleless_translation: translation,
                signed_targets: 0,
                max_heldout_momentum: 0.,
                max_heldout_colour: 0.,
                max_coherent_spin: 0.,
            };
            if translation.is_none() {
                let n = if let Some(waves) = beams {
                    TwoLoopNumerator::from_gluon_polarizations(diagram, point, waves, 2500)?
                } else {
                    TwoLoopNumerator::from_diagram(diagram, Channel::Gg, point, 2500)?
                };
                check.max_heldout_momentum =
                    n.check.max_scaled_error.max(n.check.max_rotation_error);
                check.max_heldout_colour = n.check.max_independent_colour_error;
                check.max_coherent_spin = n.check.max_coherent_spin_error;
                if [
                    check.max_heldout_momentum,
                    check.max_heldout_colour,
                    check.max_coherent_spin,
                ]
                .into_iter()
                .any(|x| !x.is_finite() || x > 1e-9)
                {
                    return Err(format!(
                        "D=9 momentum, colour or spin check failed for {}: {check:?}",
                        info.id
                    ));
                }
                let projected = KiteProjection::from_terms(info, point, &n.coefficients)?;
                check.signed_targets = projected.weights.len();
                let mut gram = IntegratedKite::default();
                for (powers, weights) in projected.weights {
                    targets.insert(powers);
                    masters.add(table, s, powers, &weights)?;
                    if placement.is_some() {
                        gram.add(table, s, powers, &weights)?;
                    }
                }
                if let Some((_, scale)) = placement {
                    for (power, values) in gram.laurent(s, scale)? {
                        let absolute = longitudinal_components(&values)
                            .iter()
                            .flatten()
                            .map(|v| v.re.hypot(v.im))
                            .fold(0., f64::max);
                        *individual.entry(power).or_default() += absolute;
                    }
                }
            }
            checks.push(check);
        }
        if placement.is_some() && 2 * checks.len() != self.graphs.len() {
            return Err(
                "the two Higgs placements have different graph counts in the gluon self energy"
                    .into(),
            );
        }
        Ok((
            SelfEnergyProjection {
                checks,
                unique_targets: targets.len(),
                masters,
                s_over_mt_squared: s,
                top_mass: point.top_mass(),
            },
            individual,
        ))
    }
}

#[derive(serde::Serialize)]
pub struct LongitudinalResidual {
    pub components: [[C64; 3]; 4],
    pub largest_absolute: f64,
    pub individual_norm: f64,
    pub scaled: Option<f64>,
}
fn longitudinal_components(w: &ColourHelicities) -> [[C64; 3]; 4] {
    std::array::from_fn(|h| std::array::from_fn(|c| w[h][c] - w[h + 12][c]))
}
