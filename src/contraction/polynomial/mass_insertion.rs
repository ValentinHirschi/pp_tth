//! Internal top-mass insertion D = m ∂/∂M of one native one-loop graph.
//!
//! The internal top mass M = m(1+δ) varies in every internal top line: in the
//! fermion propagator numerators, in the loop denominators and in the tree
//! denominators. External momenta, external spinors and polarizations (built at
//! the on-shell m), the unit Htt and QCD couplings and μ stay fixed. The result
//! is the δ¹ Taylor coefficient of the *integrand*, so every term is an
//! integral of the same on-shell family with at most one raised top power:
//!
//!   D(N / ∏ D_i^{a_i} · T) = (m∂_M N)/∏ D_i^{a_i} · T
//!                          + Σ_{top slots} 2 a_i m² N/(D_i^{a_i+1} ∏_{j≠i} D_j^{a_j}) · T
//!                          + Σ_{tree top lines} (2m²/d_t) N/∏ D_i^{a_i} · T.
//!
//! The numerator is a polynomial of degree at most n_top (the number of internal
//! top propagators) in the numerator mass. Its derivative uses exact Lagrange
//! weights on the integer nodes M/m = 0..n_top+1, which also measures the
//! vanishing (n_top+1)-th divided difference. Everything uses top units (m = 1).
use super::*;

/// Signed-target weights of the insertion and of its three parts. All share
/// the graph's family, chart and external state. Each part can be reduced on
/// its own; `total` is their exact sum. Only `central` has the ordinary D7
/// numerator holdout. The derivative targets carry zero numerator holdout sites.
/// The separate `report.integrand_check` compares the full signed integrand
/// with an independent finite difference when requested.
pub struct MassInsertionTargets {
    pub central: HelicityTargets,
    /// m ∂N/∂M with all denominators at M = m.
    pub numerator: HelicityTargets,
    /// Σ_tree 2m²/d_t times the central weights.
    pub tree: HelicityTargets,
    /// Σ_top-slots 2 a_i m² times the central weights with slot i raised by one.
    pub dotted: HelicityTargets,
    pub total: HelicityTargets,
    pub report: MassInsertionReport,
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct MassInsertionReport {
    pub graph: String,
    pub loop_top_slots: Vec<usize>,
    pub loop_top_powers: Vec<i16>,
    pub tree_top_propagators: usize,
    /// Σ_tree 2m²/d_t in top units.
    pub tree_factor: f64,
    pub numerator_mass_degree_bound: usize,
    pub lagrange_nodes: Vec<f64>,
    /// Scaled (n+1)-th mass divided difference over the D=5 interpolation coefficients.
    pub numerator_degree_residual: f64,
    pub integrand_check: Option<IntegrandCheck>,
}

/// Independent finite-difference variation of the complete graph integrand,
/// with the numerator mass and every top denominator moved together, compared
/// with the reconstructed signed targets at fresh loop momenta.
#[derive(Clone, Debug, serde::Serialize)]
pub struct IntegrandCheck {
    pub dimensions: Vec<usize>,
    pub samples: usize,
    pub steps: [f64; 2],
    /// max over samples of max|target − direct|/max|direct| for D(integrand).
    pub largest_scaled_error: f64,
    /// Same comparison for the central integrand (no insertion).
    pub largest_scaled_error_central: f64,
    /// Difference between the Richardson result and the fine-step derivative, same scaling.
    pub largest_step_difference: f64,
    /// Smallest factor min(1, min |D_top(k)|/m²) applied to the steps.
    pub smallest_step_scale: f64,
}

type Rows = BTreeMap<Vec<i16>, [WideRows; 2]>;

fn accumulate(into: &mut Rows, from: &HelicityTargets, raise: Option<usize>, factor: Wide) {
    for (key, c) in &from.terms {
        let mut key = key.clone();
        if let Some(slot) = raise {
            key[slot] += 1;
        }
        let row = into.entry(key).or_default();
        for k in 0..2 {
            for (to, v) in row[k]
                .iter_mut()
                .flatten()
                .zip(c.extended[k].iter().flatten())
            {
                *to += *v * factor;
            }
        }
    }
}

fn targets_from(template: &HelicityTargets, name: String, rows: Rows) -> HelicityTargets {
    let terms = rows
        .into_iter()
        .map(|(key, extended)| {
            (
                key,
                DimensionalCoefficient {
                    at_four: narrow_rows(&extended[0]),
                    epsilon: narrow_rows(&extended[1]),
                    extended,
                    higher: Vec::new(),
                },
            )
        })
        .collect();
    HelicityTargets {
        graph: name,
        channel: template.channel,
        family: template.family.clone(),
        coordinates: template.coordinates,
        terms,
        propagator_powers: template.propagator_powers.clone(),
        momenta_top_units: template.momenta_top_units,
        check: SamplingCheck {
            held_out_points: 0,
            largest_scaled_error: 0.,
            largest_cartesian_error: 0.,
            ..template.check.clone()
        },
    }
}

/// d/dx of the Lagrange basis polynomials on `nodes` at x.
fn lagrange_derivative(nodes: &[f64], x: f64) -> Vec<f64> {
    (0..nodes.len())
        .map(|j| {
            let den: f64 = (0..nodes.len())
                .filter(|&k| k != j)
                .map(|k| nodes[j] - nodes[k])
                .product();
            let num: f64 = (0..nodes.len())
                .filter(|&l| l != j)
                .map(|l| {
                    (0..nodes.len())
                        .filter(|&k| k != j && k != l)
                        .map(|k| x - nodes[k])
                        .product::<f64>()
                })
                .sum();
            num / den
        })
        .collect()
}

fn square(q: &[f64]) -> f64 {
    q[0] * q[0] - q[1..].iter().map(|x| x * x).sum::<f64>()
}

fn finite_rows(rows: &ColourHelicities) -> bool {
    rows.iter()
        .flatten()
        .all(|z| z.re.is_finite() && z.im.is_finite())
}

impl HelicityTargets {
    /// Evaluate the full HV integrand Σ_terms c(ε) ∏_slots x_slot^(−power).
    /// Supply the generating phase-space point (in physical or top units) and
    /// a finite K/mt in the stated spin dimension, away from propagator poles.
    pub fn integrand_at(
        &self,
        p: &PhaseSpacePoint,
        k: &[f64],
        dim: usize,
    ) -> Result<ColourHelicities, String> {
        if k.len() != dim || dim < 4 || !self.terms.values().all(|c| c.higher.is_empty()) {
            return Err(
                "integrand_at requires an HV target set and a matching loop dimension".into(),
            );
        }
        if !k.iter().all(|x| x.is_finite()) {
            return Err("integrand_at requires a finite loop momentum".into());
        }
        let p = top_units(p)?;
        if *p.momenta() != self.momenta_top_units {
            return Err("integrand_at requires the point used to build the targets".into());
        }
        let k2 = square(k);
        let dot: [f64; 4] = std::array::from_fn(|j| {
            let q = p.momenta()[j];
            2. * (k[0] * q[0] - (1..4).map(|i| k[i] * q[i]).sum::<f64>())
        });
        let mut values = vec![];
        for prop in &self.family.propagators {
            let mut q = k.to_vec();
            for mu in 0..4 {
                q[mu] += prop
                    .shift
                    .iter()
                    .zip(p.momenta())
                    .map(|(&a, r)| f64::from(a) * r[mu])
                    .sum::<f64>();
            }
            let mass = match prop.mass {
                Mass::Zero => 0.,
                Mass::Top => p.top_mass(),
                Mass::Higgs => p.higgs_mass(),
            };
            values.push(square(&q) - mass * mass);
        }
        for co in self.coordinates {
            if let Coordinate::Isp(j) = co {
                values.push(if j == 0 { k2 } else { dot[j - 1] });
            }
        }
        let eps = Wide::from(-0.5 * (dim as f64 - 4.));
        let mut out = WideRows::default();
        for (powers, c) in &self.terms {
            let factor = values
                .iter()
                .zip(powers)
                .map(|(&x, &a)| x.powi(-i32::from(a)))
                .product::<f64>();
            let factor = Wide::from(factor);
            for h in 0..16 {
                for colour in 0..3 {
                    out[h][colour] +=
                        (c.extended[0][h][colour] + c.extended[1][h][colour] * eps) * factor;
                }
            }
        }
        let result = narrow_rows(&out);
        if !finite_rows(&result) {
            return Err("non-finite signed integrand at the supplied loop momentum".into());
        }
        Ok(result)
    }
}

impl DiagramProjector {
    /// Internal top-mass insertion D = m∂/∂M of this graph at a physical point.
    /// With `check`, also compare the result with an independent finite
    /// difference of the full integrand at fresh loop momenta in D = 5 and 7.
    pub fn internal_mass_insertion(
        &self,
        point: &PhaseSpacePoint,
        check: bool,
    ) -> Result<MassInsertionTargets, String> {
        let p = top_units(point)?;
        let states = super::super::spin_states(self.low.channel, &p)?;
        let low = &self.low;
        let central = self.at_states(&p, &states)?;
        let props = low.family.propagators.len();
        let loop_top: Vec<usize> = (0..props)
            .filter(|&i| low.family.propagators[i].mass == Mass::Top && low.powers[i] > 0)
            .collect();
        let loop_top_powers: Vec<i16> = loop_top
            .iter()
            .map(|&i| i16::try_from(low.powers[i]).map_err(|e| e.to_string()))
            .collect::<Result<_, _>>()?;
        let (edges, _) = low.edges(&p, &vec![0.; low.net.clifford.dim])?;
        let mut tree_factor = 0.;
        let mut tree_count = 0;
        for e in low.routed.iter().filter(|e| e.tree_mass == Some(6)) {
            tree_factor += 2. / (square(&edges[e.edge]) - 1.);
            tree_count += 1;
        }
        let degree = loop_top_powers.iter().map(|&a| a as usize).sum::<usize>() + tree_count;
        // Numerator part: exact Lagrange derivative at M/m = 1.
        let nodes: Vec<f64> = (0..=degree + 1).map(|j| j as f64).collect();
        let weights = lagrange_derivative(&nodes, 1.);
        let top_divided: Vec<f64> = (0..nodes.len())
            .map(|j| {
                1. / (0..nodes.len())
                    .filter(|&k| k != j)
                    .map(|k| nodes[j] - nodes[k])
                    .product::<f64>()
            })
            .collect();
        let sites = &self.sites;
        let mut lo = BTreeMap::<Index, ColourHelicities>::new();
        let mut hi = BTreeMap::<Index, ColourHelicities>::new();
        let mut top_lo = BTreeMap::<Index, ColourHelicities>::new();
        let mut node_scale = 0_f64;
        for (j, &m) in nodes.iter().enumerate() {
            let l = interpolate(&low.prepare_with_numerator_mass(&p, states, m)?, sites, 5)?;
            let h = interpolate(
                &self.high.prepare_with_numerator_mass(&p, states, m)?,
                sites,
                6,
            )?;
            for &site in sites {
                add_scaled(lo.entry(site).or_insert(ZERO), &l[&site], weights[j]);
                add_scaled(hi.entry(site).or_insert(ZERO), &h[&site], weights[j]);
                add_scaled(
                    top_lo.entry(site).or_insert(ZERO),
                    &l[&site],
                    top_divided[j],
                );
                node_scale = l[&site]
                    .iter()
                    .flatten()
                    .map(|z| z.re.hypot(z.im))
                    .fold(node_scale, f64::max);
            }
        }
        let numerator_degree_residual = top_lo
            .values()
            .flatten()
            .flatten()
            .map(|z| z.re.hypot(z.im))
            .fold(0., f64::max)
            / node_scale.max(f64::MIN_POSITIVE);
        let numerator = signed_targets(
            low,
            &p,
            sites,
            self.coordinates,
            self.coordinate_slots,
            self.scalar_slots,
            |site| {
                let mut d = hi[&site];
                add_scaled(&mut d, &lo[&site], -1.);
                let mut val4 = lo[&site];
                add_scaled(&mut val4, &d, -1.);
                [val4, scale(d, -2.)]
            },
        )?;
        let name = |part: &str| format!("{}:{part}", low.name);
        let mut rows = Rows::new();
        accumulate(&mut rows, &central, None, Wide::from(tree_factor));
        let tree = targets_from(&central, name("tree"), rows);
        let mut rows = Rows::new();
        for (&slot, &a) in loop_top.iter().zip(&loop_top_powers) {
            accumulate(
                &mut rows,
                &central,
                Some(slot),
                Wide::from(2. * f64::from(a)),
            );
        }
        let dotted = targets_from(&central, name("dotted"), rows);
        let mut rows = Rows::new();
        for part in [&numerator, &tree, &dotted] {
            accumulate(&mut rows, part, None, Wide::from(1.));
        }
        let total = targets_from(&central, name("D"), rows);
        let integrand_check = if check {
            Some(self.integrand_check(&p, &states, &central, &total, &loop_top)?)
        } else {
            None
        };
        Ok(MassInsertionTargets {
            report: MassInsertionReport {
                graph: low.name.clone(),
                loop_top_slots: loop_top,
                loop_top_powers,
                tree_top_propagators: tree_count,
                tree_factor,
                numerator_mass_degree_bound: degree,
                lagrange_nodes: nodes,
                numerator_degree_residual,
                integrand_check,
            },
            central,
            numerator,
            tree,
            dotted,
            total,
        })
    }

    /// The direct integrand f(M) = N(k;M) ∏_tree d_t(m)/d_t(M) ∏_loop D_i(k;M)^(−a_i)
    /// with the native graph and tree factors at m, differentiated by 5-point
    /// central differences at two steps (Richardson-combined).
    fn integrand_check(
        &self,
        p: &PhaseSpacePoint,
        states: &[[[C64; 4]; 2]; 4],
        central: &HelicityTargets,
        total: &HelicityTargets,
        loop_top: &[usize],
    ) -> Result<IntegrandCheck, String> {
        let samples = [
            [0.37, -0.12, 0.73, -0.51, 0.38],
            [-0.82, 0.69, 0.31, 0.17, 1.27],
            [0.29, 0.44, -0.63, 0.92, 0.55],
        ];
        let steps = [2e-3, 1e-3];
        let mut out = IntegrandCheck {
            dimensions: vec![5, 7],
            samples: 0,
            steps,
            largest_scaled_error: 0.,
            largest_scaled_error_central: 0.,
            largest_step_difference: 0.,
            smallest_step_scale: 1.,
        };
        for (graph, dim) in [(&self.low, 5), (&self.verify, 7)] {
            let (edges, _) = graph.edges(p, &vec![0.; dim])?;
            let tree: Vec<f64> = graph
                .routed
                .iter()
                .filter(|e| e.tree_mass == Some(6))
                .map(|e| square(&edges[e.edge]))
                .collect();
            for x in samples {
                let k = loop_vector(x, dim);
                let f = |m: f64| -> Result<ColourHelicities, String> {
                    let prepared = graph.prepare_with_numerator_mass(p, *states, m)?;
                    let mut v = prepared.evaluate(&k)?;
                    let mut w = tree
                        .iter()
                        .map(|&q2| (q2 - 1.) / (q2 - m * m))
                        .product::<f64>();
                    for (i, prop) in graph.family.propagators.iter().enumerate() {
                        let mut q = k.clone();
                        for mu in 0..4 {
                            q[mu] += prop
                                .shift
                                .iter()
                                .zip(p.momenta())
                                .map(|(&a, r)| f64::from(a) * r[mu])
                                .sum::<f64>();
                        }
                        let mass = match prop.mass {
                            Mass::Zero => 0.,
                            Mass::Top => {
                                if loop_top.contains(&i) {
                                    m
                                } else {
                                    1.
                                }
                            }
                            Mass::Higgs => p.higgs_mass(),
                        };
                        w *= (square(&q) - mass * mass).powi(-(graph.powers[i] as i32));
                    }
                    for z in v.iter_mut().flatten() {
                        *z *= w;
                    }
                    if !finite_rows(&v) {
                        return Err(format!(
                            "non-finite direct integrand in graph {}",
                            graph.name
                        ));
                    }
                    Ok(v)
                };
                let derivative = |h: f64| -> Result<ColourHelicities, String> {
                    let mut d = ZERO;
                    for (c, s) in [(1., -2.), (-8., -1.), (8., 1.), (-1., 2.)] {
                        add_scaled(&mut d, &f(1. + s * h)?, c / (12. * h));
                    }
                    Ok(d)
                };
                // Scale the dimensionless mass step by the nearest |D_top|/m².
                let mut nearest = tree.iter().map(|&q2| (q2 - 1.).abs()).fold(1_f64, f64::min);
                for &i in loop_top {
                    let prop = &graph.family.propagators[i];
                    let mut q = k.clone();
                    for mu in 0..4 {
                        q[mu] += prop
                            .shift
                            .iter()
                            .zip(p.momenta())
                            .map(|(&a, r)| f64::from(a) * r[mu])
                            .sum::<f64>();
                    }
                    nearest = nearest.min((square(&q) - 1.).abs());
                }
                let relative = nearest.min(1.);
                if relative == 0. || !relative.is_finite() {
                    return Err(format!(
                        "mass stencil meets a propagator pole in graph {}",
                        graph.name
                    ));
                }
                out.smallest_step_scale = out.smallest_step_scale.min(relative);
                let coarse = derivative(steps[0] * relative)?;
                let fine = derivative(steps[1] * relative)?;
                // Richardson for a 4th-order stencil: (16 fine − coarse)/15.
                let mut rich = scale(fine, 16. / 15.);
                add_scaled(&mut rich, &coarse, -1. / 15.);
                if !finite_rows(&rich) {
                    return Err(format!(
                        "non-finite mass-stencil derivative in graph {}",
                        graph.name
                    ));
                }
                let reference = f(1.)?;
                let predicted = total.integrand_at(p, &k, dim)?;
                let central_predicted = central.integrand_at(p, &k, dim)?;
                let norm = |a: &ColourHelicities| {
                    a.iter()
                        .flatten()
                        .map(|z| z.re.hypot(z.im))
                        .fold(f64::MIN_POSITIVE, f64::max)
                };
                let diff = |a: &ColourHelicities, b: &ColourHelicities| {
                    a.iter()
                        .flatten()
                        .zip(b.iter().flatten())
                        .map(|(x, y)| (*x - *y).re.hypot((*x - *y).im))
                        .fold(0., f64::max)
                };
                let s = norm(&rich);
                out.largest_scaled_error =
                    out.largest_scaled_error.max(diff(&rich, &predicted) / s);
                out.largest_step_difference =
                    out.largest_step_difference.max(diff(&rich, &fine) / s);
                out.largest_scaled_error_central = out
                    .largest_scaled_error_central
                    .max(diff(&reference, &central_predicted) / norm(&reference));
                out.samples += 1;
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests;
