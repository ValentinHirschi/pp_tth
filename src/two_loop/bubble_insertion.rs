//! Subintegrate a closed massless-quark vacuum polarization on a gluon of an
//! outer one-loop graph. All momenta use the native HEPKit external labels.
//! The loop measure is dᴰl/(iπ^(D/2)); the strong coupling is stripped.

use crate::{
    amplitude::C64,
    contraction::{TwoLoopEdge, TwoLoopGraphInfo},
    families::Shift,
};
use serde::{Deserialize, Serialize};

pub mod physical_pentagon;

type Momentum = [i16; 6];

fn momentum(edge: &TwoLoopEdge) -> Momentum {
    let [a, b, c, d] = edge.shift;
    [edge.loops[0], edge.loops[1], a, b, c, d]
}

fn signed(p: Momentum, sign: i16) -> Momentum {
    p.map(|v| v * sign)
}

fn same_line(a: Momentum, b: Momentum) -> bool {
    a == b || a == signed(b, -1)
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct OuterLine {
    pub edge: usize,
    pub pdg: i64,
    /// With q the momentum of the dressed gluon, this denominator is
    /// (q + shift·[p1,p2,pt,ptbar])² − m².
    pub shift: Shift,
    pub massless: bool,
}

/// An exact change of the two independent loop momenta to the light-quark
/// momentum l and the gluon momentum q. Its integer determinant has modulus one.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BubbleInsertion {
    pub graph_id: String,
    pub graph_name: String,
    pub closed_light_pdg: i64,
    pub light_edges: [usize; 2],
    pub gluon_edges: [usize; 2],
    /// Rows are (native two-loop coefficients, four labelled external shifts).
    pub l_and_q_in_native_basis: [Momentum; 2],
    pub external_attachments: usize,
    pub tree_edges: Vec<usize>,
    /// The two copies of q² are implicit. This list holds all other loop lines.
    pub other_outer_lines: Vec<OuterLine>,
}

impl BubbleInsertion {
    /// Identify A=l², B=(l−q)², X=q², X=q² with q itself an outer integration
    /// variable. Every other loop-dependent propagator must be independent of l.
    pub fn identify(graph: &TwoLoopGraphInfo) -> Option<Self> {
        let &[light] = graph.closed_quark_flavours.as_slice() else {
            return None;
        };
        if !(1..=5).contains(&light.abs()) {
            return None;
        }
        let edges = graph
            .edges
            .iter()
            .filter(|e| !e.external && e.loops != [0, 0])
            .collect::<Vec<_>>();
        let light_edges = edges
            .iter()
            .copied()
            .filter(|e| e.massless && e.pdg.abs() == light.abs())
            .collect::<Vec<_>>();
        let gluons = edges
            .iter()
            .copied()
            .filter(|e| e.pdg == 21 && e.massless)
            .collect::<Vec<_>>();
        for (i, a) in light_edges.iter().enumerate() {
            for b in &light_edges[i + 1..] {
                if !graph.closed_quark_edges.is_empty()
                    && !graph
                        .closed_quark_edges
                        .iter()
                        .any(|c| c.len() == 2 && c.contains(&a.edge) && c.contains(&b.edge))
                {
                    continue;
                }
                // When vertex metadata is present the two quarks must make
                // the entire closed trace between the same pair of vertices.
                if let (Some(x), Some(y), Some(u), Some(v)) =
                    (a.source, a.target, b.source, b.target)
                    && (x == y || !((x == u && y == v) || (x == v && y == u)))
                {
                    continue;
                }
                let l = momentum(a);
                for (j, g) in gluons.iter().enumerate() {
                    for h in &gluons[j + 1..] {
                        if !same_line(momentum(g), momentum(h)) {
                            continue;
                        }
                        if let (Some(x), Some(y), Some(gs), Some(gt), Some(hs), Some(ht)) =
                            (a.source, a.target, g.source, g.target, h.source, h.target)
                        {
                            let joins = |v, s, t| v == s || v == t;
                            if !((joins(x, gs, gt) && joins(y, hs, ht))
                                || (joins(y, gs, gt) && joins(x, hs, ht)))
                            {
                                continue;
                            }
                        }
                        for orientation in [-1, 1] {
                            let q = signed(momentum(g), orientation);
                            if (l[0] * q[1] - l[1] * q[0]).abs() != 1
                                || !same_line(std::array::from_fn(|k| l[k] - q[k]), momentum(b))
                            {
                                continue;
                            }
                            let used = [a.edge, b.edge, g.edge, h.edge];
                            let lines = edges
                                .iter()
                                .filter(|e| !used.contains(&e.edge))
                                .map(|e| {
                                    let sign = if e.loops == [q[0], q[1]] {
                                        1
                                    } else if e.loops == [-q[0], -q[1]] {
                                        -1
                                    } else {
                                        return None;
                                    };
                                    Some(OuterLine {
                                        edge: e.edge,
                                        pdg: e.pdg,
                                        shift: std::array::from_fn(|k| {
                                            sign * e.shift[k] - q[k + 2]
                                        }),
                                        massless: e.massless,
                                    })
                                })
                                .collect::<Option<Vec<_>>>();
                            if let Some(other_outer_lines) = lines {
                                return Some(Self {
                                    graph_id: graph.id.clone(),
                                    graph_name: graph.name.clone(),
                                    closed_light_pdg: light.abs(),
                                    light_edges: [a.edge, b.edge],
                                    gluon_edges: [g.edge, h.edge],
                                    l_and_q_in_native_basis: [l, q],
                                    external_attachments: graph.external_attachments,
                                    tree_edges: graph
                                        .edges
                                        .iter()
                                        .filter(|e| !e.external && e.loops == [0, 0])
                                        .map(|e| e.edge)
                                        .collect(),
                                    other_outer_lines,
                                });
                            }
                        }
                    }
                }
            }
        }
        None
    }
}

fn gamma(x: f64) -> f64 {
    rug::Float::with_val(100, x).gamma().to_f64()
}

/// Dressed tensor and all other loop propagators for one routed graph.
/// Tree factors and the remaining external-state numerator belong to the caller.
pub struct SubintegratedPoint {
    pub q_squared: f64,
    pub spectators: Vec<f64>,
    pub tensor: DressedGluon,
}

impl BubbleInsertion {
    /// Evaluate at real outer momentum q away from individual propagator
    /// poles. External physical momenta are (p1,p2,pt,ptbar) with positive
    /// energies, using (E,px,py,pz). mu_squared = −q_perp² in the HV scheme.
    pub fn physical_point(
        &self,
        external: &[[f64; 4]; 4],
        q: [f64; 4],
        mu_squared: f64,
        top_mass_squared: f64,
        epsilon: f64,
        n_light: u32,
    ) -> Result<SubintegratedPoint, String> {
        if !mu_squared.is_finite()
            || !top_mass_squared.is_finite()
            || top_mass_squared <= 0.
            || !external.iter().flatten().chain(&q).all(|x| x.is_finite())
        {
            return Err("invalid physical insertion momenta or top mass".into());
        }
        let square =
            |p: [f64; 4]| p[0] * p[0] - p[1] * p[1] - p[2] * p[2] - p[3] * p[3] - mu_squared;
        let q_squared = square(q);
        let tensor = dressed_gluon(epsilon, q_squared, n_light)?;
        let spectators = self
            .other_outer_lines
            .iter()
            .map(|line| {
                let m2 = if line.massless {
                    0.
                } else if line.pdg.abs() == 6 {
                    top_mass_squared
                } else {
                    return Err(format!(
                        "unrecognized massive outer line with PDG {}",
                        line.pdg
                    ));
                };
                let p = std::array::from_fn(|i| {
                    q[i] + line
                        .shift
                        .iter()
                        .zip(external)
                        .map(|(s, p)| f64::from(*s) * p[i])
                        .sum::<f64>()
                });
                let den = square(p) - m2;
                if !den.is_finite() || den == 0. {
                    return Err(format!("outer propagator {} is singular", line.edge));
                }
                Ok(den)
            })
            .collect::<Result<Vec<_>, String>>()?;
        Ok(SubintegratedPoint {
            q_squared,
            spectators,
            tensor,
        })
    }
}

impl SubintegratedPoint {
    /// The two arguments are the contractions of the residual numerator
    /// J_μν with g^μν and q^μq^ν respectively, including extra dimensions.
    pub fn contract(&self, trace: C64, q_q: C64) -> C64 {
        self.spectators.iter().fold(
            self.tensor.metric * trace + self.tensor.longitudinal * q_q,
            |z, d| z * (1. / d),
        )
    }
}

/// Euclidean Feynman-parameter density after subintegration. The four
/// components of the external vectors may be embedded in D dimensions by
/// analytic continuation. All other propagators carry their native unit index.
/// The integration measure is dξ₁…dξₘ δ(1−Σξ) dy, 0<y<1. The metric and
/// longitudinal densities correspond respectively to 1 and (q·v)(q·w)/q²
/// multiplying the scalar two-loop integrand 1/[l²(l−q)²q²∏Pᵢ].
#[derive(Clone)]
pub struct EuclideanOuter {
    epsilon: f64,
    p: f64,
    normalization: f64,
    shifts: Vec<[f64; 4]>,
    masses_squared: Vec<f64>,
    v: [f64; 4],
    w: [f64; 4],
}

fn dot(a: [f64; 4], b: [f64; 4]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

impl EuclideanOuter {
    /// Momenta and masses share units. The spacelike integral converges at
    /// the isolated soft dressed line for 0<ε<1/2. Additional exceptional
    /// massless kinematics can require analytic continuation.
    pub fn new(
        shifts: Vec<[f64; 4]>,
        masses_squared: Vec<f64>,
        v: [f64; 4],
        w: [f64; 4],
        epsilon: f64,
    ) -> Result<Self, String> {
        if !(0. < epsilon && epsilon < 0.5)
            || shifts.is_empty()
            || shifts.len() != masses_squared.len()
            || !shifts
                .iter()
                .flatten()
                .chain(&v)
                .chain(&w)
                .all(|x| x.is_finite())
            || !masses_squared.iter().all(|&x| x.is_finite() && x >= 0.)
        {
            return Err("invalid Euclidean insertion geometry or epsilon outside (0,1/2)".into());
        }
        let p = shifts.len() as f64 - 1. + 2. * epsilon;
        let normalization = gamma(epsilon) * gamma(1. - epsilon).powi(2) * gamma(p)
            / (gamma(2. - 2. * epsilon) * gamma(1. + epsilon));
        Ok(Self {
            epsilon,
            p,
            normalization,
            shifts,
            masses_squared,
            v,
            w,
        })
    }

    /// Complete the remaining one-loop Gaussian at fixed tail parameters.
    pub fn at_simplex(&self, xi: &[f64]) -> Result<EuclideanSlice, String> {
        if xi.len() != self.shifts.len()
            || xi.iter().any(|x| !x.is_finite() || *x < 0.)
            || (xi.iter().sum::<f64>() - 1.).abs() > 1e-10
        {
            return Err("tail parameters must be nonnegative and sum to one".into());
        }
        let mut r = [0.; 4];
        let mut mass = 0.;
        let mut r2 = 0.;
        for ((&x, s), m2) in xi.iter().zip(&self.shifts).zip(&self.masses_squared) {
            mass += x * m2;
            r2 += x * dot(*s, *s);
            for i in 0..4 {
                r[i] += x * s[i];
            }
        }
        // Computing the variance as a sum of squares preserves the soft
        // corner when a tail is massless and one ξ tends to one.
        let variance = xi
            .iter()
            .zip(&self.shifts)
            .map(|(x, s)| {
                let d = std::array::from_fn(|i| s[i] - r[i]);
                x * dot(d, d)
            })
            .sum::<f64>();
        Ok(EuclideanSlice {
            epsilon: self.epsilon,
            p: self.p,
            normalization: self.normalization,
            mass,
            variance,
            r2,
            rv_rw: dot(r, self.v) * dot(r, self.w),
            v_w: dot(self.v, self.w),
        })
    }
}

pub struct EuclideanSlice {
    epsilon: f64,
    p: f64,
    normalization: f64,
    mass: f64,
    variance: f64,
    r2: f64,
    rv_rw: f64,
    v_w: f64,
}

impl EuclideanSlice {
    /// Supply y and its complement separately when an endpoint map evaluates
    /// them with better relative accuracy than an explicit subtraction.
    pub fn densities(&self, y: f64, one_minus_y: f64) -> [f64; 2] {
        let delta = self.mass + one_minus_y * self.variance + y * self.r2;
        let scalar = self.normalization
            * y.powf(self.epsilon)
            * one_minus_y.powf(-2. * self.epsilon)
            * delta.powf(-self.p);
        let longitudinal = scalar * y / (1. + self.epsilon)
            * (self.p * one_minus_y * self.rv_rw / delta + 0.5 * self.v_w);
        [scalar, longitudinal]
    }
}

/// Coefficient of (gᵘᵛ−qᵘqᵛ/q²) relative to a single bare gluon
/// propagator, per T_F n_l B₀, including the closed-fermion sign.
pub fn transverse_trace(d: f64) -> f64 {
    -2. * (d - 2.) / (d - 1.)
}

/// Six-line pinch of qqbar D108, identical to the physical scalar corner of
/// family T2 in arXiv:2312.08131. The raw integral has poles ε⁻³ and ε⁻².
/// I18=(1−2ε) ε³ (mH²+v12) v15 times the raw integral. The authors' two
/// raw measures dᴰk/(iπ^(D/2)) are used, with unit mass reference.
#[derive(Clone, Debug, Serialize)]
pub struct PentaBubblePoles {
    pub scalar_eps_minus3: C64,
    pub scalar_eps_minus2: C64,
    pub canonical_weight0: C64,
    pub canonical_weight1: C64,
}

/// Signed all-incoming chart (v12,v23,v34,v45,v15,mt²,mH²) of that paper.
/// The logarithms are for the positive-energy ttH production region.
pub fn penta_bubble_t2_poles(chart: [f64; 7]) -> Result<PentaBubblePoles, String> {
    let [v12, _, v34, s, v15, mt2, mh2] = chart;
    let delta = mh2 + v12;
    let st = -v15;
    let u = -v34;
    if !chart.iter().all(|v| v.is_finite()) || [delta, u, st, s, mt2, mh2].iter().any(|&v| v <= 0.)
    {
        return Err(
            "the T2 pole formula requires the physical production signs and finite positive masses"
                .into(),
        );
    }
    let c0 = C64::new(0.5, 0.);
    let euler_gamma = rug::Float::with_val(100, rug::float::Constant::Euler).to_f64();
    // The on-shell soft triangle gives ln(S/m_t), and the subtracted
    // collinear spectator gives ln(Δ/U)−iπ. The timelike light bubble adds
    // one half of the physical iπ cut. Raw loop measures supply −γ_E.
    let c1 = C64::new(
        u.ln() + 0.5 * mt2.ln() - st.ln() - delta.ln() - 0.5 * s.ln() - euler_gamma,
        1.5 * std::f64::consts::PI,
    );
    let inv = 1. / (delta * v15);
    Ok(PentaBubblePoles {
        scalar_eps_minus3: c0 * inv,
        scalar_eps_minus2: (c1 + c0 * 2.) * inv,
        canonical_weight0: c0,
        canonical_weight1: c1,
    })
}

/// The two independent terms of the dressed gluon at fixed q², with T_F=1/2.
/// Contract as gᵘᵛ·metric + qᵘqᵛ·longitudinal. Both terms retain the
/// Minkowski Feynman prescription. Neither (16π²)⁻¹ nor the MS-bar scale is included.
#[derive(Clone, Debug, Serialize)]
pub struct DressedGluon {
    pub bubble: C64,
    pub metric: C64,
    pub longitudinal: C64,
    /// Powers of (−q²−i0) in the metric and longitudinal denominators after
    /// accounting for the two explicit gluon propagators.
    pub effective_powers: [f64; 2],
}

pub fn dressed_gluon(epsilon: f64, q_squared: f64, n_light: u32) -> Result<DressedGluon, String> {
    if !q_squared.is_finite()
        || q_squared == 0.
        || !epsilon.is_finite()
        || epsilon == 0.
        || epsilon.abs() >= 1.
    {
        return Err("the massless insertion requires nonzero q² and 0 < |epsilon| < 1".into());
    }
    let magnitude = gamma(epsilon) * gamma(1. - epsilon).powi(2) / gamma(2. - 2. * epsilon)
        * q_squared.abs().powf(-epsilon);
    let phase = if q_squared > 0. {
        std::f64::consts::PI * epsilon
    } else {
        0.
    };
    let bubble = C64::new(phase.cos() * magnitude, phase.sin() * magnitude);
    let metric =
        bubble * (0.5 * f64::from(n_light) * transverse_trace(4. - 2. * epsilon) / q_squared);
    Ok(DressedGluon {
        bubble,
        metric,
        longitudinal: metric * (-1. / q_squared),
        effective_powers: [1. + epsilon, 2. + epsilon],
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quark_pole_and_timelike_discontinuity_fix_the_tensor_normalization() {
        let eps = 1e-7;
        let s = 2.;
        let tf_nl = 2.5;
        let t = dressed_gluon(eps, s, 5).unwrap();
        assert!((eps * s * t.metric.re / tf_nl + 4. / 3.).abs() < 1e-6);
        assert!((s * t.metric.im / tf_nl + 4. * std::f64::consts::PI / 3.).abs() < 2e-6);
        assert_eq!(t.metric + t.longitudinal * s, C64::new(0., 0.));
        assert_eq!(dressed_gluon(eps, -s, 5).unwrap().metric.im, 0.);
    }
}
