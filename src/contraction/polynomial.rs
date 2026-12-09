//! Fixed-helicity polynomial coefficients of one canonical loop numerator.

use super::{
    ColourHelicities, GraphContraction, PreparedGraph,
    wide::{Wide, WideRows, multiply_add, narrow_rows},
};
use crate::{
    amplitude::C64,
    families::{Channel, Family, Mass},
    kinematics::PhaseSpacePoint,
    numerator::{Coordinate, ProjectionFrame},
};
use feynkit_graph::FeynmanDiagram;
use std::collections::BTreeMap;
use symbolica::domains::float::RealLike;

mod evanescent;
pub use evanescent::{EvanescentGraphCheck, EvanescentProjector};
mod mass_insertion;
pub use mass_insertion::{IntegrandCheck, MassInsertionReport, MassInsertionTargets};

/// The raw one-loop HV numerator is affine in the spin dimension.
#[derive(Clone)]
pub struct DimensionalCoefficient {
    pub at_four: ColourHelicities,
    pub epsilon: ColourHelicities,
    pub(super) extended: [WideRows; 2],
    // Inclusive external-spin contractions can add two powers of epsilon.
    pub(super) higher: Vec<WideRows>,
}

/// Infinity-norm condition numbers of the external Lorentz Gram matrix,
/// the Cartesian map to 2K·p_i, and the denominator/ISP linear chart.
#[derive(Clone, Copy, Debug, Default, serde::Serialize)]
pub struct ChartCondition {
    pub external_gram: f64,
    pub cartesian: f64,
    pub denominator_coordinates: f64,
}

#[derive(Clone, Debug)]
pub struct SamplingCheck {
    pub rank: usize,
    pub training_points_per_dimension: usize,
    pub held_out_points: usize,
    /// Maximum over unused sites of max|target−direct|/max|direct| across helicities and colours.
    pub largest_scaled_error: f64,
    /// Same independent comparison before the signed-power change of basis.
    pub largest_cartesian_error: f64,
    pub condition: ChartCondition,
}

pub struct HelicityTargets {
    pub graph: String,
    pub(super) channel: Channel,
    pub family: Family,
    pub coordinates: [Coordinate; 5],
    pub terms: BTreeMap<Vec<i16>, DimensionalCoefficient>,
    pub propagator_powers: Vec<i16>,
    pub(super) momenta_top_units: [[f64; 4]; 5],
    pub check: SamplingCheck,
}

type Index = [u8; 5];
type Polynomial = BTreeMap<Index, Wide>;
const ZERO: ColourHelicities = [[C64 { re: 0., im: 0. }; 3]; 16];

fn add_scaled(target: &mut ColourHelicities, source: &ColourHelicities, weight: f64) {
    for (to, from) in target.iter_mut().flatten().zip(source.iter().flatten()) {
        *to += *from * weight;
    }
}

fn scale(mut value: ColourHelicities, w: f64) -> ColourHelicities {
    for v in value.iter_mut().flatten() {
        *v *= w;
    }
    value
}

fn poly_add(out: &mut Polynomial, p: &Polynomial, c: Wide) {
    if c != Wide::default() {
        for (&k, &v) in p {
            *out.entry(k).or_default() += c * v;
        }
    }
}
fn poly_mul(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut out = Polynomial::new();
    for (i, ai) in a {
        for (j, bj) in b {
            let k = std::array::from_fn(|n| i[n] + j[n]);
            *out.entry(k).or_default() += *ai * *bj;
        }
    }
    out.retain(|_, c| *c != Wide::default());
    out
}
fn constant(x: Wide) -> Polynomial {
    BTreeMap::from([([0; 5], x)])
}

/// n=0,1,2,... samples on both sides of zero for the four physical
/// coordinates. The positive variable μ² uses nodes 0,1,2,... .
fn node(axis: usize, n: u8) -> f64 {
    if axis == 4 {
        f64::from(n)
    } else if n % 2 == 0 {
        -f64::from(n / 2)
    } else {
        f64::from(n.div_ceil(2))
    }
}

fn bounded(rank: usize) -> Vec<Index> {
    fn append(axis: usize, left: usize, key: &mut Index, out: &mut Vec<Index>) {
        if axis == 5 {
            out.push(*key);
            return;
        }
        let degree = if axis == 4 { 2 } else { 1 };
        for i in 0..=left / degree {
            key[axis] = i as u8;
            append(axis + 1, left - degree * i, key, out);
        }
    }
    let mut out = vec![];
    append(0, rank, &mut [0; 5], &mut out);
    out
}

fn loop_vector(x: [f64; 5], dim: usize) -> Vec<f64> {
    let mut k = vec![0.; dim];
    k[..4].copy_from_slice(&x[..4]);
    k[4] = x[4].sqrt();
    k
}

/// Multivariate divided differences on a lower set use the same sample sites
/// for every vector component and helicity. Convert Newton to power basis
/// axis by axis while the other four degrees stay fixed.
fn interpolate(
    graph: &PreparedGraph<'_>,
    sites: &[Index],
    dim: usize,
) -> Result<BTreeMap<Index, ColourHelicities>, String> {
    let mut values = BTreeMap::new();
    for &p in sites {
        let x = std::array::from_fn(|i| node(i, p[i]));
        values.insert(p, graph.evaluate(&loop_vector(x, dim))?);
    }
    divided_differences(&mut values, sites);
    Ok(values)
}

fn divided_differences(values: &mut BTreeMap<Index, ColourHelicities>, sites: &[Index]) {
    interpolate_lower_set(values, sites, node);
}

pub(super) fn interpolate_lower_set<const N: usize>(
    values: &mut BTreeMap<[u8; N], ColourHelicities>,
    sites: &[[u8; N]],
    node: impl Fn(usize, u8) -> f64,
) {
    // A lower set has shorter rows at larger degrees in other axes.
    // Complete all Newton differences before the Newton-to-monomial conversion,
    // which mixes high degrees into low ones.
    for to_power in [false, true] {
        for axis in 0..N {
            let mut lines: BTreeMap<[u8; N], Vec<[u8; N]>> = BTreeMap::new();
            for &p in sites {
                let mut base = p;
                base[axis] = 0;
                lines.entry(base).or_default().push(p);
            }
            for keys in lines.values_mut() {
                keys.sort_by_key(|k| k[axis]);
                if !to_power {
                    for j in 1..keys.len() {
                        for k in (j..keys.len()).rev() {
                            let next = values[&keys[k - 1]];
                            let val = values.get_mut(&keys[k]).unwrap();
                            add_scaled(val, &next, -1.);
                            *val =
                                scale(*val, 1. / (node(axis, k as u8) - node(axis, (k - j) as u8)));
                        }
                    }
                } else {
                    for j in (0..keys.len() - 1).rev() {
                        for k in j..keys.len() - 1 {
                            let high = values[&keys[k + 1]];
                            add_scaled(
                                values.get_mut(&keys[k]).unwrap(),
                                &high,
                                -node(axis, j as u8),
                            );
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn lower_set_recovers_a_mixed_quartic_before_cartesian_conversion() {
        let sites = bounded(4);
        let mut values = BTreeMap::new();
        for &p in &sites {
            let x: [f64; 5] = std::array::from_fn(|i| node(i, p[i]));
            let mut v = ZERO;
            v[0][0] = C64::new(
                7. * x[0].powi(3) * x[2] - 3. * x[1].powi(2),
                2. * x[4] * x[3] * x[0],
            );
            values.insert(p, v);
        }
        divided_differences(&mut values, &sites);
        for (p, v) in values {
            let expected = match p {
                [3, 0, 1, 0, 0] => C64::new(7., 0.),
                [0, 2, 0, 0, 0] => C64::new(-3., 0.),
                [1, 0, 0, 1, 1] => C64::new(0., 2.),
                _ => C64::default(),
            };
            assert_eq!(v[0][0], expected, "at {p:?}");
        }
    }
    #[test]
    fn scalar_chart_preserves_a_cartesian_quartic_near_a_small_gram_determinant() {
        use crate::{
            families::Propagator, kinematics::Orientation, master_bank::PublishedBoundary,
        };
        let x = PublishedBoundary::point();
        let p = PhaseSpacePoint::from_invariants(
            x.coordinates.each_ref().map(|r| r.to_f64()),
            1.,
            x.higgs_mass_squared.to_f64().sqrt(),
            Orientation::Negative,
        )
        .unwrap();
        let family = Family {
            propagators: [
                (Mass::Zero, [-1, 0, 1, 0]),
                (Mass::Top, [-1, -1, 1, 1]),
                (Mass::Top, [-1, 0, 0, 0]),
                (Mass::Top, [-1, 0, 1, 1]),
                (Mass::Top, [0, 0, 0, 0]),
            ]
            .map(|(mass, shift)| Propagator { mass, shift })
            .to_vec(),
        };
        let (coordinates, slots, n) = ProjectionFrame::coordinate_layout(&family).unwrap();
        let (vars, condition) = cartesian(&family, coordinates, &p).unwrap();
        let y2 = poly_mul(&vars[2], &vars[2]);
        let base = vec![1; n];
        let terms = poly_mul(&y2, &y2)
            .into_iter()
            .map(|(k, c)| {
                let mut powers = base.clone();
                for i in 0..5 {
                    powers[slots[i]] -= i16::from(k[i]);
                }
                let mut extended = [WideRows::default(); 2];
                extended[0][0][0].re = c;
                (
                    powers,
                    DimensionalCoefficient {
                        at_four: narrow_rows(&extended[0]),
                        epsilon: ZERO,
                        extended,
                        higher: Vec::new(),
                    },
                )
            })
            .collect();
        let weights = HelicityTargets {
            graph: "D099-quartic-coordinate-check".into(),
            channel: Channel::Gg,
            family,
            coordinates,
            terms,
            propagator_powers: base,
            momenta_top_units: *p.momenta(),
            check: SamplingCheck {
                rank: 4,
                training_points_per_dimension: 0,
                held_out_points: 0,
                largest_scaled_error: 0.,
                largest_cartesian_error: 0.,
                condition,
            },
        };
        let k = [0.37, -0.12, 0.73, -0.51, 0.61];
        let got = weights.at_numerator(&p, &k, 5).unwrap()[0][0].re;
        assert!((got - k[2].powi(4)).abs() < 2e-11, "{got} for K_y^4");
    }
}

fn invert<const N: usize>(input: [[f64; N]; N]) -> Result<[[Wide; N]; N], String> {
    let mut a = input.map(|r| r.map(Wide::from));
    let mut b = std::array::from_fn(|i| std::array::from_fn(|j| Wide::from(f64::from(i == j))));
    for i in 0..N {
        let pivot = (i..N)
            .max_by(|&l, &r| a[l][i].to_f64().abs().total_cmp(&a[r][i].to_f64().abs()))
            .unwrap();
        a.swap(i, pivot);
        b.swap(i, pivot);
        let scale = a[i][i];
        if scale == Wide::default() || !scale.to_f64().is_finite() {
            return Err("singular external momentum chart".into());
        }
        for j in 0..N {
            a[i][j] /= scale;
            b[i][j] /= scale;
        }
        for l in 0..N {
            if l != i {
                let c = a[l][i];
                for j in 0..N {
                    a[l][j] -= c * a[i][j];
                    b[l][j] -= c * b[i][j];
                }
            }
        }
    }
    Ok(b)
}

fn condition_number<const N: usize>(matrix: &[[f64; N]; N], inverse: &[[Wide; N]; N]) -> f64 {
    let norm = matrix
        .iter()
        .map(|r| r.iter().map(|v| v.abs()).sum::<f64>())
        .fold(0., f64::max);
    let inv_norm = inverse
        .iter()
        .map(|r| r.iter().map(|v| v.to_f64().abs()).sum::<f64>())
        .fold(0., f64::max);
    norm * inv_norm
}

pub(super) fn top_units(p: &PhaseSpacePoint) -> Result<PhaseSpacePoint, String> {
    let m = p.top_mass();
    PhaseSpacePoint::new(
        p.momenta().map(|v| v.map(|x| x / m)),
        1.,
        p.higgs_mass() / m,
    )
    .map_err(|e| e.to_string())
}

/// Four physical Cartesian components and μ² as polynomials in the
/// denominator/ISP chart. Every coordinate has dimensions of mt² before
/// normalization. The explicit signed momentum components retain orientation.
fn cartesian(
    family: &Family,
    coordinates: [Coordinate; 5],
    p: &PhaseSpacePoint,
) -> Result<([Polynomial; 5], ChartCondition), String> {
    let inv = p.invariants();
    let invariant = [
        1.,
        inv.higgs_mass_squared,
        inv.s12,
        inv.t13,
        inv.t14,
        inv.t23,
        inv.t24,
    ]
    .map(Wide::from);
    let mut m = [[0.; 5]; 5];
    let mut offsets = [Wide::default(); 5];
    for (i, co) in coordinates.iter().enumerate() {
        match *co {
            Coordinate::Propagator(j) => {
                let (row, offset) = family.propagators[j].coefficients();
                m[i] = row.map(f64::from);
                offsets[i] = offset
                    .into_iter()
                    .zip(invariant)
                    .fold(Wide::default(), |s, (x, v)| {
                        s + Wide::from(f64::from(x)) * v
                    });
            }
            Coordinate::Isp(j) => m[i][j] = 1.,
        }
    }
    let inv_m = invert(m)?;
    let y: [Polynomial; 5] = std::array::from_fn(|i| {
        let mut r = constant(
            -inv_m[i]
                .iter()
                .zip(offsets)
                .fold(Wide::default(), |s, (&a, b)| s + a * b),
        );
        for j in 0..5 {
            if inv_m[i][j] != Wide::default() {
                let mut k = [0; 5];
                k[j] = 1;
                r.insert(k, inv_m[i][j]);
            }
        }
        r
    });
    let l = std::array::from_fn(|i| {
        std::array::from_fn(|j| p.momenta()[i][j] * if j == 0 { 2. } else { -2. })
    });
    let inv_l = invert::<4>(l)?;
    let k: [Polynomial; 4] = std::array::from_fn(|mu| {
        let mut r = Polynomial::new();
        for j in 0..4 {
            poly_add(&mut r, &y[1 + j], inv_l[mu][j]);
        }
        r
    });
    let mut mu2 = Polynomial::new();
    poly_add(&mut mu2, &y[0], Wide::from(-1.));
    for (mu, k_mu) in k.iter().enumerate() {
        poly_add(
            &mut mu2,
            &poly_mul(k_mu, k_mu),
            Wide::from(if mu == 0 { 1. } else { -1. }),
        );
    }
    let [k0, k1, k2, k3] = k;
    // Recover the inverse Lorentz Gram from the already verified invertible
    // Cartesian map. Forming and inverting a rounded p·p independently
    // can reject a near-coplanar event even when the original map is resolvable.
    let gram_inverse = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (1..4).fold(inv_l[0][i] * inv_l[0][j], |a, mu| {
                a - inv_l[mu][i] * inv_l[mu][j]
            }) * Wide::from(4.)
        })
    });
    let condition = ChartCondition {
        external_gram: condition_number(&inv.gram(), &gram_inverse),
        cartesian: condition_number(&l, &inv_l),
        denominator_coordinates: condition_number(&m, &inv_m),
    };
    Ok(([k0, k1, k2, k3, mu2], condition))
}

/// The full physical numerator transformed to the tensor-reduction API's
/// signed powers. The result uses dimensionless momenta in units of mt.
/// With master measure d^Dk/(iπ^(D/2)), the overall dimensional prefactor
/// of the five-point amplitude is mt⁻¹ (μ²/mt²)^ε.
impl HelicityTargets {
    pub fn from_diagram(
        g: &FeynmanDiagram,
        ch: Channel,
        point: &PhaseSpacePoint,
    ) -> Result<Self, String> {
        DiagramProjector::new(g, ch)?.at(point)
    }
}

/// Dimension-reconstruction plans and colour contractions shared across
/// all physical phase-space points evaluated for one labelled graph.
pub struct DiagramProjector {
    low: GraphContraction,
    high: GraphContraction,
    verify: GraphContraction,
    sites: Vec<Index>,
    coordinates: [Coordinate; 5],
    coordinate_slots: [usize; 5],
    scalar_slots: usize,
}

impl DiagramProjector {
    pub fn new(g: &FeynmanDiagram, ch: Channel) -> Result<Self, String> {
        let low = GraphContraction::new(g, ch, 5)?;
        let sites = bounded(low.rank());
        let (coordinates, coordinate_slots, scalar_slots) =
            ProjectionFrame::coordinate_layout(&low.family)?;
        Ok(Self {
            low,
            high: GraphContraction::new(g, ch, 6)?,
            verify: GraphContraction::new(g, ch, 7)?,
            sites,
            coordinates,
            coordinate_slots,
            scalar_slots,
        })
    }

    pub fn at(&self, point: &PhaseSpacePoint) -> Result<HelicityTargets, String> {
        let p = top_units(point)?;
        let states = super::spin_states(self.low.channel, &p)?;
        self.at_states(&p, &states)
    }

    /// Longitudinally replace one external gluon by its four-momentum divided
    /// by its energy. The other three particles retain their physical states.
    pub fn gluon_ward(
        &self,
        point: &PhaseSpacePoint,
        leg: usize,
    ) -> Result<HelicityTargets, String> {
        if self.low.channel != Channel::Gg || leg >= 2 {
            return Err("a gluon Ward replacement requires incoming gg leg 0 or 1".into());
        }
        let p = top_units(point)?;
        let mut states = super::spin_states(self.low.channel, &p)?;
        let momentum = p.momenta()[leg];
        states[leg] = [momentum.map(|v| C64::new(v / momentum[0], 0.)); 2];
        self.at_states(&p, &states)
    }

    /// Supply the two incoming gluon polarization pairs in minus/plus order.
    /// Each four-vector is contravariant and dimensionless. The top and
    /// antitop retain the standard native helicity states.
    pub fn gluon_polarizations(
        &self,
        point: &PhaseSpacePoint,
        beams: [[[C64; 4]; 2]; 2],
    ) -> Result<HelicityTargets, String> {
        if self.low.channel != Channel::Gg {
            return Err("external gluon polarizations require the gg channel".into());
        }
        let p = top_units(point)?;
        let mut states = super::spin_states(self.low.channel, &p)?;
        states[..2].copy_from_slice(&beams);
        self.at_states(&p, &states)
    }

    fn at_states(
        &self,
        p: &PhaseSpacePoint,
        states: &[[[C64; 4]; 2]; 4],
    ) -> Result<HelicityTargets, String> {
        let low = &self.low;
        let high = &self.high;
        let sites = &self.sites;
        let lo = interpolate(&low.prepare_with_states(p, *states)?, &sites, 5)?;
        let hi = interpolate(&high.prepare_with_states(p, *states)?, &sites, 6)?;
        let mut result = signed_targets(
            low,
            p,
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
        let prepared = self.verify.prepare_with_states(p, *states)?;
        for x in [
            [0.37, -0.12, 0.73, -0.51, 0.38],
            [-0.82, 0.69, 0.31, 0.17, 1.27],
        ] {
            let k = loop_vector(x, 7);
            let reference = prepared.evaluate(&k)?;
            let predicted = result.at_numerator(&p, &k, 7)?;
            if reference
                .iter()
                .chain(predicted.iter())
                .flatten()
                .any(|z| !z.re.is_finite() || !z.im.is_finite())
            {
                return Err(format!(
                    "non-finite held-out numerator in graph {}",
                    low.name
                ));
            }
            let scale = reference
                .iter()
                .flatten()
                .map(|v| v.re.hypot(v.im))
                .fold(f64::MIN_POSITIVE, f64::max);
            let mut cartesian = ZERO;
            for &site in sites {
                let v = site
                    .iter()
                    .zip(x)
                    .map(|(&n, z)| z.powi(i32::from(n)))
                    .product::<f64>();
                add_scaled(&mut cartesian, &hi[&site], 2. * v);
                add_scaled(&mut cartesian, &lo[&site], -v);
            }
            let cartesian_error = reference
                .iter()
                .flatten()
                .zip(cartesian.iter().flatten())
                .map(|(a, b)| {
                    let diff = *a - *b;
                    diff.re.hypot(diff.im) / scale
                })
                .fold(0., f64::max);
            result.check.largest_cartesian_error =
                result.check.largest_cartesian_error.max(cartesian_error);
            let err = reference
                .iter()
                .flatten()
                .zip(predicted.iter().flatten())
                .map(|(a, b)| {
                    let delta = *a - *b;
                    delta.re.hypot(delta.im) / scale
                })
                .fold(0., f64::max);
            result.check.largest_scaled_error = result.check.largest_scaled_error.max(err);
            result.check.held_out_points += 1;
        }
        Ok(result)
    }
}

/// Change the Cartesian numerator into signed denominator/ISP powers,
/// retaining the extended-precision Gram transformation in both channels.
fn signed_targets(
    low: &GraphContraction,
    p: &PhaseSpacePoint,
    sites: &[Index],
    coordinates: [Coordinate; 5],
    coordinate_slots: [usize; 5],
    scalar_slots: usize,
    coefficients: impl Fn(Index) -> [ColourHelicities; 2],
) -> Result<HelicityTargets, String> {
    let rank = low.rank();
    let (substitution, condition) = cartesian(&low.family, coordinates, &p)?;
    let mut base = low
        .powers
        .iter()
        .map(|&i| i16::try_from(i).map_err(|e| e.to_string()))
        .collect::<Result<Vec<_>, _>>()?;
    base.resize(scalar_slots, 0);
    let mut extended_terms: BTreeMap<Vec<i16>, [WideRows; 2]> = BTreeMap::new();
    let mut monomials = BTreeMap::from([([0_u8; 5], constant(Wide::from(1.)))]);
    for &site in sites {
        let [val4, eps] = coefficients(site);
        if val4 == ZERO && eps == ZERO {
            continue;
        }
        if !monomials.contains_key(&site) {
            // The site set is downward closed. Cache products by degree,
            // including monomials whose fitted coefficient vanishes.
            fn product_for(
                key: Index,
                vars: &[Polynomial; 5],
                cache: &mut BTreeMap<Index, Polynomial>,
            ) -> Polynomial {
                if let Some(v) = cache.get(&key) {
                    return v.clone();
                }
                let i = key.iter().position(|&v| v != 0).unwrap();
                let mut prior = key;
                prior[i] -= 1;
                let v = poly_mul(&product_for(prior, vars, cache), &vars[i]);
                cache.insert(key, v.clone());
                v
            }
            product_for(site, &substitution, &mut monomials);
        }
        for (monomial, c) in &monomials[&site] {
            let mut powers = base.clone();
            for i in 0..5 {
                powers[coordinate_slots[i]] -= i16::from(monomial[i]);
            }
            let row = extended_terms.entry(powers).or_default();
            multiply_add(&mut row[0], &val4, *c);
            multiply_add(&mut row[1], &eps, *c);
        }
    }
    let terms = extended_terms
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
    Ok(HelicityTargets {
        graph: low.name.clone(),
        channel: low.channel,
        family: low.family.clone(),
        momenta_top_units: *p.momenta(),
        coordinates,
        terms,
        propagator_powers: base,
        check: SamplingCheck {
            rank,
            training_points_per_dimension: sites.len(),
            held_out_points: 0,
            largest_scaled_error: 0.,
            largest_cartesian_error: 0.,
            condition,
        },
    })
}

impl HelicityTargets {
    /// Reconstruct the unreduced numerator at a fresh real K/mt and integer
    /// spin dimension. The supplied point also uses units of the top mass.
    pub fn at_numerator(
        &self,
        p: &PhaseSpacePoint,
        k: &[f64],
        dim: usize,
    ) -> Result<ColourHelicities, String> {
        if k.len() != dim || dim < 4 {
            return Err("inconsistent loop-vector dimension".into());
        }
        let k: Vec<_> = k.iter().copied().map(Wide::from).collect();
        let k2 = k[1..].iter().fold(k[0] * k[0], |v, &a| v - a * a);
        let dot: [Wide; 4] = std::array::from_fn(|j| {
            let q = p.momenta()[j].map(Wide::from);
            (1..4).fold(k[0] * q[0], |v, i| v - k[i] * q[i]) * Wide::from(2.)
        });
        let mut values = vec![];
        for prop in &self.family.propagators {
            let r: [Wide; 4] = std::array::from_fn(|mu| {
                prop.shift
                    .iter()
                    .zip(p.momenta())
                    .fold(Wide::default(), |s, (&a, q)| {
                        s + Wide::from(f64::from(a)) * Wide::from(q[mu])
                    })
            });
            let mass = Wide::from(match prop.mass {
                Mass::Zero => 0.,
                Mass::Top => p.top_mass(),
                Mass::Higgs => p.higgs_mass(),
            });
            let linear = dot
                .iter()
                .zip(prop.shift)
                .fold(k2, |v, (&q, s)| v + q * Wide::from(f64::from(s)));
            values.push((1..4).fold(linear + r[0] * r[0] - mass * mass, |v, i| v - r[i] * r[i]));
        }
        for co in self.coordinates {
            if let Coordinate::Isp(j) = co {
                values.push(if j == 0 { k2 } else { dot[j - 1] });
            }
        }
        let eps = Wide::from(-0.5 * (dim as f64 - 4.));
        let mut out = WideRows::default();
        for (powers, c) in &self.terms {
            let mut factor = Wide::from(1.);
            for ((&x, &base), &power) in values.iter().zip(&self.propagator_powers).zip(powers) {
                for _ in 0..(base - power) {
                    factor *= x;
                }
            }
            for h in 0..16 {
                for colour in 0..3 {
                    let mut coefficient = c.extended[0][h][colour] + c.extended[1][h][colour] * eps;
                    let mut power = eps * eps;
                    for row in &c.higher {
                        coefficient += row[h][colour] * power;
                        power *= eps;
                    }
                    out[h][colour] += coefficient * factor;
                }
            }
        }
        Ok(narrow_rows(&out))
    }
}
