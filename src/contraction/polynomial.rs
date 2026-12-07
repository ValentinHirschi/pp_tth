//! Fixed-helicity polynomial coefficients of one canonical loop numerator.

use super::{ColourHelicities, GraphContraction, PreparedGraph};
use crate::{
    amplitude::C64,
    families::{Channel, Family, Mass},
    kinematics::PhaseSpacePoint,
    numerator::{Coordinate, ProjectionFrame},
};
use feynkit_graph::FeynmanDiagram;
use std::collections::BTreeMap;
use symbolica::{atom::Atom, prelude::Rational};

/// The raw one-loop HV numerator is affine in the spin dimension.
#[derive(Clone)]
pub struct DimensionalCoefficient {
    pub at_four: ColourHelicities,
    pub epsilon: ColourHelicities,
}

#[derive(Clone, Debug)]
pub struct SamplingCheck {
    pub rank: usize,
    pub training_points_per_dimension: usize,
    pub held_out_points: usize,
    pub largest_scaled_error: f64,
}

pub struct HelicityTargets {
    pub family: Family,
    pub coordinates: [Coordinate; 5],
    pub terms: BTreeMap<Vec<i16>, DimensionalCoefficient>,
    pub propagator_powers: Vec<i16>,
    pub(super) momenta_top_units: [[f64; 4]; 5],
    pub check: SamplingCheck,
}

type Index = [u8; 5];
type Polynomial = BTreeMap<Index, f64>;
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

fn poly_add(out: &mut Polynomial, p: &Polynomial, c: f64) {
    if c != 0. {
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
            *out.entry(k).or_default() += ai * bj;
        }
    }
    out.retain(|_, c| *c != 0.);
    out
}
fn constant(x: f64) -> Polynomial {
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

/// Multivariate divided differences on a lower set; all vector components
/// and helicities use the same sample sites. Convert Newton to power basis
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
    // A lower set has shorter rows at larger degrees in other axes.
    // Complete all Newton differences before the Newton-to-monomial conversion,
    // which mixes high degrees into low ones.
    for to_power in [false, true] {
        for axis in 0..5 {
            let mut lines: BTreeMap<Index, Vec<Index>> = BTreeMap::new();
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
}

fn invert<const N: usize>(mut a: [[f64; N]; N]) -> Result<[[f64; N]; N], String> {
    let mut b = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j)));
    for i in 0..N {
        let pivot = (i..N)
            .max_by(|&l, &r| a[l][i].abs().total_cmp(&a[r][i].abs()))
            .unwrap();
        a.swap(i, pivot);
        b.swap(i, pivot);
        let scale = a[i][i];
        if scale == 0. || !scale.is_finite() {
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

fn top_units(p: &PhaseSpacePoint) -> Result<PhaseSpacePoint, String> {
    let m = p.top_mass();
    PhaseSpacePoint::new(
        p.momenta().map(|v| v.map(|x| x / m)),
        1.,
        p.higgs_mass() / m,
    )
    .map_err(|e| e.to_string())
}

fn frame(family: &Family, p: &PhaseSpacePoint) -> Result<ProjectionFrame, String> {
    let inv = p.invariants();
    let v = [
        1.,
        inv.higgs_mass_squared,
        inv.s12,
        inv.t13,
        inv.t14,
        inv.t23,
        inv.t24,
    ];
    ProjectionFrame::new(
        family,
        v.map(|x| {
            Atom::num(Rational::from(
                rug::Rational::from_f64(x).expect("finite validated phase-space sample"),
            ))
        }),
    )
}

/// Four physical Cartesian components and μ² as polynomials in the
/// denominator/ISP chart. Every coordinate has dimensions of mt² before
/// normalization. The explicit signed momentum components retain orientation.
fn cartesian(
    family: &Family,
    coordinates: [Coordinate; 5],
    p: &PhaseSpacePoint,
) -> Result<[Polynomial; 5], String> {
    let inv = p.invariants();
    let invariant = [
        1.,
        inv.higgs_mass_squared,
        inv.s12,
        inv.t13,
        inv.t14,
        inv.t23,
        inv.t24,
    ];
    let mut m = [[0.; 5]; 5];
    let mut offsets = [0.; 5];
    for (i, co) in coordinates.iter().enumerate() {
        match *co {
            Coordinate::Propagator(j) => {
                let (row, offset) = family.propagators[j].coefficients();
                m[i] = row.map(f64::from);
                offsets[i] = offset
                    .into_iter()
                    .zip(invariant)
                    .map(|(x, v)| f64::from(x) * v)
                    .sum();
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
                .map(|(&a, b)| a * b)
                .sum::<f64>(),
        );
        for j in 0..5 {
            if inv_m[i][j] != 0. {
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
    poly_add(&mut mu2, &y[0], -1.);
    for (mu, k_mu) in k.iter().enumerate() {
        poly_add(
            &mut mu2,
            &poly_mul(k_mu, k_mu),
            if mu == 0 { 1. } else { -1. },
        );
    }
    let [k0, k1, k2, k3] = k;
    Ok([k0, k1, k2, k3, mu2])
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
}

impl DiagramProjector {
    pub fn new(g: &FeynmanDiagram, ch: Channel) -> Result<Self, String> {
        let low = GraphContraction::new(g, ch, 5)?;
        let sites = bounded(low.rank());
        Ok(Self {
            low,
            high: GraphContraction::new(g, ch, 6)?,
            verify: GraphContraction::new(g, ch, 7)?,
            sites,
        })
    }

    pub fn at(&self, point: &PhaseSpacePoint) -> Result<HelicityTargets, String> {
        let p = top_units(point)?;
        let low = &self.low;
        let high = &self.high;
        let rank = low.rank();
        let sites = &self.sites;
        let lo = interpolate(&low.prepare(&p)?, &sites, 5)?;
        let hi = interpolate(&high.prepare(&p)?, &sites, 6)?;
        let frame = frame(&low.family, &p)?;
        let coordinates = frame.coordinates;
        let substitution = cartesian(&low.family, coordinates, &p)?;
        let mut base = low
            .powers
            .iter()
            .map(|&i| i16::try_from(i).map_err(|e| e.to_string()))
            .collect::<Result<Vec<_>, _>>()?;
        base.resize(frame.slots(), 0);
        let mut terms = BTreeMap::new();
        let mut monomials = BTreeMap::from([([0_u8; 5], constant(1.))]);
        for &site in sites {
            let mut d = hi[&site];
            add_scaled(&mut d, &lo[&site], -1.);
            let mut val4 = lo[&site];
            add_scaled(&mut val4, &d, -1.);
            let eps = scale(d, -2.);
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
                    powers[frame.coordinate_slots[i]] -= i16::from(monomial[i]);
                }
                let row = terms
                    .entry(powers)
                    .or_insert_with(|| DimensionalCoefficient {
                        at_four: ZERO,
                        epsilon: ZERO,
                    });
                add_scaled(&mut row.at_four, &val4, *c);
                add_scaled(&mut row.epsilon, &eps, *c);
            }
        }
        let mut result = HelicityTargets {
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
            },
        };
        let prepared = self.verify.prepare(&p)?;
        for x in [
            [0.37, -0.12, 0.73, -0.51, 0.38],
            [-0.82, 0.69, 0.31, 0.17, 1.27],
        ] {
            let k = loop_vector(x, 7);
            let reference = prepared.evaluate(&k)?;
            let predicted = result.at_numerator(&p, &k, 7)?;
            let scale = reference
                .iter()
                .flatten()
                .map(|v| v.re.hypot(v.im))
                .fold(f64::MIN_POSITIVE, f64::max);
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
        let k2 = k[0] * k[0] - k[1..].iter().map(|v| v * v).sum::<f64>();
        let dot: [f64; 4] = std::array::from_fn(|j| {
            2. * (k[0] * p.momenta()[j][0] - (1..4).map(|i| k[i] * p.momenta()[j][i]).sum::<f64>())
        });
        let mut values = vec![];
        for prop in &self.family.propagators {
            let r: [f64; 4] = std::array::from_fn(|mu| {
                prop.shift
                    .iter()
                    .zip(p.momenta())
                    .map(|(&a, p)| f64::from(a) * p[mu])
                    .sum()
            });
            let mass = match prop.mass {
                Mass::Zero => 0.,
                Mass::Top => p.top_mass(),
                Mass::Higgs => p.higgs_mass(),
            };
            values.push(
                k2 + dot
                    .iter()
                    .zip(prop.shift)
                    .map(|(&q, s)| q * f64::from(s))
                    .sum::<f64>()
                    + r[0] * r[0]
                    - r[1..].iter().map(|v| v * v).sum::<f64>()
                    - mass * mass,
            );
        }
        for co in self.coordinates {
            if let Coordinate::Isp(j) = co {
                values.push(if j == 0 { k2 } else { dot[j - 1] });
            }
        }
        let mut out = ZERO;
        for (powers, coefficient) in &self.terms {
            let factor = values
                .iter()
                .zip(&self.propagator_powers)
                .zip(powers)
                .map(|((&x, &base), &power)| x.powi(i32::from(base - power)))
                .product();
            add_scaled(&mut out, &coefficient.at_four, factor);
            add_scaled(
                &mut out,
                &coefficient.epsilon,
                -0.5 * (dim as f64 - 4.) * factor,
            );
        }
        Ok(out)
    }
}
