//! Certify a complex continuation by a homotopy to a regular real physical path.
//! For the first- and second-type Landau loci of one-loop subgraphs, see
//! Abreu, Britto, Duhr and Gardi, <https://arxiv.org/abs/1702.03163>.
use crate::families::{Mass, ScalarSector};
use crate::kinematics::{Orientation, PhaseSpacePoint};
use crate::master_bank::{BankPoint, SectorCatalog};
use rug::{Integer, Rational as R};
use serde::Serialize;
use std::array;
use std::collections::{BTreeMap, BTreeSet};
use symbolica::prelude::Rational;
use symbolica_amflow::{Error, Result};

// Coefficients of [1, h, s, t13, t14, t23, t24].
type Form = [i64; 7];
// Six independent variable exponents. Four bits per exponent suffice at one loop, N <= 5.
type Polynomial = BTreeMap<u32, Integer>;

fn determinant(matrix: &[Vec<Form>]) -> Polynomial {
    let n = matrix.len();
    let mut minors = vec![Polynomial::new(); 1 << n];
    minors[0].insert(0, 1.into());
    for mask in 1..1usize << n {
        let row = n - mask.count_ones() as usize;
        let mut result = Polynomial::new();
        let mut sign = 1;
        for j in 0..n {
            if mask & (1 << j) == 0 {
                continue;
            }
            for (k, c) in matrix[row][j].iter().enumerate().filter(|(_, c)| **c != 0) {
                let power = if k == 0 { 0 } else { 1 << (4 * (k - 1)) };
                for (&other, weight) in &minors[mask ^ (1 << j)] {
                    *result.entry(power + other).or_default() += weight * (c * sign);
                }
            }
            sign = -sign;
        }
        result.retain(|_, c| *c != 0);
        minors[mask] = result;
    }
    minors.pop().unwrap()
}

fn forms(key: &ScalarSector) -> (Vec<Vec<Form>>, Vec<Vec<Form>>) {
    let n = key.masses.len();
    let mut q = vec![vec![[0; 7]; n]; n];
    let mut intervals = key.intervals.iter();
    for i in 0..n {
        for j in i + 1..n {
            q[i][j] = intervals.next().unwrap().map(i64::from);
            q[j][i] = q[i][j];
        }
    }
    let mass = |i: usize, k: usize| {
        i64::from(matches!(
            (key.masses[i], k),
            (Mass::Top, 0) | (Mass::Higgs, 1)
        ))
    };
    let cayley = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| array::from_fn(|k| mass(i, k) + mass(j, k) - q[i][j][k]))
                .collect()
        })
        .collect();
    let gram = (1..n)
        .map(|i| {
            (1..n)
                .map(|j| array::from_fn(|k| q[0][i][k] + q[0][j][k] - q[i][j][k]))
                .collect()
        })
        .collect();
    (cayley, gram)
}

fn external_gram() -> Vec<Vec<Form>> {
    let z = [0; 7];
    let s = [0, 0, 1, 0, 0, 0, 0];
    let a = [1, 0, 0, -1, 0, 0, 0];
    let b = [1, 0, 0, 0, -1, 0, 0];
    let c = [1, 0, 0, 0, 0, -1, 0];
    let d = [1, 0, 0, 0, 0, 0, -1];
    let m = [2, 0, 0, 0, 0, 0, 0];
    let pair = [2, 1, -1, -1, -1, -1, -1];
    vec![
        vec![z, s, a, b],
        vec![s, z, c, d],
        vec![a, c, m, pair],
        vec![b, d, pair, m],
    ]
}

/// Channel-wide one-loop pinch and Gram surfaces, including the four-momentum Gram.
/// Construct once with the complete channel catalogue. No scalar values enter these tests.
pub struct CausalDomain {
    factors: Vec<(usize, usize)>,
    surfaces: Vec<Surface>,
}

struct Surface {
    description: String,
    terms: Vec<(usize, Integer)>,
}

/// The returned waypoints are absolute, in (s12,t13,t14,t23,t24) order.
#[derive(Clone, Debug, Serialize)]
pub struct CertifiedCausalRoute {
    pub waypoints: Vec<[[f64; 2]; 5]>,
    pub checked_surfaces: usize,
    /// Number of accepted real subsegments whose entire deformation was certified.
    pub subdivisions: usize,
}

impl CertifiedCausalRoute {
    fn stationary() -> Self {
        Self {
            waypoints: vec![],
            checked_surfaces: 0,
            subdivisions: 0,
        }
    }
}

fn preceding(power: u32) -> (u32, usize) {
    let axis = (power.trailing_zeros() / 4) as usize;
    (power - (1 << (4 * axis)), axis)
}

impl CausalDomain {
    pub fn new(catalog: &SectorCatalog) -> Result<Self> {
        let mut unique = BTreeMap::new();
        let mut register = |matrix: Vec<Vec<Form>>, description: String| {
            let mut p = determinant(&matrix);
            // A structurally zero determinant (e.g. a fixed on-shell IR pinch)
            // cannot acquire an isolated zero along a change in event coordinates.
            if p.keys().all(|k| *k == 0) {
                return;
            }
            let mut gcd = p.values().fold(Integer::new(), |g, v| g.gcd(v));
            if p.first_key_value().unwrap().1 < &0 {
                gcd = -gcd;
            }
            for v in p.values_mut() {
                *v /= &gcd;
            }
            unique.entry(p).or_insert(description);
        };
        register(
            external_gram(),
            "external four-momentum Gram determinant".into(),
        );
        for key in catalog.sector_keys() {
            if key.masses.len() > 5 {
                return Err(Error::Unsupported(
                    "ttH causal certification supports one through five propagators".into(),
                ));
            }
            if key.masses.is_empty() {
                continue;
            }
            let (cayley, gram) = forms(key);
            register(
                cayley,
                format!("modified Cayley determinant of the {:?} sector", key.masses),
            );
            register(
                gram,
                format!("chord Gram determinant of the {:?} sector", key.masses),
            );
        }
        let mut powers = BTreeSet::from([0u32]);
        for p in unique.keys() {
            for &term in p.keys() {
                let mut term = term;
                while powers.insert(term) {
                    term = preceding(term).0;
                }
            }
        }
        let positions: BTreeMap<_, _> = powers.iter().enumerate().map(|(i, &n)| (n, i)).collect();
        let factors = powers
            .into_iter()
            .skip(1)
            .map(|n| {
                let (parent, axis) = preceding(n);
                (positions[&parent], axis)
            })
            .collect();
        let surfaces = unique
            .into_iter()
            .map(|(p, description)| Surface {
                description,
                terms: p
                    .into_iter()
                    .map(|(power, c)| (positions[&power], c))
                    .collect(),
            })
            .collect();
        Ok(Self { factors, surfaces })
    }

    /// Certify that the direct real segment stays on the regular physical sheet
    /// of the supplied anchor. The result contains no intermediate waypoints.
    pub fn certify_real(
        &self,
        anchor: &BankPoint,
        target: &BankPoint,
    ) -> Result<CertifiedCausalRoute> {
        fixed_mass_ratio(anchor, target)?;
        self.real_segment(anchor, target, false)
    }

    /// Certify a real segment linear in all six dimensionless physical
    /// variables [mH²/mt², s12, t13, t14, t23, t24]. The positive-energy
    /// endpoints use their own Higgs masses and a common unit top mass.
    /// Nonvanishing Gram and modified Cayley determinants continue the
    /// supplied Feynman boundary throughout the same open physical chamber.
    pub fn certify_varying_mass_real(
        &self,
        anchor: &BankPoint,
        target: &BankPoint,
    ) -> Result<CertifiedCausalRoute> {
        self.real_segment(anchor, target, true)
    }

    fn real_segment(
        &self,
        anchor: &BankPoint,
        target: &BankPoint,
        bernstein: bool,
    ) -> Result<CertifiedCausalRoute> {
        let (start, end) = physical_endpoints(anchor, target)?;
        if anchor == target {
            return Ok(CertifiedCausalRoute::stationary());
        }
        let mut pieces = 0;
        self.certify(
            &start,
            &end,
            &array::from_fn(|_| R::new()),
            bernstein,
            0,
            &mut pieces,
        )?;
        Ok(CertifiedCausalRoute {
            waypoints: vec![],
            checked_surfaces: self.surfaces.len(),
            subdivisions: pieces,
        })
    }

    /// Raise the four timelike invariants into their Feynman upper half-planes,
    /// and enclose every varied Landau determinant throughout the homotopy to
    /// the real path. A singular or unproved path returns an accuracy error.
    pub fn route(
        &self,
        anchor: &BankPoint,
        target: &BankPoint,
        height: f64,
    ) -> Result<CertifiedCausalRoute> {
        if !height.is_finite() || height <= 0. || !(3. * height).is_finite() {
            return Err(Error::InvalidInput(
                "the causal height must be finite and positive".into(),
            ));
        }
        fixed_mass_ratio(anchor, target)?;
        let (start, end) = physical_endpoints(anchor, target)?;
        if anchor == target {
            return Ok(CertifiedCausalRoute::stationary());
        }
        let mut midpoint: [R; 6] = array::from_fn(|i| R::from(&start[i] + &end[i]) / 2);
        let imag = [3. * height, -height, -height, -height, -height];
        let waypoint = array::from_fn(|i| [midpoint[i + 1].to_f64(), imag[i]]);
        let mut lift = array::from_fn(|_| R::new());
        for (k, pair) in waypoint.iter().enumerate() {
            // Certify the actual public binary64 waypoint accepted by the runtime.
            midpoint[k + 1] = R::from_f64(pair[0])
                .ok_or_else(|| Error::InvalidInput("nonfinite causal waypoint".into()))?;
            lift[k + 1] = R::from_f64(pair[1]).unwrap();
        }
        let [_, s, t13, t14, t23, t24] = &lift;
        // In this chart Im(s12,s34,s35,s45) must point into the upper half-plane.
        // The ideal lift gives (3,1,1,1)*height. Check its represented values.
        let ttbar = -R::from(s + t13) - t14 - t23 - t24;
        let t_h = R::from(s + t14) + t24;
        let tbar_h = R::from(s + t13) + t23;
        if s <= &0 || ttbar <= 0 || t_h <= 0 || tbar_h <= 0 {
            return Err(Error::InvalidInput(
                "causal direction fails the timelike +i0 signs".into(),
            ));
        }
        let mut pieces = 0;
        for (a, b) in [(&start, &midpoint), (&midpoint, &end)] {
            self.certify(a, b, &lift, false, 0, &mut pieces)?;
        }
        Ok(CertifiedCausalRoute {
            waypoints: vec![waypoint],
            checked_surfaces: self.surfaces.len(),
            subdivisions: pieces,
        })
    }

    fn certify(
        &self,
        start: &[R; 6],
        end: &[R; 6],
        lift: &[R; 6],
        bernstein: bool,
        depth: u32,
        pieces: &mut usize,
    ) -> Result<()> {
        let center = array::from_fn(|i| R::from(&start[i] + &end[i]) / 2);
        let change: [R; 6] = array::from_fn(|i| R::from(&end[i] - &start[i]) / 2);
        // Every coordinate is center + t*change + i*w*lift, |t|<=1, 0<=w<=1.
        // Exact bivariate monomial coefficients use index 8*power(t) + power(i*w).
        let mut mono = vec![BTreeMap::from([(0u8, R::from(1))])];
        for &(parent, axis) in &self.factors {
            let mut row = BTreeMap::<u8, R>::new();
            for (&p, v) in &mono[parent] {
                for (k, x) in [(0, &center[axis]), (8, &change[axis]), (1, &lift[axis])] {
                    if x != &0 {
                        *row.entry(p + k).or_default() += R::from(v * x);
                    }
                }
            }
            row.retain(|_, v| *v != 0);
            mono.push(row);
        }
        for surface in &self.surfaces {
            let mut real = BTreeMap::<u8, R>::new();
            for (p, c) in &surface.terms {
                for (&k, v) in &mono[*p] {
                    // Odd powers are pure imaginary and leave the real part unchanged.
                    if k % 2 == 0 {
                        *real.entry(k).or_default() += R::from(v * c);
                    }
                }
            }
            let constant = real.get(&0).cloned().unwrap_or_default().abs();
            // Absolute excursions remove the signs of i^(2m) in a homotopy.
            let excursion = real
                .range(1..)
                .fold(R::new(), |a, (_, b)| a + b.clone().abs());
            if constant <= excursion {
                if bernstein && real_bernstein_separates_zero(&real) {
                    continue;
                }
                if depth >= 9 || *pieces >= 512 {
                    return Err(Error::Accuracy(format!(
                        "cannot exclude a zero of the {} on the physical +i0 route. Use a closer verified physical anchor or an independently established explicit contour",
                        surface.description
                    )));
                }
                self.certify(start, &center, lift, bernstein, depth + 1, pieces)?;
                return self.certify(&center, end, lift, bernstein, depth + 1, pieces);
            }
        }
        *pieces += 1;
        Ok(())
    }
}

/// For an exactly real interval t ∈ [−1,1], enclose the pullback by its
/// Bernstein control points on u=(t+1)/2. A common nonzero sign excludes
/// any crossing or tangency, including near a boundary of the physical cone.
fn real_bernstein_separates_zero(real: &BTreeMap<u8, R>) -> bool {
    const CHOOSE: [[i64; 6]; 6] = [
        [1, 0, 0, 0, 0, 0],
        [1, 1, 0, 0, 0, 0],
        [1, 2, 1, 0, 0, 0],
        [1, 3, 3, 1, 0, 0],
        [1, 4, 6, 4, 1, 0],
        [1, 5, 10, 10, 5, 1],
    ];
    const FACTORIAL: [i64; 6] = [1, 1, 2, 6, 24, 120];
    let n = real
        .last_key_value()
        .map_or(0, |(&p, _)| usize::from(p / 8));
    let mut powers = vec![R::new(); n + 1];
    for (&key, c) in real {
        debug_assert_eq!(key % 8, 0);
        let p = usize::from(key / 8);
        for (k, a) in powers[..=p].iter_mut().enumerate() {
            let factor = CHOOSE[p][k] * (1i64 << k);
            *a += R::from(c * if (p - k) % 2 == 0 { factor } else { -factor });
        }
    }
    let positive = powers[0] > 0;
    if powers[0] == 0 {
        return false;
    }
    (1..=n).all(|j| {
        // Converting power to Bernstein coefficients gives binom(j,k)/binom(n,k).
        // The common positive n! makes these rational combination weights integers.
        let coefficient = powers[..=j].iter().enumerate().fold(R::new(), |a, (k, c)| {
            a + R::from(c * (CHOOSE[j][k] * (FACTORIAL[n] / CHOOSE[n][k])))
        });
        if positive {
            coefficient > 0
        } else {
            coefficient < 0
        }
    })
}

fn fixed_mass_ratio(anchor: &BankPoint, target: &BankPoint) -> Result<()> {
    if anchor.higgs_mass_squared != target.higgs_mass_squared {
        return Err(Error::InvalidInput(
            "physical transport requires one fixed squared mass ratio".into(),
        ));
    }
    Ok(())
}

fn physical_endpoints(anchor: &BankPoint, target: &BankPoint) -> Result<([R; 6], [R; 6])> {
    let coordinates = |p: &BankPoint| -> Result<[R; 6]> {
        PhaseSpacePoint::from_invariants(
            p.coordinates.clone().map(|v| v.to_f64()),
            1.,
            p.higgs_mass_squared.to_f64().sqrt(),
            Orientation::Positive,
        )
        .map_err(|e| {
            Error::InvalidInput(format!("physical endpoint reconstruction failed ({e})"))
        })?;
        let mut values = array::from_fn(|_| R::new());
        values[0] = exact(&p.higgs_mass_squared)?;
        for (out, x) in values[1..].iter_mut().zip(&p.coordinates) {
            *out = exact(x)?;
        }
        positive_energy_gram(&values)?;
        Ok(values)
    };
    Ok((coordinates(anchor)?, coordinates(target)?))
}

fn positive_energy_gram(x: &[R; 6]) -> Result<()> {
    let [h, s, t13, t14, t23, t24] = x;
    let [a, b, c, d] = [t13, t14, t23, t24].map(|t| R::from(1) - t);
    let rt = R::from(&a * &c) - s;
    let ru = R::from(&b * &d) - s;
    let pair = h.clone() + 2 - s - t13 - t14 - t23 - t24;
    let twice_cross = R::from(&a * &d) + R::from(&b * &c) - R::from(s * &pair);
    let det = R::from(&rt * &ru) * 4 - twice_cross.square();
    let et = R::from(&a + &c);
    let eu = R::from(&b + &d);
    let eh = R::from(s * 2) - &et - &eu;
    if h <= &0 || s <= &0 || rt < 0 || ru < 0 || det < 0 || et <= 0 || eu <= 0 || eh <= 0 {
        return Err(Error::InvalidInput(
            "causal endpoint lies outside the exact positive-energy ttH Gram cone".into(),
        ));
    }
    Ok(())
}

fn exact(x: &Rational) -> Result<R> {
    x.to_string()
        .parse()
        .map_err(|e| Error::InvalidInput(format!("rational physical coordinate: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::families::Inventory;
    use std::time::Instant;

    #[test]
    fn physical_endpoints_can_have_an_unphysical_real_midpoint() {
        let domain = CausalDomain::new(&SectorCatalog::from_families([])).unwrap();
        let point = |v: [i64; 5]| BankPoint {
            higgs_mass_squared: Rational::from((12, 23)),
            coordinates: v.map(Rational::from),
        };
        let low = point([40, -2, -13, -33, -3]);
        let high = point([50, -30, -2, -5, -40]);
        for p in [&low, &high] {
            assert!(domain.route(p, p, 1e-4).unwrap().waypoints.is_empty());
            assert_eq!(domain.certify_real(p, p).unwrap().subdivisions, 0);
        }
        // Transverse Gram determinants at the endpoints are +0.183 and
        // +0.471. The midpoint gives −0.0571, forcing an intervening zero.
        let error = domain.route(&low, &high, 1e-4).unwrap_err().to_string();
        assert!(error.contains("external four-momentum Gram"), "{error}");
        let error = domain.certify_real(&low, &high).unwrap_err().to_string();
        assert!(
            error.contains("external four-momentum Gram")
                && error.contains("closer verified physical anchor")
                && error.contains("independently established explicit contour"),
            "{error}"
        );
    }

    #[test]
    fn real_bernstein_bounds_distinguish_an_endpoint_near_a_zero_from_a_tangency() {
        let tiny = R::from((1, 1_000_000_000));
        // tiny + (1+t)^2 stays positive. Its centred triangle inequality
        // fails until a very fine splitting near the t=-1 endpoint.
        let positive = BTreeMap::from([(0, R::from(1) + tiny), (8, R::from(2)), (16, R::from(1))]);
        assert!(real_bernstein_separates_zero(&positive));
        let negative = positive.into_iter().map(|(p, c)| (p, -c)).collect();
        assert!(real_bernstein_separates_zero(&negative));
        assert!(!real_bernstein_separates_zero(&BTreeMap::from([(
            16,
            R::from(1)
        )])));
        let touches = BTreeMap::from([(0, R::from(1)), (8, R::from(2)), (16, R::from(1))]);
        assert!(!real_bernstein_separates_zero(&touches));
    }

    #[test]
    fn moving_higgs_mass_exposes_its_internal_heavy_pair_threshold() {
        use crate::families::{Family, Propagator};
        // The momentum between these two top lines is pH. Its determinant
        // changes sign at h=4 even when all five scattering invariants stay fixed.
        let family = Family {
            propagators: [[0; 4], [1, 1, -1, -1]]
                .map(|shift| Propagator {
                    mass: Mass::Top,
                    shift,
                })
                .to_vec(),
        };
        let domain = CausalDomain::new(&SectorCatalog::from_families([family])).unwrap();
        let exterior = CausalDomain::new(&SectorCatalog::from_families([])).unwrap();
        let point = |num: i64| BankPoint {
            higgs_mass_squared: Rational::from((num, 100)),
            coordinates: [36, -10, -10, -10, -10].map(Rational::from),
        };
        let anchor = point(390);
        let close = point(395);
        let far = point(410);
        assert!(domain.certify_real(&anchor, &close).is_err());
        assert!(domain.route(&anchor, &close, 0.001).is_err());
        let same_chamber = domain.certify_varying_mass_real(&anchor, &close).unwrap();
        assert!(same_chamber.waypoints.is_empty() && same_chamber.checked_surfaces >= 3);
        exterior.certify_varying_mass_real(&anchor, &far).unwrap();
        let rejected = domain
            .certify_varying_mass_real(&anchor, &far)
            .unwrap_err()
            .to_string();
        assert!(
            rejected.contains("modified Cayley determinant"),
            "{rejected}"
        );
    }

    #[test]
    fn an_internal_normal_threshold_can_obstruct_a_physical_segment() {
        use crate::families::{Family, Propagator};
        // A two-heavy scalar with q = pt+pH has q² = s+t14+t24−1.
        // The external ttH Gram stays positive while q² crosses 4.
        let family = Family {
            propagators: [[0; 4], [1, 1, 0, -1]]
                .map(|shift| Propagator {
                    shift,
                    mass: Mass::Top,
                })
                .to_vec(),
        };
        let domain = CausalDomain::new(&SectorCatalog::from_families([family])).unwrap();
        let only_external = CausalDomain::new(&SectorCatalog::from_families([])).unwrap();
        let mut low = BankPoint {
            higgs_mass_squared: Rational::from((12, 23)),
            coordinates: [13, -3, -5, -4, -3].map(Rational::from),
        };
        let mut high = low.clone();
        low.coordinates[0] -= Rational::from((1, 100));
        high.coordinates[0] += Rational::from((1, 100));
        only_external.certify_real(&low, &high).unwrap();
        for error in [
            domain.certify_real(&low, &high).unwrap_err(),
            domain.route(&low, &high, 0.001).unwrap_err(),
        ] {
            assert!(
                error.to_string().contains("modified Cayley determinant"),
                "{error}"
            );
        }
    }

    #[test]
    fn an_archived_500_to_1200_gev_segment_is_certified_by_subdivision() {
        let data: serde_json::Value =
            serde_json::from_str(include_str!("../../benchmarks/one-loop-probes.json")).unwrap();
        let events = data["ttH_MadLoop"]["runs"].as_array().unwrap();
        let archived = |name: &str| {
            let event = events.iter().find(|e| e["id"] == name).unwrap();
            let momenta = array::from_fn(|i| {
                array::from_fn(|j| {
                    event["momenta_E_px_py_pz_GeV"][i][j]
                        .as_str()
                        .unwrap()
                        .parse::<f64>()
                        .unwrap()
                })
            });
            BankPoint::from_point(&PhaseSpacePoint::new(momenta, 173.3, 125.).unwrap()).unwrap()
        };
        let start = archived("archived");
        let end = archived("sqrt1200");
        let data: serde_json::Value =
            serde_json::from_str(include_str!("../../benchmarks/one-loop-families.json")).unwrap();
        for channel in ["qqbar", "gg"] {
            let inventory: Inventory =
                serde_json::from_value(data["channels"][channel]["inventory"].clone()).unwrap();
            let domain = CausalDomain::new(&SectorCatalog::new(&inventory)).unwrap();
            let real = domain.certify_real(&start, &end).unwrap();
            let detour = domain.route(&start, &end, 0.001).unwrap();
            assert!(real.subdivisions > 1 && detour.subdivisions > 2);
            assert_eq!(real.checked_surfaces, detour.checked_surfaces);
        }
    }

    #[test]
    fn both_full_channels_admit_the_causal_lift_at_moving_physical_invariants() {
        let inventory: serde_json::Value =
            serde_json::from_str(include_str!("../../benchmarks/one-loop-families.json")).unwrap();
        let anchor = BankPoint {
            higgs_mass_squared: Rational::from((12, 23)),
            coordinates: [
                (778, 21),
                (-376063, 14448),
                (-159, 25),
                (-103, 16),
                (-134237, 8925),
            ]
            .map(Rational::from),
        };
        let mut target = anchor.clone();
        for (x, n) in target.coordinates.iter_mut().zip([3, -1, 1, 1, -2]) {
            *x += Rational::from((n, 10_000));
        }
        for channel in ["qqbar", "gg"] {
            let inv: Inventory =
                serde_json::from_value(inventory["channels"][channel]["inventory"].clone())
                    .unwrap();
            let catalog = SectorCatalog::new(&inv);
            let now = Instant::now();
            let domain = CausalDomain::new(&catalog).unwrap();
            let prep = now.elapsed();
            let now = Instant::now();
            let straight = domain.certify_real(&anchor, &target).unwrap();
            let real_time = now.elapsed();
            let now = Instant::now();
            let route = domain.route(&anchor, &target, 0.001).unwrap();
            eprintln!(
                "{channel} {} determinant surfaces, {} detour cells, preparation {prep:?}, certified real {real_time:?}, causal detour {:?}",
                route.checked_surfaces,
                route.subdivisions,
                now.elapsed()
            );
            assert!(route.checked_surfaces > 20 && route.subdivisions >= 2);
            assert!(straight.waypoints.is_empty() && straight.subdivisions >= 1);
            assert_eq!(straight.checked_surfaces, route.checked_surfaces);
            let [s, t13, t14, t23, t24] = route.waypoints[0].map(|x| x[1]);
            assert!(
                s > 0.
                    && -s - t13 - t14 - t23 - t24 > 0.
                    && s + t14 + t24 > 0.
                    && s + t13 + t23 > 0.
            );
            assert!(
                domain
                    .route(&anchor, &anchor, 0.001)
                    .unwrap()
                    .waypoints
                    .is_empty()
            );
            assert!(domain.route(&anchor, &target, 0.).is_err());
            assert!(domain.route(&anchor, &target, 1e3).is_err());
            let mut bad = target.clone();
            bad.coordinates[1] = Rational::from(5);
            assert!(domain.route(&anchor, &bad, 0.001).is_err());
            let authors = crate::master_bank::PublishedBoundary::point();
            let shifted = |n, d| {
                let mut point = authors.clone();
                point.coordinates[0] += Rational::from((n, d));
                point
            };
            for ds in [1, 2, 3] {
                let path = domain.route(&authors, &shifted(ds, 1000), 0.0002).unwrap();
                assert!(path.checked_surfaces == route.checked_surfaces);
                assert_eq!(
                    domain
                        .certify_real(&authors, &shifted(ds, 1000))
                        .unwrap()
                        .checked_surfaces,
                    route.checked_surfaces
                );
            }
            assert!(domain.route(&authors, &shifted(1, 50), 0.0002).is_err());
        }
    }
}
