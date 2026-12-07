//! Rotational reduction of native two-loop self energies with massless lines.
//! The independent scalar denominators are K²,(K+q)²,L²,(L+q)²,(K−L)².
//! In the rest frame of q the angular group acts on n=D−1 spatial indices.
pub mod assembly;
mod frame;
mod sector;
use super::{
    ColourHelicities, TwoLoopGraphInfo,
    wide::{Wide as F, WideRows, multiply_add, narrow_rows},
};
use crate::kinematics::PhaseSpacePoint;
pub use frame::KiteFrame;
pub use sector::{
    LongitudinalResidual, NativeGluonSelfEnergy, SelfEnergyGraphCheck, SelfEnergyProjection,
};
use std::collections::{BTreeMap, BTreeSet};
use symbolica::domains::float::RealLike;
type Index = [u8; 5];
type Polynomial = BTreeMap<Index, F>;
const UNIT: Index = [0; 5];
const PAIRS: [[(usize, usize); 2]; 3] = [[(0, 1), (2, 3)], [(0, 2), (1, 3)], [(0, 3), (1, 2)]];

fn add(out: &mut Polynomial, source: &Polynomial, weight: F) {
    if weight == F::default() {
        return;
    }
    for (key, value) in source {
        *out.entry(*key).or_default() += *value * weight;
    }
    out.retain(|_, v| *v != F::default());
}
fn multiply(left: &Polynomial, right: &Polynomial) -> Polynomial {
    let mut out = Polynomial::new();
    for (a, v) in left {
        for (b, w) in right {
            let k = std::array::from_fn(|i| a[i] + b[i]);
            *out.entry(k).or_default() += *v * *w;
        }
    }
    out.retain(|_, v| *v != F::default());
    out
}
fn normalize(mut a: [i16; 3]) -> [i16; 3] {
    if a[..2]
        .iter()
        .copied()
        .find(|v| *v != 0)
        .is_some_and(|v| v < 0)
    {
        a = a.map(|v| -v);
    }
    a
}
fn edge_forms(k: [i16; 3], l: [i16; 3]) -> [[i16; 3]; 5] {
    [
        k,
        [k[0], k[1], k[2] + 1],
        l,
        [l[0], l[1], l[2] + 1],
        std::array::from_fn(|i| k[i] - l[i]),
    ]
}

/// A connected two-point insertion carried by q=p1+p2 between the two
/// s-channel gluon propagators. Both possible heavy-line Higgs emissions are included.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
pub enum SelfEnergyKind {
    Proper,
    Iterated,
}

pub fn gluon_self_energy_kind(g: &TwoLoopGraphInfo) -> Option<SelfEnergyKind> {
    if !g.closed_quark_flavours.is_empty()
        || [21, 21, 6, -6, 25].iter().enumerate().any(|(leg, pdg)| {
            !g.edges
                .iter()
                .any(|e| e.external_index == Some(leg) && e.pdg == *pdg)
        })
    {
        return None;
    }
    let loops = g
        .edges
        .iter()
        .filter(|e| e.loops != [0, 0])
        .collect::<Vec<_>>();
    if loops.is_empty()
        || loops.iter().any(|e| {
            !e.massless
                || !matches!(e.pdg.abs(), 21 | 9000005)
                || e.shift[0] != e.shift[1]
                || e.shift[2..] != [0, 0]
        })
    {
        return None;
    }
    let vertices = loops
        .iter()
        .flat_map(|e| [e.source, e.target])
        .flatten()
        .collect::<BTreeSet<_>>();
    let attachment = |leg| {
        g.edges
            .iter()
            .find(|e| e.external_index == Some(leg))
            .and_then(|e| e.source.or(e.target))
    };
    if attachment(0).is_none()
        || attachment(0) != attachment(1)
        || g.edges.iter().any(|e| {
            e.external
                && [e.source, e.target]
                    .into_iter()
                    .flatten()
                    .any(|v| vertices.contains(&v))
        })
    {
        return None;
    }
    let mut boundary = 0;
    let mut internal_bridges = 0;
    for e in g.edges.iter().filter(|e| !e.external && e.loops == [0, 0]) {
        let a = e.source.is_some_and(|v| vertices.contains(&v));
        let b = e.target.is_some_and(|v| vertices.contains(&v));
        if a || b {
            if e.pdg != 21 || e.shift[0].abs() != 1 || e.shift != [e.shift[0], e.shift[0], 0, 0] {
                return None;
            }
        }
        if a && b {
            internal_bridges += 1;
        }
        if a != b {
            boundary += 1;
        }
    }
    match (boundary, internal_bridges) {
        (2, 0) => Some(SelfEnergyKind::Proper),
        (2, 1) => Some(SelfEnergyKind::Iterated),
        _ => None,
    }
}

/// Slots and signed massless line momenta expressed in the native two-loop basis.
#[derive(Clone, Debug, serde::Serialize)]
pub struct KiteRoute {
    pub k_prime: [i16; 3],
    pub l_prime: [i16; 3],
    pub physical_powers: [i16; 5],
    pub native_edge_slots: BTreeMap<usize, usize>,
}
/// A common translation of the two native loop momenta removes every external
/// scale from these massless denominators. Polynomial insertions then vanish
/// term by term in dimensional regularization. Returns both translation
/// numerators and their common denominator, in units of q.
pub fn vacuum_translation(g: &TwoLoopGraphInfo) -> Option<[i32; 3]> {
    let lines = g
        .edges
        .iter()
        .filter(|e| e.loops != [0, 0])
        .map(|e| {
            (e.massless && e.shift == [e.shift[0], e.shift[0], 0, 0]).then_some([
                i32::from(e.loops[0]),
                i32::from(e.loops[1]),
                i32::from(e.shift[0]),
            ])
        })
        .collect::<Option<Vec<_>>>()?;
    for &[a, b, t] in &lines {
        for &[c, d, u] in &lines {
            let det = a * d - b * c;
            if det == 0 {
                continue;
            }
            let x = t * d - b * u;
            let y = a * u - t * c;
            return lines
                .iter()
                .all(|&[k, l, s]| k * x + l * y == s * det)
                .then_some([x * det.signum(), y * det.signum(), det.abs()]);
        }
    }
    None
}
impl KiteRoute {
    pub fn new(g: &TwoLoopGraphInfo) -> Result<Self, String> {
        let mut edges = Vec::new();
        for e in g.edges.iter().filter(|e| e.loops != [0, 0]) {
            if !e.massless || e.shift[0] != e.shift[1] || e.shift[2..] != [0, 0] {
                return Err("non-massless or many-scale self-energy denominator".into());
            }
            edges.push((e.edge, normalize([e.loops[0], e.loops[1], e.shift[0]])));
        }
        let try_basis = |k: [i16; 3], l: [i16; 3]| -> Option<Self> {
            if (k[0] * l[1] - k[1] * l[0]).abs() != 1 {
                return None;
            }
            let slots = edge_forms(k, l).map(normalize);
            let mut powers = [0; 5];
            let mut native = BTreeMap::new();
            for (e, q) in &edges {
                let slot = slots.iter().position(|m| m == q)?;
                powers[slot] += 1;
                native.insert(*e, slot);
            }
            Some(Self {
                k_prime: k,
                l_prime: l,
                physical_powers: powers,
                native_edge_slots: native,
            })
        };
        if let Some(r) = try_basis([0, 1, 0], [1, 1, 0]) {
            return Ok(r);
        }
        let mut choices = BTreeSet::new();
        for (_, v) in &edges {
            for sign in [-1, 1] {
                for offset in [0, -1] {
                    choices.insert([v[0] * sign, v[1] * sign, v[2] * sign + offset]);
                }
            }
        }
        for &k in &choices {
            for &l in &choices {
                if let Some(r) = try_basis(k, l) {
                    return Ok(r);
                }
            }
        }
        Err("native propagators do not embed in the massless kite".into())
    }
}

/// Four n-dependent angular factors: 1, 1/n, (n+1)/[n(n−1)(n+2)],
/// −1/[n(n−1)(n+2)]. The last pair is the inverse Gram matrix of the three
/// pairings of four spatial indices. At n=3 each factor is regular.
pub fn angular_factors(d: f64) -> [f64; 4] {
    let n = d - 1.;
    let q = n * (n - 1.) * (n + 2.);
    [1., 1. / n, (n + 1.) / q, -1. / q]
}
pub fn angular_series(count: usize) -> [Vec<f64>; 4] {
    let mut out = std::array::from_fn(|_| vec![0.; count]);
    if count == 0 {
        return out;
    }
    out[0][0] = 1.;
    for (r, (a, b)) in [(3., -2.), (2., -2.), (5., -2.)].into_iter().enumerate() {
        if r == 0 {
            out[1][0] = 1. / a;
            for j in 1..count {
                out[1][j] = out[1][j - 1] * (-b / a);
            }
        }
        if r == 0 {
            out[3][0] = -1.;
        }
        for j in 0..count {
            let previous = if j == 0 { 0. } else { out[3][j - 1] };
            out[3][j] = (out[3][j] - b * previous) / a;
        }
    }
    for j in 0..count {
        out[2][j] = -4. * out[3][j] + if j > 0 { 2. * out[3][j - 1] } else { 0. };
    }
    out
}

pub struct KiteProjector {
    pub route: KiteRoute,
    frame: KiteFrame,
    // k0,l0,|k_spatial|²,k_spatial·l_spatial,|l_spatial|², all as polynomials in D_i.
    cartesian_gram: [Polynomial; 5],
    products: BTreeMap<Index, Polynomial>,
}

impl KiteProjector {
    pub fn new(g: &TwoLoopGraphInfo, point: &PhaseSpacePoint) -> Result<Self, String> {
        let frame = KiteFrame::from_point(point)?;
        let route = KiteRoute::new(g)?;
        let q0 = F::from(frame.rest_energy);
        let s = q0 * q0;
        // Solve for k²,l²,k·l,2k·q,2l·q as affine functions of the five D_i.
        let mut a = [[F::default(); 11]; 5];
        for (i, [x, y, t]) in edge_forms(route.k_prime, route.l_prime)
            .map(|p| p.map(|v| F::from(f64::from(v))))
            .into_iter()
            .enumerate()
        {
            a[i][..5].copy_from_slice(&[x * x, y * y, F::from(2.) * x * y, t * x, t * y]);
            a[i][5] = -t * t * s;
            a[i][6 + i] = F::from(1.);
        }
        for i in 0..5 {
            let k = (i..5)
                .max_by(|&j, &k| a[j][i].to_f64().abs().total_cmp(&a[k][i].to_f64().abs()))
                .unwrap();
            a.swap(i, k);
            let div = a[i][i];
            if div == F::default() {
                return Err("singular scalar kite completion".into());
            }
            for v in &mut a[i] {
                *v /= div;
            }
            let pivot = a[i];
            for (_, row) in a.iter_mut().enumerate().filter(|(j, _)| *j != i) {
                let c = row[i];
                for k in 0..11 {
                    row[k] -= c * pivot[k];
                }
            }
        }
        let y = a.map(|r| {
            let mut p = Polynomial::new();
            if r[5] != F::default() {
                p.insert(UNIT, r[5]);
            }
            for i in 0..5 {
                if r[6 + i] != F::default() {
                    let mut v = UNIT;
                    v[i] = 1;
                    p.insert(v, r[6 + i]);
                }
            }
            p
        });
        let mut z: [Polynomial; 5] = std::array::from_fn(|_| Polynomial::new());
        add(&mut z[0], &y[3], F::from(0.5) / q0);
        add(&mut z[1], &y[4], F::from(0.5) / q0);
        for (i, (l, r, scalar)) in [(0, 0, 0), (0, 1, 2), (1, 1, 1)].into_iter().enumerate() {
            z[2 + i] = multiply(&z[l], &z[r]);
            add(&mut z[2 + i], &y[scalar], F::from(-1.));
        }
        Ok(Self {
            route,
            frame,
            cartesian_gram: z,
            products: BTreeMap::from([(UNIT, Polynomial::from([(UNIT, F::from(1.))]))]),
        })
    }
    fn product(&mut self, power: Index) -> &Polynomial {
        if !self.products.contains_key(&power) {
            let i = power.iter().position(|v| *v != 0).unwrap();
            let mut p = power;
            p[i] -= 1;
            let prev = self.product(p).clone();
            self.products
                .insert(power, multiply(&prev, &self.cartesian_gram[i]));
        }
        &self.products[&power]
    }
    fn weights(&mut self, edges: [u8; 11]) -> Result<[Polynomial; 4], String> {
        let degree = edges[..8].iter().map(|&v| u16::from(v)).sum::<u16>()
            + 2 * edges[8..].iter().map(|&v| u16::from(v)).sum::<u16>();
        if degree > 4 {
            return Err("the gluon self-energy angular contraction supports total momentum rank through four".into());
        }
        if self.frame.at_rest {
            return self.rest_weights(edges);
        }
        let mut out = std::array::from_fn(|_| Polynomial::new());
        for (key, c) in self.frame.monomials(edges) {
            for (target, source) in out.iter_mut().zip(self.rest_weights(key)?) {
                add(target, &source, c);
            }
        }
        Ok(out)
    }
    fn rest_weights(&mut self, edges: [u8; 11]) -> Result<[Polynomial; 4], String> {
        let mut terms = BTreeMap::from([(
            (
                [edges[0], edges[4], 0, 0, 0],
                [edges[1], edges[2], edges[3], edges[5], edges[6], edges[7]],
            ),
            1_i64,
        )]);
        // μij = Gij − sum over the three physical spatial axes of k_i^a k_j^a.
        for (m, (l, r)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
            for _ in 0..edges[8 + m] {
                let mut next = BTreeMap::new();
                for ((z, spatial), v) in terms {
                    let mut zz = z;
                    zz[2 + m] += 1;
                    *next.entry((zz, spatial)).or_default() += v;
                    for a in 0..3 {
                        let mut ss = spatial;
                        ss[3 * l + a] += 1;
                        ss[3 * r + a] += 1;
                        *next.entry((z, ss)).or_default() -= v;
                    }
                }
                terms = next;
            }
        }
        let mut pol: [Polynomial; 4] = std::array::from_fn(|_| Polynomial::new());
        for ((z, spatial), mult) in terms {
            let indices = spatial
                .into_iter()
                .enumerate()
                .flat_map(|(i, n)| std::iter::repeat_n(i, n as usize))
                .collect::<Vec<_>>();
            let gram = |i: usize, j: usize| 2 + indices[i] / 3 + indices[j] / 3;
            let same = |i: usize, j: usize| indices[i] % 3 == indices[j] % 3;
            let factor = F::from(mult as f64);
            match indices.len() {
                0 => add(&mut pol[0], self.product(z), factor),
                1 | 3 => {}
                2 => {
                    if same(0, 1) {
                        let mut p = z;
                        p[gram(0, 1)] += 1;
                        add(&mut pol[1], self.product(p), factor);
                    }
                }
                4 => {
                    for (i, pair) in PAIRS.iter().enumerate() {
                        if pair.iter().all(|&(l, r)| same(l, r)) {
                            for (j, other) in PAIRS.iter().enumerate() {
                                let mut p = z;
                                for &(l, r) in other {
                                    p[gram(l, r)] += 1;
                                }
                                add(
                                    &mut pol[if i == j { 2 } else { 3 }],
                                    self.product(p),
                                    factor,
                                );
                            }
                        }
                    }
                }
                _ => {
                    return Err(
                        "the self-energy angular projection supports spatial rank through four"
                            .into(),
                    );
                }
            }
        }
        Ok(pol)
    }
}

/// All physical helicities and ordered colours, still factored in the four rational functions of D−1.
pub type FactoredKiteWeights = [[ColourHelicities; 3]; 4];
pub struct KiteProjection {
    pub route: KiteRoute,
    pub weights: BTreeMap<[i16; 5], FactoredKiteWeights>,
}
impl KiteProjection {
    pub fn from_terms<'a>(
        g: &TwoLoopGraphInfo,
        point: &PhaseSpacePoint,
        terms: impl IntoIterator<Item = (&'a [u8; 11], &'a [ColourHelicities; 3])>,
    ) -> Result<Self, String> {
        let mut chart = KiteProjector::new(g, point)?;
        let mut result: BTreeMap<[i16; 5], [[WideRows; 3]; 4]> = BTreeMap::new();
        for (key, w) in terms {
            let factors = chart.weights(*key)?;
            for (kind, poly) in factors.iter().enumerate() {
                for (den, factor) in poly {
                    let n =
                        std::array::from_fn(|i| chart.route.physical_powers[i] - i16::from(den[i]));
                    let target = result.entry(n).or_insert_with(|| {
                        std::array::from_fn(|_| std::array::from_fn(|_| WideRows::default()))
                    });
                    for eps in 0..3 {
                        multiply_add(&mut target[kind][eps], &w[eps], *factor);
                    }
                }
            }
        }
        let weights = result
            .into_iter()
            .map(|(k, t)| (k, t.map(|r| r.map(|w| narrow_rows(&w)))))
            .collect();
        Ok(Self {
            route: chart.route,
            weights,
        })
    }
}
