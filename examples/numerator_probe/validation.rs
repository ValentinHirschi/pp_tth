//! A direct angular quadrature, independent of tensor pairing and its Gram
//! inversion. It checks each loop-component monomial of the generated graph.
use feynkit_graph::symbols;
use pp_tth::{
    families::Mass,
    numerator::{Coordinate, LoopNumerator, ProjectionFrame},
};
use spenso::network::library::symbolic::ETS;
use std::collections::{BTreeMap, BTreeSet};
use symbolica::{
    atom::{Atom, AtomCore},
    id::{Pattern, Replacement},
};

fn q(n: i64, d: i64) -> Atom {
    Atom::num(n) / d
}
type Vector = [Atom; 6];
fn vector(c: [(i64, i64); 6]) -> Vector {
    c.map(|(n, d)| q(n, d))
}
fn dot(a: &Vector, b: &Vector) -> Atom {
    &a[0] * &b[0] - Atom::add_many((1..6).map(|i| &a[i] * &b[i]))
}

pub fn momenta() -> [Vector; 4] {
    [
        vector([(5, 2), (0, 1), (0, 1), (5, 2), (0, 1), (0, 1)]),
        vector([(2, 1), (0, 1), (0, 1), (-2, 1), (0, 1), (0, 1)]),
        vector([(5, 3), (4, 3), (0, 1), (0, 1), (0, 1), (0, 1)]),
        vector([(5, 4), (0, 1), (3, 5), (9, 20), (0, 1), (0, 1)]),
    ]
}

pub fn invariants() -> [Atom; 7] {
    [
        [1, 1],
        [11, 30],
        [20, 1],
        [-22, 3],
        [-3, 1],
        [-17, 3],
        [-29, 5],
    ]
    .map(|[n, d]| q(n, d))
}

/// The signed directions on S^0 are exact for every rank. On S^1, the
/// following positive quadrature integrates every polynomial of degree ≤5:
/// category weights give <x²y²>=1/8, and its dihedral symmetry determines
/// the remaining second/fourth moments and all odd moments.
fn orientations(dimension: i64) -> Vec<(Atom, Atom, Atom)> {
    if dimension == 5 {
        return vec![
            (q(1, 2), Atom::one(), Atom::new()),
            (q(1, 2), -Atom::one(), Atom::new()),
        ];
    }
    let mut samples = Vec::new();
    for sign in [-1, 1] {
        samples.push((q(527, 4608), Atom::num(sign), Atom::new()));
        samples.push((q(527, 4608), Atom::new(), Atom::num(sign)));
        for t in [-1, 1] {
            samples.push((q(625, 9216), q(3 * sign, 5), q(4 * t, 5)));
            samples.push((q(625, 9216), q(4 * sign, 5), q(3 * t, 5)));
        }
    }
    samples
}

pub fn verify(
    numerator: &LoopNumerator,
    frame: &ProjectionFrame,
    dimension: i64,
) -> Result<usize, String> {
    if !(dimension == 5 || dimension == 6) || numerator.rank() > 5 {
        return Err("quadrature supports D=5,6 through rank five".into());
    }
    let p = momenta();
    let kbar = vector([(7, 3), (2, 5), (-1, 4), (3, 7), (0, 1), (0, 1)]);
    let radius = q(2, 3);
    let k2 = dot(&kbar, &kbar) - &radius * &radius;
    let ys: [Atom; 5] = std::array::from_fn(|i| {
        if i == 0 {
            k2.clone()
        } else {
            dot(&kbar, &p[i - 1]) * 2
        }
    });
    let scalar = frame.coordinates.map(|c| match c {
        Coordinate::Isp(i) => ys[i].clone(),
        Coordinate::Propagator(i) => {
            let pr = &frame.family.propagators[i];
            let shifted: Vector = std::array::from_fn(|j| {
                &kbar[j]
                    + Atom::add_many((0..4).map(|t| Atom::num(i64::from(pr.shift[t])) * &p[t][j]))
            });
            let mass = match pr.mass {
                Mass::Zero => Atom::new(),
                Mass::Top => Atom::one(),
                Mass::Higgs => q(11, 30),
            };
            dot(&shifted, &shifted) - &radius * &radius - mass
        }
    });
    let slots: BTreeSet<_> = numerator.components.keys().flatten().cloned().collect();
    let dirs: BTreeMap<_, Vector> = slots
        .into_iter()
        .enumerate()
        .map(|(i, slot)| {
            let i = i as i64 + 1;
            let mut v = vector([
                (1 + i, 3),
                (2 - i, 5),
                (2 * i + 1, 7),
                (3 - i, 4),
                (3 * i + 1, 5),
                (i - 4, 9),
            ]);
            if dimension == 5 {
                v[5] = Atom::new()
            }
            (slot, v)
        })
        .collect();
    let mut subs = Vec::new();
    for (slot, a) in &dirs {
        for (i, v) in p.iter().enumerate() {
            subs.push(Replacement::new(
                Pattern::Literal(symbols::external_momentum().call((i, slot))),
                Pattern::Literal(dot(a, v)),
            ));
        }
        for (other, b) in &dirs {
            // Spenso normalizes g(mu,mu) to D. Registering that expression
            // as a rule for a fixed test vector would rewrite the loop dimension.
            if slot == other {
                continue;
            }
            subs.push(Replacement::new(
                Pattern::Literal(ETS.metric.call((slot, other))),
                Pattern::Literal(dot(a, b)),
            ));
        }
    }
    let measures = orientations(dimension);
    if Atom::add_many(measures.iter().map(|(w, _, _)| w)) != Atom::one() {
        return Err("quadrature fails unit normalization".into());
    }
    let mut count = 0;
    for slots in numerator.components.keys() {
        let moment = frame.project(&BTreeMap::from([(slots.clone(), Atom::one())]));
        let summed = Atom::add_many(moment.iter().map(|(powers, coeff)| {
            let entry = coeff
                .replace_multiple(subs.iter())
                .replace(symbols::dimension())
                .with(dimension);
            entry
                * Atom::mul_many(
                    powers
                        .iter()
                        .zip(&scalar)
                        .map(|(&n, x)| x.pow(i64::from(n))),
                )
        }));
        let direct = Atom::add_many(measures.iter().map(|(weight, nx, ny)| {
            let mut k = kbar.clone();
            k[4] = &radius * nx;
            k[5] = &radius * ny;
            weight * Atom::mul_many(slots.iter().map(|slot| dot(&dirs[slot], &k)))
        }));
        if summed != direct {
            return Err(format!(
                "{} rank {} D{dimension} angular residual {}",
                numerator.route.name,
                slots.len(),
                summed - direct
            ));
        }
        count += 1;
    }
    Ok(count)
}

/// Coefficient of the massless bubble in the stripped light-quark trace
/// tr[γμ K/ γν (K/−q/)]. Pinches are scaleless, so only its constant term
/// in the two inverse propagators survives. Test a transverse quadratic
/// component and the Ward contraction at D=5 and D=6.
pub fn bubble_trace(n: &LoopNumerator, frame: &ProjectionFrame) -> Result<(), String> {
    if frame.external_rank() != 1 {
        return Err("bubble frame should span q only".into());
    }
    let slots = n
        .components
        .keys()
        .find(|s| s.len() == 2)
        .ok_or("rank-two bubble trace missing")?;
    let p = momenta();
    let qv: Vector = std::array::from_fn(|i| &p[0][i] + &p[1][i]);
    let s = dot(&qv, &qv);
    let a = vector([(1, 3), (2, 5), (1, 7), (1, 4), (2, 3), (0, 1)]);
    let moment = frame.project(&BTreeMap::from([(slots.clone(), Atom::one())]));
    let quadratic = moment
        .get(&[0; 5])
        .ok_or("massless rank-two bubble missing")?;
    for d in [5, 6] {
        for b in [&a, &qv] {
            let mut maps = Vec::new();
            for (i, slot) in slots.iter().enumerate() {
                let v = if i == 0 { &a } else { b };
                for (j, momentum) in p.iter().enumerate() {
                    maps.push(Replacement::new(
                        Pattern::Literal(symbols::external_momentum().call((j, slot))),
                        Pattern::Literal(dot(momentum, v)),
                    ));
                }
            }
            maps.push(Replacement::new(
                Pattern::Literal(ETS.metric.call((&slots[0], &slots[1]))),
                Pattern::Literal(dot(&a, b)),
            ));
            let ab = quadratic
                .replace_multiple(maps)
                .replace(symbols::dimension())
                .with(d);
            // Constant K²=0, K·q=s/2, Kμ=qμ/2 under the integral.
            let aq = dot(&a, &qv);
            let bq = dot(b, &qv);
            let observed = (ab * 2 - &aq * &bq + dot(&a, b) * &s / 2) * 4;
            let expected = (&s * 2 * (d - 2) / (d - 1)) * (dot(&a, b) - &aq * &bq / &s);
            if observed != expected {
                return Err(format!(
                    "{} stripped trace D{d} residual {}",
                    n.route.name,
                    observed - expected
                ));
            }
        }
    }
    Ok(())
}
