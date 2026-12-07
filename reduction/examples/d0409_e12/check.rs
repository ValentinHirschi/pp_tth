use super::reference::{Mod, Reference, Row};
use super::{Edge, Lowered, Powers, poly};
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::BTreeMap;

fn inv(x: u64, p: u64) -> u64 {
    let (mut a, mut n, mut out) = (x, p - 2, 1);
    while n > 0 {
        if n % 2 == 1 {
            out = out * a % p;
        }
        a = a * a % p;
        n /= 2;
    }
    out
}
fn rat(f: Mod, q: &Q) -> u64 {
    use rug::{Integer, ops::RemRounding};
    let prime = Integer::from(f.0);
    let a = q.numer().clone().rem_euc(&prime).to_u64().unwrap();
    let b = q.denom().clone().rem_euc(prime).to_u64().unwrap();
    assert_ne!(b, 0);
    a * inv(b, f.0) % f.0
}
fn image(p: &poly::Poly, f: Mod, x: u64) -> u64 {
    p.iter().rev().fold(0, |a, v| (a * x + rat(f, v)) % f.0)
}
fn add(row: &mut Row, other: &Row, c: u64, p: u64) {
    for (n, &a) in other {
        let x = row.entry(*n).or_default();
        *x = (*x + c * a) % p;
    }
    row.retain(|_, a| *a != 0);
}
fn solution(
    seed: Powers,
    reference: &Reference,
    cache: &mut BTreeMap<Powers, Row>,
    p: u64,
) -> Result<Row, String> {
    if let Some(row) = cache.get(&seed) {
        return Ok(row.clone());
    }
    let mut differential = reference.row(seed, 3);
    add(&mut differential, &reference.row(seed, 5), 1, p);
    let diagonal = differential
        .remove(&seed)
        .ok_or("zero numerical diagonal in e12 recursion")?;
    let scale = p - inv(diagonal, p);
    let mut out = Row::new();
    for (n, c) in differential {
        let row = if n[..7].iter().all(|&v| v > 0) {
            if n[8..].iter().sum::<i16>() <= seed[8..].iter().sum::<i16>() {
                return Err("failed independent numerator rank decrease".into());
            }
            solution(n, reference, cache, p)?
        } else {
            [(n, 1)].into()
        };
        add(&mut out, &row, c * scale % p, p);
    }
    cache.insert(seed, out.clone());
    Ok(out)
}
pub(super) fn verify(
    maps: &[Lowered],
    chart: &[String; 6],
    edges: &[Edge],
    p: u64,
    eps: &str,
) -> Result<Value, String> {
    let f = Mod(p);
    let eps = f.rational(eps)?;
    let d = (p + 4 - 2 * eps % p) % p;
    let mut point = [0; 7];
    point[0] = d;
    for (i, x) in chart.iter().enumerate() {
        point[i + 1] = f.rational(x)?;
    }
    let direct = Reference::new(f, point, edges)?;
    let mut cache = BTreeMap::new();
    let mut cells = 0;
    for map in maps {
        let mut actual = solution(map.seed, &direct, &mut cache, p)?;
        if map.top {
            let divisor = (d + p - 4 + map.seed[8..].iter().map(|x| (-x) as u64).sum::<u64>()) % p;
            let scale = p - inv(divisor, p);
            for c in actual.values_mut() {
                *c = *c * scale % p;
            }
        }
        let den = image(&map.den, f, eps);
        if den == 0 {
            return Err("singular field test".into());
        }
        let scale = inv(den, p);
        let expected: Row = map
            .num
            .iter()
            .map(|(n, v)| (*n, image(v, f, eps) * scale % p))
            .filter(|(_, c)| *c != 0)
            .collect();
        if actual != expected {
            return Err(format!(
                "independent signed-IBP recursion differs for {:?} at {p}",
                map.source
            ));
        }
        cells += expected.len();
    }
    Ok(
        json!({"prime":p,"epsilon_residue":eps,"independently_solved_origin_and_lowered_seeds":cache.len(),"source_maps":maps.len(),"nonzero_daughter_coefficients_checked":cells}),
    )
}
