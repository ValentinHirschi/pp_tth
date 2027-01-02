//! Colour factors of SU(N) as polynomials in N: products of traces and structure constants,
//! contracted with the Fierz identity, `tr(T^a T^b) = delta^ab / 2`.
use rug::Rational;
use std::collections::BTreeMap;

/// Coefficients of the powers of N.
pub type InN = BTreeMap<i32, Rational>;

fn reduce(mut traces: Vec<Vec<u16>>, factor: Rational, mut power: i32, out: &mut InN) {
    let all = traces.len();
    traces.retain(|t| !t.is_empty());
    power += (all - traces.len()) as i32;
    if traces.iter().any(|t| t.len() == 1) {
        return;
    }
    let Some(first) = traces.first().cloned() else {
        *out.entry(power).or_default() += factor;
        return;
    };
    let half = Rational::from(&factor / 2);
    let (mut joined, mut split) = (traces.clone(), traces);
    if let Some(j) = (1..first.len()).find(|&j| first[j] == first[0]) {
        // tr(a B a C) = [tr B tr C - tr(B C)/N]/2
        let (b, c) = (first[1..j].to_vec(), first[j + 1..].to_vec());
        joined[0] = [b.clone(), c.clone()].concat();
        split[0] = b;
        split.push(c);
        reduce(split, half.clone(), power, out);
        reduce(joined, -half, power - 1, out);
    } else {
        // tr(a B) tr(a C) = [tr(B C) - tr B tr C/N]/2
        let other = (1..split.len()).find(|&q| split[q].contains(&first[0]));
        let other = other.expect("every colour index occurs twice");
        let place = split[other].iter().position(|x| *x == first[0]).expect("found above");
        let b = first[1..].to_vec();
        let c = [&split[other][place + 1..], &split[other][..place]].concat();
        joined[0] = [b.clone(), c.clone()].concat();
        joined.remove(other);
        split[0] = b;
        split[other] = c;
        reduce(joined, half.clone(), power, out);
        reduce(split, -half, power - 1, out);
    }
}

/// A product of traces and of structure constants `f(a,b,c) = -2i [tr(abc) - tr(bac)]`; the
/// factor `i` of every structure constant is left out.
pub fn factor(traces: &[Vec<u16>], structure: &[[u16; 3]]) -> InN {
    let mut out = InN::new();
    for choice in 0..1usize << structure.len() {
        let mut all = traces.to_vec();
        let mut factor = Rational::from(1);
        for (i, &[a, b, c]) in structure.iter().enumerate() {
            let turned = choice >> i & 1 == 1;
            factor *= if turned { 2 } else { -2 };
            all.push(if turned { vec![b, a, c] } else { vec![a, b, c] });
        }
        reduce(all, factor, 0, &mut out);
    }
    out.retain(|_, x| *x != 0);
    out
}

/// The polynomial divided by `(N^2 - 1)/4`, the colour factor of the Born graphs of the quark
/// channel; `None` if that leaves a remainder.
pub fn over_born(p: &InN) -> Option<InN> {
    let mut rest = p.clone();
    let mut out = InN::new();
    while let Some((&power, x)) = rest.iter().next_back() {
        if power < -12 {
            return None;
        }
        let x = Rational::from(x * 4);
        rest.remove(&power);
        *rest.entry(power - 2).or_default() += Rational::from(&x / 4);
        rest.retain(|_, x| *x != 0);
        out.insert(power - 2, x);
    }
    Some(out)
}
