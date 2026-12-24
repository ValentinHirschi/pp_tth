//! edge_events V SQRT_S [PAIR_MASS]: an event as JSON momenta with 60 digits, m_t = 173.3, m_H = 125.
//! V: relative velocity of the two tops, tanh(eta), as text ("1e-6"); SQRT_S in GeV. With V = 0 the mass of the pair is PAIR_MASS.
//! The directions are fixed and generic: tops along (2,3,6)/7 in the rest frame of the pair, the pair along (1,-2,2)/3.
use oneloop_live::{num::{Real, Wide}, point::decimal};
fn main() {
    let a: Vec<Wide> = std::env::args().skip(1).map(|x| <Wide as Real>::parse(&x).expect("number")).collect();
    let q = |x: i64, y: i64| Wide::from_i64(x) / Wide::from_i64(y);
    let root = |x: Wide| <Wide as Real>::sqrt(x);
    let (one, m, h) = (q(1, 1), q(1733, 10), q(125, 1));
    // tanh(eta/2), then energy and momentum of a top in the rest frame of the pair.
    let (e, p) = if a[0].is_zero() { let e = a[2] * q(1, 2); (e, root(e * e - m * m)) } else { let t = a[0] / (one + root(one - a[0] * a[0])); let g = one / root(one - t * t); (m * g, m * g * t) };
    let (s, mass) = (a[1] * a[1], e + e);
    let k = { let x = s - mass * mass - h * h; root(x * x - q(4, 1) * mass * mass * h * h) / (a[1] + a[1]) };
    let n = [q(2, 7), q(3, 7), q(6, 7)];
    let d = [q(1, 3), q(-2, 3), q(2, 3)];
    let pair = root(mass * mass + k * k);
    let boost = |sign: i64| -> [Wide; 4] {
        let v: [Wide; 3] = n.map(|x| x * p * q(sign, 1));
        let along = v[0] * d[0] + v[1] * d[1] + v[2] * d[2];
        let f = (pair * along + k * e) / mass - along;
        [(pair * e + k * along) / mass, v[0] + d[0] * f, v[1] + d[1] * f, v[2] + d[2] * f]
    };
    let (t, b) = (boost(1), boost(-1));
    let half = a[1] * q(1, 2);
    let z = Wide::ZERO;
    let all = [[half, z, z, half], [half, z, z, -half], t, b, [a[1] - t[0] - b[0], -t[1] - b[1], -t[2] - b[2], -t[3] - b[3]]];
    println!("[{}]", all.map(|v| format!("[{}]", v.map(|x| format!("\"{}\"", decimal(&x, 60))).join(","))).join(","));
}
