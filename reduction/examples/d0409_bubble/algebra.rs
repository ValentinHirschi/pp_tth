//! Laurent polynomials in X and the four spectator denominators, with bounded A and B powers.
use rug::Rational as Q;
use std::collections::BTreeMap;
pub type Key = [i8; 7];
pub type Polynomial = BTreeMap<Key, Q>;
pub const ZERO: Key = [0; 7];
pub fn term(key: Key, v: Q) -> Polynomial {
    if v == 0 {
        Polynomial::new()
    } else {
        [(key, v)].into()
    }
}
pub fn atom(i: usize, p: i8) -> Polynomial {
    let mut n = ZERO;
    n[i] = p;
    term(n, Q::from(1))
}
pub fn add_into(result: &mut Polynomial, src: &Polynomial, scale: &Q) {
    for (k, v) in src {
        let val = result.entry(*k).or_insert_with(Q::new);
        *val += v.clone() * scale;
    }
    result.retain(|_, c| *c != 0);
}
pub fn sum(values: &[(&Polynomial, i32)]) -> Polynomial {
    let mut out = Polynomial::new();
    for (p, c) in values {
        add_into(&mut out, p, &Q::from(*c));
    }
    out
}
pub fn scal(a: &Polynomial, b: Q) -> Polynomial {
    let mut out = Polynomial::new();
    add_into(&mut out, a, &b);
    out
}
pub fn product(a: &Polynomial, b: &Polynomial, caps: [i8; 2]) -> Polynomial {
    let mut out = Polynomial::new();
    for (x, v) in a {
        for (y, w) in b {
            if x[5] + y[5] >= caps[0] || x[6] + y[6] >= caps[1] {
                continue;
            }
            let p = std::array::from_fn(|i| x[i] + y[i]);
            *out.entry(p).or_insert_with(Q::new) += v.clone() * w;
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
pub fn linear(a: &mut Vec<Q>, constant: i32) {
    let mut out = vec![Q::new(); a.len() + 1];
    for (i, x) in a.iter().enumerate() {
        out[i] += x.clone() * constant;
        out[i + 1] += x;
    }
    *a = out;
}
pub fn q(s: &str) -> Result<Q, String> {
    Q::parse(s).map(Q::from).map_err(|e| e.to_string())
}
