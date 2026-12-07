//! Exact univariate arithmetic for rational weights in epsilon.
use rug::Rational as Q;
pub type Poly = Vec<Q>;
pub fn trim(mut p: Poly) -> Poly {
    while p.last().is_some_and(|v| *v == 0) {
        p.pop();
    }
    p
}
pub fn one() -> Poly {
    vec![Q::from(1)]
}
pub fn add(p: &mut Poly, q: &Poly) {
    p.resize(p.len().max(q.len()), Q::new());
    for (i, c) in q.iter().enumerate() {
        p[i] += c;
    }
    while p.last().is_some_and(|x| *x == 0) {
        p.pop();
    }
}
pub fn mul(a: &Poly, b: &Poly) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut p = vec![Q::new(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            p[i + j] += x.clone() * y;
        }
    }
    trim(p)
}
pub fn eval(p: &Poly, x: &Q) -> Q {
    p.iter().rev().fold(Q::new(), |a, c| a * x + c)
}
pub fn divide(a: &Poly, b: &Poly) -> (Poly, Poly) {
    assert!(!b.is_empty());
    let mut r = a.clone();
    let mut q = vec![Q::new(); a.len().saturating_sub(b.len()) + 1];
    while r.len() >= b.len() {
        let pos = r.len() - b.len();
        let scale = r.last().unwrap().clone() / b.last().unwrap();
        q[pos] = scale.clone();
        for (i, x) in b.iter().enumerate() {
            r[i + pos] -= scale.clone() * x;
        }
        r = trim(r);
    }
    (trim(q), r)
}
pub fn exact(a: &Poly, b: &Poly) -> Result<Poly, String> {
    let (q, r) = divide(a, b);
    if !r.is_empty() {
        Err("nonexact polynomial division".into())
    } else {
        Ok(q)
    }
}
fn monic(mut p: Poly) -> Poly {
    let a = p.last().unwrap().clone();
    for c in &mut p {
        *c /= &a;
    }
    p
}
pub fn gcd(a: &Poly, b: &Poly) -> Poly {
    let (mut a, mut b) = (a.clone(), b.clone());
    while !b.is_empty() {
        let (_, r) = divide(&a, &b);
        a = b;
        b = r;
    }
    monic(a)
}
pub fn lcm(a: &Poly, b: &Poly) -> Result<Poly, String> {
    Ok(monic(mul(&exact(a, &gcd(a, b))?, b)))
}
pub fn from_strings(v: &[String]) -> Result<Poly, String> {
    v.iter()
        .map(|s| Q::parse(s).map(Q::from).map_err(|e| e.to_string()))
        .collect::<Result<Poly, _>>()
        .map(trim)
}
pub fn text(p: &Poly) -> Vec<String> {
    p.iter().map(ToString::to_string).collect()
}
pub fn affine_d(polynomial: &Poly) -> Poly {
    let d = vec![Q::from(4), Q::from(-2)];
    let mut out = vec![];
    for q in polynomial.iter().rev() {
        out = mul(&out, &d);
        add(&mut out, &vec![q.clone()]);
    }
    out
}
pub fn factors(offsets: &[i32]) -> Poly {
    offsets
        .iter()
        .fold(one(), |a, j| mul(&a, &vec![Q::from(4 + *j), Q::from(-2)]))
}
