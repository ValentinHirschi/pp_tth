//! Scalar rational interpolation and CRT utilities shared by the ordinary D0409 replay examples.
use super::sparse;
use rug::{Integer, Rational as Q};
pub(super) type V = Vec<u64>;
pub(super) type Rat = (V, V);
pub(super) type QQ = (Vec<Q>, Vec<Q>);
pub(super) fn val(c: &V, e: u64, p: u64) -> u64 {
    c.iter().rev().fold(0, |s, a| (s * e + a) % p)
}
pub(super) fn trim(v: &mut V) {
    while v.last() == Some(&0) {
        v.pop();
    }
}
pub(super) fn add_scaled(a: &mut V, b: &V, s: u64, p: u64) {
    if a.len() < b.len() {
        a.resize(b.len(), 0);
    }
    for (x, y) in a.iter_mut().zip(b) {
        *x = (*x + s * y) % p;
    }
    trim(a);
}
pub(super) fn product(a: &V, b: &V, p: u64) -> V {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut v = vec![0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            v[i + j] = (v[i + j] + x * y) % p;
        }
    }
    trim(&mut v);
    v
}
pub(super) fn divrem(mut a: V, b: &V, p: u64) -> (V, V) {
    assert!(!b.is_empty());
    let mut q = vec![0; a.len().saturating_sub(b.len()) + 1];
    let lead = sparse::inverse(*b.last().unwrap(), p);
    while a.len() >= b.len() {
        let j = a.len() - b.len();
        let t = a.last().unwrap() * lead % p;
        q[j] = t;
        for (k, x) in b.iter().enumerate() {
            a[j + k] = (a[j + k] + (p - t) * x) % p;
        }
        trim(&mut a);
    }
    trim(&mut q);
    (q, a)
}
/// Cauchy rational interpolation via the extended Euclidean algorithm with a monic denominator.
pub(super) fn fit(x: &V, y: &V, p: u64) -> Result<Rat, String> {
    let mut a = vec![1];
    let mut b = vec![];
    for (&x, &y) in x.iter().zip(y) {
        let scale = (p + y - val(&b, x, p)) % p * sparse::inverse(val(&a, x, p), p) % p;
        add_scaled(&mut b, &a, scale, p);
        a = product(&a, &vec![p - x, 1], p);
    }
    if b.is_empty() {
        return Ok((vec![], vec![1]));
    }
    let mut s = vec![];
    let mut t = vec![1];
    let bound = (x.len() - 1) / 2;
    while b.len() > bound + 1 {
        let (q, r) = divrem(a, &b, p);
        a = b;
        b = r;
        let mut z = s;
        add_scaled(&mut z, &product(&q, &t, p), p - 1, p);
        s = t;
        t = z;
    }
    if t.is_empty() {
        return Err("zero rational denominator".into());
    }
    let lead = sparse::inverse(*t.last().unwrap(), p);
    for a in b.iter_mut().chain(&mut t) {
        *a = *a * lead % p;
    }
    for (&x, &y) in x.iter().zip(y) {
        if val(&b, x, p) != y * val(&t, x, p) % p {
            return Err("specialized rational fit failed".into());
        }
    }
    Ok((b, t))
}
pub(super) fn rr(x: &Integer, m: &Integer) -> Option<Q> {
    if x == &0 {
        return Some(Q::new());
    }
    let threshold = Integer::from(m / 2u32).sqrt();
    let (mut a, mut b) = (m.clone(), x.clone());
    let (mut s, mut t) = (Integer::new(), Integer::from(1));
    while b > threshold {
        let q = Integer::from(&a / &b);
        let r = a - &q * &b;
        a = b;
        b = r;
        let u = s - &q * &t;
        s = t;
        t = u;
    }
    if t == 0 || t.clone().abs() > threshold || b.clone().gcd(&t) != 1 {
        return None;
    }
    Some(Q::from((b, t)))
}
pub(super) fn next_prime(mut n: u64) -> u64 {
    if n % 2 == 0 {
        n += 1;
    }
    loop {
        if (3..)
            .step_by(2)
            .take_while(|i| i * i <= n)
            .all(|i| n % i != 0)
        {
            return n;
        }
        n += 2;
    }
}
pub(super) fn crt(x: &mut Integer, m: &Integer, a: u64, p: u64, inv: u64) {
    let r = u64::from(x.mod_u(p as u32));
    let k = (p + a - r) % p * inv % p;
    *x += Integer::from(m * k);
}
pub(super) fn pol_from(v: &[Integer], m: &Integer) -> Option<Vec<Q>> {
    v.iter().map(|x| rr(x, m)).collect()
}
