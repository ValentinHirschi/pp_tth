//! Sparse polynomials in T and the four physical spectator denominators. All
//! coefficients are symbolic expressions in the external invariants and D.
use super::expression::{Arena, Expr};
use std::collections::BTreeMap;
pub type Powers = [i8; 5];
pub type Poly = BTreeMap<Powers, Expr>;
pub const ZERO: Powers = [0; 5];
pub fn scalar(w: Expr) -> Poly {
    if w == 0 {
        Poly::new()
    } else {
        Poly::from([(ZERO, w)])
    }
}
pub fn atom(i: usize) -> Poly {
    let mut k = ZERO;
    k[i] = 1;
    Poly::from([(k, 1)])
}
pub fn add(r: &mut Poly, k: Powers, c: Expr, a: &mut Arena) {
    if c != 0 {
        let prev = r.get(&k).copied().unwrap_or(0);
        let z = a.sum(prev, c);
        if z == 0 {
            r.remove(&k);
        } else {
            r.insert(k, z);
        }
    }
}
pub fn add_scaled(r: &mut Poly, x: &Poly, w: Expr, a: &mut Arena) {
    for (&k, &v) in x {
        let c = a.product(w, v);
        add(r, k, c, a);
    }
}
pub fn product(x: &Poly, y: &Poly, a: &mut Arena) -> Poly {
    let mut out = Poly::new();
    for (s, &c) in x {
        for (t, &d) in y {
            let k = std::array::from_fn(|i| s[i] + t[i]);
            let w = a.product(c, d);
            add(&mut out, k, w, a);
        }
    }
    out
}
pub fn diff(x: &Poly, y: &Poly, a: &mut Arena) -> Poly {
    let mut s = x.clone();
    let neg = a.neg(1);
    add_scaled(&mut s, y, neg, a);
    s
}
