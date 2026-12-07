//! Probe the rank-three open-H/closed-top three-gluon trace on the original A,B,C master basis.
use pp_tth_reduction::ibp::Laporta;
use std::collections::BTreeMap;
use symbolica::domains::finite_field::{FiniteFieldCore, FiniteFieldElement, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
type F = FiniteFieldElement<u64>;
type Polynomial = BTreeMap<[i16; 3], F>;
fn term(k: [i16; 3], v: F) -> Polynomial {
    BTreeMap::from([(k, v)])
}
fn add(f: &Zp64, a: &Polynomial, b: &Polynomial, scale: F) -> Polynomial {
    let mut p = a.clone();
    for (k, c) in b {
        let old = p.entry(*k).or_insert_with(|| f.zero());
        *old = f.add(&*old, &f.mul(&scale, c));
    }
    p.retain(|_, c| !f.is_zero(c));
    p
}
fn product(f: &Zp64, a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut p = Polynomial::new();
    for (k, c) in a {
        for (l, d) in b {
            let old = p
                .entry(std::array::from_fn(|i| k[i] + l[i]))
                .or_insert_with(|| f.zero());
            *old = f.add(&*old, &f.mul(c, d));
        }
    }
    p.retain(|_, c| !f.is_zero(c));
    p
}
fn numerator(f: &Zp64, s: F, d: F) -> Polynomial {
    let (one, two, four, sixteen) = (f.one(), f.to_element(2), f.to_element(4), f.to_element(16));
    let half = f.div(&one, &two);
    let a = term([1, 0, 0], one);
    let b = term([0, 1, 0], one);
    let c = term([0, 0, 1], one);
    let shift = add(f, &b, &add(f, &a, &c, one), f.neg(&half));
    let q = add(f, &shift, &term([0; 3], s), one);
    let r = add(f, &shift, &term([0; 3], f.mul(&s, &half)), one);
    let u = add(f, &b, &a, f.neg(&one));
    let v = add(f, &b, &c, f.neg(&one));
    let p = add(
        f,
        &add(f, &term([0; 3], one), &b, one),
        &product(f, &u, &v),
        f.div(&one, &s),
    );
    let left = add(f, &Polynomial::new(), &product(f, &b, &q), f.div(&four, &s));
    add(
        f,
        &left,
        &product(f, &r, &p),
        f.neg(&f.div(&sixteen, &f.mul(&f.sub(&d, &two), &s))),
    )
}
#[test]
fn equal_mass_gluon_projection_matches_independent_signed_rank_three_table() -> Result<(), String> {
    let source = "I(name(gg_top),loops(k),externals(p1,p2),parameters(d,s),dimension(d),prop(D0,k^2-1,1),prop(D1,(k+p1)^2-1,1),prop(D2,(k+p1+p2)^2-1,1),gram(p1,p1,0),gram(p2,p2,0),gram(p1,p2,s/2))";
    for prime in [2_147_483_647, 1_000_000_007] {
        let f = Zp64::new(prime);
        for (di, si) in [(11, 19), (13, 23)] {
            let d = f.to_element(di);
            let s = f.to_element(si);
            let c = |n| f.to_element(n);
            let dm = f.sub(&d, &c(2));
            let d1 = f.sub(&d, &c(1));
            let poly = numerator(&f, s, d);
            let targets = poly.keys().map(|n| n.map(|v| 1 - v)).collect::<Vec<_>>();
            let probe = Laporta::new(source, &["d", "s"], &targets)?;
            let table = probe.residue_table(prime, &[di, si], true)?;
            let mut coefs = [f.zero(); 3];
            for (&weight, row) in poly.values().zip(&table.values) {
                for (m, &v) in table.masters.iter().zip(row) {
                    let i = if m == &[1, 1, 1] {
                        2
                    } else if m == &[1, 0, 1] {
                        1
                    } else if m.iter().filter(|&&v| v == 1).count() == 1
                        && !m.iter().any(|&v| v < 0 || v > 1)
                    {
                        0
                    } else {
                        return Err(format!("unexpected reduced column {m:?}"));
                    };
                    coefs[i] = f.add(&coefs[i], &f.mul(&weight, &c(v)));
                }
            }
            let tad = f.div(&f.mul(&c(8), &dm), &f.mul(&d1, &s));
            let bubble = f.sub(
                &f.sub(&c(2), &f.div(&c(4), &f.mul(&dm, &d1))),
                &f.div(&c(16), &f.mul(&d1, &s)),
            );
            assert_eq!(coefs, [tad, bubble, f.neg(&f.div(&c(8), &dm))]);
        }
    }
    Ok(())
}
