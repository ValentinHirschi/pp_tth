//! Ordinary one-loop outer IBP for fractional central index c+2-D/2. The
//! inverse four-spectator Cayley matrix is a rational function of five invariants.
use super::{
    expression::{Arena, Expr},
    fibre::Fibre,
    outer::*,
};
use std::collections::BTreeMap;
fn corner(c: i8) -> Powers {
    [c, 1, 1, 1, 1]
}
fn determinant(a: &[Vec<Expr>], g: &mut Arena) -> Expr {
    if a.is_empty() {
        return 1;
    }
    if a.len() == 1 {
        return a[0][0];
    }
    let mut v = 0;
    for j in 0..a.len() {
        if a[0][j] == 0 {
            continue;
        }
        let minor: Vec<_> = a[1..]
            .iter()
            .map(|r| {
                r.iter()
                    .enumerate()
                    .filter(|(i, _)| *i != j)
                    .map(|(_, v)| *v)
                    .collect()
            })
            .collect();
        let s = determinant(&minor, g);
        let x = g.product(a[0][j], s);
        v = if j % 2 == 0 { g.sum(v, x) } else { g.sub(v, x) };
    }
    v
}
fn dotrows(
    c: i8,
    alpha: Expr,
    y: &[[Expr; 5]; 5],
    inv: &[[Expr; 4]; 4],
    d: Expr,
    a: &mut Arena,
) -> [Poly; 4] {
    let rhs: [Poly; 4] = std::array::from_fn(|j| {
        let j = j + 1;
        let mut r = Poly::new();
        let x = a.sub(d, alpha);
        let x = a.plus_int(x, -5);
        add(&mut r, corner(c), x, a);
        let w = a.product(alpha, y[0][j]);
        let w = a.neg(w);
        add(&mut r, corner(c + 1), w, a);
        let mut n = corner(c + 1);
        n[j] = 0;
        let w = a.neg(alpha);
        add(&mut r, n, w, a);
        for i in 1..5 {
            if i != j {
                let mut k = corner(c);
                k[i] = 2;
                k[j] = 0;
                let w = a.neg(1);
                add(&mut r, k, w, a);
            }
        }
        r
    });
    std::array::from_fn(|i| {
        let mut r = Poly::new();
        for j in 0..4 {
            add_scaled(&mut r, &rhs[j], inv[i][j], a);
        }
        r
    })
}
pub fn rules(f: &mut Fibre, lo: i8, hi: i8) -> Result<BTreeMap<i8, Poly>, String> {
    let a = &mut f.arena;
    let r = [
        [0i32; 4],
        [0, 1, 0, -1],
        [-1, 0, 1, 0],
        [0, 1, 0, 0],
        [-1, 0, 0, 0],
    ];
    let mass = [0, 1, 1, 0, 0];
    let ext = [3, 0, 1, 2];
    let y: [[Expr; 5]; 5] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mut v = a.int(mass[i] + mass[j]);
            for x in 0..4 {
                for z in 0..4 {
                    let c = (r[i][x] - r[j][x]) * (r[i][z] - r[j][z]);
                    if c != 0 {
                        let c = a.int(c);
                        let m = a.product(c, f.gram[ext[x]][ext[z]]);
                        v = a.sub(v, m);
                    }
                }
            }
            v
        })
    });
    let mat: Vec<Vec<_>> = (1..5).map(|i| (1..5).map(|j| y[i][j]).collect()).collect();
    let det = determinant(&mat, a);
    if det == 0 {
        return Err("identically singular S95 spectator matrix".into());
    }
    let inv_det = a.inv(det);
    let inv: [[Expr; 4]; 4] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let minor: Vec<_> = mat
                .iter()
                .enumerate()
                .filter(|(k, _)| *k != j)
                .map(|(_, r)| {
                    r.iter()
                        .enumerate()
                        .filter(|(k, _)| *k != i)
                        .map(|(_, x)| *x)
                        .collect()
                })
                .collect();
            let z = determinant(&minor, a);
            let z = if (i + j) % 2 == 0 { z } else { a.neg(z) };
            a.product(z, inv_det)
        })
    });
    let half = a.constant(rug::Rational::from((1, 2)));
    let hd = a.product(f.d, half);
    let two = a.int(2);
    let beta = a.sub(two, hd);
    let mut dots = BTreeMap::new();
    for c in lo.min(-1)..=hi.max(1) - 1 {
        let alpha = a.plus_int(beta, i32::from(c));
        dots.insert(c, dotrows(c, alpha, &y, &inv, f.d, a));
    }
    let mut routine = BTreeMap::from([
        (-1, Poly::from([(corner(-1), 1)])),
        (0, Poly::from([(corner(0), 1)])),
    ]);
    let order = (1..=hi)
        .map(|t| (t - 1, t))
        .chain((lo..-1).rev().map(|t| (t + 1, t)));
    for (c, target) in order {
        let mut eq = Poly::new();
        let alpha = a.plus_int(beta, i32::from(c));
        let two_alpha = a.product(two, alpha);
        let z = a.sub(f.d, two_alpha);
        let z = a.plus_int(z, -4);
        add(&mut eq, corner(c), z, a);
        for i in 0..4 {
            let yy = a.neg(y[i + 1][0]);
            add_scaled(&mut eq, &dots[&c][i], yy, a);
            let m = a.neg(1);
            add_scaled(&mut eq, &dots[&(c - 1)][i], m, a);
        }
        let pivot = eq
            .remove(&corner(target))
            .ok_or("central fractional pivot absent")?;
        let inv = a.inv(pivot);
        let scale = a.neg(inv);
        let mut out = Poly::new();
        for (key, c) in eq {
            let w = a.product(c, scale);
            if key[1..] == [1; 4] {
                let old = routine
                    .get(&key[0])
                    .ok_or("unresolved full-spectator corner before substitution")?;
                add_scaled(&mut out, old, w, a);
            } else {
                add(&mut out, key, w, a);
            }
        }
        routine.insert(target, out);
    }
    Ok(routine)
}
pub fn apply(r: &Poly, table: &BTreeMap<i8, Poly>, a: &mut Arena) -> Result<Poly, String> {
    let mut out = Poly::new();
    for (&key, &w) in r {
        if key[1..] == [1; 4] {
            add_scaled(
                &mut out,
                table.get(&key[0]).ok_or("missing integer central index")?,
                w,
                a,
            );
        } else {
            add(&mut out, key, w, a);
        }
    }
    Ok(out)
}
