//! Independent unreduced integrand test at freely chosen eleven off-cut loop scalar products.
use super::{Affine, Chord, Q, System};
use rug::ops::Pow;
fn momentum_dot(g: &[[Q; 6]; 6], a: &[i16; 6], b: &[i16; 6]) -> Q {
    let mut out = Q::new();
    for i in 0..6 {
        for j in 0..6 {
            if a[i] != 0 && b[j] != 0 {
                out += g[i][j].clone() * (a[i] * b[j]);
            }
        }
    }
    out
}
pub(super) fn check(
    system: &System,
    chords: &[Chord],
    chart: &[Q; 6],
    d: &Q,
) -> Result<usize, String> {
    let external = super::super::lift::external_matrix(chart.clone())?;
    let q = [1, -1, 0, 1, 0, 0];
    let t = [0, 0, 0, 0, 1, 0];
    let tb = [0, 0, 0, 0, 0, 1];
    let mut regular = 0;
    let mut checks = 0;
    for draw in 1..=10 {
        let mut g: [[Q; 6]; 6] = std::array::from_fn(|_| std::array::from_fn(|_| Q::new()));
        for i in 0..4 {
            for j in 0..4 {
                g[i + 2][j + 2] = external[i][j].clone();
            }
        }
        let mut n = 0;
        for i in 0..2 {
            for j in i..6 {
                n += 1;
                let a = 19
                    + n * 17
                    + (3 + draw) * n * n
                    + (draw + 1) * (draw + 2) * (n + 2) * (n + 2) * (n + 2);
                g[i][j] = Q::from((a, 17 + draw));
                g[j][i] = g[i][j].clone();
            }
        }
        let mut scalar: Vec<_> = chords
            .iter()
            .map(|(m, r)| momentum_dot(&g, r, r) - i32::from(m == "top"))
            .collect();
        scalar.extend([g[0][4].clone(), g[0][5].clone(), g[1][3].clone()]);
        if scalar.iter().any(|x| x == &0) {
            continue;
        }
        let mut diff: Vec<_> = chords
            .iter()
            .map(|(_, r)| momentum_dot(&g, &q, r) * (2 * r[0]))
            .collect();
        diff.extend([
            momentum_dot(&g, &q, &t),
            momentum_dot(&g, &q, &tb),
            Q::new(),
        ]);
        let logarithmic: Vec<_> = diff
            .iter()
            .zip(&scalar)
            .map(|(v, r)| v.clone() / r)
            .collect();
        let evaluate = |c: &Affine| c[0].clone() + d.clone() * &c[1];
        for (seed, row) in &system.equations {
            let direct = d.clone()
                - seed
                    .iter()
                    .zip(&logarithmic)
                    .map(|(&p, v)| v.clone() * p)
                    .sum::<Q>();
            let mut integral = Q::new();
            for (key, c) in row {
                let mut ratio = Q::from(1);
                for j in 0..11 {
                    let exponent = seed[j] - key[j];
                    if exponent != 0 {
                        ratio *= scalar[j].clone().pow(i32::from(exponent));
                    }
                }
                integral += evaluate(c) * ratio;
            }
            if direct != integral {
                return Err(format!(
                    "direct off-shell loop-vector derivative mismatch in {seed:?}, draw {draw}"
                ));
            }
            checks += 1;
        }
        regular += 1;
        if regular == 3 {
            break;
        }
    }
    if regular != 3 {
        return Err("insufficient independent regular uncut loop assignments".into());
    }
    Ok(checks)
}
