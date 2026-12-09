//! S95 projection of the four-spectator triangle and its transverse numerator onto T1[78,79].
use super::{BTreeMap, Chart, Complex, Frac, Frame, Outer, Q, Real, Value, algebra, json, poly};

pub(super) fn unit(k: Outer) -> bool {
    k[1..] == [1; 4]
}

pub(super) fn outer(c: i8) -> Outer {
    [c, 1, 1, 1, 1]
}

pub(super) fn addc(bank: &mut Frame, n: Outer, weight: &Complex, scale: &Frac) {
    if scale.is_zero() {
        return;
    }
    let row = bank
        .entry(n)
        .or_insert_with(|| [Frac::zero(), Frac::zero()]);
    for j in 0..2 {
        row[j] = row[j].plus(&weight[j].product(scale));
    }
}

fn add_real(r: &mut Real, n: Outer, w: &Frac) {
    let a = r.entry(n).or_insert_with(Frac::zero);
    *a = a.plus(w);
}

pub(super) fn fractions(w: &Complex) -> Value {
    json!(w.each_ref().map(|f|json!({"numerator":poly::text(&f.n),"denominator":poly::text(&f.d),"pole_order":f.pole()})))
}

fn inverse_gram(g: &[[Q; 4]; 4]) -> Result<[[Q; 4]; 4], String> {
    let mut a = g.clone();
    let mut b = std::array::from_fn(|i| std::array::from_fn(|j| Q::from(i32::from(i == j))));
    for i in 0..4 {
        let j = (i..4)
            .find(|&j| a[j][i] != 0)
            .ok_or("singular external Gram matrix")?;
        a.swap(i, j);
        b.swap(i, j);
        let z = a[i][i].clone();
        for k in 0..4 {
            a[i][k] /= &z;
            b[i][k] /= &z;
        }
        for j in 0..4 {
            if i == j {
                continue;
            }
            let v = a[j][i].clone();
            for k in 0..4 {
                let aa = a[i][k].clone() * &v;
                let bb = b[i][k].clone() * &v;
                a[j][k] -= aa;
                b[j][k] -= bb;
            }
        }
    }
    Ok(b)
}

pub(super) fn mu95(chart: &Chart, rules: &BTreeMap<Outer, Real>) -> Result<Real, String> {
    use algebra::*;
    let inv = inverse_gram(&chart.gram)?;
    let mut mu = atom(0, 1);
    for i in 0..4 {
        for j in 0..4 {
            let pair = product(&chart.longitudinal[i], &chart.longitudinal[j], [1, 1]);
            add_into(&mut mu, &pair, &(-inv[i][j].clone() / 4));
        }
    }
    let mut out = Real::new();
    for (k, q) in mu {
        let n: Outer = std::array::from_fn(|i| 1 - k[i]);
        let coeff = Frac::new(vec![-q.clone(), q * 2], poly::one());
        if unit(n) {
            for (&t, w) in rules
                .get(&n)
                .ok_or_else(|| format!("missing outer rule for mu11 {n:?}"))?
            {
                add_real(&mut out, t, &coeff.product(w));
            }
        } else {
            add_real(&mut out, n, &coeff);
        }
    }
    out.retain(|_, c| !c.is_zero());
    Ok(out)
}
