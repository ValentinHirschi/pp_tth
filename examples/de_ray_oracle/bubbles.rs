//! Independent two-point Feynman-parameter derivation in the exact ray field.
use super::*;
use pp_tth::families::Mass;
type RF = RationalPolynomial<IntegerRing, u16>;
pub(super) fn verify(
    f: &RationalPolynomialField<IntegerRing, u16>,
    x: &[RF; 7],
    v: &[RF; 5],
    eps: &RF,
    basis: &[ScalarSector],
    matrix: &BTreeMap<usize, RF>,
) -> Result<usize, String> {
    let tad = basis
        .iter()
        .position(|m| m.masses == [Mass::Top])
        .ok_or("missing massive tadpole")?;
    let mass = |m: &Mass| -> Result<RF, String> {
        match m {
            Mass::Zero => Ok(f.zero()),
            Mass::Top => Ok(f.one()),
            _ => Err("unknown internal mass in analytic two-point control".into()),
        }
    };
    let mut checked = 0;
    for (row, k) in basis.iter().enumerate() {
        if k.masses.len() > 2 {
            continue;
        }
        let mut want = BTreeMap::new();
        if k.masses.len() == 2 {
            let coefficients = k.intervals[0];
            let lin = |xs: &[RF], cs: &[i32]| {
                xs.iter().zip(cs).fold(f.zero(), |sum, (x, c)| {
                    f.add(&sum, &f.mul(x, &f.nth(i64::from(*c).into())))
                })
            };
            let s = lin(x, &coefficients);
            let ds = lin(v, &coefficients[2..]);
            if !f.is_zero(&ds) {
                // F(t)=s*t^2+b*t+c, alpha=-epsilon. Matching alpha*(t²-t) to
                // C*F + F^(1-alpha)*d_t[(u*t+w)*F^alpha] yields the formulas below.
                let m1 = mass(&k.masses[1])?;
                let c = mass(&k.masses[0])?;
                let b = f.sub(&f.sub(&m1, &c), &s);
                let two = f.nth(2.into());
                let b2 = f.mul(&b, &b);
                let sc = f.mul(&s, &c);
                let lambda = f.sub(&b2, &f.mul(&f.nth(4.into()), &sc));
                let norm = f.mul(&s, &lambda);
                if f.is_zero(&norm) {
                    return Err("singular active two-point master on ray".into());
                }
                let l = f.add(&f.mul(&two, &s), &b);
                let u = f.div(
                    &f.sub(&f.add(&b2, &f.mul(&s, &b)), &f.mul(&two, &sc)),
                    &norm,
                );
                let w = f.div(&f.mul(&c, &l), &norm);
                let cdiag = f.sub(&f.div(&f.mul(&f.mul(eps, &b), &l), &norm), &u);
                want.insert(row, f.mul(&ds, &cdiag));
                let mut edge = f.zero();
                if !f.is_zero(&m1) {
                    edge = f.div(&f.add(&u, &w), &m1)
                }
                if !f.is_zero(&c) {
                    edge = f.sub(&edge, &f.div(&w, &c))
                }
                let endpoint = f.mul(&f.mul(&ds, &f.sub(&f.one(), eps)), &edge);
                if !f.is_zero(&endpoint) {
                    want.insert(tad, endpoint);
                }
            }
        }
        for col in 0..basis.len() {
            let a = matrix
                .get(&(82 * row + col))
                .cloned()
                .unwrap_or_else(|| f.zero());
            let b = want.get(&col).cloned().unwrap_or_else(|| f.zero());
            if !f.is_zero(&f.sub(&a, &b)) {
                return Err(format!(
                    "independent two-point parameter derivative differs at row {row}, column {col}"
                ));
            }
        }
        checked += 1;
    }
    Ok(checked)
}
