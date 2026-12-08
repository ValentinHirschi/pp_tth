//! A polynomial deformation of the two native momenta keeps all eight denominators fixed on the cut.
//! Contracting the induced ordinary momentum-space IBPs retains all off-cut daughters.
mod direct;
pub(super) mod moments;
use super::{GeneratedRows, Integral, Zp, monomial, top};
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;

type Vector = [Q; 4];
type Matrix4 = [[Q; 4]; 4];
type Poly = BTreeMap<(i16, i16, i16, usize), Q>;
fn scalar(a: &Vector, b: &Vector) -> Q {
    a.iter().zip(b).map(|(x, y)| x.clone() * y).sum()
}
fn matvec(a: &Matrix4, b: &Vector) -> Vector {
    std::array::from_fn(|i| scalar(&a[i], b))
}
fn inverse(g: &Matrix4) -> Result<Matrix4, String> {
    let mut a: [[Q; 8]; 4] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if j < 4 {
                g[i][j].clone()
            } else {
                Q::from(usize::from(j - 4 == i))
            }
        })
    });
    for k in 0..4 {
        let i = (k..4)
            .find(|&i| a[i][k] != 0)
            .ok_or("noninvertible external Gram matrix")?;
        a.swap(i, k);
        let pivot = a[k][k].clone();
        for v in &mut a[k] {
            *v /= &pivot;
        }
        let row = a[k].clone();
        for (i, r) in a.iter_mut().enumerate() {
            if i != k {
                let c = r[k].clone();
                for (v, t) in r.iter_mut().zip(&row) {
                    *v -= c.clone() * t;
                }
            }
        }
    }
    Ok(std::array::from_fn(|i| {
        std::array::from_fn(|j| a[i][j + 4].clone())
    }))
}
pub(super) fn lagrange(xs: &[Q], ys: &[Q]) -> Vec<Q> {
    let n = xs.len();
    let mut p = vec![Q::from(0); n];
    for i in 0..n {
        let mut term = vec![ys[i].clone()];
        for j in 0..n {
            if i == j {
                continue;
            }
            let d = xs[i].clone() - &xs[j];
            let mut next = vec![Q::from(0); term.len() + 1];
            for (k, v) in term.iter().enumerate() {
                let f = v.clone() / &d;
                next[k] -= f.clone() * &xs[j];
                next[k + 1] += f;
            }
            term = next;
        }
        for (k, c) in term.into_iter().enumerate() {
            p[k] += c;
        }
    }
    p
}
struct Geometry {
    g: Matrix4,
    e: Matrix4,
    s: Q,
}
impl Geometry {
    fn new(chart: &[Rational; 6]) -> Result<Self, String> {
        let v = chart
            .iter()
            .map(|v| v.to_string().parse::<Q>().map_err(|e| e.to_string()))
            .collect::<Result<Vec<_>, _>>()?;
        Self::from_exact(v.try_into().map_err(|_| "six chart coordinates required")?)
    }
    fn from_exact([h, s, t13, t14, t23, t24]: [Q; 6]) -> Result<Self, String> {
        let mut g: Matrix4 = std::array::from_fn(|_| std::array::from_fn(|_| Q::from(0)));
        for (i, j, x) in [
            (0, 1, s.clone()),
            (0, 2, Q::from(1) - &t13),
            (0, 3, Q::from(1) - &t14),
            (1, 2, Q::from(1) - &t23),
            (1, 3, Q::from(1) - &t24),
            (2, 3, h + 2 - &s - &t13 - &t14 - &t23 - &t24),
            (2, 2, Q::from(2)),
            (3, 3, Q::from(2)),
        ] {
            g[i][j] = x / 2;
            g[j][i] = g[i][j].clone();
        }
        Ok(Self {
            e: inverse(&g)?,
            g,
            s,
        })
    }
    fn v(&self, z: &Q) -> Vector {
        [
            self.s.clone() / 2 - z,
            z.clone(),
            Q::from(0),
            self.g[0][3].clone() + &self.g[1][3],
        ]
    }
    fn quartic(&self) -> [Q; 5] {
        let v = self.v(&Q::from(0));
        let w = [Q::from(-1), Q::from(1), Q::from(0), Q::from(0)];
        let ew = matvec(&self.e, &w);
        let a = scalar(&v, &matvec(&self.e, &v));
        let b: Q = scalar(&v, &ew) * 2;
        let c = scalar(&w, &ew);
        let half_s: Q = self.s.clone() / 2;
        [
            Q::from(0),
            a.clone() * &half_s,
            b.clone() * &half_s - a,
            c.clone() * half_s - b,
            -c,
        ]
    }
    /// At fixed kinematics these twelve coefficients depend affinely on x,y and polynomially on z.
    fn velocity(&self, x: &Q, y: &Q, z: &Q) -> Result<[Q; 12], String> {
        let half_s: Q = self.s.clone() / 2;
        let one_half = Q::from((1, 2));
        let v = self.v(z);
        let vprime = [Q::from(-1), Q::from(1), Q::from(0), Q::from(0)];
        let ev = matvec(&self.e, &v);
        let ev_prime = matvec(&self.e, &vprime);
        let t = scalar(&v, &ev);
        let tprime: Q = scalar(&vprime, &ev) * 2;
        let beam: Q = z.clone() * (half_s.clone() - z);
        let q = beam.clone() * &t;
        let qprime: Q = (half_s - z.clone() * 2) * &t + beam.clone() * &tprime;
        if q == 0 {
            return Err("exceptional quartic velocity sample".into());
        }
        let u = [Q::from(0), z.clone(), x.clone(), y.clone()];
        let eu = matvec(&self.e, &u);
        // In the exterior two-plane transverse to p1,p2 the stationary u equals v/2.
        let centre: [Q; 2] = std::array::from_fn(|j| {
            let i = j + 2;
            v[i].clone() / 2
                + z.clone() / &self.s * &self.g[0][i]
                + (z.clone() / &self.s - &one_half) * &self.g[1][i]
        });
        let delta = [x.clone() - &centre[0], y.clone() - &centre[1]];
        let h: [[Q; 2]; 2] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                t.clone() * &self.e[i + 2][j + 2] - ev[i + 2].clone() * &ev[j + 2]
            })
        });
        let dh: [[Q; 2]; 2] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                tprime.clone() * &self.e[i + 2][j + 2]
                    - ev_prime[i + 2].clone() * &ev[j + 2]
                    - ev[i + 2].clone() * &ev_prime[j + 2]
            })
        });
        let det = h[0][0].clone() * &h[1][1] - h[0][1].clone() * &h[1][0];
        if det == 0 {
            return Err("singular centred Hessian".into());
        }
        let change: [Q; 2] =
            std::array::from_fn(|i| dh[i][0].clone() * &delta[0] + dh[i][1].clone() * &delta[1]);
        let inv_change = [
            (h[1][1].clone() * &change[0] - h[0][1].clone() * &change[1]) / &det,
            (h[0][0].clone() * &change[1] - h[1][0].clone() * &change[0]) / &det,
        ];
        let dxy: [Q; 2] = std::array::from_fn(|j| {
            let i = j + 2;
            let centre_prime = (self.g[0][i].clone() + &self.g[1][i]) / &self.s;
            q.clone() * centre_prime + (qprime.clone() * &delta[j] - q.clone() * &inv_change[j]) / 2
        });
        let du = [Q::from(0), q.clone(), dxy[0].clone(), dxy[1].clone()];
        let dv = vprime.map(|w| w * q.clone());
        // W=k_perp·l_perp, V=l_perp². The transverse determinant scales by Q'.
        let w = -scalar(&u, &ev);
        let dw = -scalar(&du, &ev) - scalar(&eu, &dv);
        let log_v = q.clone() * &tprime / &t;
        let a: Q = (qprime.clone() - &log_v) / 2;
        let b: Q = (w * qprime / 2i32 - dw) / &t;
        let d: Q = log_v / 2;
        let k_external = matvec(
            &self.e,
            &std::array::from_fn(|i| du[i].clone() - a.clone() * &u[i] - b.clone() * &v[i]),
        );
        let l_external = matvec(
            &self.e,
            &std::array::from_fn(|i| dv[i].clone() - d.clone() * &v[i]),
        );
        // Ordinal order is contraction momentum first and differentiated loop second.
        Ok([
            a,
            Q::from(0),
            b,
            d,
            k_external[0].clone(),
            l_external[0].clone(),
            k_external[1].clone(),
            l_external[1].clone(),
            k_external[2].clone(),
            l_external[2].clone(),
            k_external[3].clone(),
            l_external[3].clone(),
        ])
    }
    fn polynomials(&self) -> Result<Poly, String> {
        self.polynomial_velocity(4, |x, y, z| self.velocity(x, y, z))
    }
    fn polynomial_velocity(
        &self,
        degree: usize,
        velocity: impl Fn(&Q, &Q, &Q) -> Result<[Q; 12], String>,
    ) -> Result<Poly, String> {
        let mut xs = vec![];
        let mut values = vec![];
        let zero = Q::from(0);
        let one = Q::from(1);
        for i in 1..=14 {
            let z = Q::from(-i);
            let Ok(c) = velocity(&zero, &zero, &z) else {
                continue;
            };
            let x = velocity(&one, &zero, &z)?;
            let y = velocity(&zero, &one, &z)?;
            values.push([
                c.clone(),
                std::array::from_fn(|i| x[i].clone() - &c[i]),
                std::array::from_fn(|i| y[i].clone() - &c[i]),
            ]);
            xs.push(z);
            if xs.len() == degree + 1 {
                break;
            }
        }
        if xs.len() != degree + 1 {
            return Err("no regular velocity interpolation stencil".into());
        }
        let mut p = Poly::new();
        for (j, (a, b)) in [(0, 0), (1, 0), (0, 1)].into_iter().enumerate() {
            for vector in 0..12 {
                let ys: Vec<_> = values.iter().map(|v| v[j][vector].clone()).collect();
                for (k, q) in lagrange(&xs, &ys).into_iter().enumerate() {
                    if q != 0 {
                        if i32::from(a) + i32::from(b) + k as i32 > degree as i32 {
                            return Err(format!(
                                "velocity polynomial exceeded total degree {degree}"
                            ));
                        }
                        p.insert((a, b, k as i16, vector), q);
                    }
                }
            }
        }
        for (x, y, z) in [
            (Q::from((1, 3)), Q::from((-2, 5)), Q::from((1, 7))),
            (Q::from((-3, 7)), Q::from((8, 3)), Q::from((-17, 11))),
            (Q::from(2), Q::from(-3), Q::from(-17)),
        ] {
            let expected = velocity(&x, &y, &z)?;
            let mut actual: [Q; 12] = std::array::from_fn(|_| Q::from(0));
            for (&(a, b, c, i), value) in &p {
                let mut term = value.clone();
                for _ in 0..a {
                    term *= &x;
                }
                for _ in 0..b {
                    term *= &y;
                }
                for _ in 0..c {
                    term *= &z;
                }
                actual[i] += term;
            }
            if actual != expected {
                return Err(
                    "velocity polynomial failed a fresh exact loop-coordinate comparison".into(),
                );
            }
        }
        Ok(p)
    }
}
type Row = BTreeMap<Integral, Zp>;
fn add(f: &Zp64, row: &mut Row, key: Integral, value: Zp) {
    f.add_assign(row.entry(key).or_insert_with(|| f.zero()), &value);
}
fn compact(f: &Zp64, row: &mut Row) {
    row.retain(|_, v| !f.is_zero(v));
}
fn packet(f: &Zp64, row: &Row) -> Vec<(Integral, u64)> {
    row.iter()
        .map(|(key, a)| (*key, f.from_element(a)))
        .collect()
}

/// Direct divergence in eleven independent off-cut scalar products. The proper terms contribute
/// here, and the comparison takes place before either side is integrated.
fn check_divergence(
    f: &Zp64,
    coords: &[Zp],
    chords: &[super::Chord],
    weights: &[((i16, i16, i16, usize), Zp)],
    n: i16,
    raw: &Row,
) -> Result<usize, String> {
    let point: [Zp; 7] = coords
        .try_into()
        .map_err(|_| "seven exact residues required")?;
    let external = crate::two_loop_nf::pentagon::external_gram(f, point);
    let field_int = |v: i16| {
        if v < 0 {
            f.neg(&f.to_element(v.unsigned_abs().into()))
        } else {
            f.to_element(v as u64)
        }
    };
    let mut trials = 0;
    for draw in 0..12u64 {
        let mut g = [[f.zero(); 6]; 6];
        for i in 0..4 {
            for j in 0..4 {
                g[i + 2][j + 2] = external[i][j];
            }
        }
        let mut number = 0u64;
        for i in 0..2 {
            for j in i..6 {
                number += 1;
                let value = 13
                    + number * 17
                    + (draw + 1) * number.pow(2)
                    + (draw + 2).pow(2) * (number + 2).pow(3);
                g[i][j] = f.to_element(value);
                g[j][i] = g[i][j];
            }
        }
        let mut values = [f.zero(); 11];
        let mut derivative = [[f.zero(); 11]; 12];
        for (line, (mass, chord)) in chords.iter().enumerate() {
            let projection: [Zp; 6] = std::array::from_fn(|j| {
                let mut v = f.zero();
                for (a, &coef) in chord.iter().enumerate() {
                    f.add_mul_assign(&mut v, &field_int(coef), &g[a][j]);
                }
                v
            });
            for (i, &a) in chord.iter().enumerate() {
                f.add_mul_assign(&mut values[line], &field_int(a), &projection[i]);
            }
            if mass == "top" {
                f.sub_assign(&mut values[line], &f.one());
            }
            for dir in 0..6 {
                for k in 0..2 {
                    derivative[2 * dir + k][line] =
                        f.mul(&field_int(2 * chord[k]), &projection[dir]);
                }
            }
        }
        for (j, (k, p)) in [(0, 4usize), (0, 5), (1, 3)].into_iter().enumerate() {
            values[8 + j] = g[k][p];
            for dir in 0..6 {
                derivative[2 * dir + k][8 + j] = g[dir][p];
            }
        }
        if values.iter().any(|v| f.is_zero(v)) {
            continue;
        }
        for row in &mut derivative {
            for (c, v) in row.iter_mut().zip(values) {
                *c = f.div(c, &v);
            }
        }
        let integrand = |powers: &Integral| {
            let mut result = f.one();
            for (&i, v) in powers.iter().zip(values) {
                let a = f.pow(&v, i.unsigned_abs().into());
                if i > 0 {
                    result = f.div(&result, &a);
                } else {
                    result = f.mul(&result, &a);
                }
            }
            result
        };
        let mut direct = f.zero();
        for &((x, y, z, op), coefficient) in weights {
            let seed = monomial(x, y, z + n);
            let mut logarithm = if op == 0 || op == 3 {
                coords[0]
            } else {
                f.zero()
            };
            for (&i, v) in seed.iter().zip(derivative[op]) {
                f.sub_mul_assign(&mut logarithm, &field_int(i), &v);
            }
            f.add_mul_assign(
                &mut direct,
                &f.mul(&integrand(&seed), &coefficient),
                &logarithm,
            );
        }
        let mut native = f.zero();
        for (key, c) in raw {
            f.add_mul_assign(&mut native, c, &integrand(key));
        }
        if direct != native {
            return Err(format!(
                "direct off-cut divergence disagrees for z^{n}Q at draw {draw}: {} versus {}",
                f.from_element(&direct),
                f.from_element(&native)
            ));
        }
        trials += 1;
        if trials == 3 {
            break;
        }
    }
    if trials != 3 {
        return Err("insufficient regular independent off-cut loop samples".into());
    }
    Ok(trials)
}

pub(super) fn external_matrix(chart: [Q; 6]) -> Result<[[Q; 4]; 4], String> {
    Ok(Geometry::from_exact(chart)?.g)
}

pub(super) fn exact(chart: [Q; 6], chords: &[super::Chord]) -> Result<Value, String> {
    direct::document(&Geometry::from_exact(chart)?, chords)
}

pub(super) fn certificate(
    templates: &GeneratedRows<11>,
    f: &Zp64,
    coords: &[Zp],
    chart: &[Rational; 6],
    chords: &[super::Chord],
) -> Result<Value, String> {
    let start = Instant::now();
    let g = Geometry::new(chart)?;
    let quartic = g.quartic();
    let velocity = g.polynomials()?;
    let exact_rows = direct::rows(&g, chords, &velocity)?;
    let geometry_seconds = start.elapsed().as_secs_f64();
    let q = quartic
        .iter()
        .map(|v| super::image(f, &Rational::from(v.clone())))
        .collect::<Result<Vec<_>, _>>()?;
    let coefficients: Vec<_> = velocity
        .iter()
        .map(|(&k, v)| Ok((k, super::image(f, &Rational::from(v.clone()))?)))
        .collect::<Result<_, String>>()?;
    let mut known: BTreeMap<Integral, Row> = BTreeMap::new();
    let alpha1 = f.div(&f.sub(&coords[0], &f.to_element(4)), &f.to_element(2));
    let mut reports = vec![];
    for n in 0..=3i16 {
        let mut row = Row::new();
        for &((a, b, c, op), weight) in &coefficients {
            let seed = monomial(a, b, c + n);
            for (key, v) in templates.row(f, coords, seed, &[(op, 1)])? {
                add(f, &mut row, key, f.mul(&weight, &v));
            }
        }
        compact(f, &mut row);
        let mut exact_image = Row::new();
        for (&integral, coef) in &exact_rows[n as usize] {
            let a = super::image(f, &Rational::from(coef[0].clone()))?;
            let b = super::image(f, &Rational::from(coef[1].clone()))?;
            add(
                f,
                &mut exact_image,
                integral,
                f.add(&a, &f.mul(&coords[0], &b)),
            );
        }
        compact(f, &mut exact_image);
        if row != exact_image {
            return Err(format!(
                "ordinary RustRed and exact uncut momentum derivatives differ at n={n}"
            ));
        }
        let exact_terms = exact_image.len();
        let direct_checks = check_divergence(f, coords, chords, &coefficients, n, &row)?;
        let actual_top: Row = row
            .iter()
            .filter(|(k, _)| top(k))
            .map(|(a, b)| (*a, *b))
            .collect();
        let mut expected = Row::new();
        for (j, coeff) in q.iter().enumerate() {
            if j == 0 && n == 0 {
                continue;
            }
            let v = f.add(
                &f.to_element(n as u64),
                &f.mul(&alpha1, &f.to_element(j as u64)),
            );
            add(
                f,
                &mut expected,
                monomial(0, 0, n + j as i16 - 1),
                f.mul(coeff, &v),
            );
        }
        compact(f, &mut expected);
        if actual_top != expected {
            return Err(format!(
                "uncut ordinary numerator failed for z^{n}Q: expected {:?}, obtained {:?}",
                packet(f, &expected),
                packet(f, &actual_top)
            ));
        }
        let target = monomial(0, 0, n + 3);
        let pivot = row
            .remove(&target)
            .ok_or("vanishing quartic reduction pivot")?;
        let inv = f.neg(&f.inv(&pivot));
        let mut reduced = Row::new();
        let proper_count = row.keys().filter(|k| !top(k)).count();
        for (key, c) in row {
            let coeff = f.mul(&c, &inv);
            if let Some(previous) = known.get(&key) {
                for (&t, &v) in previous {
                    add(f, &mut reduced, t, f.mul(&coeff, &v));
                }
            } else {
                add(f, &mut reduced, key, coeff);
            }
        }
        compact(f, &mut reduced);
        if reduced
            .keys()
            .any(|v| top(v) && !super::basis().contains(v))
            || proper_count == 0
        {
            return Err(
                "the uncut row did not reduce to the three moments plus true daughter terms".into(),
            );
        }
        reports.push(json!({"power":n+3,"ordinary_seed_operators":coefficients.len(),"raw_top_terms":packet(f,&actual_top),"direct_off_cut_divergence_checks":direct_checks,"exact_independent_terms_checked":exact_terms,"raw_proper_terms":proper_count,"top_terms":packet(f,&reduced).into_iter().filter(|(v,_)|top(v)).collect::<Vec<_>>(),"proper_daughters":packet(f,&reduced).into_iter().filter(|(v,_)|!top(v)).collect::<Vec<_>>()}));
        known.insert(target, reduced);
    }
    Ok(
        json!({"polynomial_vector_field":velocity.iter().map(|(&(x,y,z,op),q)|json!({"isp_powers":[x,y,z],"operator":op,"coefficient":q.to_string()})).collect::<Vec<_>>(),"quartic_low_to_high":quartic.map(|q|q.to_string()),"exact_velocity_holdouts":3,"geometry_seconds":geometry_seconds,"total_seconds":start.elapsed().as_secs_f64(),"reductions":reports}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn polynomial_loop_flow_holds_all_eight_native_quadrics_fixed_on_the_cut() -> Result<(), String>
    {
        let h = Geometry::from_exact(
            [
                "12/23",
                "778/21",
                "-376063/14448",
                "-159/25",
                "-103/16",
                "-134237/8925",
            ]
            .map(|s| s.parse().unwrap()),
        )?;
        let polys = h.polynomials()?;
        assert!(polys.len() > 12);
        let (x, y, z) = (Q::from((3, 7)), Q::from((-7, 11)), Q::from((17, 13)));
        let u = [Q::from(0), z.clone(), x.clone(), y.clone()];
        let v = h.v(&z);
        let flow = h.velocity(&x, &y, &z)?;
        let chords: [[i32; 6]; 8] = [
            [0, 1, -1, -1, 0, 0],
            [0, 1, 0, 0, 0, 0],
            [1, -1, 0, 0, 0, 0],
            [1, -1, 0, 1, 0, 0],
            [1, 0, -1, 0, 0, 0],
            [1, 0, 0, 0, 0, 0],
            [0, 1, -1, -1, 0, 1],
            [0, 1, 0, 0, -1, 0],
        ];
        let gram: [[Q; 6]; 6] = std::array::from_fn(|i| {
            std::array::from_fn(|j| match (i, j) {
                (0, 0) | (1, 1) | (0, 1) | (1, 0) => Q::from(0),
                (0, j) => u[j - 2].clone(),
                (1, j) => v[j - 2].clone(),
                (i, 0) => u[i - 2].clone(),
                (i, 1) => v[i - 2].clone(),
                (i, j) => h.g[i - 2][j - 2].clone(),
            })
        });
        for m in chords {
            let mut drho = Q::from(0);
            for i in 0..6 {
                let du: Q = flow[2 * i].clone() * m[0] + flow[2 * i + 1].clone() * m[1];
                for j in 0..6 {
                    drho += du.clone() * m[j] * &gram[i][j];
                }
            }
            assert_eq!(drho, 0);
        }
        let dz: Q = (0..6).map(|i| flow[2 * i + 1].clone() * &gram[i][3]).sum();
        let target = h.quartic().iter().rev().fold(Q::from(0), |t, c| t * &z + c);
        assert_eq!(dz, target);
        Ok(())
    }
}
