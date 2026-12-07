//! The Abelian closed-quark two-loop polarization and a longitudinal Ward projection.
use super::massless::{Polynomial, plus, times, variable};
use super::{Laporta, MasslessKite, Powers, Row, Sector, VARS, Zp, image};
use rustred::algebra::reconstruct::{
    Interpolator, Lift, RationalFunction, probe_points, reconstruction_primes,
};
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;

const NAMES: [&str; 8] = [
    "transverse_P",
    "transverse_S_over_s",
    "Ward_vertex_P",
    "Ward_vertex_S_over_s",
    "Ward_one_self_P",
    "Ward_one_self_S_over_s",
    "Ward_sum_P",
    "Ward_sum_S_over_s",
];
fn scale(f: &Zp64, p: &Polynomial, v: Zp) -> Polynomial {
    plus(f, &Polynomial::new(), p, v)
}
fn powers(f: &Zp64, base: Powers, numerator: &Polynomial) -> Row {
    let mut result = Row::new();
    for (monomial, &c) in numerator {
        let k = std::array::from_fn(|i| base[i] - monomial[i]);
        f.add_assign(result.entry(k).or_insert_with(|| f.zero()), &c);
    }
    result
}
/// Direct Dirac-trace polynomials. No reduced scalar coefficient enters here.
fn traces(f: &Zp64, d: Zp, s: Zp) -> Result<[Row; 4], String> {
    let num = |n| f.to_element(n);
    let one = f.one();
    let neg = f.neg(&one);
    let half = f.inv(&num(2));
    let a = variable(f, 0, 1);
    let b = variable(f, 1, 1);
    let c = variable(f, 2, 1);
    let e = variable(f, 3, 1);
    let g = variable(f, 4, 1);
    let constant = Polynomial::from([([0; 5], s)]);
    let pair = |x: &Polynomial, y: &Polynomial, z: &Polynomial| {
        scale(f, &plus(f, &plus(f, x, y, one), z, neg), half)
    };
    let kl = pair(&a, &c, &g);
    let big_kl = pair(&b, &e, &g);
    let k_bigk = pair(&a, &b, &constant);
    let l_bigl = pair(&c, &e, &constant);
    let k_bigl = plus(f, &pair(&b, &c, &g), &constant, f.neg(&half));
    let l_bigk = plus(f, &pair(&a, &e, &g), &constant, f.neg(&half));
    let kp = pair(&a, &constant, &b);
    let dm2 = f.sub(&d, &num(2));
    let dm4 = f.sub(&d, &num(4));
    let dm8 = f.sub(&d, &num(8));
    let vv = plus(f, &times(f, &kl, &big_kl), &times(f, &k_bigk, &l_bigl), one);
    let v = scale(
        f,
        &plus(
            f,
            &scale(f, &vv, f.neg(&dm4)),
            &times(f, &k_bigl, &l_bigk),
            dm8,
        ),
        f.mul(&num(4), &dm2),
    );
    let t = scale(
        f,
        &plus(
            f,
            &scale(f, &times(f, &kl, &k_bigk), num(2)),
            &times(f, &a, &l_bigk),
            neg,
        ),
        f.mul(&num(4), &f.mul(&dm2, &dm2)),
    );
    let base = [1; 5];
    let selfbase = [2, 1, 1, 0, 1];
    let den = f.mul(&f.sub(&d, &one), &s);
    if f.is_zero(&den) {
        return Err("singular transverse projector".into());
    }
    let transverse = scale(
        f,
        &plus(f, &powers(f, base, &v), &powers(f, selfbase, &t), num(2)),
        f.neg(&f.inv(&den)),
    );

    let mut z = times(f, &times(f, &a, &c), &big_kl);
    z = plus(f, &z, &times(f, &times(f, &a, &e), &l_bigk), neg);
    z = plus(f, &z, &times(f, &times(f, &b, &c), &k_bigl), neg);
    z = plus(f, &z, &times(f, &times(f, &b, &e), &kl), one);
    let a_mb = plus(f, &a, &b, neg);
    let t = plus(
        f,
        &times(f, &times(f, &a, &a_mb), &l_bigk),
        &times(f, &times(f, &b, &kp), &kl),
        f.neg(&num(2)),
    );
    // Divide the longitudinal numerator by s² so every row has basis P,S/s.
    let long_scale = f.div(&f.mul(&num(4), &f.neg(&dm2)), &f.mul(&s, &s));
    let ward_v = scale(f, &powers(f, base, &z), long_scale);
    let ward_t = scale(f, &powers(f, selfbase, &t), long_scale);
    let total = plus(f, &ward_v, &ward_t, num(2));
    Ok([transverse, ward_v, ward_t, total])
}
fn combine(f: &Zp64, s: Zp, targets: &[Powers], rows: &[[u64; 2]], trace: &[Row; 4]) -> [u64; 8] {
    let mut result = [f.zero(); 8];
    for (j, coef) in trace.iter().enumerate() {
        for (n, row) in targets.iter().zip(rows) {
            if let Some(c) = coef.get(n) {
                f.add_mul_assign(&mut result[2 * j], c, &f.to_element(row[0]));
                f.add_mul_assign(&mut result[2 * j + 1], c, &f.mul(&s, &f.to_element(row[1])));
            }
        }
    }
    result.map(|v| f.from_element(&v))
}
struct Native {
    laporta: Laporta<5>,
    map: MasslessKite,
    targets: Vec<Powers>,
    trace_count: usize,
}
impl Native {
    fn new() -> Result<Self, String> {
        let f = Zp64::new(1009);
        let mut targets = BTreeSet::new();
        let mut transverse = BTreeSet::new();
        for (d, s) in [(11, 19), (13, 23)] {
            let t = traces(&f, f.to_element(d), f.to_element(s))?;
            transverse.extend(t[0].keys().copied());
            for row in t {
                targets.extend(row.into_keys());
            }
        }
        let targets: Vec<_> = targets.into_iter().collect();
        let source = Sector::Kite { massive: false }.source(None);
        Ok(Self {
            laporta: Laporta::new(&source, &VARS, &targets)?,
            map: MasslessKite::new()?,
            targets,
            trace_count: transverse.len(),
        })
    }
    fn sample(&self, p: u64, d: u64, s: u64, fresh: bool) -> Result<[u64; 8], String> {
        let f = Zp64::new(p);
        let data = if fresh {
            let fixed = Laporta::fixed_point(
                &Sector::Kite { massive: false }
                    .source(Some((&Rational::from(d), &Rational::from(s)))),
                &self.targets,
                p,
            )?;
            fixed.residue_table(p, &[], true)?
        } else {
            self.laporta.residue_table(p, &[d, s], false)?
        };
        let master_map = data
            .masters
            .iter()
            .map(|&n| super::labelled_kite_master(n))
            .collect::<Result<Vec<_>, _>>()?;
        let rows: Vec<_> = data
            .values
            .iter()
            .map(|r| {
                let mut a = [f.zero(); 2];
                for (&c, m) in r.iter().zip(&master_map) {
                    for j in 0..2 {
                        f.add_mul_assign(&mut a[j], &f.to_element(c), &f.to_element(m[j]));
                    }
                }
                a.map(|v| f.from_element(&v))
            })
            .collect();
        let trace = traces(&f, f.to_element(d), f.to_element(s))?;
        let sum = combine(&f, f.to_element(s), &self.targets, &rows, &trace);
        if fresh {
            let independent = self.map.sample(p, d, s, &self.targets)?;
            if rows != independent {
                return Err(format!(
                    "independent signed rank reduction disagrees at target {:?}",
                    self.targets[rows
                        .iter()
                        .zip(&independent)
                        .position(|(a, b)| a != b)
                        .unwrap()]
                ));
            }
            if sum != combine(&f, f.to_element(s), &self.targets, &independent, &trace) {
                return Err("independent trace mismatch".into());
            }
        }
        Ok(sum)
    }
}
/// A separate source-level closed form is used only after the functions have been fitted.
fn analytic_control(f: &Zp64, d: Zp) -> Option<[u64; 8]> {
    let n = |i| f.to_element(i);
    let d2 = f.mul(&d, &d);
    let x = f.sub(&d, &n(4));
    let dm1 = f.sub(&d, &n(1));
    if f.is_zero(&x) || f.is_zero(&dm1) {
        return None;
    }
    let common = f.div(&f.mul(&n(2), &f.sub(&d, &n(2))), &dm1);
    let pn = f.add(&f.sub(&d2, &f.mul(&n(7), &d)), &n(16));
    let sn = f.add(&f.sub(&d2, &f.mul(&n(4), &d)), &n(8));
    let a = f.neg(&f.div(&f.mul(&common, &pn), &x));
    let b = f.div(
        &f.mul(&f.mul(&common, &n(4)), &f.mul(&f.sub(&d, &n(3)), &sn)),
        &f.mul(&x, &x),
    );
    let w = f.div(&f.mul(&n(4), &f.sub(&n(2), &d)), &n(3));
    Some(
        [
            a,
            b,
            f.zero(),
            w,
            f.zero(),
            f.neg(&f.div(&w, &n(2))),
            f.zero(),
            f.zero(),
        ]
        .map(|v| f.from_element(&v)),
    )
}
/// Fit rational functions of dimension with independent virtualities shared among the component samples.
pub fn reconstruct(physical: &[(String, Rational)]) -> Result<Value, String> {
    if physical.len() < 2 {
        return Err("at least two physical virtualities are required".into());
    }
    let start = Instant::now();
    let native = Native::new()?;
    let setup_seconds = start.elapsed().as_secs_f64();
    let mut lifts = vec![Lift::carrying(); 8];
    let primes = reconstruction_primes(9);
    let mut train = vec![];
    let mut singular = 0usize;
    for (i, &p) in primes[..6].iter().enumerate() {
        let f = Zp64::new(p);
        let mut interps = vec![Interpolator::new(3); 8];
        let mut accepted = 0;
        let ds = probe_points(0x634b66 + i as u64, p, 64);
        let ss = probe_points(0x150ccf + i as u64, p, 64);
        for (d, s) in ds.into_iter().zip(ss) {
            let values = match native.sample(p, d, s, false) {
                Ok(x) => x,
                Err(e) => {
                    singular += 1;
                    if accepted == 0 && singular > 8 {
                        return Err(e);
                    }
                    continue;
                }
            };
            accepted += 1;
            for (poly, v) in interps.iter_mut().zip(values) {
                poly.feed(&f, &f.to_element(d), &f.to_element(v));
            }
            if interps.iter().all(Interpolator::done) {
                break;
            }
        }
        for (l, poly) in lifts.iter_mut().zip(interps) {
            let (n, d) = poly
                .rational(&f)
                .ok_or("univariate degree survey exhausted")?;
            l.add(&f, &n, &d);
        }
        train.push(json!({"prime":p,"accepted_d_and_s_samples":accepted}));
        if lifts.iter().all(|l| l.result().is_some()) {
            break;
        }
    }
    let functions: Vec<RationalFunction> = lifts
        .into_iter()
        .map(|l| l.result().cloned().ok_or("CRT budget exhausted"))
        .collect::<Result<_, _>>()?;
    let mut hold = vec![];
    for &p in &primes[7..] {
        let f = Zp64::new(p);
        for (event, sq) in physical {
            let s = f.from_element(&image(&f, sq)?);
            for dx in ["7/2", "23/5", "11"] {
                let dq = Rational::from(dx.parse::<rug::Rational>().map_err(|e| e.to_string())?);
                let d = f.from_element(&image(&f, &dq)?);
                let image = native.sample(p, d, s, true)?;
                let evaluation: Vec<_> = functions
                    .iter()
                    .map(|r| {
                        r.evaluate(&f, &f.to_element(d))
                            .map(|v| f.from_element(&v))
                            .ok_or("singular fitted control")
                    })
                    .collect::<Result<_, _>>()?;
                let analytic =
                    analytic_control(&f, f.to_element(d)).ok_or("singular analytic control")?;
                if image.as_slice() != evaluation || image != analytic {
                    return Err(format!(
                        "held-out Abelian trace mismatch d={d}, s={s}, computed={image:?}, fitted={evaluation:?}, analytic={analytic:?}"
                    ));
                }
                hold.push(json!({"prime":p,"d":dx,"d_residue":d,"event":event,"s":sq.to_string(),"s_residue":s,"eight_components":image,"full_IBP_row_reselection":true,"all_signed_integrals_checked":native.targets.len()}));
            }
        }
    }
    let functions:Vec<_>=functions.iter().zip(NAMES).map(|(v,label)|json!({"name":label,"numerator_low_degree_first":v.numerator.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator_low_degree_first":v.denominator.iter().map(ToString::to_string).collect::<Vec<_>>()})).collect();
    Ok(
        json!({"schema":"pp-tth-two-loop-abelian-trace-v1","basis":["P=I(1,1,1,1,0)","S/s=I(1,0,0,1,1)/s"],"variable":"d","ward_normalization":"p_mu p_nu numerator divided by s^2, with two identical self-energy insertions","transverse_normalization":"-(V+2T)/((d-1)s)","unique_transverse_targets":native.trace_count,"target_union":native.targets,"primary_laporta":native.laporta.stats,"primary_native_masters":native.laporta.masters,"setup_seconds":setup_seconds,"training":train,"singular_training_probes":singular,"verification":hold,"functions":functions,"total_seconds":start.elapsed().as_secs_f64()}),
    )
}
