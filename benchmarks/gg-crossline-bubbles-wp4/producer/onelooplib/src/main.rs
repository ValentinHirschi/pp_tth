//! Read integral requests (JSON), return every Cartesian tensor component (and mu^2-weighted ones) of
//! int d^Dq (mu^2)^k q^{n0}_0 q^{n1}_1 q^{n2}_2 q^{n3}_3 / prod_i [(q+V_i)^2 - m_i^2 - mu^2]
//! in NinjaRS/OneLOop normalisation, Laurent [finite, 1/eps, 1/eps^2], by reducing one-hot
//! MuTensorNumerator lanes with the fast engine and oneloopmaster's native binary64 masters.
use ninjars::fast::tensor_layout::{monomials, mu_block_offset, ncoeff_mu};
use ninjars::fast::{C64, FastAmplitude, FastInput, FastOptions, FastResult, FastStatus, MuTensorNumerator, RMom};
use ninjars_symbolica::OneLoopNativeMasters;
use serde_json::{Value, json};
use std::time::Instant;

fn f(v: &Value) -> f64 {
    v.as_f64().expect("number")
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).expect("read requests");
    let req: Value = serde_json::from_str(&text).expect("json");
    let t_setup = Instant::now();
    let mut masters = OneLoopNativeMasters::new().expect("masters");
    let setup = t_setup.elapsed().as_secs_f64();
    let mut out = Vec::new();
    for item in req["integrals"].as_array().unwrap() {
        let shifts: Vec<RMom> = item["shifts"].as_array().unwrap().iter()
            .map(|s| { let a = s.as_array().unwrap(); [f(&a[0]), f(&a[1]), f(&a[2]), f(&a[3])] }).collect();
        let n = shifts.len();
        let m2: Vec<C64> = item["m2"].as_array().unwrap().iter()
            .map(|z| { let a = z.as_array().unwrap(); C64 { re: f(&a[0]), im: f(&a[1]) } }).collect();
        let rank = item["rank"].as_u64().unwrap() as usize;
        let mu_powers = item["mu_powers"].as_u64().unwrap_or(0) as usize;
        let mu2 = f(&item["mu2"]);
        let total = rank + 2 * mu_powers; // mu^2 block k carries monomials up to `rank`
        let ncoeff = ncoeff_mu(total, mu_powers);
        // one lane per (block k, monomial of rank total - 2k)
        let mut labels = Vec::new();
        for k in 0..=mu_powers {
            for (j, mono) in monomials(total - 2 * k).into_iter().enumerate() {
                labels.push((k, mono, mu_block_offset(total, k) + j));
            }
        }
        let lanes = labels.len();
        let mut coeffs = vec![C64::ZERO; lanes * ncoeff];
        for (lane, (_, _, slot)) in labels.iter().enumerate() {
            coeffs[lane * ncoeff + slot] = C64 { re: 1.0, im: 0.0 };
        }
        let mut numerator = MuTensorNumerator::new(total, mu_powers, lanes).expect("numerator");
        numerator.set_coefficients(lanes, &coeffs).expect("coefficients");
        let shifts_l: Vec<RMom> = (0..lanes).flat_map(|_| shifts.iter().copied()).collect();
        let m2_l: Vec<C64> = (0..lanes).flat_map(|_| m2.iter().copied()).collect();
        let scales = vec![mu2; lanes];
        let input = FastInput { lanes, shifts: &shifts_l, masses_squared: &m2_l, scales_squared: &scales, s_matrix: None };
        let mut results = vec![FastResult::default(); lanes];
        let mut statuses = vec![FastStatus::NotEvaluated; lanes];
        let t0 = Instant::now();
        let mut amp = FastAmplitude::new(n, total, FastOptions::default()).expect("engine");
        amp.evaluate(&input, &mut numerator, &mut masters, &mut results, &mut statuses).expect("evaluate");
        let dt = t0.elapsed().as_secs_f64();
        let rows: Vec<Value> = labels.iter().enumerate().map(|(lane, (k, mono, _))| {
            let r = &results[lane];
            json!({"mu_power": k, "exponents": mono, "status": format!("{:?}", statuses[lane]),
                   "laurent": r.laurent.iter().map(|z| [z.re, z.im]).collect::<Vec<_>>(),
                   "rational": [r.rational.re, r.rational.im]})
        }).collect();
        out.push(json!({"id": item["id"], "n": n, "rank": total, "lanes": lanes, "seconds": dt, "components": rows}));
    }
    println!("{}", json!({"library": "ninjars", "masters_setup_seconds": setup, "integrals": out}));
}
