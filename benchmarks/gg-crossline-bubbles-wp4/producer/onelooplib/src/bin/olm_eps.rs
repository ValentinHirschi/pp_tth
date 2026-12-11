//! oneloopmaster A0/B0 Laurent coefficients including the O(eps) one (tag 1), at 256 bits and in binary64.
//! Input: a file of rows "p2 m0sq m1sq mu2" (decimal text). Output: one JSON object per row.
//! OneLOop normalisation: the integral is r_Gamma^-1-normalised, coefficients ordered by tag.
use oneloop::{A0, B0};
use serde_json::json;
use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::float::{Complex, Float};
use symbolica::domains::float::Scalar;

fn main() {
    std::thread::Builder::new().stack_size(256 * 1024 * 1024).spawn(run).unwrap().join().unwrap();
}

fn run() {
    let path = std::env::args().nth(1).expect("rows file");
    let bits = 256u32;
    let args = ["olm_p2", "olm_m0", "olm_m1", "olm_mu2"].map(|s| symbolica::symbol!(s).to_atom());
    let mut labels = Vec::new();
    let mut calls = Vec::new();
    for tag in [-2i64, -1, 0, 1] {
        labels.push(format!("B0[{tag}]"));
        calls.push(B0().call((tag, &args[0], &args[1], &args[2], &args[3])));
    }
    for tag in [-1i64, 0, 1] {
        labels.push(format!("A0m0[{tag}]"));
        calls.push(A0().call((tag, &args[1], &args[3])));
        labels.push(format!("A0m1[{tag}]"));
        calls.push(A0().call((tag, &args[2], &args[3])));
    }
    let views: Vec<_> = calls.iter().map(|c| c.as_view()).collect();
    let exact = Atom::evaluator_multiple(&views, &args).direct_translation(true).build().expect("compile");
    let proto = Float::new(bits);
    let mut high = exact.clone().map_coeff_with_prec(
        &|z| Complex::new(proto.from_rational(&z.re), proto.from_rational(&z.im)), bits);
    let mut machine = exact.clone().map_coeff(&|z| Complex::new(z.re.to_f64(), z.im.to_f64()));
    for line in std::fs::read_to_string(path).unwrap().lines().filter(|l| !l.trim().is_empty()) {
        let fields: Vec<&str> = line.split_whitespace().collect();
        let t0 = std::time::Instant::now();
        let inputs: Vec<_> = fields.iter().map(|s| Complex::new(Float::parse(s, Some(bits)).unwrap(), Float::new(bits))).collect();
        let mut out = vec![Complex::new(Float::new(bits), Float::new(bits)); calls.len()];
        high.evaluate(&inputs, &mut out);
        let dt_high = t0.elapsed().as_secs_f64();
        let t1 = std::time::Instant::now();
        let inputs64: Vec<_> = fields.iter().map(|s| Complex::new(s.parse::<f64>().unwrap(), 0.0)).collect();
        let mut out64 = vec![Complex::new(0.0, 0.0); calls.len()];
        machine.evaluate(&inputs64, &mut out64);
        let dt64 = t1.elapsed().as_secs_f64();
        let values: serde_json::Map<_, _> = labels.iter().zip(out.iter().zip(out64.iter())).map(|(l, (h, m))| {
            (l.clone(), json!({"high": [h.re.to_string(), h.im.to_string()], "f64": [m.re, m.im]}))
        }).collect();
        println!("{}", json!({"row": fields, "bits": bits, "seconds_high": dt_high, "seconds_f64": dt64, "values": values}));
    }
}
