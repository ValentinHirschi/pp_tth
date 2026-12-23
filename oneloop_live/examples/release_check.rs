//! Second half of tests/release_test.sh: is a result of `oneloop-live` right?
//! usage: release_check REQUEST RESULT EXPECTED [--spoil]
//! Compares with stored numbers of a 256-bit run, with the exact tree and with the known poles; every miss is
//! measured in stated errors. `--spoil` changes one number of the result first: then the check must fail.
//! Exit code 0: everything right, 1: something wrong.
use oneloop_live::{api::QUANTITIES, json::Json, kinematics::Channel, num::*};
mod theory;
use theory::*;

fn read(f: &str) -> Json { Json::parse(&std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{f}: {e}"))).unwrap_or_else(|e| panic!("{f}: {e}")) }
fn field<'a>(j: &'a Json, k: &str) -> &'a Json { j.get(k).unwrap_or_else(|| panic!("the field {k} is missing")) }
fn number(j: &Json, k: &str) -> f64 { field(j, k).number().unwrap_or_else(|| panic!("{k} is not a number")) }
fn numbers(j: &Json, k: &str) -> Vec<f64> { field(j, k).list().expect(k).iter().map(|x| x.number().expect(k)).collect() }
fn complex(j: &Json, k: &str) -> Vec<C<f64>> { field(j, k).list().expect(k).iter().map(|x| C::new(number(x, "re"), number(x, "im"))).collect() }

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (request, result, expected) = (read(&a[0]), read(&a[1]), read(&a[2]));
    let (x, y) = (&result.list().expect("list of events")[0], &expected.list().expect("list of events")[0]);
    let channel = if field(&request, "channel").text() == Some("gg") { Channel::Gg } else { Channel::Qqbar };
    let mut wrong = 0;
    let mut check = |what: String, miss: f64, error: f64| {
        let r = if miss == 0.0 { 0.0 } else { miss / error };
        let ok = r <= 1.0;
        println!("{:5} {what:46} miss / stated error {r:.1e}", if ok { "ok" } else { "WRONG" });
        if !ok { wrong += 1; }
    };
    if field(x, "status").text() != Some("ok") { println!("WRONG the event was refused: {}", field(x, "reason").text().unwrap_or("")); std::process::exit(1); }
    // All orders that were asked for.
    let last = number(&request, "last_epsilon_power") as i32;
    let orders: Vec<f64> = (-2..=last).map(f64::from).collect();
    check(format!("orders e^-2 to e^{last}"), if numbers(x, "epsilon_powers") == orders { 0.0 } else { f64::INFINITY }, 1.0);
    check("exact relations were tested".into(), if matches!(field(field(x, "diagnostics"), "relations_checked"), Json::Bool(true)) { 0.0 } else { f64::INFINITY }, 1.0);
    // The exact tree fixes the normalisation, the anomalous dimensions fix the poles.
    let points = field(&request, "points").list().unwrap();
    let p: [[f64; 4]; 5] = std::array::from_fn(|i| std::array::from_fn(|m| points[0].list().unwrap()[i].list().unwrap()[m].number().unwrap()));
    let t = theory(channel, &p, number(&request, "top_mass"), number(&request, "higgs_mass"), number(&request, "mu_squared"), number(&request, "n_light") as i64);
    let born = number(x, "born");
    check("tree".into(), (T::from_f64(born) - t.born.re).to_f64().abs(), number(x, "born_abs_error"));
    let mut values: Vec<(Vec<C<f64>>, Vec<f64>)> = QUANTITIES.iter().map(|q| (complex(x, &format!("{q}_interference")), numbers(x, &format!("{q}_interference_abs_error")))).collect();
    if a.iter().any(|a| a == "--spoil") { let e = values[2].1[2]; values[2].0[2].re += 10.0 * e; println!("spoiled: hard e^0 changed by ten stated errors, {:.1e} of its value", 10.0 * e / values[2].0[2].re.abs()); }
    for (name, q, o, want) in &t.rows { let (v, e) = (values[*q].0[*o], values[*q].1[*o]); check(name.to_string(), (C::new(T::from_f64(v.re), T::from_f64(v.im)) - *want).abs_f64(), e); }
    // Stored numbers of a run with 256 bits, with their own errors.
    check("stored tree".into(), (born - number(y, "born")).abs(), number(x, "born_abs_error") + number(y, "born_abs_error"));
    for (q, (v, e)) in QUANTITIES.iter().zip(&values) {
        let (w, f) = (complex(y, &format!("{q}_interference")), numbers(y, &format!("{q}_interference_abs_error")));
        check(format!("stored {q}: number of orders"), (w.len() as f64 - v.len() as f64).abs(), 0.5);
        for o in 0..w.len().min(v.len()) { check(format!("stored {q} e^{}", o as i32 - 2), (v[o] - w[o]).abs_f64(), e[o] + f[o]); }
    }
    println!("{}", if wrong == 0 { "all right" } else { "NOT right" });
    std::process::exit((wrong > 0) as i32);
}
