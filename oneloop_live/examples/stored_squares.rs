//! stored_squares AMPLITUDES.json EXPECTED.json PREFIX [CHANNEL]: compares with the stored amplitudes through e^2 and with the stored
//! squares of the one-loop amplitude (one_loop_squared/fixtures), n_l = 5 and 0. Every line: largest difference relative to the size, and
//! divided by the sum of both errors. Exit code 1 if a square lies outside the errors.
use oneloop_live::{ask, digits::*, json::Json};
fn read(f: &str) -> Json { Json::parse(&std::fs::read_to_string(f).unwrap()).unwrap() }
fn z(j: &Json) -> (f64, f64) { let l = j.list().unwrap(); (l[0].number().unwrap(), l[1].number().unwrap()) }
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (amp, exp) = (read(&a[0]), read(&a[1]));
    let k = amp.get("kinematics").unwrap();
    let text = |j: &Json| { let mut s = String::new(); j.write(&mut s); s };
    let mut bad = false;
    for ch in ["qqbar", "gg"] {
        if a.get(3).is_some_and(|c| c != ch) { continue; }
        let request = |what: &str, last: i32, nl: i32| format!("{{\"channel\":\"{ch}\",\"contribution\":\"{what}\",\"digits\":20,\"n_light\":{nl},\"last_epsilon_power\":{last},\"top_mass\":{},\"higgs_mass\":{},\"mu_squared\":{},\"points\":[{}]}}", text(k.get("top_mass").unwrap()), text(k.get("higgs_mass").unwrap()), text(k.get("mu_squared").unwrap()), text(k.get("momenta").unwrap()));
        let run = |s: String| { let r = ask::read(&s, None, false).unwrap(); evaluate(&r[0]).unwrap() };
        let x = run(request("full_virtual", 2, 5));
        println!("{ch}: amplitudes, {} digits reached, worst relation {:.1e}", x.reached, x.diagnostics.relations.iter().map(|r| r.miss).fold(0.0, f64::max));
        let c = amp.get("channels").unwrap().get(ch).unwrap();
        for q in ["bare", "renormalized", "light_bare", "light_renormalized"] {
            let y = x.amplitudes.iter().find(|y| y.name == q).unwrap();
            for o in 0..5 {
                let (mut worst, mut top, mut ratio) = (0f64, 0f64, 0f64);
                for h in c.get("helicities").and_then(Json::list).unwrap() {
                    let s: Vec<f64> = h.get("helicities").unwrap().list().unwrap().iter().map(|v| v.number().unwrap()).collect();
                    let i = s.iter().fold(0usize, |i, v| i << 1 | (*v > 0.0) as usize);
                    for (n, v) in h.get(q).unwrap().list().unwrap()[o].list().unwrap().iter().enumerate() {
                        let ((re, im), w) = (z(v), &y.value[o][i][n]);
                        let d = (w.re.to_f64() - re).hypot(w.im.to_f64() - im);
                        let e: f64 = ["colour_master_abs_error", "colour_projection_roundoff_estimate", "colour_numerator_roundoff_sensitivity"].iter().map(|k| h.get(k).unwrap().list().unwrap()[o].list().unwrap()[n].number().unwrap()).sum();
                        worst = worst.max(d); top = top.max(re.hypot(im)); ratio = ratio.max(d / (e + y.error[o][i][n] + y.input[o][i][n]));
                    }
                }
                println!("  {q:20} e^{:<2} diff/size {:.1e}{}", o as i32 - 2, if top > 0.0 { worst / top } else { worst }, if q.starts_with('l') { String::new() } else { format!("  diff/errors {ratio:.2}") });
            }
        }
        for nl in [5i32, 0] {
            let x = run(request("one_loop_squared", 0, nl));
            for q in ["bare", "renormalized"] {
                let s = x.sums.iter().find(|s| s.name == q).unwrap();
                for o in 0..5usize {
                    let (mut v, mut e) = (0f64, 0f64);
                    for k in 0..3 { let p = z(exp.get(&format!("{}/{ch}/{q}/nl{k}/{}", a[2], o as i32 - 4)).unwrap()); v += p.0 * (nl as f64).powi(k); e += p.1 * (nl as f64).powi(k); }
                    let w = s.value[o].re.to_f64();
                    let r = (w - v).abs() / (e + s.error[o] + s.input[o] + 1e-15 * v.abs());
                    println!("  square n_l={nl} {q:13} e^{:<2} {w:.12e} stored {v:.12e} +- {e:.1e}: diff/size {:.1e}, diff/errors {r:.2}", o as i32 - 4, ((w - v) / v).abs());
                    if !(r <= 1.0) { bad = true; }
                }
            }
        }
    }
    if bad { println!("OUTSIDE THE ERRORS"); std::process::exit(1); }
}
