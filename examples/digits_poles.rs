//! digits_poles gg|qqbar DIGITS EVENTS.json...: the poles of `oneloop_live` with `digits` against the calls in double precision, per
//! helicity and summed. EVENTS: top_mass, higgs_mass, mu_squared, events; or the word anchor. Prints per quantity and order the largest difference over the
//! largest helicity, for the sum over the sum, and, where the older call states an error, the largest difference over that error.
//! Exit code 1 if a difference is above a stated error or, where none is stated, above 1e-12.
use oneloop_live::{digits::*, num::Real, point::Number};
use pp_tth::{amplitude::C64, calculator::LightQuarkCalculator, families::Channel, kinematics::PhaseSpacePoint, renormalization::born_and_poles, two_loop_ir::{GluonHardInput, full_gluon::full_gluon_poles_at_event, light_poles_for_flavours}};

struct Worst(Vec<(String, [f64; 3])>);
impl Worst {
    /// `old`: 16 helicities and their sum, `errors` in the same order.
    fn see(&mut self, x: &Answer, name: &str, order: i32, old: &[C64], errors: Option<&[f64]>) {
        let s = x.sums.iter().find(|s| s.name == name).expect(name);
        let o = (order - s.first) as usize;
        let of = |z: &oneloop_live::num::C<oneloop_live::num::Wide>| C64::new(z.re.to_f64(), if s.real { 0. } else { z.im.to_f64() });
        let size = |z: C64| z.re.hypot(z.im);
        let new: Vec<C64> = s.helicity[o].iter().map(of).chain([of(&s.value[o])]).collect();
        let top = old[..16].iter().map(|z| size(*z)).fold(0., f64::max);
        let d: Vec<f64> = new.iter().zip(old).map(|(a, b)| size(*a - *b)).collect();
        let r = [d[..16].iter().copied().fold(0., f64::max) / top, d[16] / size(old[16]), errors.map_or(-1., |e| d.iter().zip(e).filter(|(d, _)| **d > 0.).map(|(d, e)| d / e).fold(0., f64::max))];
        let key = format!("{name} e^{order}");
        let i = self.0.iter().position(|w| w.0 == key).unwrap_or_else(|| { self.0.push((key, [0., 0., -1.])); self.0.len() - 1 });
        for k in 0..3 { if !(r[k] <= self.0[i].1[k]) { self.0[i].1[k] = r[k]; } }
    }
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (channel, ch) = if args[0] == "gg" { (Channel::Gg, oneloop_live::kinematics::Channel::Gg) } else { (Channel::Qqbar, oneloop_live::kinematics::Channel::Qqbar) };
    let digits: u32 = args[1].parse().map_err(|_| "digits")?;
    let light = LightQuarkCalculator::new()?;
    let (mut w, mut planted) = (Worst(vec![]), Worst(vec![]));
    let mut count = 0;
    for file in &args[2..] {
        let j: serde_json::Value = if file == "anchor" {
            let p = pp_tth::calculator::published_anchor()?;
            serde_json::json!({"top_mass": p.top_mass(), "higgs_mass": p.higgs_mass(), "mu_squared": p.top_mass() * p.top_mass(), "events": [p.momenta()]})
        } else { serde_json::from_str(&std::fs::read_to_string(file).map_err(|e| e.to_string())?).map_err(|e| e.to_string())? };
        let f = |k: &str| j[k].as_f64().ok_or(format!("{k} is missing"));
        let (mt, mh, mu2) = (f("top_mass")?, f("higgs_mass")?, f("mu_squared")?);
        let events: Vec<[[f64; 4]; 5]> = serde_json::from_value(j["events"].clone()).map_err(|e| e.to_string())?;
        for e in events {
            count += 1;
            let ask = |c: Contribution| -> Result<Answer, String> {
                let given = Given::Momenta(Box::new(e.map(|v| v.map(Number::double))));
                let mut r = Request::new(ch, c, given, Number::double(mt), Number::double(mh), Number::double(mu2), 5, 0, digits);
                if c == Contribution::LightQuark { r.last_order = 2; }
                let x = evaluate(&r).map_err(|e| e.to_string())?;
                if x.is_reached() { Ok(x) } else { Err(format!("event {count}: {} digits, limited by {}", x.reached, x.limited_by)) }
            };
            let sum = |v: Vec<C64>| -> Vec<C64> { let s = v.iter().fold(C64::new(0., 0.), |s, z| s + *z); v.into_iter().chain([s]).collect() };
            let x = ask(Contribution::BornAndPoles)?;
            // The event after the rule, as doubles.
            let p = PhaseSpacePoint::new(x.event.momenta.map(|v| v.map(|c| c.to_f64())), mt, mh).map_err(|e| e.to_string())?;
            let old = born_and_poles(channel, &p, mu2, 5)?;
            for k in 0..2 { w.see(&x, "infrared_poles", k - 2, &sum(old.helicities.iter().map(|h| h.interference.ir_poles[k as usize]).collect()), None); }
            for k in 1..5 { w.see(&x, "ultraviolet_counterterm", k - 2, &sum(old.helicities.iter().map(|h| h.interference.uv_counterterm[k as usize]).collect()), None); }
            for (k, n) in ["12", "13", "14", "23", "24", "34"].iter().enumerate() { w.see(&x, &format!("born_charges_{n}"), 0, &sum(old.helicities.iter().map(|h| C64::new(h.interference.colour_correlated_born[k], 0.)).collect()), None); }
            w.see(&x, "born", 0, &sum(old.helicities.iter().map(|h| C64::new(h.interference.born, 0.)).collect()), None);
            let x = ask(Contribution::LightQuark)?;
            let (bare, ren): (Vec<[C64; 5]>, Vec<[C64; 5]>) = if channel == Channel::Gg {
                let y = light.evaluate_gg(&p, mu2, 5)?;
                y.light_quark_loop.helicities.iter().map(|h| (h.bare_interference, h.renormalized_interference)).unzip()
            } else {
                let y = light.evaluate(&p, mu2, 5)?;
                let z = |a: [f64; 5], b: [f64; 5]| -> [C64; 5] { std::array::from_fn(|k| C64::new(a[k], b[k])) };
                y.light_quark_loop.helicities.iter().map(|h| (z(h.bare_interference, h.imaginary_interference), z(h.renormalized_interference, h.imaginary_interference))).unzip()
            };
            let first = if channel == Channel::Gg { [2, 1] } else { [1, 2] };
            for k in first[0]..5 { w.see(&x, "light_bare", k as i32 - 2, &sum(bare.iter().map(|h| h[k]).collect()), None); }
            for k in first[1]..5 { w.see(&x, "light_renormalized", k as i32 - 2, &sum(ren.iter().map(|h| h[k]).collect()), None); }
            // The gluon channel needs the finite one-loop amplitude for its last light pole.
            let hard = if channel == Channel::Gg {
                let (_, m) = pp_tth::live::one_loop(channel, p.momenta(), mt, mh, mu2, 5, 0)?;
                // Its own Born squares: the two trees differ by more than the 2.8e-14 allowed there for the small helicities of some events.
                let born = pp_tth::amplitude::GgBorn::from_point(&p)?;
                let rows = std::array::from_fn(|i| { let h = &m.helicities[i]; let z = &h.interference[2].value[2]; (h.helicities, born.helicities[i].colour_sum, C64::new(z.re, z.im)) });
                Some(GluonHardInput::from_five_flavour_finite(&p, mu2, rows)?)
            } else { None };
            let old = light_poles_for_flavours(channel, &p, mu2, 5, hard.as_ref())?;
            let x = ask(Contribution::LightPoles)?;
            for k in 1..3 { w.see(&x, "light_poles", k - 4, &sum(old.helicities.iter().map(|h| h.interference.higher_poles[k as usize]).collect()), None); }
            w.see(&x, "light_poles", -1, &sum(old.helicities.iter().map(|h| h.interference.single.unwrap()).collect()), None);
            if channel == Channel::Gg {
                w.see(&x, "light_poles_without_pure_one_loop", -1, &sum(old.helicities.iter().map(|h| h.interference.single_without_gluon_hard).collect()), None);
                let old = full_gluon_poles_at_event(&p, mu2, None, None, false)?;
                let x = ask(Contribution::GluonPoles)?;
                let of = |f: &dyn Fn(&pp_tth::two_loop_ir::full_gluon::FullGluonInterference) -> C64| sum(old.helicities.iter().map(|h| f(&h.interference)).collect());
                let c = old.computed_one_loop.as_ref().ok_or("no errors")?;
                let errors = |e: &pp_tth::two_loop_ir::full_gluon::PoleErrors| -> Vec<f64> { e.by_helicity.iter().chain([&e.spin_sum]).map(|e| e.abs_error + e.input_error).collect() };
                w.see(&x, "two_loop_poles", -4, &of(&|h| h.fourth), None);
                w.see(&x, "two_loop_poles", -3, &of(&|h| h.third), None);
                w.see(&x, "two_loop_poles", -2, &of(&|h| h.double.unwrap()), Some(&errors(&c.double)));
                w.see(&x, "two_loop_poles", -1, &of(&|h| h.single.unwrap()), Some(&errors(&c.hv_single)));
                // The older result with the sign of its three-parton term turned: must miss in single helicities, cannot in the sum.
                let turned: Vec<C64> = old.helicities.iter().map(|h| h.interference.single.unwrap() - h.three_parton_single_interference * 2.).collect();
                planted.see(&x, "two_loop_poles", -1, &sum(turned), Some(&errors(&c.hv_single)));
                w.see(&x, "two_loop_poles_of_the_tree", -2, &of(&|h| h.double_without_finite_one_loop), None);
                w.see(&x, "two_loop_poles_of_the_tree", -1, &of(&|h| h.single_without_one_loop), None);
            }
        }
    }
    println!("{count} events, {}", args[0]);
    let mut bad = false;
    for (name, [h, s, e]) in &w.0 {
        println!("{name:44} helicities {h:.1e}  sum {s:.1e}{}", if *e >= 0. { format!("  over stated error {e:.2}") } else { String::new() });
        bad |= !(if *e >= 0. { *e <= 1. } else { h.max(*s) <= 1e-12 });
    }
    for (_, [h, s, e]) in &planted.0 {
        println!("planted: three-parton term with the wrong sign, e^-1: helicities {h:.1e}  sum {s:.1e}  over stated error {e:.1e}");
        bad |= !(*h > 1e-6 && *e > 1.);
    }
    if bad { std::process::exit(1); }
    Ok(())
}
