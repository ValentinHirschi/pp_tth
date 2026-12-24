//! Tests of the two-loop and one-loop poles with `digits`.
use oneloop_live::amplitude::Fault;
use oneloop_live::ask;
use oneloop_live::digits::*;
use oneloop_live::json::Json;
use oneloop_live::kinematics::Channel::{self, Gg, Qqbar};
use oneloop_live::num::{Real, Wide, C};
use oneloop_live::point::Number;
use oneloop_live::scalars::Cut;

const LINE: &str = "NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1";
fn n(s: &str) -> Number { Number::parse(s).unwrap() }
fn line(ch: Channel, c: Contribution, digits: u32) -> Request { Request::new(ch, c, Given::Line(LINE.into()), n("173.3"), n("125"), n("30625"), 5, 0, digits) }
fn far(a: &C<Wide>, b: &C<Wide>) -> f64 { (a.re - b.re).to_f64().hypot((a.im - b.im).to_f64()) }
fn amplitude<'a>(x: &'a Answer, name: &str) -> &'a Amplitude { x.amplitudes.iter().find(|a| a.name == name).unwrap() }
fn sum<'a>(x: &'a Answer, name: &str) -> &'a Sum { x.sums.iter().find(|a| a.name == name).unwrap() }

/// Mistakes that every evaluation contains. None may pass as an answer with 20 digits.
fn caught(ch: Channel, c: Contribution, cut: Cut, fault: Fault) {
    let mut r = line(ch, c, 20);
    (r.cut, r.fault) = (cut, fault);
    match evaluate(&r) {
        Err(e) => println!("{ch:?} {} {cut:?} {fault:?}: refused, {e}", c.name()),
        Ok(x) => { println!("{ch:?} {} {cut:?} {fault:?}: {} digits, {}", c.name(), x.reached, x.limited_by); assert!(!x.is_reached(), "passed"); }
    }
}
#[test]
fn planted_cut_of_zeta3() { caught(Gg, Contribution::GluonPoles, Cut::Zeta3, Fault::None); }
#[test]
fn planted_cut_of_the_cusp() { caught(Gg, Contribution::GluonPoles, Cut::Cusp, Fault::None); }
#[test]
fn planted_cut_of_gamma1() { caught(Gg, Contribution::GluonPoles, Cut::Gamma1, Fault::None); }
#[test]
fn planted_cut_of_eta() { caught(Gg, Contribution::GluonPoles, Cut::Eta, Fault::None); }
#[test]
fn planted_cuts_in_the_light_poles() { for c in [Cut::Gamma1, Cut::Pi, Cut::Dipole] { caught(Qqbar, Contribution::LightPoles, c, Fault::None); } }

/// The sign of the three-parton term cannot be seen in the sum over helicities. It must be seen in single ones, and is refused.
#[test]
fn wrong_sign_of_the_three_parton_term() {
    let r = line(Gg, Contribution::GluonPoles, 20);
    match evaluate(&Request { fault: Fault::ThreeParton, summed: true, ..r.clone() }) {
        Err(e) => { println!("refused: {e}"); assert!(e.to_string().contains("soft_matrix_gamma1") || e.to_string().contains("differ"), "{e}"); }
        Ok(x) => panic!("answered with {} digits", x.reached),
    }
}

/// The sums of an answer again from its single amplitudes, with whole numbers for the colour: 3 <T^a T^b, ...> of the README bases.
fn sums_again(ch: Channel, a: &Answer) {
    let g: [[i64; 3]; 3] = if ch == Gg { [[16, -2, 12], [-2, 16, 12], [12, 12, 72]] } else { [[6, 0, 0], [0, 27, 0], [0, 0, 0]] };
    let born = &a.amplitudes[0].value[0];
    let mut seen = 0;
    for s in &a.sums {
        let Some(x) = a.amplitudes.iter().find(|x| x.name == s.name) else { continue };
        let factor = if s.name == "born" { 1 } else { 2 };
        for (o, x) in x.value.iter().enumerate().take(s.value.len()) {
            if s.zero[o] { continue; }
            let mut sum = Wide::ZERO;
            for (b, x) in born.iter().zip(x) { for i in 0..b.len() { for j in 0..x.len() { sum += (b[i].re * x[j].re + b[i].im * x[j].im) * Wide::from_i64(factor * g[i][j]); } } }
            let d = (sum / Wide::from_i64(3) - s.value[o].re).to_f64().abs();
            assert!(d <= s.error[o], "{ch:?} {} {o}: {d:.1e} against {:.1e}", s.name, s.error[o]);
            seen += 1;
        }
    }
    assert!(seen > 1);
}

/// Exchange of the gluons for the whole answer: beams, helicities and ordered colours change places.
#[test]
fn exchange_of_the_gluons() {
    let f: Vec<&str> = LINE.split(' ').collect();
    // t13 and t23, t14 and t24; the orientation changes its sign, and the frame turns by 180 degrees about the top direction in the
    // plane, so only what does not depend on phases is compared: sums and single interferences.
    let other = [f[0], f[1], f[4], f[5], f[2], f[3], "-1"].join(" ");
    for c in [Contribution::GluonPoles, Contribution::LightPoles, Contribution::BornAndPoles] {
        let a = evaluate(&line(Gg, c, 25)).unwrap();
        let b = evaluate(&Request { event: Given::Line(other.clone()), ..line(Gg, c, 25) }).unwrap();
        assert!(a.is_reached() && b.is_reached());
        let swap = |s: &str| match s { "born_charges_13" => "born_charges_23".into(), "born_charges_14" => "born_charges_24".into(), "born_charges_23" => "born_charges_13".into(), "born_charges_24" => "born_charges_14".into(), s => s.to_string() };
        sums_again(Gg, &a);
        for x in &a.sums {
            let y = sum(&b, &swap(&x.name));
            for o in 0..x.value.len() {
                assert!(far(&x.value[o], &y.value[o]) <= x.error[o] + y.error[o], "{} {o}", x.name);
                for h in 0..16 { let g = h & 3 | (h & 4) << 1 | (h & 8) >> 1; let d = far(&x.helicity[o][h], &y.helicity[o][g]); assert!(d <= x.helicity_error[o][h] + y.helicity_error[o][g], "{} {o} {h}: {d:.1e}", x.name); }
            }
        }
    }
}

/// The poles at one scale from those at another, with the running of the coupling alone, between two complete calls. mu'^2 = 4 mu^2.
/// Here for the coefficient of 1/e^4 and 1/e^3, where the one-loop amplitude is not needed; lower ones are tested in every call.
#[test]
fn second_scale_between_calls() {
    let a = evaluate(&line(Gg, Contribution::GluonPoles, 25)).unwrap();
    let b = evaluate(&Request { mu_squared: n("122500"), ..line(Gg, Contribution::GluonPoles, 25) }).unwrap();
    let (x, y) = (sum(&a, "two_loop_poles"), sum(&b, "two_loop_poles"));
    assert!(far(&x.value[0], &y.value[0]) <= x.error[0] + y.error[0]);
    // d/d ln mu^2: e^2 l times the e^-4 term, minus 2 b0 l /e^2 X1 which starts at e^-3: 2 l p4 - b0 l M1[-2], with 2<B|M1[-2]> = -12 |B|^2.
    let l = <Wide as Real>::ln(Wide::from_i64(4));
    let d = y.value[1].re - x.value[1].re - Wide::from_i64(2) * l * x.value[0].re;
    assert!(d.to_f64().abs() <= 4.0 * (x.error[1] + y.error[1]), "{:.3e}", d.to_f64());
}

/// The part of the poles linear in n_l and the poles of the tree, between contributions; and born_and_poles against full_virtual.
#[test]
fn contributions_agree() {
    for ch in [Qqbar, Gg] {
        let p = evaluate(&line(ch, Contribution::BornAndPoles, 25)).unwrap();
        sums_again(ch, &p);
        let v = evaluate(&Request { last_order: 2, ..line(ch, Contribution::FullVirtual, 25) }).unwrap();
        let q = evaluate(&Request { last_order: 2, ..line(ch, Contribution::LightQuark, 25) }).unwrap();
        let (r, b) = (amplitude(&v, "renormalized"), amplitude(&v, "bare"));
        let (i, u) = (amplitude(&p, "infrared_poles"), amplitude(&p, "ultraviolet_counterterm"));
        for h in 0..16 { for k in 0..r.value[0][h].len() {
            for o in 0..2 { assert!(far(&r.value[o][h][k], &i.value[o][h][k]) <= r.error[o][h][k] + i.error[o][h][k], "{ch:?} pole {o}"); }
            for o in 0..5 {
                let d = C { re: r.value[o][h][k].re - b.value[o][h][k].re, im: r.value[o][h][k].im - b.value[o][h][k].im };
                assert!(far(&d, &u.value[o][h][k]) <= r.error[o][h][k] + b.error[o][h][k] + u.error[o][h][k], "{ch:?} counterterm {o}");
                for name in ["light_bare", "light_renormalized"] {
                    let (x, y) = (amplitude(&v, name), amplitude(&q, name));
                    let five = C { re: x.value[o][h][k].re * Wide::from_i64(5), im: x.value[o][h][k].im * Wide::from_i64(5) };
                    assert!(far(&five, &y.value[o][h][k]) <= 5.0 * x.error[o][h][k] + y.error[o][h][k], "{ch:?} {name} {o}");
                }
            }
        } }
        // Colour conservation in the tree.
        let c = |s: &str| sum(&p, &format!("born_charges_{s}")).value[0].re.to_f64() / p.sums[0].value[0].re.to_f64();
        let beam = if ch == Gg { 3.0 } else { 4.0 / 3.0 };
        assert!((c("12") + c("13") + c("14") + beam).abs() < 1e-13 && (c("13") + c("23") + c("34") + 4.0 / 3.0).abs() < 1e-13);
    }
}

/// What is refused, by name.
#[test]
fn requests() {
    let base = |c: &str, ch: &str, more: &str| format!("{{\"contribution\":\"{c}\",\"channel\":\"{ch}\",\"top_mass\":\"1733/10\",\"higgs_mass\":125,\"mu_squared\":\"30625\",\"n_light\":5,\"digits\":20{more},\"points\":[\"{LINE}\"]}}");
    for c in Contribution::ALL { assert!(ask::read(&base(c.name(), "gg", ""), None, false).is_ok()); }
    for (c, more, reason) in [("full_gluon_poles", ",\"tree_poles_only\":true", "tree_poles_only"), ("full_gluon_poles", ",\"native_cdr\":true", "native_cdr"), ("two_loop_light_poles", ",\"anchor\":[]", "anchor"), ("born_and_poles", ",\"last_epsilon_power\":1", "last_epsilon_power"), ("two_loop", "", "full_gluon_poles")] {
        let e = ask::read(&base(c, "gg", more), None, false).unwrap_err();
        assert!(e.contains(reason), "{e}");
    }
    let (out, code) = ask::run(&base("full_gluon_poles", "qqbar", ""), None, false, |_, _, _| ()).unwrap();
    assert!(code == ask::REFUSED && out[0].get("reason").and_then(Json::text).unwrap().contains("requires channel gg"));
}
