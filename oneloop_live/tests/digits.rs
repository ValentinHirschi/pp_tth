//! Tests of the call with `digits`. Numbers are compared in 768 bits.
use oneloop_live::api::Refusal;
use oneloop_live::ask;
use oneloop_live::digits::*;
use oneloop_live::json::Json;
use oneloop_live::kinematics::Channel;
use oneloop_live::num::{Constants, Dd, Real, Wide, C, Q256};
use oneloop_live::fl::Fl;
use oneloop_live::point::{Number, Point};
use oneloop_live::scalars::Cut;

const LINE: &str = "NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1";
fn n(s: &str) -> Number { Number::parse(s).unwrap() }
fn request(channel: Channel, event: Given, digits: u32) -> Request { Request::new(channel, Contribution::FullVirtual, event, n("173.3"), n("125"), n("30625"), 5, 1, digits) }
fn line(channel: Channel, digits: u32) -> Request { request(channel, Given::Line(LINE.into()), digits) }
fn far(a: &C<Wide>, b: &C<Wide>) -> f64 { (a.re - b.re).to_f64().hypot((a.im - b.im).to_f64()) }

/// Every constant against a series, in every type.
#[test]
fn constants_against_series() {
    fn one<T: Real>() { let m = Constants::<T>::literal().miss(&Constants::series()); println!("{} bits: {m:.1e}", T::BITS); assert!(m < 0.5f64.powi(T::BITS as i32 - 6)); }
    one::<Dd>(); one::<Q256>(); one::<Fl<6>>(); one::<Fl<8>>(); one::<Wide>();
}

/// The setting: what cannot be given is refused, with the name of the shortest literal where that is the limit.
#[test]
fn limits() {
    assert!(check_digits(MOST).is_ok() && check_digits(0).is_err());
    assert!(check_digits(MOST + 1).unwrap_err().contains("512 bits"));
    assert!(check_digits(245).unwrap_err().contains("zeta(5)"));
}

/// A constant that is cut to double precision, one at a time, in all three evaluations where they share it.
/// None may pass as an answer with 20 digits, also not after two longer number types.
fn cuts(ch: Channel, last_order: i32, cuts: &[Cut]) {
    for cut in cuts {
        let mut r = line(ch, 20);
        (r.cut, r.last_order) = (*cut, last_order);
        match evaluate(&r) {
            Err(e) => println!("{ch:?} {cut:?}: refused, {e}"),
            Ok(x) => { println!("{ch:?} {cut:?}: {} digits, {}", x.reached, x.limited_by); assert!(!x.is_reached(), "{ch:?} {cut:?} passed"); }
        }
    }
}
#[test]
fn planted_cuts_of_constants() { cuts(Channel::Qqbar, 1, &[Cut::Pi, Cut::Zeta3, Cut::Scale, Cut::Measure]); }
#[test]
fn planted_cuts_of_factors() { cuts(Channel::Qqbar, 1, &[Cut::Counterterm, Cut::Dipole, Cut::Polarisation, Cut::Unit]); }
/// zeta(5) enters only with e^2.
#[test]
fn planted_cut_of_zeta5() { cuts(Channel::Qqbar, 2, &[Cut::Zeta5]); }
#[test]
fn planted_cut_of_pi_gg() { cuts(Channel::Gg, 1, &[Cut::Pi]); }
#[test]
fn planted_cut_of_a_gluon() { cuts(Channel::Gg, 1, &[Cut::Polarisation]); }

/// The same event in another frame, given by momenta: every sum agrees to the digits asked for. In g g the bare sum depends
/// on the gauge of the gluons and so on the frame.
#[test]
fn another_frame() {
    let p = Point::from_line(LINE, &n("173.3"), &n("125")).unwrap();
    // Boost with g = 5/4, v = 3/5 along x, then a rotation about x by 3/5, 4/5: exact in fractions.
    let q = |a: i64, b: i64| Wide::from_i64(a) / Wide::from_i64(b);
    let turned: [[Number; 4]; 5] = p.momenta.map(|v| {
        let (e, x) = (q(5, 4) * (v[0] + q(3, 5) * v[1]), q(5, 4) * (v[1] + q(3, 5) * v[0]));
        [e, x, q(4, 5) * v[2] - q(3, 5) * v[3], q(3, 5) * v[2] + q(4, 5) * v[3]].map(Number::exact)
    });
    for ch in [Channel::Qqbar, Channel::Gg] {
        let (a, b) = (evaluate(&line(ch, 30)).unwrap(), evaluate(&request(ch, Given::Momenta(Box::new(turned.clone())), 30)).unwrap());
        assert!(a.is_reached() && b.is_reached());
        for (x, y) in a.sums.iter().zip(&b.sums) {
            if ch == Channel::Gg && x.name == "bare" { continue; }
            for o in 0..x.value.len() { if !x.zero[o] { let d = far(&x.value[o], &y.value[o]); assert!(d <= x.error[o] + y.error[o], "{ch:?} {} {o}: {d:.1e}, stated {:.1e} {:.1e}", x.name, x.error[o], y.error[o]); } }
        }
        assert_eq!(a.line.split(' ').skip(1).map(|x| x.len() > 3).collect::<Vec<_>>(), b.line.split(' ').skip(1).map(|x| x.len() > 3).collect::<Vec<_>>());
    }
}

/// 40 digits and the same event cut to 17: two different events, each with its own correct answer.
#[test]
fn input_of_40_digits() {
    let p = Point::from_line(LINE, &n("173.3"), &n("125")).unwrap();
    let text = |d: usize| -> Box<[[Number; 4]; 5]> { Box::new(p.momenta.map(|v| v.map(|x| n(&oneloop_live::point::decimal(&x, d))))) };
    let run = |d: usize| evaluate(&request(Channel::Qqbar, Given::Momenta(text(d)), 30)).unwrap();
    let (exact, long, short) = (evaluate(&line(Channel::Qqbar, 30)).unwrap(), run(40), run(17));
    let i = exact.sums.iter().position(|s| s.name == "renormalized").unwrap();
    let (e, l, s) = (&exact.sums[i], &long.sums[i], &short.sums[i]);
    let (near, away) = (far(&e.value[2], &l.value[2]), far(&e.value[2], &s.value[2]));
    println!("40 digits: {near:.1e}, stated input {:.1e}; 17 digits: {away:.1e}, stated input {:.1e}, numerics {:.1e}", l.input[2], s.input[2], s.error[2]);
    assert!(long.is_reached() && short.is_reached());
    assert!(near <= e.error[2] + l.error[2] + l.input[2]);
    assert!(away > 100.0 * (e.error[2] + s.error[2]), "17 digits must give a different answer");
    assert!(away <= e.error[2] + s.error[2] + s.input[2], "and the stated input error must cover the difference");
}

/// A top almost exactly against the beam axis: |p| + pz loses its digits there if it is formed by adding.
#[test]
fn top_against_the_axis() {
    let shell = |m: f64, p: [&str; 3]| -> [Number; 4] {
        let v: Vec<Wide> = p.iter().map(|x| n(x).value).collect();
        let e = <Wide as Real>::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + Wide::from_f64_any(m) * Wide::from_f64_any(m));
        [e, v[0], v[1], v[2]].map(Number::exact)
    };
    for pt in ["0.02", "0.000001"] {
        let minus = |s: &str| format!("-{s}");
        let (t, b, h) = (shell(173.0, [pt, "0", "-180.25"]), shell(173.0, ["30.5", "-41.25", "77.125"]), [&format!("-{}", 30.5), "41.25", "103.125"]);
        // The Higgs boson takes the rest of the three-momentum.
        let hx = n(&minus(pt)).value - Wide::from_f64_any(30.5);
        let hv = [hx, n(h[1]).value, n(h[2]).value];
        let he = <Wide as Real>::sqrt(hv[0] * hv[0] + hv[1] * hv[1] + hv[2] * hv[2] + Wide::from_f64_any(125.0 * 125.0));
        let e = (t[0].value + b[0].value + he) * Wide::from_f64_any(0.5);
        let zero = Wide::ZERO;
        let p = [[e, zero, zero, e].map(Number::exact), [e, zero, zero, -e].map(Number::exact), t, b, [he, hv[0], hv[1], hv[2]].map(Number::exact)];
        for ch in [Channel::Qqbar, Channel::Gg] {
            let mut r = Request::new(ch, Contribution::FullVirtual, Given::Momenta(Box::new(p.clone())), n("173"), n("125"), n("29929"), 5, 0, 20);
            let a = evaluate(&r);
            let a = match a { Ok(a) => a, Err(e) => { println!("{ch:?} pT = {pt}: refused, {e}"); assert!(!matches!(e, Refusal::Input(_))); continue; } };
            println!("{ch:?} pT = {pt}: {} digits, born {:.17e}", a.reached, a.sums[0].value[0].re.to_f64());
            r.digits = 30;
            let b = evaluate(&r).unwrap();
            assert!(far(&a.sums[0].value[0], &b.sums[0].value[0]) <= a.sums[0].error[0] + b.sums[0].error[0]);
            assert!(a.is_reached());
        }
    }
}

/// Requests as text: what is refused, and what a refusal says.
#[test]
fn requests() {
    let base = |more: &str, point: &str| format!("{{\"contribution\":\"full_virtual\",\"channel\":\"qqbar\",\"top_mass\":\"1733/10\",\"higgs_mass\":125,\"mu_squared\":\"30625\",\"n_light\":5{more},\"points\":[{point}]}}");
    let l = format!("\"{LINE}\"");
    assert!(ask::is_mine(&base(",\"digits\":20", &l)) && !ask::is_mine(&base("", &l)));
    assert!(ask::read(&base(",\"digits\":20", &l), None, false).is_ok());
    assert!(ask::read(&base(",\"digits\":20", &format!("{{\"event_line\":{l}}}")), None, false).is_ok());
    for (more, point, reason) in [
        (",\"digits\":300", l.as_str(), "zeta(5)"), (",\"digits\":20,\"last_epsilon_power\":3", &l, "last_epsilon_power"), (",\"digits\":20,\"speed\":1", &l, "unknown entry"),
        (",\"digits\":20", "[[250.00000000000000000001,0,0,1],[1,0,0,1],[1,0,0,1],[1,0,0,1],[1,0,0,1]]", "string"), (",\"digits\":20", "[1,2]", "five momenta"), (",\"digits\":20", "[[\"a\",0,0,1],[1,0,0,1],[1,0,0,1],[1,0,0,1],[1,0,0,1]]", "not a decimal"),
    ] { let e = ask::read(&base(more, point), None, false).unwrap_err(); assert!(e.contains(reason), "{e}"); }
    let (out, code) = ask::run(&base(",\"digits\":20", &l.replace("36000000/3003289", "4/1")), None, false, |_, _, _| ()).unwrap();
    assert_eq!((code, out[0].get("status").and_then(Json::text)), (ask::REFUSED, Some("refused")));
}

/// The square of the one-loop amplitude is a polynomial of degree 2 in the number of light flavours. Its last coefficient, from
/// n_l = 0, 1, 2, is the square in the n_l^2 double virtual, which comes from another assembly. Both hold through e^0.
#[test]
fn squares_agree_between_contributions() {
    for ch in [Channel::Qqbar, Channel::Gg] {
        let run = |c: Contribution, nl: i64| { let mut r = line(ch, 20); (r.contribution, r.n_light, r.last_order, r.summed) = (c, nl, 0, true); let x = evaluate(&r).unwrap(); assert!(x.is_reached()); x };
        let s: Vec<Answer> = (0..3).map(|nl| run(Contribution::OneLoopSquared, nl)).collect();
        let l = run(Contribution::LightSquared, 0);
        for q in ["bare", "renormalized", "hard"] {
            let at = |x: &Answer, name: &str| x.sums.iter().position(|s| s.name == name).unwrap();
            let i = at(&s[0], q);
            let y = &l.sums[at(&l, &format!("one_loop_squared_{q}"))];
            for o in 0..5 {
                let v = |k: usize| s[k].sums[i].value[o].re;
                let last = (v(2) - v(1) - v(1) + v(0)).shl(-1).to_f64();
                let e = 0.5 * (s[2].sums[i].error[o] + 2.0 * s[1].sums[i].error[o] + s[0].sums[i].error[o]);
                // e^-4 and e^-3 have no light part of second order.
                let (want, f) = if o < 2 { (Wide::ZERO, 0.0) } else { (y.value[o - 2].re, y.error[o - 2]) };
                let d = ((v(2) - v(1) - v(1) + v(0)).shl(-1) - want).to_f64().abs();
                println!("{ch:?} {q} e^{}: {last:.12e}, difference {d:.1e}, stated {:.1e}", o as i32 - 4, e + f);
                assert!(d <= e + f);
            }
        }
        // The hard one-loop square through e^0 is the square of the finite part, and the sum is the sum of its pieces.
        for q in ["bare", "renormalized", "hard"] { let at = |p: &str| &l.sums.iter().find(|s| s.name == format!("{p}_{q}")).unwrap().value; for o in 0..3 { let d = (at("born_two_loop")[o].re + at("one_loop_squared")[o].re - at("double_virtual")[o].re).to_f64().abs(); assert!(d <= 1e-28 * at("double_virtual")[2].re.to_f64().abs().max(at("born_two_loop")[2].re.to_f64().abs())); } }
    }
}

/// The same event in GeV and in units of the top mass: masses and scale are not doubles, so none of them may pass through one.
/// Sums scale with the inverse square of the unit.
#[test]
fn another_unit() {
    let ask = |ch, m: [&str; 3]| evaluate(&Request::new(ch, Contribution::FullVirtual, Given::Line(LINE.into()), n(m[0]), n(m[1]), n(m[2]), 5, 1, 30)).unwrap();
    for ch in [Channel::Qqbar, Channel::Gg] {
        let (a, b) = (ask(ch, ["173.3", "124.9", "40000.01"]), ask(ch, ["1", "1249/1733", "4000001/3003289"]));
        assert!(a.is_reached() && b.is_reached());
        let unit = n("30032.89").value;
        for (x, y) in a.sums.iter().zip(&b.sums) { for o in 0..x.value.len() { if !x.zero[o] {
            let z = C { re: x.value[o].re * unit, im: x.value[o].im * unit };
            let (d, e) = (far(&z, &y.value[o]), x.error[o] * unit.to_f64() + y.error[o]);
            assert!(d <= e, "{ch:?} {} {o}: {d:.1e}, stated {e:.1e}", x.name);
        } } }
    }
}

/// The strings that are written: 30 digits against a longer number type, and the safety factor of the stated error.
#[test]
fn written_digits() {
    for ch in [Channel::Qqbar, Channel::Gg] {
        let long = evaluate(&line(ch, 70)).unwrap();
        // The sums again from the single amplitudes, with whole numbers for the colour: 3 <T^a T^b, ...> of the README bases.
        let g: [[i64; 3]; 3] = if ch == Channel::Gg { [[16, -2, 12], [-2, 16, 12], [12, 12, 72]] } else { [[6, 0, 0], [0, 27, 0], [0, 0, 0]] };
        for (k, o, f) in [(0, 0, 1), (2, 2, 2)] {
            let (a, b, s) = (&long.amplitudes[0].value[0], &long.amplitudes[k].value[o], &long.sums[k]);
            let mut sum = Wide::ZERO;
            for (x, y) in a.iter().zip(b) { for i in 0..x.len() { for j in 0..y.len() { sum += (x[i].re * y[j].re + x[i].im * y[j].im) * Wide::from_i64(f * g[i][j]); } } }
            assert!((sum / Wide::from_i64(3) - s.value[o].re).to_f64().abs() <= s.error[o], "{ch:?} {}", s.name);
        }
        for digits in [16, 30] {
            let name = if ch == Channel::Gg { "gg" } else { "qqbar" };
            let text = format!("{{\"contribution\":\"full_virtual\",\"channel\":\"{name}\",\"top_mass\":\"173.3\",\"higgs_mass\":\"125\",\"mu_squared\":\"30625\",\"n_light\":5,\"last_epsilon_power\":1,\"digits\":{digits},\"points\":[\"{LINE}\"]}}");
            let (out, code) = ask::run(&text, None, true, |_, _, _| ()).unwrap();
            assert_eq!(code, 0);
            let sums = out[0].get("digits").unwrap().get("sums").unwrap();
            let mut worst = 0f64;
            for s in &long.sums { for (o, x) in sums.get(&s.name).and_then(Json::list).unwrap().iter().enumerate() {
                if s.zero[o] { continue; }
                let read = |k: &str| x.get(k).and_then(Json::text).map_or(Wide::ZERO, Wide::parse);
                worst = worst.max(far(&C { re: read("value"), im: read("imaginary") }, &s.value[o]) / (read("error").to_f64() + s.error[o]));
            } }
            println!("{name} {digits}: largest difference over stated error {worst:.2}");
            // Two digits are written beyond the error; the error itself has a safety factor of ten.
            assert!(worst <= 0.2, "{name} {digits}: {worst}");
        }
    }
}

/// The factor 2/3 /(16 pi^2) of the n_l^2 part is common to all three evaluations: only the poles that must cancel see it.
#[test]
fn planted_cut_of_the_light_part() {
    for ch in [Channel::Qqbar, Channel::Gg] {
        let mut r = line(ch, 30);
        (r.contribution, r.n_light, r.last_order) = (Contribution::LightSquared, 0, 0);
        assert!(evaluate(&r).unwrap().is_reached());
        r.cut = Cut::Light;
        match evaluate(&r) { Err(e) => println!("{ch:?}: refused, {e}"), Ok(x) => { println!("{ch:?}: {} digits, {}", x.reached, x.limited_by); assert!(!x.is_reached(), "{ch:?} passed"); } }
    }
}
