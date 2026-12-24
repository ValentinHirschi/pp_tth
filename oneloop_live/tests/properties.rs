//! Tests that need no outside numbers.
use oneloop_live::amplitude::*;
use oneloop_live::api::*;
use oneloop_live::kinematics::*;
use oneloop_live::num::*;
use oneloop_live::scalars::PATH_A;

/// An event in a general frame: tops with given momenta, Higgs recoiling, beams along a tilted axis after a boost.
fn event(mt: f64, mh: f64, general: bool) -> [[f64; 4]; 5] {
    let on = |m: f64, x: f64, y: f64, z: f64| [(m * m + x * x + y * y + z * z).sqrt(), x, y, z];
    let t = on(mt, 121.3, 51.9, 69.4);
    let b = on(mt, -60.6, 103.9, -31.2);
    let h = on(mh, -t[1] - b[1], -t[2] - b[2], -t[3] - b[3]);
    let e = 0.5 * (t[0] + b[0] + h[0]);
    let mut p = [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], t, b, h];
    if general {
        let (g, v) = (1.25f64, 0.6f64); // boost along x, then a rotation about x
        for q in p.iter_mut() { let (a, x) = (q[0], q[1]); q[0] = g * (a + v * x); q[1] = g * (x + v * a); let (y, z) = (q[2], q[3]); q[2] = 0.8 * y - 0.6 * z; q[3] = 0.6 * y + 0.8 * z; }
    }
    p
}
fn request(channel: Channel, p: [[f64; 4]; 5]) -> Request {
    Request { channel, momenta: p, top_mass: 173.0, higgs_mass: 125.0, mu_squared: 173.0 * 200.0, last_order: 1, setting: Setting::Normal, n_light: 5, relations: true, fault: Fault::None }
}
const CHANNELS: [Channel; 2] = [Channel::Qqbar, Channel::Gg];
fn close(a: C<f64>, b: C<f64>, scale: f64, what: &str) { let d = (a.re - b.re).hypot(a.im - b.im); assert!(d <= 1e-13 * scale, "{what}: {a:?} {b:?}"); }

const WAY: Way = Way { path: PATH_A, rotated: false, last_line: false };

/// Longitudinal gluons decouple: with e1 = p1 the bare diagrams plus the mass counterterm of the inner top lines vanish,
/// at every order in e, for every colour structure, separately for the light-quark loops.
#[test]
fn ward_identity_gg() {
    for leg in 0..2 {
        let run = |p1: bool| {
            let mut ev = Event::<Dd>::new(Channel::Gg, &event(173.0, 125.0, true), 173.0, 125.0, false).unwrap();
            if p1 { let p = ev.sum[1 << leg].map(C::real); ev.states[leg] = [p; 2]; }
            let b = bare_at::<Dd, 5>(ev, WAY, Fault::None).unwrap();
            // delta m / m = -4/3 A (3 - 2e) / (e (1 - 2e)), A = e^(gamma e) Gamma(1+e), at mu = m_t.
            let a = gamma_series::<Dd>(5);
            let ct: Vec<Dd> = (0..4).map(|k| (0..=k).fold(Dd::ZERO, |s, j| s + a[k - j].re * Dd::int([3, 4, 8, 16][j])) * Dd::ratio(-4, 3)).collect();
            let mut worst = [[0f64; 4]; 2];
            for h in 0..16 { for k in 0..3 { for o in 0..4 {
                let mut v = b.rest[h][k].0[o];
                if o > 0 { v += b.insertion[h][k].scale(ct[o - 1]); }
                worst[0][o] = worst[0][o].max(v.abs_f64());
                worst[1][o] = worst[1][o].max(b.light[h][k].0[o].abs_f64());
            } } }
            worst
        };
        let (zero, full) = (run(true), run(false));
        for o in 0..4 { for q in 0..2 { println!("leg {leg} order {} {}: {:.1e} of {:.1e}", o as i32 - 2, ["all but light loops", "light loops"][q], zero[q][o], full[q][o]); assert!(zero[q][o] < 1e-25 * full[0][o].max(1.0)); } }
    }
}

#[test]
fn exchange_of_the_gluons() {
    let p = event(173.0, 125.0, true);
    let mut q = p;
    q.swap(0, 1);
    let (a, b) = (evaluate(&request(Channel::Gg, p)).unwrap(), evaluate(&request(Channel::Gg, q)).unwrap());
    for h in 0..16usize {
        let e = (h & 3) | (h & 4) << 1 | (h & 8) >> 1;
        for x in 0..5 { for o in 0..4 { for k in 0..3 { close(a.helicities[h].amplitudes[x].value[o][k], b.helicities[e].amplitudes[x].value[o][[1, 0, 2][k]], a.born.sqrt(), "gluon exchange"); } } }
    }
}

/// Charge conjugation: all fermions change places with their antifermions, the order of colour matrices is reversed.
#[test]
fn exchange_of_top_and_antitop() {
    for ch in CHANNELS {
        let p = event(173.0, 125.0, true);
        let mut q = p;
        q.swap(2, 3);
        if ch == Channel::Qqbar { q.swap(0, 1); }
        let (a, b) = (evaluate(&request(ch, p)).unwrap(), evaluate(&request(ch, q)).unwrap());
        for h in 0..16usize {
            let tops = (h & 1) << 1 | (h & 2) >> 1;
            let e = tops | if ch == Channel::Qqbar { (h & 4) << 1 | (h & 8) >> 1 } else { h & 12 };
            let at = |x: &OneLoop, i: usize, q: usize, o: usize| x.helicities[i].interference[q].value[o];
            for x in 0..5 { for o in 0..4 { close(at(&a, h, x, o), at(&b, e, x, o), a.born, "charge conjugation"); } }
        }
    }
}

/// Lorentz invariance of the helicity sum and dependence on the units.
/// The bare g g diagrams depend on the frame: a boost changes the gauge of the polarisation vectors, and the diagrams are
/// gauge invariant only together with the mass counterterm of the inner top lines. That sum is tested here instead.
#[test]
fn frame_and_units() {
    for ch in CHANNELS {
        let (p, g) = (event(173.0, 125.0, false), event(173.0, 125.0, true));
        let a = evaluate(&request(ch, p)).unwrap();
        let b = evaluate(&request(ch, g)).unwrap();
        let mut r = request(ch, p.map(|v| v.map(|x| x / 1000.0)));
        r.top_mass /= 1000.0; r.higgs_mass /= 1000.0; r.mu_squared /= 1e6;
        let c = evaluate(&r).unwrap();
        for x in 0..5 { for o in 0..4 {
            let v = a.interference[x].value[o];
            let moved = b.interference[x].value[o];
            if ch == Channel::Gg && x == 0 {
                assert!((v.im - moved.im).abs() < 1e-13 * a.born);
                if o == 1 { assert!((v.re - moved.re).abs() > 1e-9 * a.born, "the bare sum should depend on the gauge"); }
            } else { close(v, moved, a.born, "boost and rotation"); }
            let w = c.interference[x].value[o];
            close(v, C::new(w.re / 1e6, w.im / 1e6), a.born, "units");
        } }
    }
}

/// Change of the scale: the hard amplitude moves by the known logarithms of bare poles and of the coupling.
#[test]
fn scale() {
    for ch in CHANNELS {
        let r = request(ch, event(173.0, 125.0, true));
        let mut s = r.clone();
        s.mu_squared = 91.0 * 91.0;
        let l = (s.mu_squared / r.mu_squared).ln();
        let (a, b) = (evaluate(&r).unwrap(), evaluate(&s).unwrap());
        let k = 1.0 / (16.0 * std::f64::consts::PI.powi(2));
        for h in 0..16 {
            let (x, y) = (&a.helicities[h], &b.helicities[h]);
            for c in 0..x.born.len() {
                let v = |o: usize| x.amplitudes[1].value[o][c];
                // The pole -beta0/e of the coupling carries no factor mu^(2e); the decoupled top keeps it.
                let beta = k * (-11.0 + 10.0 / 3.0);
                let mut want = v(2);
                for (z, f) in [(v(1), l), (v(0), l * l / 2.0), (x.born[c], -beta * l)] { want.re += f * z.re; want.im += f * z.im; }
                close(y.amplitudes[2].value[2][c], want, a.born.sqrt(), "scale");
            }
        }
    }
}

/// Closed form in e of the light-quark loops at the scale mu = m_t: value(e^0) follows from the pole; e^1 from both.
#[test]
fn light_quark_loops_qqbar() {
    let mut r = request(Channel::Qqbar, event(173.0, 125.0, false));
    r.mu_squared = 1.0;
    let a = evaluate(&r).unwrap();
    let s = { let p = r.momenta; (p[0][0] + p[1][0]).powi(2) };
    // Pi(s) = -(4/3) T_F B x (1 - e)/(3 - 2e) x 2 ...: ratio to the pole 1 + (5/3 + L) e + (28/9 + 5/3 L + L^2/2 - pi^2/12) e^2, L = ln(mu^2/-s)
    let (lr, li) = (-s.ln(), std::f64::consts::PI);
    let (l2r, l2i) = (lr * lr - li * li, 2.0 * lr * li);
    let z = std::f64::consts::PI.powi(2) / 12.0;
    let i = &a.interference[3];
    let pole = i.value[1].re;
    close(i.value[2], C::new(pole * (5.0 / 3.0 + lr), pole * li), i.value[3].re.abs(), "e^0");
    close(i.value[3], C::new(pole * (28.0 / 9.0 + 5.0 / 3.0 * lr + l2r / 2.0 - z), pole * (5.0 / 3.0 * li + l2i / 2.0)), i.value[3].re.abs(), "e^1");
}

/// Largest violation of the Ward identity of gluon 1, all orders and colours, relative to the largest amplitude.
fn ward_violation(fault: Fault) -> f64 {
    let run = |p1: bool| {
        let mut ev = Event::<Dd>::new(Channel::Gg, &event(173.0, 125.0, true), 173.0, 125.0, false).unwrap();
        if p1 { let p = ev.sum[1].map(C::real); ev.states[0] = [p; 2]; }
        let b = bare_at::<Dd, 5>(ev, WAY, fault).unwrap();
        let q = assemble(&b, 1.0, 1.0, 5);
        (0..16).flat_map(|h| (0..3).flat_map(move |k| (0..4).map(move |o| (h, k, o)))).map(|(h, k, o)| q.renormalized[h][k].0[o].abs_f64()).fold(0.0, f64::max)
    };
    run(true) / run(false)
}

/// Planted faults, each refused at run time with a reason. The first two spoil the poles. The others change finite parts only
/// and are seen by the exact relations; with those switched off they pass.
#[test]
fn planted_faults() {
    let run = |ch: Channel, fault, relations| { let mut r = request(ch, event(173.0, 125.0, true)); r.fault = fault; r.relations = relations; evaluate(&r) };
    for ch in CHANNELS {
        let nodes = &process(ch).tensors.scalars.nodes;
        let divergent = nodes.iter().position(|n| n.lines == [(0, 1), (0, 2), (0, 4), (1, 24)]).unwrap();
        for fault in [Fault::Sign(0), Fault::Integral(divergent, 1e-9)] {
            match run(ch, fault, true) { Err(e @ Refusal::Poles { .. }) => println!("{ch:?} {fault:?}: {e}"), x => panic!("{ch:?} {fault:?}: {:?}", x.map(|x| x.diagnostics)) }
        }
        let finite = nodes.iter().position(|n| n.lines.len() == 3 && n.lines.iter().all(|l| l.0 == 1)).unwrap();
        for fault in [Fault::GluonDimension, Fault::IntegralEverywhere(finite, 1e-9), Fault::Class(0), Fault::Counterterm(0), Fault::Counterterm(1)] {
            match run(ch, fault, true) { Err(e @ Refusal::Relation { .. }) => println!("{ch:?} {fault:?}: {e}"), x => panic!("{ch:?} {fault:?}: {:?}", x.map(|x| x.diagnostics)) }
            assert!(run(ch, fault, false).is_ok(), "{ch:?} {fault:?} should leave the poles alone");
        }
    }
    assert!(ward_violation(Fault::None) < 1e-27);
}

/// Number of light flavours: the amplitude is linear in it, with the light part as slope.
#[test]
fn light_flavours() {
    for ch in CHANNELS {
        let mut r = request(ch, event(173.0, 125.0, true));
        let five = evaluate(&r).unwrap();
        r.n_light = 0;
        let none = evaluate(&r).unwrap();
        for q in 0..2 { for o in 0..4 {
            let (a, b, l) = (five.interference[q].value[o], none.interference[q].value[o], five.interference[q + 3].value[o]);
            close(a, C::new(b.re + 5.0 * l.re, b.im + 5.0 * l.im), a.re.hypot(a.im).max(a.im.abs()) + five.born * 0.02, "light flavours");
        } }
    }
}

/// The error for rounded momenta: events moved within the last bit stay inside it.
#[test]
fn rounding_of_the_input() {
    for ch in CHANNELS {
        let r = request(ch, event(173.0, 125.0, true));
        let a = evaluate(&r).unwrap();
        let mut worst = 0f64;
        for i in 2..4 { for m in 1..4 {
            let mut s = r.clone();
            s.momenta[i][m] = f64::from_bits(s.momenta[i][m].to_bits() + 1);
            let b = evaluate(&s).unwrap();
            for q in 0..3 { for o in 0..4 {
                let (x, y) = (&a.interference[q], &b.interference[q]);
                if o < 2 && q == 2 { continue; }
                let d = (x.value[o].re - y.value[o].re).hypot(x.value[o].im - y.value[o].im);
                // One whole bit is two units of the assumed rounding.
                worst = worst.max(d / (2.0 * x.input[o] + x.error[o] + y.error[o]));
            } }
        } }
        println!("{ch:?}: largest change / stated error {worst:.2}");
        assert!(worst < 1.0);
    }
}

#[test]
fn bad_input_is_refused() {
    let good = request(Channel::Gg, event(173.0, 125.0, true));
    let change = |f: &dyn Fn(&mut Request)| { let mut r = good.clone(); f(&mut r); matches!(evaluate(&r), Err(Refusal::Input(_))) };
    assert!(change(&|r| r.momenta[2][0] *= 1.001));
    assert!(change(&|r| r.momenta[4][3] += 0.1));
    assert!(change(&|r| r.momenta[0][1] = f64::NAN));
    assert!(change(&|r| r.top_mass = 172.0));
    assert!(change(&|r| r.higgs_mass = -125.0));
    assert!(change(&|r| r.mu_squared = 0.0));
    assert!(change(&|r| r.last_order = 2));
    assert!(change(&|r| r.n_light = 6));
    assert!(change(&|r| r.momenta.swap(1, 4)));
}

/// All momenta in one plane: the reduction does not exist. No number must come out.
#[test]
fn planar_event_is_refused() {
    let on = |m: f64, x: f64, z: f64| [(m * m + x * x + z * z).sqrt(), x, 0.0, z];
    let (t, b) = (on(173.0, 100.0, 30.0), on(173.0, -40.0, 55.0));
    let h = on(125.0, -60.0, -85.0);
    let e = 0.5 * (t[0] + b[0] + h[0]);
    for ch in CHANNELS { match evaluate(&request(ch, [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], t, b, h])) { Err(e) => println!("{ch:?}: {e}"), Ok(x) => panic!("{ch:?} {:?}", x.diagnostics) } }
}

#[test]
fn fine_agrees_with_normal() {
    for ch in CHANNELS {
        let mut r = request(ch, event(173.0, 125.0, true));
        let a = evaluate(&r).unwrap();
        r.setting = Setting::Fine;
        let b = evaluate(&r).unwrap();
        println!("{ch:?} {:?} {:?}", a.diagnostics, b.diagnostics);
        for (x, y) in a.helicities.iter().zip(&b.helicities) { for q in 0..5 { for o in 0..4 { for k in 0..x.born.len() {
            let (u, v) = (x.amplitudes[q].value[o][k], y.amplitudes[q].value[o][k]);
            assert!((u.re - v.re).hypot(u.im - v.im) <= x.amplitudes[q].error[o][k] + y.amplitudes[q].error[o][k]);
        } } } }
    }
}

/// An antitop next to the negative z axis: its azimuth is the phase of the spinors, also where |p| + pz is
/// zero in double-double numbers.
#[test]
fn spinor_phases_next_to_the_negative_z_axis() {
    fn states<T: Real>(pt: f64) -> Vec<[f64; 2]> {
        let on = |m: f64, x: f64, y: f64, z: f64| [m.hypot(x).hypot(y).hypot(z), x, y, z];
        let (t, b) = (on(173.0, 50.0, 80.0, 20.0), on(173.0, 0.6 * pt, -0.8 * pt, -200.0));
        let h = on(125.0, -t[1] - b[1], -t[2] - b[2], -t[3] - b[3]);
        let e = 0.5 * (t[0] + b[0] + h[0]);
        let p = [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], t, b, h];
        let s = Event::<T>::new(Channel::Gg, &p, 173.0, 125.0, false).unwrap().states;
        s.iter().flatten().flatten().map(|z| [z.re.to_f64(), z.im.to_f64()]).collect()
    }
    for pt in [1.0, 1e-4, 1e-8, 1e-12, 1e-16, 1e-20, 1e-30] {
        for (a, b) in states::<Dd>(pt).iter().zip(states::<Q256>(pt)) {
            assert!((a[0] - b[0]).hypot(a[1] - b[1]) < 1e-15, "{pt}: {a:?} {b:?}");
        }
    }
}
