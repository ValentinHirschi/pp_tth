//! Difficult events: what comes out, and are the stated errors true? The normal setting is compared with 256 bits,
//! and with events whose momenta are moved by one unit in the last place.
//! usage: stress CHANNEL PART PARTS
use oneloop_live::{api::*, kinematics::Channel};

fn on(m: f64, x: f64, y: f64, z: f64) -> [f64; 4] { [(m * m + x * x + y * y + z * z).sqrt(), x, y, z] }
/// Beams along z for given three-momenta of the tops; the frame is that of the top pair plus recoiling Higgs boson.
fn event(mt: f64, mh: f64, t: [f64; 3], b: [f64; 3]) -> [[f64; 4]; 5] {
    let (t, b) = (on(mt, t[0], t[1], t[2]), on(mt, b[0], b[1], b[2]));
    let h = on(mh, -t[1] - b[1], -t[2] - b[2], -t[3] - b[3]);
    let e = 0.5 * (t[0] + b[0] + h[0]);
    [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], t, b, h]
}
/// Reproducible numbers in (0, 1).
struct Dice(u64);
impl Dice { fn next(&mut self) -> f64 { self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (self.0 >> 11) as f64 / (1u64 << 53) as f64 } }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let channel = if a[1] == "gg" { Channel::Gg } else { Channel::Qqbar };
    let (part, parts): (usize, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let mut list: Vec<(String, f64, f64, [[f64; 4]; 5])> = vec![];
    let (mt, mh) = (173.0, 125.0);
    for k in 1..=10 {
        let x = 10f64.powi(-k);
        list.push((format!("out_of_plane {x:.0e}"), mt, mh, event(mt, mh, [100.0, 0.0, 30.0], [-40.0, 90.0 * x, 55.0])));
        list.push((format!("threshold_all p/m={x:.0e}"), mt, mh, event(mt, mh, [100.0 * x, 30.0 * x, 60.0 * x], [-40.0 * x, 90.0 * x, 55.0 * x])));
        list.push((format!("threshold_pair dp/m={x:.0e}"), mt, mh, event(mt, mh, [100.0, 30.0, 60.0], [100.0 + 90.0 * x, 30.0 - 120.0 * x, 60.0 + 70.0 * x])));
    }
    for k in 1..=5 {
        let x = 3f64 * 10f64.powi(k);
        list.push((format!("high_energy p={x:.0e}"), mt, mh, event(mt, mh, [0.7 * x, 0.2 * x, 0.3 * x], [-0.4 * x, 0.5 * x, -0.1 * x])));
        list.push((format!("top_along_beam p={x:.0e}"), mt, mh, event(mt, mh, [40.0, 25.0, x], [-30.0, 50.0, -0.6 * x])));
        list.push((format!("higgs_along_top p={x:.0e}"), mt, mh, event(mt, mh, [0.5 * x, 0.2 * x, 0.3 * x], [-0.8 * x + 30.0, -0.32 * x + 20.0, -0.48 * x - 30.0])));
    }
    for h in [1.0, 10.0, 90.0, 173.0, 300.0, 345.9, 346.1, 400.0, 1000.0] { list.push((format!("higgs_mass {h}"), mt, h, event(mt, h, [121.0, 52.0, 69.0], [-60.0, 104.0, -31.0]))); }
    for m in [1.5, 4.7, 50.0, 500.0] { list.push((format!("top_mass {m}"), m, mh, event(m, mh, [121.0, 52.0, 69.0], [-60.0, 104.0, -31.0]))); }
    let mut d = Dice(20261223);
    for i in 0..60 {
        let s = 50.0 * 100f64.powf(d.next());
        let mut v = || (d.next() - 0.5) * 2.0 * s;
        let (t, b) = ([v(), v(), v()], [v(), v(), v()]);
        list.push((format!("random{i} p<{s:.0}"), mt, mh, event(mt, mh, t, b)));
    }
    for (i, (name, mt, mh, p)) in list.into_iter().enumerate() {
        if i % parts != part { continue; }
        let mut r = Request { channel, momenta: p, top_mass: mt, higgs_mass: mh, mu_squared: mt * mt, last_order: 1, setting: Setting::Normal, n_light: 5, relations: true, fault: Default::default() };
        let x = evaluate(&r);
        r.setting = Setting::Fine;
        let y = evaluate(&r);
        r.setting = Setting::Normal;
        // Rounding of the input: every used component one unit up or down, twice.
        let mut moved = 0f64;
        if let Ok(x) = &x {
            for _ in 0..2 {
                let mut s = r.clone();
                for i in 0..4 { for m in 1..4 { let b = s.momenta[i][m].to_bits(); if s.momenta[i][m] != 0.0 { s.momenta[i][m] = f64::from_bits(if d.next() < 0.5 { b + 1 } else { b - 1 }); } } }
                let Ok(y) = evaluate(&s) else { moved = f64::NAN; break };
                // One unit is twice the rounding that the stated error covers.
                for q in 0..5 { for o in 0..4 { if q == 2 && o < 2 { continue; }
                    let of = |i: &Interference, j: &Interference| (i.value[o].re - j.value[o].re).hypot(i.value[o].im - j.value[o].im) / (2.0 * i.input[o] + i.error[o] + j.error[o]);
                    moved = moved.max(of(&x.interference[q], &y.interference[q]));
                } }
            }
        }
        match (&x, &y) {
            (Ok(x), Ok(y)) => {
                // Largest ratio of true difference to stated error, and largest true difference relative to the order's size.
                let (mut ratio, mut rel) = (0f64, 0f64);
                for q in 0..5 { for o in 0..4 {
                    let size = x.helicities.iter().flat_map(|h| h.amplitudes[0].value[o].iter().map(|z| z.re.hypot(z.im))).fold(0.0, f64::max);
                    for (h, g) in x.helicities.iter().zip(&y.helicities) { for k in 0..h.born.len() {
                        let (u, v) = (h.amplitudes[q].value[o][k], g.amplitudes[q].value[o][k]);
                        let dif = (u.re - v.re).hypot(u.im - v.im);
                        if dif > 0.0 { ratio = ratio.max(dif / (h.amplitudes[q].error[o][k] + g.amplitudes[q].error[o][k])); rel = rel.max(dif / size); }
                    } }
                } }
                println!("{name:32} ok bits {} two-way {:.1e} poles {:.1e} gram {:.1e} true/size {rel:.1e} true/stated {ratio:.2} input-true/stated {moved:.2} input/size {:.1e} relations {:.1e} fine-two-way {:.1e}", x.diagnostics.bits, x.diagnostics.two_way_difference, x.diagnostics.pole_rest, x.diagnostics.smallest_gram, x.interference[2].input[2] / x.interference[2].value[2].re.hypot(x.interference[2].value[2].im), x.diagnostics.relations.iter().map(|r| r.miss).fold(0.0, f64::max), y.diagnostics.two_way_difference);
            }
            (Ok(x), Err(e)) => println!("{name:32} ok bits {} two-way {:.1e} poles {:.1e} gram {:.1e}; fine: {e}", x.diagnostics.bits, x.diagnostics.two_way_difference, x.diagnostics.pole_rest, x.diagnostics.smallest_gram),
            (Err(e), _) => println!("{name:32} REFUSED {e}"),
        }
    }
}
