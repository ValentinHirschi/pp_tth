//! Everything that theory fixes exactly, as miss divided by stated error, at events that cover the whole domain.
//! Trees and poles come from a second calculation, `theory/mod.rs`.
//! usage: exact_relations CHANNEL PART PARTS
use oneloop_live::{amplitude::*, api::*, kinematics::*, num::*, scalars::PATH_A};
mod theory;
use theory::*;

struct Dice(u64);
impl Dice { fn next(&mut self) -> f64 { self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (self.0 >> 11) as f64 / (1u64 << 53) as f64 } }
fn event(mt: f64, mh: f64, root: f64, t: [f64; 3], b: [f64; 3]) -> [[f64; 4]; 5] {
    let on = |m: f64, v: [f64; 3]| [(m * m + v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt(), v[0], v[1], v[2]];
    let make = |f: f64| { let (t, b) = (t.map(|x| x * f), b.map(|x| x * f)); (on(mt, t), on(mt, b), on(mh, std::array::from_fn(|i| -t[i] - b[i]))) };
    // One factor on all momenta gives the wanted total energy.
    let (mut lo, mut hi) = (0.0, 1.0);
    let e = |f| { let x = make(f); x.0[0] + x.1[0] + x.2[0] };
    while e(hi) < root { hi *= 2.0; }
    for _ in 0..200 { let m = 0.5 * (lo + hi); if e(m) < root { lo = m } else { hi = m } }
    let x = make(hi);
    let e = 0.5 * (x.0[0] + x.1[0] + x.2[0]);
    [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], x.0, x.1, x.2]
}
fn events() -> Vec<(&'static str, f64, f64, [[f64; 4]; 5])> {
    let (m, h) = (173.0, 125.0);
    let th = 2.0 * m + h;
    let mut d = Dice(77);
    let mut v = || [0, 1, 2].map(|_| 2.0 * d.next() - 1.0);
    vec![
        ("1.0005 x threshold", m, h, event(m, h, 1.0005 * th, v(), v())),
        ("1.05 x threshold", m, h, event(m, h, 1.05 * th, v(), v())),
        ("600 GeV", m, h, event(m, h, 600.0, v(), v())),
        ("1 TeV", m, h, event(m, h, 1000.0, v(), v())),
        ("40 m_t", m, h, event(m, h, 40.0 * m, v(), v())),
        ("top 0.3 degrees from beam 1, 1 TeV", m, h, event(m, h, 1000.0, [0.004, 0.003, 1.0], [0.3, -0.2, -0.6])),
        ("top 0.3 degrees from beam 2, 40 m_t", m, h, event(m, h, 40.0 * m, [0.004, -0.003, -1.0], [0.3, 0.2, 0.5])),
        ("top pair nearly at rest, 800 GeV", m, h, event(m, h, 800.0, [0.5001, 0.3, 0.2], [0.5, 0.3002, 0.1999])),
        ("Higgs soft, 700 GeV", m, h, event(m, h, 700.0, [0.5, 0.3, 0.2], [-0.5005, -0.2998, -0.2002])),
        ("Higgs hard, 40 m_t", m, h, event(m, h, 40.0 * m, [0.5, 0.31, 0.2], [0.45, 0.30, 0.23])),
        ("1e-4 out of plane, 1 TeV", m, h, event(m, h, 1000.0, [0.5, 0.0, 0.2], [-0.2, 5e-5, 0.4])),
        ("1e-7 out of plane, 40 m_t", m, h, event(m, h, 40.0 * m, [0.5, 0.0, 0.2], [-0.2, 5e-8, 0.4])),
        ("m_H = 400, m_t = 100, 1.5 TeV", 100.0, 400.0, event(100.0, 400.0, 1500.0, v(), v())),
    ]
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ch = if a[1] == "gg" { Channel::Gg } else { Channel::Qqbar };
    let (part, parts): (usize, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let (norm, _) = colour_operators(ch);
    for (number, (name, mt, mh, p)) in events().into_iter().enumerate() {
        if number % parts != part { continue; }
        let mu2 = 200.0 * 200.0;
        let r = Request { channel: ch, momenta: p, top_mass: mt, higgs_mass: mh, mu_squared: mu2, last_order: 1, setting: Setting::Normal, n_light: 5, relations: true, fault: Fault::None };
        let x = match evaluate(&r) { Ok(x) => x, Err(e) => { println!("{name} | REFUSED {e}"); continue; } };
        let mut row: Vec<(&str, f64)> = vec![];
        let ratio = |miss: f64, error: f64| if miss == 0.0 { 0.0 } else { miss / error };
        // --- second evaluation of the tree and of the poles
        let theory = theory(ch, &p, mt, mh, mu2, 5);
        let (born, double, single) = (theory.born, theory.double, theory.single);
        let n = (T::pi() * T::pi() * T::int(16)).recip();
        row.push(("tree", ratio((Z::real(T::from_f64(x.born)) - born).abs_f64(), x.born_error)));
        for (name, q, o, want) in theory.rows {
            let (v, e) = (x.interference[q].value[o], x.interference[q].error[o]);
            row.push((name, ratio((v.re - want.re.to_f64()).abs().max((T::from_f64(v.re) - want.re).to_f64().abs()), e).max(ratio((T::from_f64(v.im) - want.im).to_f64().abs(), e))));
        }
        // --- poles of the closed top loop: -2/3 Born for q qbar (gluon propagator only), 0 for g g; from the library's classes
        {
            let way = Way { path: PATH_A, rotated: false, last_line: false };
            let run = |f| { let b = bare::<Dd, 5>(ch, &p, mt, mh, way, f).unwrap(); let q = assemble(&b, mt, mu2, 5); (0..2).map(|o| (0..16).fold(C::<Dd>::ZERO, |s, h| s + colour_product(ch, &q.born[h], &q.bare[h].map(|e| e.0[o]))).scale(Dd::int(2)).f64()).collect::<Vec<_>>() };
            let (all, no0, no1) = (run(Fault::None), run(Fault::Class(0)), run(Fault::Class(1)));
            let want = if ch == Channel::Qqbar { (born.scale(T::ratio(-4, 3) * n)).f64() } else { C::ZERO };
            let mut worst = 0f64;
            for o in 0..2 { let v = |g: &dyn Fn(&C<f64>) -> f64| g(&all[o]) - 0.5 * (g(&no0[o]) + g(&no1[o])); let t = if o == 1 { want } else { C::ZERO }; worst = worst.max(ratio((v(&|c| c.re) - t.re).abs().max((v(&|c| c.im) - t.im).abs()), x.interference[0].error[o])); }
            row.push(("heavy loop poles", worst));
        }
        // --- zeros by proof
        let mut z = 0f64;
        for h in &x.helicities { if ch == Channel::Qqbar && h.helicities[0] == h.helicities[1] { for b in &h.amplitudes { for c in b.value.iter().flatten() { if c.re != 0.0 || c.im != 0.0 { z = f64::INFINITY; } } } } }
        z = z.max(ratio(x.interference[1].value[0].im.abs(), x.interference[1].error[0]));
        row.push(("zeros", z));
        // --- rows built from other rows: sums over helicities, products of amplitudes with the colour metric
        let mut squares = ratio((x.born - x.helicities.iter().map(|h| h.born_squared).sum::<f64>()).abs(), x.born_error);
        for q in 0..5 { for o in 0..4 {
            let mut all = C::<f64>::ZERO;
            for h in &x.helicities {
                all += h.interference[q].value[o];
                let mut s = C::<f64>::ZERO;
                for i in 0..h.born.len() { for j in 0..h.born.len() { s += h.born[i].conj() * h.amplitudes[q].value[o][j].scale(2.0 * norm[i][j].to_f64()); } }
                let v = h.interference[q].value[o];
                squares = squares.max(ratio((v - s).abs_f64(), h.interference[q].error[o]));
            }
            squares = squares.max(ratio((x.interference[q].value[o] - all).abs_f64(), x.interference[q].error[o]));
        } }
        row.push(("squares and sums", squares));
        // --- the same amplitude from an event with exchanged particles
        let compare = |y: &OneLoop, map: &dyn Fn(usize) -> usize| { let mut w = ratio((x.born - y.born).abs(), x.born_error + y.born_error); for h in 0..16 { let (u, v) = (&x.helicities[h], &y.helicities[map(h)]); for q in 0..5 { for o in 0..4 { w = w.max(ratio((u.interference[q].value[o] - v.interference[q].value[o]).abs_f64(), u.interference[q].error[o] + v.interference[q].error[o])); } } } w };
        // Parity: the mirror image of the event with all helicities reversed.
        let mut s = r.clone();
        for p in s.momenta.iter_mut() { p[2] = -p[2]; }
        row.push(("parity", evaluate(&s).map(|y| compare(&y, &|h| 15 - h)).unwrap_or(f64::NAN)));
        let mut s = r.clone();
        if ch == Channel::Gg {
            s.momenta.swap(0, 1);
            row.push(("gluon exchange", evaluate(&s).map(|y| compare(&y, &|h| (h & 3) | (h & 4) << 1 | (h & 8) >> 1)).unwrap_or(f64::NAN)));
            s.momenta.swap(0, 1);
        } else { s.momenta.swap(0, 1); }
        s.momenta.swap(2, 3);
        row.push(("t, tbar exchange", evaluate(&s).map(|y| compare(&y, &|h| (h & 1) << 1 | (h & 2) >> 1 | if ch == Channel::Qqbar { (h & 4) << 1 | (h & 8) >> 1 } else { h & 12 })).unwrap_or(f64::NAN)));
        // --- H at another scale from the poles and the running coupling
        {
            let mut s = r.clone();
            s.mu_squared = 91.0 * 91.0;
            let y = evaluate(&s).unwrap();
            let l = (T::from_f64(s.mu_squared) / T::from_f64(mu2)).ln();
            let beta = T::int(11) - T::ratio(10, 3);
            // The counterterm -beta0/e has no factor mu^(2e).
            let moved = (single + born.scale(beta.mul_pow2(1) * n)).scale(l) + double.scale(l * l.half());
            let (u, v) = (&x.interference[2], &y.interference[2]);
            let miss = (C::new(T::from_f64(v.value[2].re) - T::from_f64(u.value[2].re), T::from_f64(v.value[2].im) - T::from_f64(u.value[2].im)) - moved).abs_f64();
            row.push(("H at mu = 91", ratio(miss, u.error[2] + v.error[2])));
        }
        // --- internal relations of the run, times the largest amplitude at e^0, over the stated error of that amplitude
        let (mut top, mut err) = (0f64, 1f64);
        for h in &x.helicities { for (v, e) in h.amplitudes[1].value[2].iter().zip(&h.amplitudes[1].error[2]) { if v.abs_f64() > top { top = v.abs_f64(); err = *e; } } }
        for q in &x.diagnostics.relations { row.push((q.name, q.miss * top / err)); }
        // --- measured error: 256 bits against the normal setting, all numbers
        let mut s = r.clone();
        s.setting = Setting::Fine;
        let y = evaluate(&s).unwrap();
        let mut w = compare(&y, &|h| h);
        for (u, v) in x.helicities.iter().zip(&y.helicities) { for q in 0..5 { for o in 0..4 { for c in 0..u.born.len() { w = w.max(ratio((u.amplitudes[q].value[o][c] - v.amplitudes[q].value[o][c]).abs_f64(), u.amplitudes[q].error[o][c] + v.amplitudes[q].error[o][c])); } } } }
        row.push(("256 bits", w));
        let e = &x.interference[2];
        println!("{name} | bits {} | input/numerical error of H {:.1e} | {}", x.diagnostics.bits, e.input[2] / e.error[2], row.iter().map(|(n, v)| format!("{n} = {v:.1e}")).collect::<Vec<_>>().join(" | "));
    }
}
