//! Which planted faults does which check see? One evaluation each, double-double, one event.
//! usage: faults CHANNEL PART PARTS
//! Prints: name, change of the finite part, what is left of the poles, the miss of every exact relation.
use oneloop_live::{amplitude::*, checks::relations, kinematics::*, num::*, scalars::*};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ch = if a[1] == "gg" { Channel::Gg } else { Channel::Qqbar };
    let (part, parts): (usize, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let on = |m: f64, x: f64, y: f64, z: f64| [(m * m + x * x + y * y + z * z).sqrt(), x, y, z];
    let (t, b) = (on(173.0, 121.3, 51.9, 69.4), on(173.0, -60.6, 103.9, -31.2));
    let h = on(125.0, -t[1] - b[1], -t[2] - b[2], -t[3] - b[3]);
    let e = 0.5 * (t[0] + b[0] + h[0]);
    let p = [[e, 0.0, 0.0, e], [e, 0.0, 0.0, -e], t, b, h];
    let way = Way { path: PATH_A, rotated: false, last_line: false };
    let run = |f: Fault| {
        let l = loops::<Dd, 4>(Event::<Dd>::new(ch, &p, 173.0, 125.0, false).unwrap(), way, f).unwrap();
        let b = sum_diagrams(&l.event, &l);
        (assemble(&b, 173.0, 173.0 * 173.0, 5), relations(&l, &b, PATH_B).unwrap())
    };
    let max = |x: &Vec<Colours<Eps<Dd, 4>>>, o: std::ops::Range<usize>| x.iter().flatten().flat_map(|e| e.0[o.clone()].iter().map(|c| c.abs_f64()).collect::<Vec<_>>()).fold(0.0, f64::max);
    let good = run(Fault::None).0;
    let (pole, size) = (max(&good.renormalized, 0..2), max(&good.renormalized, 2..3));
    let pr = process(ch);
    let name = |s: String| s.replace(' ', "_");
    let mut list: Vec<(String, Fault)> = (0..pr.diagrams.len()).map(|i| (name(format!("sign {i} {:?}", pr.diagrams[i].kind)), Fault::Sign(i))).collect();
    for i in 0..pr.tensors.scalars.nodes.len() { for (n, f) in [("integral", Fault::Integral(i, 1e-6)), ("integral-everywhere", Fault::IntegralEverywhere(i, 1e-6))] { list.push((name(format!("{n} {i} {:?}", pr.tensors.scalars.nodes[i].lines)), f)); } }
    // Invariants of two adjacent legs and the squared Higgs mass; massless and top legs stay on shell.
    for s in [16usize, 3, 5, 6, 9, 10, 12, 17, 18, 20, 24] { list.push((format!("invariant {s}").replace(' ', "_"), Fault::Invariant(s, 1e-6))); }
    for (i, n) in ["top_loops_with_Higgs", "top_loops_without_Higgs", "light_loops", "gluon_and_ghost_loops", "loops_on_top_line", "loops_on_light_line", "exchange"].iter().enumerate() { list.push((format!("class_{i}_{n}"), Fault::Class(i))); }
    for i in 0..pr.diagrams.len() { for k in 0..3 { if pr.diagrams[i].colour[k] != (0, 0) { list.push((name(format!("colour {i}.{k} {:?}", pr.diagrams[i].kind)), Fault::Colour(i, k))); } } }
    for (i, n) in ["mass_and_Yukawa", "field", "top_loop_in_gluon"].iter().enumerate() { list.push((format!("counterterm_{i}_{n}"), Fault::Counterterm(i))); }
    list.push(("gluon-dimension".into(), Fault::GluonDimension));
    for (i, (n, f)) in list.into_iter().enumerate() {
        if i % parts != part { continue; }
        let (x, r) = run(f);
        let change = x.hard.iter().flatten().zip(good.hard.iter().flatten()).map(|(a, b)| (a.0[2] - b.0[2]).abs_f64()).fold(0.0, f64::max) / size;
        println!("{n} finite_change {change:.1e} poles {:.1e} {}", max(&x.hard, 0..2) / pole, r.iter().map(|r| format!("{} {:.1e}", r.name, r.miss)).collect::<Vec<_>>().join(" "));
    }
}
