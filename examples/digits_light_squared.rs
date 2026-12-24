//! digits_light_squared REQUEST.json: the n_l² double virtual of `oneloop_live` with `digits` against the library
//! `LightSquaredDoubleVirtual`, at every event of a request with contribution light_squared_double_virtual.
//! Prints the largest difference per quantity, relative to the larger of the two pieces of the sum. Exit code 1 above 1e-12.
#[path = "support/massless_bubble.rs"]
mod massless_bubble;
use oneloop_live::{ask, digits::evaluate, kinematics::Channel};
use pp_tth::{
    amplitude::{GgBorn, QqBorn},
    kinematics::PhaseSpacePoint,
    two_loop::double_polarization::light_squared_double_virtual::{DoubleVirtualPieces, LightSquaredDoubleVirtual},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let text = std::fs::read_to_string(std::env::args().nth(1).ok_or("usage: REQUEST.json")?)?;
    let library = LightSquaredDoubleVirtual::prepare()?;
    let mut worst = 0f64;
    for (i, r) in ask::read(&text, None, true)?.iter().enumerate() {
        let x = evaluate(r).map_err(|e| e.to_string())?;
        let (mt, mh, mu2) = (r.top_mass.f64(), r.higgs_mass.f64(), r.mu_squared.f64());
        let p = PhaseSpacePoint::new(x.event.momenta.map(|v| v.map(|c| c.to_f64())), mt, mh)?;
        let pieces = |b: &DoubleVirtualPieces| [b.born_two_loop.hv, b.one_loop_squared.hv, b.double_virtual.hv];
        let theirs = if r.channel == Channel::Gg {
            let b = GgBorn::from_point(&p)?;
            let y = library.gg(&b, &massless_bubble::light_bubble(b.s_hat / mt.powi(2)), mu2)?;
            [pieces(&y.bare), pieces(&y.renormalized), pieces(&y.hard)]
        } else {
            let b = QqBorn::from_point(&p)?;
            let y = library.qqbar(&b, &massless_bubble::light_bubble(b.s_hat / mt.powi(2)), mu2)?;
            [pieces(&y.bare), pieces(&y.renormalized), pieces(&y.hard)]
        };
        for (s, scheme) in ["bare", "renormalized", "hard"].iter().enumerate() {
            for (k, piece) in ["born_two_loop", "one_loop_squared", "double_virtual"].iter().enumerate() {
                let ours = x.sums.iter().find(|q| q.name == format!("{piece}_{scheme}")).ok_or("missing sum")?;
                // Library: e^-4 to e^1. Here: e^-2 to e^0. Zeros by theory against the size at e^0.
                let size = theirs[s][0][4].abs().max(theirs[s][1][4].abs());
                let mut d = 0f64;
                for o in 0..3 {
                    let (a, b) = (ours.value[o].re.to_f64(), theirs[s][k][o + 2]);
                    d = d.max((a - b).abs() / size.max(theirs[s][0][o + 2].abs()));
                }
                worst = worst.max(d);
                println!("event {} {:?} {scheme:13} {piece:17} e^0 = {:.15e}  largest difference {d:.1e}  ({} digits)", i + 1, r.channel, ours.value[2].re.to_f64(), x.reached);
            }
        }
    }
    println!("largest of all: {worst:.1e}");
    if worst > 1e-12 {
        return Err("differences above 1e-12".into());
    }
    Ok(())
}
