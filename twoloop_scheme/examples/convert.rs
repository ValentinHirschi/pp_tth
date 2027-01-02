//! `convert gg|qqbar s12 t13 t14 t23 t24 [mu]`: the poles that the bare sum must have at this
//! point and scale, the finite part that is subtracted, and the time. Invariants in units of
//! m_t^2 as fractions or decimals, mu in GeV; m_t = 173.3, m_H = 125.
use std::time::Instant;
use twoloop_scheme::{Channel, Form, LowerOrders};

fn main() {
    let words: Vec<String> = std::env::args().skip(1).collect();
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    let (channel, [a, b, c, d, e], mu) = match words[..] {
        [x, a, b, c, d, e] => (x, [a, b, c, d, e], 173.3),
        [x, a, b, c, d, e, mu] => (x, [a, b, c, d, e], mu.parse().expect("mu is a number")),
        _ => ("gg", ["12", "-147/50", "-19/5", "-399/100", "-73/25"], 173.3),
    };
    let channel = if channel == "gg" { Channel::Gg } else { Channel::Qqbar };
    let start = Instant::now();
    let lower = LowerOrders::new(channel, [a, b, c, d, e], "1562500/3003289", "173.3").expect("a physical point");
    let first = start.elapsed();
    let poles = lower.bare_poles(mu).expect("a scale");
    let finite = lower.additions(Form::Subtracted, mu).expect("a scale");
    println!("n_l n_h  N born      bare eps^-4      bare eps^-3      bare eps^-2      bare eps^-1    added at eps^0");
    for (row, p) in &poles.0 {
        let f = finite.0.get(row).map_or(0.0, |v| v[4].re);
        println!("{:3} {:3} {:2} {:4} {:16.8e} {:16.8e} {:16.8e} {:16.8e} {:16.8e}", row.n_l, row.n_h, row.power_of_n, row.born_order, p[0].re, p[1].re, p[2].re, p[3].re, f);
    }
    println!("one-loop amplitudes {:.2} s, both conversions {:.2} s, inner test {:.0e}", first.as_secs_f64(), (start.elapsed() - first).as_secs_f64(), lower.miss());
}
