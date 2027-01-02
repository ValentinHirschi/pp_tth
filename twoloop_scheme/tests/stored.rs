//! The conversions against stored tables at two points, for every power of eps, N, n_l and
//! n_h. The tables (`data/*.tsv`) were made earlier by other programs: poles, counterterms and
//! subtractions from one-loop amplitudes, sums of the two-loop graphs, and the change of scale
//! from the differential equation in mu. `mt` is mu = m_t, `half` is sqrt(m_t Q), `Q` is the
//! energy of the collision, `0.5mt` and `2mt` are m_t/2 and 2 m_t.
use oneloop_live::kinematics::Channel;
use std::collections::BTreeMap;
use std::sync::LazyLock;
use twoloop_scheme::{Error, Form, Interference, LowerOrders, ORDERS, Row, Value};

const HIGGS: &str = "2343056035488559/4503599627370496";
const TOP: &str = "3048725841497293/17592186044416";

struct Stored {
    channel: &'static str,
    quantity: &'static str,
    scale: &'static str,
    /// `None`: summed over it with N = 3, n_h = 1.
    row: Option<Row>,
    /// Both colour orders of the Born amplitude added.
    both: bool,
    n_l: u8,
    /// Place of the power of eps, 0 for `eps^-4`.
    order: usize,
    re: f64,
    im: Option<f64>,
    error: f64,
}

struct Event {
    name: &'static str,
    energy: f64,
    gluons: LowerOrders,
    quarks: LowerOrders,
    table: Vec<Stored>,
}

fn read(text: &'static str) -> Vec<Stored> {
    let line = |l: &'static str| {
        let w: Vec<&'static str> = l.split('\t').collect();
        let n_l = w[3].parse().unwrap();
        let born_order = w[6].parse().unwrap_or(0);
        let row = w[5].parse().ok().map(|power_of_n| Row { n_l, n_h: w[4].parse().unwrap(), power_of_n, born_order });
        Stored {
            channel: w[0],
            quantity: w[1],
            scale: w[2],
            row,
            both: w[6] == "both",
            n_l,
            order: (w[7].parse::<i32>().unwrap() + 4) as usize,
            re: w[8].parse().unwrap(),
            im: w[9].parse().ok(),
            error: w[10].parse().unwrap(),
        }
    };
    text.lines().skip(1).map(line).collect()
}

fn event(name: &'static str, invariants: [&str; 5], table: &'static str) -> Event {
    let orders = |c| LowerOrders::new(c, invariants, HIGGS, TOP).unwrap();
    let s = invariants[0].split_once('/').map_or_else(|| invariants[0].parse().unwrap(), |(a, b)| a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap());
    Event { name, energy: f64::sqrt(s) * top(), gluons: orders(Channel::Gg), quarks: orders(Channel::Qqbar), table: read(table) }
}

fn top() -> f64 {
    3048725841497293.0 / 17592186044416.0
}

static EVENTS: LazyLock<[Event; 2]> = LazyLock::new(|| {
    [
        event("N600", ["12", "-147/50", "-19/5", "-399/100", "-73/25"], include_str!("data/N600.tsv")),
        event(
            "T2",
            ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"],
            include_str!("data/T2.tsv"),
        ),
    ]
});

impl Event {
    fn mu(&self, scale: &str) -> f64 {
        match scale {
            "mt" => top(),
            "1GeV" => 1.0,
            "half" => (top() * self.energy).sqrt(),
            "Q" => self.energy,
            "0.5mt" => top() / 2.0,
            "2mt" => top() * 2.0,
            _ => panic!("{scale}"),
        }
    }

    fn orders(&self, channel: &str) -> &LowerOrders {
        if channel == "gg" { &self.gluons } else { &self.quarks }
    }

    /// Stored rows of a quantity as an interference.
    fn stored(&self, channel: &str, quantities: &[&str], scale: &str, n_l: u8) -> Interference {
        let mut out = BTreeMap::new();
        for s in &self.table {
            if let Some(row) = s.row
                && s.channel == channel
                && !s.both
                && quantities.contains(&s.quantity)
                && s.scale == scale
                && s.n_l == n_l
            {
                out.entry(row).or_insert([Value::default(); ORDERS])[s.order] = Value { re: s.re, im: s.im.unwrap_or(0.0), error: s.error };
            }
        }
        Interference(out)
    }
}

/// The number that a stored line means.
fn pick(sum: &Interference, s: &Stored) -> (f64, f64) {
    let mut all = (0.0, 0.0);
    for (r, v) in &sum.0 {
        let factor = match s.row {
            Some(row) if *r == row || (s.both && (r.n_l, r.n_h, r.power_of_n) == (row.n_l, row.n_h, row.power_of_n)) => 1.0,
            None if r.n_l == s.n_l => 3f64.powi(r.power_of_n),
            _ => continue,
        };
        all.0 += factor * v[s.order].re;
        all.1 += factor * v[s.order].im;
    }
    all
}

/// Largest difference from the stored lines, relative to the largest stored number of the same
/// power of eps, after `allowed` times the stated errors. Returns it with the number of lines.
fn compare(name: &str, lines: &[&Stored], numbers: impl Fn(&Stored) -> Interference, allowed: f64) -> (f64, usize) {
    let mut sums: Vec<((&str, &str, u8), Interference)> = vec![];
    let mut largest = [0f64; ORDERS];
    for s in lines {
        largest[s.order] = largest[s.order].max(s.re.abs()).max(s.im.unwrap_or(0.0).abs());
    }
    let whole = largest.iter().fold(0.0, |a: f64, b| a.max(*b));
    let mut worst = 0f64;
    for s in lines {
        let key = (s.channel, s.scale, s.n_l);
        if !sums.iter().any(|(k, _)| *k == key) {
            sums.push((key, numbers(s)));
        }
        let sum = &sums.iter().find(|(k, _)| *k == key).unwrap().1;
        let (re, im) = pick(sum, s);
        let miss = (re - s.re).abs().max(s.im.map_or(0.0, |x| (im - x).abs()));
        let scale = if largest[s.order] > 1e-20 * whole { largest[s.order] } else { whole };
        worst = worst.max((miss - allowed * s.error).max(0.0) / scale);
    }
    println!("{name}: {} lines, largest difference {worst:.1e}", lines.len());
    (worst, lines.len())
}

/// Every stored line of these quantities, at every scale.
fn check(quantity: &str, count: usize, allowed: f64, numbers: impl Fn(&Event, &Stored) -> Interference) {
    for e in EVENTS.iter() {
        let mut all = 0;
        for channel in ["gg", "qqbar"] {
            for n_l in 0..3 {
                let lines: Vec<&Stored> = e.table.iter().filter(|s| s.quantity == quantity && s.channel == channel && s.n_l == n_l).collect();
                if lines.is_empty() {
                    continue;
                }
                let (worst, n) = compare(&format!("{} {channel} n_l^{n_l} {quantity}", e.name), &lines, |s| numbers(e, s), allowed);
                assert!(worst < 1e-13, "{} {channel} n_l^{n_l} {quantity}: {worst:e}", e.name);
                all += n;
            }
        }
        assert_eq!(all, count, "{} {quantity}", e.name);
    }
}

fn minus(a: &Interference, b: &Interference) -> Interference {
    let mut out = a.clone();
    for (row, values) in &b.0 {
        for (x, y) in out.0.entry(*row).or_default().iter_mut().zip(values) {
            x.re -= y.re;
            x.im -= y.im;
        }
    }
    out
}

#[test]
fn born() {
    for e in EVENTS.iter() {
        for s in e.table.iter().filter(|s| s.quantity == "born") {
            let born = e.orders(s.channel).born();
            let row = s.row.unwrap();
            let sum: f64 = born.iter().filter(|(r, _)| r.power_of_n == row.power_of_n).map(|(_, x)| x).sum();
            // The stored gluon numbers are twice the square.
            let factor = if s.channel == "gg" { 2.0 } else { 1.0 };
            assert!((factor * sum / s.re - 1.0).abs() < 1e-14, "{} {} {row:?} {}", e.name, s.channel, factor * sum / s.re);
        }
        assert!(e.gluons.miss() < 1e-20 && e.quarks.miss() < 1e-20, "{:e} {:e}", e.gluons.miss(), e.quarks.miss());
    }
}

#[test]
fn poles_of_the_bare_sum() {
    check("bare_pole", 438, 1.0, |e, s| e.orders(s.channel).bare_poles(e.mu(s.scale)).unwrap());
}

#[test]
fn counterterms() {
    check("counterterm", 430, 1.0, |e, s| e.orders(s.channel).additions(Form::Renormalised, e.mu(s.scale)).unwrap());
}

#[test]
fn infrared_poles() {
    check("infrared", 272, 1.0, |e, s| {
        let (o, mu) = (e.orders(s.channel), e.mu(s.scale));
        minus(&o.additions(Form::Renormalised, mu).unwrap(), &o.additions(Form::Subtracted, mu).unwrap())
    });
}

#[test]
fn finite_subtraction() {
    check("subtraction", 116, 1.0, |e, s| {
        minus(&Interference::default(), &e.orders(s.channel).additions(Form::Subtracted, e.mu(s.scale)).unwrap())
    });
}

/// The sums of the graphs at `eps^0` with the poles they must have: renormalised and
/// subtracted, the poles must go away and the stored remainders come out.
#[test]
fn from_bare_to_subtracted() {
    for e in EVENTS.iter() {
        for channel in ["gg", "qqbar"] {
            let o = e.orders(channel);
            let bare = e.stored(channel, &["bare", "bare_pole"], "mt", 0);
            let renormalised = o.convert(&bare, (Form::Bare, top()), (Form::Renormalised, top())).unwrap();
            let finite = o.convert(&renormalised, (Form::Renormalised, top()), (Form::Subtracted, top())).unwrap();
            let lines: Vec<&Stored> = e.table.iter().filter(|s| s.quantity == "subtracted" && s.channel == channel && s.n_l == 0).collect();
            // Two-loop sums are added in another order: allow the rounding of doubles only.
            let (worst, n) = compare(&format!("{} {channel} n_l^0 remainder", e.name), &lines, |_| finite.clone(), 0.0);
            assert!(worst < 1e-12 && n == if channel == "gg" { 24 } else { 6 }, "{worst:e} {n}");
            let largest = bare.0.values().flatten().map(|v| v.re.abs()).fold(0.0, f64::max);
            let left = |part: fn(&Value) -> f64| finite.0.values().flat_map(|v| &v[..4]).map(|v| part(v).abs()).fold(0.0, f64::max);
            let re = left(|v| v.re);
            assert!(re < 1e-13 * largest, "{} {channel}: poles are left, {re:e} of {largest:e}", e.name);
            // The table has no imaginary parts for the quark poles.
            if channel == "gg" {
                let im = left(|v| v.im);
                assert!(im < 1e-13 * largest, "{} {channel}: imaginary poles are left, {im:e} of {largest:e}", e.name);
            }
        }
    }
}

/// One light-quark loop, gluons: the measured renormalised sum with all its poles.
#[test]
fn light_loop_of_gluons() {
    for e in EVENTS.iter() {
        let o = &e.gluons;
        let sum = e.stored("gg", &["renormalised"], "mt", 1);
        let finite = o.convert(&sum, (Form::Renormalised, top()), (Form::Subtracted, top())).unwrap();
        let bare = o.convert(&sum, (Form::Renormalised, top()), (Form::Bare, top())).unwrap();
        let of = |q: &str| e.table.iter().filter(|s| s.quantity == q && s.channel == "gg" && s.n_l == 1).collect::<Vec<_>>();
        let (worst, n) = compare(&format!("{} gg n_l^1 remainder", e.name), &of("subtracted"), |_| finite.clone(), 1.0);
        assert!(worst < 1e-13 && n == 14, "{worst:e} {n}");
        // The graphs have the poles that follow from one loop, within their own errors.
        let errors = sum.0.values().flatten().map(|v| v.error).fold(0.0, f64::max);
        let (worst, _) = compare(&format!("{} gg n_l^1 bare poles", e.name), &of("bare_pole"), |_| bare.clone(), 0.0);
        let largest = of("bare_pole").iter().map(|s| s.re.abs()).fold(0.0, f64::max);
        assert!(worst < 1e-12 + 10.0 * errors / largest, "{worst:e}");
    }
}

/// Parts that are stored only as sums at N = 3.
#[test]
fn light_loops_at_three_colours() {
    for e in EVENTS.iter() {
        for (channel, n_l, from) in [("qqbar", 1, Form::Bare), ("gg", 2, Form::Bare), ("qqbar", 2, Form::Bare), ("gg", 2, Form::Renormalised), ("qqbar", 2, Form::Renormalised)] {
            let change = minus(&e.orders(channel).additions(Form::Subtracted, top()).unwrap(), &e.orders(channel).additions(from, top()).unwrap());
            let name = if from == Form::Bare { "bare" } else { "renormalised" };
            let lines = |q: &'static str| e.table.iter().filter(move |s| s.channel == channel && s.n_l == n_l && s.row.is_none() && s.quantity == q);
            let finite = lines("subtracted").find(|s| s.order == 4).unwrap().re;
            let largest = lines(name).map(|s| s.re.abs()).fold(0.0, f64::max);
            let mut seen = 0;
            for s in lines(name) {
                let sum = s.re + pick(&change, s).0;
                let wanted = if s.order == 4 { finite } else { 0.0 };
                assert!((sum - wanted).abs() < 1e-13 * largest + 2.0 * s.error, "{} {channel} n_l^{n_l} {name} eps^{}: {sum:e} {wanted:e}", e.name, s.order as i32 - 4);
                seen += 1;
            }
            assert_eq!(seen, if n_l == 1 { 5 } else { 3 });
        }
    }
}

/// From m_t to other scales: the finite remainder moves as the stored tables say.
#[test]
fn another_scale() {
    for e in EVENTS.iter() {
        for channel in ["gg", "qqbar"] {
            let o = e.orders(channel);
            for scale in ["0.5mt", "2mt", "half", "Q"] {
                // Any sum will do: the change does not depend on it.
                let sum = o.additions(Form::Subtracted, top()).unwrap();
                let moved = o.convert(&sum, (Form::Subtracted, top()), (Form::Subtracted, e.mu(scale))).unwrap();
                let lines: Vec<&Stored> = e.table.iter().filter(|s| s.quantity == "difference" && s.channel == channel && s.scale == scale).collect();
                let change = minus(&moved, &sum);
                let (worst, n) = compare(&format!("{} {channel} to {scale}", e.name), &lines, |_| change.clone(), 1.0);
                assert!(worst < 1e-12 && n >= if channel == "gg" { 18 } else { 9 }, "{worst:e} {n}");
                // No poles may come back.
                let largest = sum.0.values().flatten().map(|v| v.re.abs()).fold(0.0, f64::max);
                let poles = change.0.values().flat_map(|v| &v[..4]).map(|v| v.re.abs()).fold(0.0, f64::max);
                assert!(poles < 1e-12 * largest, "{} {channel} {scale}: {poles:e}", e.name);
            }
        }
    }
}

/// Bare sums move by mu^(4 eps); the poles at the new scale are those predicted there.
#[test]
fn bare_poles_at_another_scale() {
    for e in EVENTS.iter() {
        for o in [&e.gluons, &e.quarks] {
            for mu in [top() / 2.0, e.energy, 1.0] {
                let poles = o.bare_poles(top()).unwrap();
                let moved = o.convert(&poles, (Form::Bare, top()), (Form::Bare, mu)).unwrap();
                let wanted = o.bare_poles(mu).unwrap();
                let largest = wanted.0.values().flat_map(|v| &v[..4]).map(|v| v.re.abs()).fold(0.0, f64::max);
                let miss = minus(&moved, &wanted).0.values().flat_map(|v| &v[..4]).map(|v| v.re.abs().max(v.im.abs())).fold(0.0, f64::max);
                assert!(miss < 1e-13 * largest, "{} {mu}: {miss:e} of {largest:e}", e.name);
            }
        }
    }
}

#[test]
fn there_and_back() {
    let e = &EVENTS[0];
    let sum = e.stored("gg", &["bare", "bare_pole"], "mt", 0);
    let to = (Form::Subtracted, 250.0);
    let there = e.gluons.convert(&sum, (Form::Bare, top()), to).unwrap();
    let back = e.gluons.convert(&there, to, (Form::Bare, top())).unwrap();
    for (row, values) in &sum.0 {
        for (x, y) in values.iter().zip(&back.0[row]) {
            assert!((x.re - y.re).abs() < 1e-19 && (x.im - y.im).abs() < 1e-19, "{row:?}");
        }
    }
}

/// The comparison sees a wrong number, and nonsense is refused.
#[test]
fn mistakes_are_seen() {
    let e = &EVENTS[1];
    let lines: Vec<&Stored> = e.table.iter().filter(|s| s.quantity == "counterterm" && s.n_l == 1).collect();
    let wrong = |_: &Stored| {
        let mut sum = e.gluons.additions(Form::Renormalised, top()).unwrap();
        for values in sum.0.values_mut() {
            values[4].re *= 1.0 + 1e-10;
        }
        sum
    };
    let (worst, _) = compare("planted", &lines, wrong, 1.0);
    assert!(worst > 1e-11);
    let mut sum = e.stored("gg", &["bare", "bare_pole"], "mt", 0);
    assert!(matches!(e.gluons.convert(&sum, (Form::Bare, 0.0), (Form::Bare, 1.0)), Err(Error::Scale(_))));
    let row = *sum.0.keys().next().unwrap();
    sum.0.remove(&row);
    let missing = e.gluons.convert(&sum, (Form::Bare, top()), (Form::Subtracted, top()));
    assert_eq!(missing, Err(Error::MissingRow(row)));
    assert!(LowerOrders::new(Channel::Gg, ["1", "-1", "-1", "-1", "-1"], HIGGS, TOP).is_err());
}

/// The second way through the one-loop integrals gives the same numbers.
#[test]
fn second_way() {
    let e = &EVENTS[1];
    let invariants = ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"];
    for channel in [Channel::Gg, Channel::Qqbar] {
        let second = LowerOrders::second_way(channel, invariants, HIGGS, TOP).unwrap();
        let first = if channel == Channel::Gg { &e.gluons } else { &e.quarks };
        let (a, b) = (first.additions(Form::Subtracted, 200.0).unwrap(), second.additions(Form::Subtracted, 200.0).unwrap());
        let largest = a.0.values().flatten().map(|v| v.re.abs()).fold(0.0, f64::max);
        let miss = minus(&a, &b).0.values().flatten().map(|v| v.re.abs().max(v.im.abs())).fold(0.0, f64::max);
        assert!(miss < 1e-14 * largest, "{miss:e} of {largest:e}");
    }
}
