//! Check the native one-loop hard input at the authors' distinct physical
//! point against an independent signed MadLoop evaluation at μ=mt.
use super::*;
use pp_tth::{amplitude::GgBorn, calculator::published_anchor};
use serde::Deserialize;

#[derive(Deserialize)]
struct Saved {
    result: OneLoop,
}
#[derive(Deserialize)]
struct OneLoop {
    channel: Channel,
    n_light: u32,
    mu_squared: f64,
    epsilon_powers: Vec<i32>,
    helicities: Vec<Row>,
}
#[derive(Deserialize)]
struct Row {
    helicities: [i8; 4],
    born: f64,
    hard_interference: Vec<C64>,
}

pub fn check() -> Check<Value> {
    let p = published_anchor()?;
    let native =
        serde_json::from_str::<Saved>(include_str!("../../benchmarks/full-virtual-buccioni.json"))?
            .result;
    if native.channel != Channel::Gg || native.n_light != 5 || native.helicities.len() != 16 {
        return Err("invalid native gg sample".into());
    }
    let mu = native.mu_squared;
    let born = GgBorn::from_point(&p)?;
    let k = native
        .epsilon_powers
        .iter()
        .position(|&v| v == 0)
        .ok_or("missing finite coefficient")?;
    let mut native_rows = [([0; 4], 0., C64::default()); 16];
    let mut measured = native_rows;
    let mut found = [false; 16];
    let mut src = include_str!("../../benchmarks/oracle/authors_madloop.csv").lines();
    let header: Vec<_> = src.next().ok_or("header")?.split(',').collect();
    for (i, h) in native.helicities.iter().enumerate() {
        native_rows[i] = (h.helicities, h.born, h.hard_interference[k]);
    }
    for line in src {
        let r: BTreeMap<_, _> = header.iter().copied().zip(line.split(',')).collect();
        if r["point"] != "authors"
            || r["scale"] != "mu_mt"
            || r["channel"] != "gg"
            || r["helicity"] == "sum"
        {
            continue;
        }
        let label = r["helicity"];
        if label.len() != 4 || label.bytes().any(|b| !matches!(b, b'-' | b'+')) {
            return Err("invalid MG helicity".into());
        }
        let i = label.bytes().fold(0, |v, h| 2 * v + usize::from(h == b'+'));
        let h = &born.helicities[i];
        let measured_born = r["born"].parse::<f64>()?;
        if found[i] || (measured_born - h.colour_sum).abs() > 3e-11 * h.colour_sum {
            return Err("duplicate row or different MG Born".into());
        }
        let part = |z: &str| -> Check<f64> {
            let read = |k: &str| r[format!("full_ren_{z}_eps_{k}").as_str()].parse::<f64>();
            Ok(read("0")? - PI * PI / 12. * read("m2")?)
        };
        measured[i] = (
            h.helicities,
            h.colour_sum,
            C64::new(part("re")?, part("im")?),
        );
        found[i] = true;
    }
    if found.contains(&false) {
        return Err("missing MG fixed-helicity input".into());
    }
    let output = |rows| -> Check<_> {
        let h = GluonHardInput::from_five_flavour_finite(&p, mu, rows)?;
        Ok(light_poles(Channel::Gg, &p, mu, Some(&h))?)
    };
    let a = output(native_rows)?;
    let b = output(measured)?;
    let mut worst = 0_f64;
    for (a, b) in a.helicities.iter().zip(&b.helicities) {
        let diff = a.interference.single.unwrap() - b.interference.single.unwrap();
        worst = worst.max(diff.re.hypot(diff.im) / a.interference.born);
    }
    if worst > 2e-5 {
        return Err(
            format!("native gg one-loop hard discrepancy in two-loop single/Born {worst}").into(),
        );
    }
    Ok(
        json!({"point":"Buccioni exact ancillary anchor, mu=175 GeV, per one light flavour with one massive top",
        "native_one_loop":"all 164 diagrams and 82 published scalar boundary measurements; benchmarks/full-virtual-buccioni.json",
        "born_GeV_minus2":a.cdr_spin_sum.born,"native_signed_cdr_single_GeV_minus2":a.cdr_spin_sum.single,
        "madloop_hard_signed_cdr_single_GeV_minus2":b.cdr_spin_sum.single,
        "maximum_fixed_helicity_difference_over_born":worst}),
    )
}
