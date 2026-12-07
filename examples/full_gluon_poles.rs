//! Complete-flavour CDR poles against Chen et al., Tables 1–4.
use pp_tth::{
    amplitude::C64,
    kinematics::{Orientation, PhaseSpacePoint},
    two_loop_ir::full_gluon::{ProjectedGluonHard, full_gluon_poles},
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, error::Error, f64::consts::PI};

#[path = "full_gluon_poles/additional.rs"]
mod additional;
type Check<T> = Result<T, Box<dyn Error>>;
const POINTS: &str = include_str!("../benchmarks/oracle/two_loop/amplitude_points.json");
const COLOURS: &str = include_str!("../benchmarks/oracle/two_loop/chen_components.csv");
const HARD: &str = include_str!("../benchmarks/oracle/two_loop/chen_gg_one_loop.csv");
fn rows(tab: &str) -> impl Iterator<Item = BTreeMap<&str, &str>> {
    let mut lines = tab.lines();
    let head: Vec<_> = lines.next().unwrap().split(',').collect();
    lines.map(move |l| head.iter().copied().zip(l.split(',')).collect())
}
fn rational(s: &Value) -> Check<f64> {
    Ok(s.as_str()
        .ok_or("rational string required")?
        .parse::<rug::Rational>()?
        .to_f64())
}
fn hard(name: &str, p: &PhaseSpacePoint, table: &str) -> Check<ProjectedGluonHard> {
    let mut data = [None; 16];
    for row in rows(table).filter(|r| r["point"] == name && r["helicity"] != "sum") {
        let idx = row["helicity"].bytes().try_fold(0, |i, s| match s {
            b'-' => Ok(2 * i),
            b'+' => Ok(2 * i + 1),
            _ => Err("invalid helicity"),
        })?;
        let v = |part: &str| -> Check<f64> {
            let z = |k: &str| row[format!("five_light_one_top_{part}_{k}").as_str()].parse::<f64>();
            Ok(16. * PI * PI * (z("0")? - PI * PI / 12. * z("m2")?))
        };
        if data
            .get_mut(idx)
            .ok_or("invalid helicity index")?
            .replace(C64::new(v("re")?, v("im")?))
            .is_some()
        {
            return Err("duplicate input".into());
        }
    }
    if data.contains(&None) {
        return Err("missing fixed-helicity finite hard".into());
    }
    Ok(ProjectedGluonHard::new(p, 1., data.map(Option::unwrap))?)
}
fn main() -> Check<()> {
    let mut args = std::env::args_os().skip(1);
    if let Some(name) = args.next() {
        if name != "--native-anchor" {
            return Err(
                "usage: full_gluon_poles [--native-anchor /path/to/one_loop_amflow]".into(),
            );
        }
        let dir = args
            .next()
            .ok_or("missing published scalar-source directory")?;
        if args.next().is_some() {
            return Err("unexpected extra native anchor argument".into());
        }
        println!(
            "{}",
            serde_json::to_string_pretty(&additional::native_projection(std::path::Path::new(
                &dir
            ))?)?
        );
        return Ok(());
    }
    let coords: Value = serde_json::from_str(POINTS)?;
    let mut results = Vec::new();
    let mut max = 0_f64;
    let mut worst_fraction = 0_f64;
    for i in 1..=4 {
        let name = format!("chen{i}");
        let ps = &coords["points"][&name];
        let coordinates = ps["native_chart"]
            .as_array()
            .ok_or("bad chart")?
            .iter()
            .map(rational)
            .collect::<Check<Vec<_>>>()?
            .try_into()
            .map_err(|_| "five invariants required")?;
        let p = PhaseSpacePoint::from_invariants(
            coordinates,
            1.,
            rational(&ps["higgs_mass_squared_over_mt_squared"])?.sqrt(),
            Orientation::Negative,
        )?;
        let h = hard(&name, &p, HARD)?;
        let output = full_gluon_poles(&p, 1., Some(&h))?;
        let mut target = [0_f64; 3];
        let mut errors = [0_f64; 3];
        let mut counts = [0; 3];
        for row in rows(COLOURS).filter(|r| r["channel"] == "gg" && r["point"] == name) {
            let power = row["epsilon_power"].parse::<i32>()?;
            if !(-4..=-2).contains(&power) {
                continue;
            }
            let n = (power + 4) as usize;
            // SU(3) full-colour decomposition, Chen et al. Eq. (33).
            let w = 8.
                * match row["structure"] {
                    "A" => 27.,
                    "B" => 3.,
                    "C" => 1. / 3.,
                    "D" => 1. / 27.,
                    "E_l" => 45.,
                    "E_h" => 9.,
                    "F_l" => 5.,
                    "F_h" => 1.,
                    "G_l" => 5. / 9.,
                    "G_h" => 1. / 9.,
                    "H_l" => 75.,
                    "H_lh" => 15.,
                    "H_h" => 3.,
                    "I_l" => 25. / 3.,
                    "I_lh" => 5. / 3.,
                    "I_h" => 1. / 3.,
                    unknown => return Err(format!("unknown Chen structure {unknown}").into()),
                };
            counts[n] += 1;
            target[n] += w * row["value"].parse::<f64>()?;
            errors[n] += w * row["absolute_error"].parse::<f64>()?;
        }
        if counts != [16; 3] {
            return Err("missing Chen colour structures".into());
        }
        let c = &output.cdr_spin_sum;
        let actual = [c.fourth, c.third, c.double.ok_or("missing double pole")?];
        let abs_err = std::array::from_fn::<_, 3, _>(|k| (actual[k].re - target[k]).abs());
        let per = abs_err.map(|v| v / c.born);
        for k in 0..3 {
            max = max.max(per[k]);
            worst_fraction = worst_fraction.max(abs_err[k] / (errors[k] + 2e-11 * c.born));
        }
        results.push(json!({"point":name,"born":c.born,"prediction":actual,"six_flavour_reference":target,"combined_print_uncertainty":errors,"absolute_difference_over_born":per,
                            "flavour_components":additional::flavours(&name,&p,&h,actual)?}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"epsilon_powers":[-4,-3,-2],"n_light":5,"n_heavy":1,"mu_over_mt":1,
        "reference":"Chen et al. arXiv:2202.02913v2 Tables 1–4; upper three poles identical in 5F and 6F at mu=mt",
        "lower_loop_input":"oneloop signed 5F MadLoop finite for double pole, independent of two-loop references",
        "maximum_difference_over_born":max,"maximum_fraction_of_printed_uncertainty":worst_fraction,"points":results,
        "boosted_independent_wang":additional::boosted()?,
        "native_colour_epsilon_one":additional::native()?,
        "full_cdr_simple_input":"requires finite projected one-loop colours and the inclusive CDR epsilon^1 hard interference; the HV epsilon^1 hard omits evanescent external states",
        "five_minus_six_flavour_simple_at_mu_mt":"-8 C_A T_F n_h pi^2 Born/9, solely in the one-heavy term"})
        )?
    );
    if worst_fraction > 1.05 {
        return Err(format!(
            "Chen full-colour discrepancy {worst_fraction} times propagated rounding"
        )
        .into());
    }
    Ok(())
}
