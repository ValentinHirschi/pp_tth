//! Independent UV/IR checks against Chen et al. and Agarwal et al.
//! cargo run --release --offline --locked --example two_loop_poles
use pp_tth::{
    amplitude::C64,
    families::Channel,
    kinematics::{Orientation, PhaseSpacePoint},
    two_loop_ir::{GluonHardInput, light_poles},
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, error::Error, f64::consts::PI};

const POINTS: &str = include_str!("../benchmarks/oracle/two_loop/amplitude_points.json");
const POLES: &str = include_str!("../benchmarks/oracle/two_loop/linear_light_interference.csv");
const HARD: &str = include_str!("../benchmarks/oracle/two_loop/chen_gg_one_loop.csv");
type Check<T> = Result<T, Box<dyn Error>>;
#[path = "two_loop_poles/native_gluon.rs"]
mod native_gluon;
#[path = "two_loop_poles/uv.rs"]
mod uv;
#[path = "two_loop_poles/wang_flavours.rs"]
mod wang_flavours;

fn ratio(s: &Value) -> Check<f64> {
    let s = s.as_str().ok_or("expected a rational string")?;
    let (a, b) = s.split_once('/').unwrap_or((s, "1"));
    Ok(a.parse::<f64>()? / b.parse::<f64>()?)
}

fn gluon_hard(
    point: &str,
    event: &PhaseSpacePoint,
    mu_squared: f64,
    table: &str,
) -> Check<GluonHardInput> {
    let mut lines = table.lines();
    let keys: Vec<_> = lines
        .next()
        .ok_or("missing one-loop header")?
        .split(',')
        .collect();
    let mut rows = [None; 16];
    for line in lines {
        let row: BTreeMap<_, _> = keys.iter().copied().zip(line.split(',')).collect();
        if row["point"] != point || row["helicity"] == "sum" {
            continue;
        }
        let mut i = 0;
        let helicity = row["helicity"];
        if helicity.len() != 4 {
            return Err("bad helicity label".into());
        }
        for c in helicity.chars() {
            i = 2 * i
                + match c {
                    '-' => 0,
                    '+' => 1,
                    _ => return Err("invalid helicity".into()),
                };
        }
        let component = |part: &str| -> Check<f64> {
            let finite = row[format!("zero_light_one_top_{part}_0").as_str()].parse::<f64>()?;
            let double = row[format!("zero_light_one_top_{part}_m2").as_str()].parse::<f64>()?;
            // K_MG / S_MSbar = 1−ζ₂ ε²/2+... .
            Ok((finite - PI * PI / 12. * double) * (16. * PI * PI))
        };
        if rows[i]
            .replace(C64::new(component("re")?, component("im")?))
            .is_some()
        {
            return Err("duplicate one-loop helicity".into());
        }
    }
    if rows.iter().any(Option::is_none) {
        return Err("incomplete zero-light gg one-loop hard input".into());
    }
    Ok(GluonHardInput::new(
        event,
        mu_squared,
        true,
        rows.map(Option::unwrap),
    )?)
}

fn main() -> Check<()> {
    if std::env::args().nth(1).as_deref() == Some("--wang-flavours") {
        println!(
            "{}",
            serde_json::to_string_pretty(&wang_flavours::evaluate()?)?
        );
        return Ok(());
    }
    let input: Value = serde_json::from_str(POINTS)?;
    let mut results = Vec::new();
    let mut worst = 0_f64;
    let mut worst_print_fraction = 0_f64;
    for n in 1..=4 {
        let name = format!("chen{n}");
        let kin = &input["points"][&name];
        let chart = kin["native_chart"]
            .as_array()
            .ok_or("missing native chart")?
            .iter()
            .map(ratio)
            .collect::<Check<Vec<_>>>()?
            .try_into()
            .map_err(|_| "five invariants required")?;
        // Chen factors 1/mt from each matrix element.
        let point = PhaseSpacePoint::from_invariants(
            chart,
            1.,
            ratio(&kin["higgs_mass_squared_over_mt_squared"])?.sqrt(),
            Orientation::Negative,
        )?;
        let mu2 = ratio(&kin["mu_squared_over_mt_squared"])?;
        let hard = gluon_hard(&name, &point, mu2, HARD)?;
        for (channel, label) in [(Channel::Qqbar, "qqbar"), (Channel::Gg, "gg")] {
            let output = light_poles(
                channel,
                &point,
                mu2,
                (channel == Channel::Gg).then_some(&hard),
            )?;
            let cdr = &output.cdr_spin_sum;
            let values = [
                cdr.higher_poles[0],
                cdr.higher_poles[1],
                cdr.higher_poles[2],
                cdr.single.ok_or("missing full single")?,
            ];
            let mut relative = Vec::new();
            let mut absolute = Vec::new();
            for (index, actual) in values.iter().enumerate() {
                let power = (index as i32 - 4).to_string();
                let fields = POLES
                    .lines()
                    .skip(1)
                    .map(|l| l.split(',').collect::<Vec<_>>())
                    .find(|row| {
                        row[0] == "chen" && row[1] == name && row[2] == label && row[4] == power
                    })
                    .ok_or("missing published interference")?;
                let expected = fields[7].parse::<f64>()?;
                let err = (actual.re - expected).abs();
                // The CSV propagates each printed colour component's last
                // decimal place through the SU(3) projection for five flavours.
                let printed = fields[9].parse::<f64>()? / 5.;
                let fraction = err / (printed + 1e-11 * cdr.born);
                worst_print_fraction = worst_print_fraction.max(fraction);
                let err_born = err / cdr.born;
                worst = worst.max(err_born);
                relative.push(err_born);
                absolute.push(err);
            }
            results.push(json!({"point":name,"channel":label,"born":cdr.born,
                "cdr_per_light":values,"cdr_over_born":values.map(|w|w/cdr.born),
                "absolute_difference":absolute,"difference_over_born":relative,
                "five_light_cdr":values.map(|w|w*5.)}));
        }
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({"epsilon_powers":[-4,-3,-2,-1],
        "reference":"Chen et al. arXiv:2202.02913v2 Tables 1–4; CDR, mt=mu=1, a=alpha_s/(4pi), n_h=1",
        "gg_single_input":"finite zero-light MS-bar one-loop hard interference from independent four/five-flavour MadLoop runs",
        "maximum_absolute_difference_over_born":worst,"maximum_fraction_of_printed_uncertainty_plus_roundoff":worst_print_fraction,"channels":results,
        "agarwal_uv_check":uv::check(&input)?,"native_gg_one_loop_hard_check":native_gluon::check()?}))?
    );
    if worst > 5e-8 || worst_print_fraction > 1.01 {
        return Err(format!("CDR pole discrepancy / Born = {worst:.5e}").into());
    }
    Ok(())
}
