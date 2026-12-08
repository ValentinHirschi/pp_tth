//! Spin and colour decomposition of the lowest one-loop colour power, μ=mt.
use pp_tth::{
    kinematics::{Orientation, PhaseSpacePoint},
    ordered_solution::OrderedPhysicalSolution,
    two_loop_ir::full_gluon::{
        abelian::AbelianGluonHard,
        colour::{PureGluonBareColour, light_positive_control},
    },
};
use std::{error::Error, path::Path};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [file, sign, rest @ ..] = args.as_slice() else {
        return Err(
            "usage: abelian_gluon_hard ordered-gg-solution.json positive|negative [all-colours|one-light]"
                .into(),
        );
    };
    let orientation = match sign.as_str() {
        "positive" => Orientation::Positive,
        "negative" => Orientation::Negative,
        _ => return Err("expected positive or negative orientation".into()),
    };
    let bank = OrderedPhysicalSolution::load(Path::new(file))?;
    let point = PhaseSpacePoint::from_invariants(
        bank.point.coordinates.each_ref().map(|x| x.to_f64()),
        1.,
        bank.point.higgs_mass_squared.to_f64().sqrt(),
        orientation,
    )?;
    let result = match rest {
        [] => serde_json::to_value(AbelianGluonHard::from_solution(&point, &bank)?)?,
        [choice] if choice == "all-colours" => {
            serde_json::to_value(PureGluonBareColour::from_solution(&point, &bank)?)?
        }
        [choice] if choice == "one-light" => {
            let [hv, cdr] = light_positive_control(&point, 1.)?;
            serde_json::json!({"hv_one_light_hard_epsilon_one":hv,
                "cdr_one_light_hard_epsilon_one": cdr})
        }
        _ => return Err("expected a single optional all-colours or one-light mode".into()),
    };
    serde_json::to_writer_pretty(
        std::io::stdout().lock(),
        &serde_json::json!({"event":bank.event,"result":result}),
    )?;
    println!();
    Ok(())
}
