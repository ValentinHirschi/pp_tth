//! Direct per-closed-PDG partition of the 164 gluon one-loop numerators.
//! Each subset is contracted, reduced and integrated in its own accumulator.
use pp_tth::{
    amplitude::GgBorn,
    contraction::EvanescentColour,
    families::route_diagram,
    kinematics::{Orientation, PhaseSpacePoint},
    ordered_solution::OrderedPhysicalSolution,
    two_loop_ir::full_gluon::evanescent::EvanescentProcess,
};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    time::Instant,
};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [source, sign] = args.as_slice() else {
        return Err(
            "usage: cdr_flavour_split ordered-gluon-solution.json positive|negative".into(),
        );
    };
    let orientation = match sign.as_str() {
        "positive" => Orientation::Positive,
        "negative" => Orientation::Negative,
        _ => return Err("expected positive or negative orientation".into()),
    };
    let start = Instant::now();
    let scalar_bytes = std::fs::read(source)?;
    let scalar_hash = format!("{:x}", Sha256::digest(&scalar_bytes));
    let bank = OrderedPhysicalSolution::read(&scalar_bytes[..])?;
    if bank.channel.as_deref() != Some("gg") {
        return Err("the scalar solution must identify gluon fusion".into());
    }
    let chart = &bank.point;
    let point = PhaseSpacePoint::from_invariants(
        chart.coordinates.each_ref().map(|v| v.to_f64()),
        1.,
        chart.higgs_mass_squared.to_f64().sqrt(),
        orientation,
    )?;
    let process = EvanescentProcess::new()?;
    let mut labels = BTreeMap::new();
    let mut groups: [Vec<_>; 7] = Default::default();
    for graph in process.diagrams() {
        let route = route_diagram(graph)?;
        let cyclic_pdgs: BTreeSet<_> = route
            .edges
            .iter()
            .filter(|e| e.slot.is_some())
            .map(|e| e.pdg.abs())
            .collect();
        let pdg = cyclic_pdgs
            .first()
            .copied()
            .filter(|x| cyclic_pdgs.len() == 1 && (1..=6).contains(x));
        groups[pdg.unwrap_or(0) as usize].push(graph.name().to_owned());
        if labels.insert(graph.name().to_owned(), pdg).is_some() {
            return Err("duplicate graph in the one-loop flavour partition".into());
        }
    }
    let held_out: BTreeMap<String, Option<i64>> = serde_json::from_str(include_str!(
        "../benchmarks/renormalization/gg-one-loop-closed-pdgs.json"
    ))?;
    if labels != held_out || groups.each_ref().map(Vec::len) != [108, 6, 6, 6, 6, 6, 26] {
        return Err(
            "routed flavour classification disagrees with the archived 164-graph manifest".into(),
        );
    }
    let mut rows = Vec::new();
    for (pdg, names) in groups.iter().enumerate() {
        let t = Instant::now();
        let weights = process.project_subset(&point, names, EvanescentColour::All)?;
        let measured = weights.bare_from_solution(
            chart,
            &bank.masters,
            &bank,
            "ordered physical gg scalar solution",
            1.,
        )?;
        rows.push(json!({"closed_pdg":(pdg!=0).then_some(pdg), "labels":names,
                         "bare":measured,"seconds":t.elapsed().as_secs_f64()}));
    }
    let tree = GgBorn::from_point(&point)?;
    // The light sum is a finite massless commutator with weight −2T_F/3
    // at ε⁰. Its evanescent density starts at ε¹. It has no bare pole.
    let exact_light = tree.cdr_commutator_interference()?[1] * (-1. / 3.);
    let result = json!({"schema":"ttH-gg-bare-external-flavour-partition-v2",
        "observable":"CDR minus HV, signed doubled bare one-loop/Born spin and colour interference in top-mass units; alpha_s/(4 pi) stripped, mu=mt, physical +i0",
        "event":bank.event,"orientation":sign,"scalar_member_sha256":scalar_hash,
        "scalar_point":{"h":chart.higgs_mass_squared.to_string(),
                        "coordinates":chart.coordinates.each_ref().map(ToString::to_string)},
        "first_scalar_power":bank.first_power,
        "last_scalar_power":bank.last_power,"scalar_columns":bank.masters.len(),
        "scalar_working_bits":bank.working_bits, "scalar_verified_digits":bank.verified_digits,
        "exact_one_light_bare_epsilon_one":exact_light, "groups":rows,"seconds":start.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(std::io::stdout().lock(), &result)?;
    println!();
    Ok(())
}
