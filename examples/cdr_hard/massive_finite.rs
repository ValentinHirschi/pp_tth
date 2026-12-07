//! The finite closed-Higgs correction from massive triangles/boxes, with
//! finite OneLOop/COLLIER scalar input and an audited ε valuation.
use super::{full_comparison, ordered_scalar_bank};
use pp_tth::{
    contraction::EvanescentColour,
    families::route_diagram,
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::BankPoint,
    two_loop::closed_higgs_three_gluon::classify_parent,
    two_loop_ir::full_gluon::evanescent::EvanescentProcess,
};
use serde_json::{Value, json};
use std::{error::Error, path::Path, time::Instant};
use symbolica::prelude::Rational;

pub fn run(selected: &str) -> Result<(), Box<dyn Error>> {
    let start = Instant::now();
    let proc = EvanescentProcess::new()?;
    let mut labels = Vec::new();
    for g in proc.diagrams() {
        let route = route_diagram(g)?;
        if classify_parent(&route)?.is_some() {
            labels.push(route.name);
        }
    }
    if labels.len() != 20 {
        return Err("the 20 massive Higgs parents are required".into());
    }
    let source = Path::new("benchmarks/oracle");
    let regular = ordered_scalar_bank::OrderedBank::load(source)?;
    let literature = source.join("two_loop_gg");
    let chen = ordered_scalar_bank::OrderedBank::load_paths(
        &literature.join("ordered_scalar_pole_points.csv"),
        &literature.join("ordered_scalar_pole_errors.csv"),
        None,
    )?;
    let mut events = full_comparison::physical_events_with_charts()?;
    let (chart, authors) = full_comparison::published_event()?;
    events.push(("authors".into(), authors, chart));
    let points: Value = serde_json::from_str(include_str!(
        "../../benchmarks/oracle/two_loop/amplitude_points.json"
    ))?;
    for i in 1..=4 {
        let name = format!("chen{i}");
        let row = &points["points"][&name];
        let q = |s: &Value| -> Result<Rational, Box<dyn Error>> {
            Ok(Rational::from(
                s.as_str()
                    .ok_or("expected rational")?
                    .parse::<rug::Rational>()?,
            ))
        };
        let x = row["native_chart"]
            .as_array()
            .ok_or("missing chart")?
            .iter()
            .map(q)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .unwrap();
        let chart = BankPoint {
            coordinates: x,
            higgs_mass_squared: q(&row["higgs_mass_squared_over_mt_squared"])?,
        };
        let point = PhaseSpacePoint::from_invariants(
            chart.coordinates.each_ref().map(Rational::to_f64),
            1.,
            chart.higgs_mass_squared.to_f64().sqrt(),
            Orientation::Negative,
        )?;
        events.push((name, point, chart));
    }
    let mut reports = Vec::new();
    for (name, point, at) in events
        .into_iter()
        .filter(|(n, _, _)| selected == "all" || n == selected)
    {
        let projector =
            proc.project_subset(&point, &labels, EvanescentColour::AntisymmetricOctet)?;
        if projector.highest_master_power() > 0 {
            return Err(format!(
                "{name}: the exact massive spin shift must need only finite scalar integrals"
            )
            .into());
        }
        let measured = if name.starts_with("chen") {
            &chen
        } else {
            &regular
        };
        let mut series = measured.series(&name, "gg", projector.master_order())?;
        for row in &mut series {
            row.coefficients.retain(|p, _| *p <= 0);
            row.comparison_errors.retain(|p, _| *p <= 0);
        }
        let bare = projector.bare_supplied(
            &at,
            projector.master_order(),
            &series,
            "independent finite OneLOop and COLLIER measurements",
            1.,
        )?;
        let z = bare.signed[3];
        let at_top_mass = projector.bare_supplied(
            &at,
            projector.master_order(),
            &series,
            "independent finite OneLOop and COLLIER measurements",
            point.top_mass().powi(2),
        )?;
        let scale_difference = at_top_mass.signed[3] - z;
        let norm = 16. * std::f64::consts::PI.powi(2);
        reports.push(json!({"event":name,"top_mass":point.top_mass(),"from_masters_through":projector.highest_master_power(),
            "cdr_minus_hv_one_loop_epsilon_one_stripped":z,"cdr_minus_hv_one_loop_epsilon_one_unit_gs":z/norm,
            "cdr_minus_hv_one_loop_epsilon_one_unit_gs_scalar_error":bare.scalar_abs_error[3]/norm,
            "cdr_minus_hv_one_loop_epsilon_one_unit_gs_numerator_sensitivity":bare.numerator_roundoff_sensitivity[3]/norm,
            "mu_squared":1.,"difference_between_mu_mt_and_mu_one_unit_gs":scale_difference/norm,
            "independent_finite_scalars":bare}));
    }
    if reports.is_empty() {
        return Err("the requested finite scalar event is absent".into());
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"selected_colour":"[Ta,Tb] only","parents":labels,"events":reports,"seconds":start.elapsed().as_secs_f64()})
        )?
    );
    Ok(())
}
