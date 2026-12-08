use pp_tth::{
    contraction::{EvanescentColour, EvanescentProjector},
    families::{Channel, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    two_loop_ir::full_gluon::abelian::ordered_sum_weight,
};
use serde_json::json;
use std::{
    error::Error,
    io::{self, Write},
};

/// Export the unintegrated 48-graph coefficient with the two ordered
/// amplitudes summed on each side. No scalar integral values are required.
pub fn write(
    point: &PhaseSpacePoint,
    event: &str,
    coordinates: &[String; 5],
    h: &str,
) -> Result<(), Box<dyn Error>> {
    let graphs = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?;
    let projector =
        EvanescentProjector::new(point, EvanescentColour::OrderedWeights([[1., 1., 0.]; 2]))?;
    let mut stream = io::BufWriter::new(io::stdout().lock());
    let meta = json!({
        "event":event,"momenta":point.momenta(),"chart":coordinates,"h":h,
        "source":"Joint CDR minus HV gg graph polynomials prior to scalar reduction, canonical K=(k0,kx,ky,kz), mu2 positive, m_t=mu=1",
        "colour_projection":"pure one-loop coefficient multiplying (N²−1)/N²; ordered-sum external density with each graph's open-line Fierz weight included in the polynomial",
        "powers":["k0","kx","ky","kz","mu2"],"epsilon_power_order":[0,1,2,3]
    });
    writeln!(stream, "{meta}")?;
    let mut count = 0;
    for graph in &graphs.diagrams {
        let Some(weight) = ordered_sum_weight(&route_diagram(graph)?)? else {
            continue;
        };
        let mut terms = Vec::new();
        let (target, check) = projector.audited_graph_with_cartesian(graph, |powers, v| {
            if v.iter().any(|z| z.re != 0. || z.im != 0.) {
                terms.push((powers, v.map(|z| [weight * z.re, weight * z.im])));
            }
        })?;
        let row = json!({
            "graph":graph.name(),"family":target.family,"denominator_powers":target.propagator_powers,
            "rank":target.check.rank,"terms":terms,"graph_holdout":check,
            "colour_weight_applied_after_graph_holdout":weight
        });
        writeln!(stream, "{row}")?;
        count += 1;
    }
    if count != 48 {
        return Err("the pure abelian graph projection must contain 48 labels".into());
    }
    stream.flush()?;
    Ok(())
}
