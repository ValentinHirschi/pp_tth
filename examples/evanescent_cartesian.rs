//! Export boosted gluon-fusion numerators ahead of tensor reduction. The
//! input requires only a channel, an event name and six kinematic invariants.
use pp_tth::{
    contraction::{EvanescentColour, EvanescentProjector},
    families::{Channel, generate_diagrams, route_diagram, tt_h_model},
    kinematics::{Orientation, PhaseSpacePoint},
};
use serde::Deserialize;
use serde_json::json;
use std::{
    error::Error,
    fs::File,
    io::{self, Write},
};

#[derive(Deserialize)]
struct Input {
    event: String,
    channel: String,
    point: Chart,
}

#[derive(Deserialize)]
struct Chart {
    h: String,
    coordinates: [String; 5],
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .ok_or("supply a positive-orientation gluon event JSON, or the command flavours")?;
    let graphs = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?;
    if path == "flavours" {
        let mut labels = std::collections::BTreeMap::new();
        for graph in &graphs.diagrams {
            let routed = route_diagram(graph)?;
            let pdgs: std::collections::BTreeSet<_> = routed
                .edges
                .iter()
                .filter(|edge| edge.slot.is_some())
                .map(|edge| edge.pdg.abs())
                .collect();
            let fermion = pdgs
                .first()
                .copied()
                .filter(|pdg| pdgs.len() == 1 && (1..=6).contains(pdg));
            labels.insert(graph.name(), fermion);
        }
        println!("{}", serde_json::to_string_pretty(&labels)?);
        return Ok(());
    }
    let input: Input = serde_json::from_reader(io::BufReader::new(File::open(path)?))?;
    if input.channel != "gg" {
        return Err("expected a gluon-fusion event".into());
    }
    let to_f64 = |s: &str| {
        s.parse::<rug::Rational>()
            .map(|x| symbolica::prelude::Rational::from(x).to_f64())
    };
    let [s, t13, t14, t23, t24] = &input.point.coordinates;
    let point = PhaseSpacePoint::from_invariants(
        [
            to_f64(s)?,
            to_f64(t13)?,
            to_f64(t14)?,
            to_f64(t23)?,
            to_f64(t24)?,
        ],
        1.,
        to_f64(&input.point.h)?.sqrt(),
        Orientation::Positive,
    )?;
    let selected = args.collect::<Vec<_>>();
    let projector = EvanescentProjector::new(&point, EvanescentColour::All)?;
    let mut stream = io::BufWriter::new(io::stdout().lock());
    writeln!(
        stream,
        "{}",
        json!({"event":input.event,"momenta":point.momenta(),"chart":input.point.coordinates,
        "h":input.point.h,"source":"Joint CDR minus HV gg graph polynomials prior to scalar reduction, canonical K=(k0,kx,ky,kz), mu2 positive, m_t=mu=1",
        "powers":["k0","kx","ky","kz","mu2"],"epsilon_power_order":[0,1,2,3]})
    )?;
    for graph in graphs
        .diagrams
        .iter()
        .filter(|g| selected.is_empty() || selected.iter().any(|x| x == g.name()))
    {
        let mut terms = Vec::new();
        let (target, check) = projector.audited_graph_with_cartesian(graph, |powers, v| {
            if v.iter().any(|z| z.re != 0. || z.im != 0.) {
                terms.push((powers, v.map(|z| [z.re, z.im])));
            }
        })?;
        writeln!(
            stream,
            "{}",
            json!({"graph":graph.name(),"family":target.family,"denominator_powers":target.propagator_powers,
            "rank":target.check.rank,"terms":terms,"graph_holdout":check})
        )?;
        stream.flush()?;
    }
    Ok(())
}
