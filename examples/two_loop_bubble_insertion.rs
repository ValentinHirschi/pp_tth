//! Replay the light-bubble subintegration on generated qqbar and gg pentagons.
//! To rebuild the input fixture, pass --inventory QQ.jsonl GG.jsonl and save stdout.
#[path = "two_loop_bubble_insertion/quadrature.rs"]
mod quadrature;
use pp_tth::{
    amplitude::C64,
    contraction::{TwoLoopEdge, TwoLoopGraphInfo},
    families::Mass,
    two_loop::bubble_insertion::{BubbleInsertion, dressed_gluon, penta_bubble_t2_poles},
    two_loop::routing::RoutedGraph,
};
use quadrature::{EXTERNAL, V, Vector, W, gamma, gauss};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader},
};

#[derive(Serialize, Deserialize)]
struct Witness {
    channel: String,
    #[serde(default)]
    inventory_scope: String,
    inventory_graphs: usize,
    nonfactorizing_bubble_graphs: usize,
    bubble_graphs_by_outer_propagator_count: BTreeMap<usize, usize>,
    five_point_pentagon_graphs: usize,
    graph: TwoLoopGraphInfo,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    opposite_insertion: Option<TwoLoopGraphInfo>,
}

fn load_graphs(path: &str) -> Result<(String, Vec<TwoLoopGraphInfo>), String> {
    let reader = BufReader::new(File::open(path).map_err(|e| e.to_string())?);
    if path.ends_with(".jsonl") {
        let mut graphs = vec![];
        for line in reader.lines() {
            let line = line.map_err(|e| e.to_string())?;
            if !line.trim_start().starts_with('{') {
                continue;
            }
            let mut item: serde_json::Value =
                serde_json::from_str(&line).map_err(|e| e.to_string())?;
            graphs.push(serde_json::from_value(item["graph"].take()).map_err(|e| e.to_string())?);
        }
        return Ok(("coupled single closed-light-trace contraction inventory, one representative massless flavour".into(),graphs));
    }
    let mut doc: serde_json::Value = serde_json::from_reader(reader).map_err(|e| e.to_string())?;
    if doc["active_light_flavours"] != 1 {
        return Err("expected a one-representative-flavour inventory".into());
    }
    let routes: Vec<RoutedGraph> =
        serde_json::from_value(doc["routes"].take()).map_err(|e| e.to_string())?;
    let graphs = routes
        .into_iter()
        .map(|r| {
            let mut vertices = BTreeSet::new();
            let mut directions = BTreeSet::new();
            let mut denominators = BTreeSet::new();
            let mut loop_propagators = 0;
            let mut internal_bridges = 0;
            let edges = r
                .edges
                .iter()
                .map(|e| {
                    let [a, b, x, y, z, w] = e.coeff;
                    if [a, b] == [0, 0] {
                        internal_bridges += 1;
                    } else {
                        vertices.extend([e.source, e.target]);
                        loop_propagators += 1;
                        let sign = if a != 0 { a.signum() } else { b.signum() };
                        directions.insert([a * sign, b * sign]);
                        denominators.insert((e.coeff.map(|x| x * sign), e.mass));
                    }
                    TwoLoopEdge {
                        edge: e.edge,
                        pdg: e.pdg,
                        loops: [a, b],
                        shift: [x, y, z, w],
                        external: false,
                        massless: e.mass == Mass::Zero,
                        source: Some(e.source),
                        target: Some(e.target),
                        external_index: None,
                    }
                })
                .collect();
            let external_attachments = r
                .external_vertices
                .into_iter()
                .filter(|v| vertices.contains(v))
                .collect::<BTreeSet<_>>()
                .len();
            TwoLoopGraphInfo {
                id: r.id,
                name: r.name,
                closed_quark_flavours: r
                    .fermions
                    .iter()
                    .filter(|c| c.external.is_empty())
                    .map(|c| c.pdg)
                    .collect(),
                closed_quark_edges: r
                    .fermions
                    .iter()
                    .filter(|c| c.external.is_empty())
                    .map(|c| c.edges.clone())
                    .collect(),
                loop_directions: directions.into_iter().collect(),
                loop_propagators,
                internal_bridges,
                loop_denominators: denominators.len(),
                external_attachments,
                edges,
            }
        })
        .collect();
    Ok(("full generated linear-light inventory, one representative massless flavour, with all internal edges and labelled external attachments".into(),graphs))
}

fn select(channel: &str, path: &str) -> Result<Witness, String> {
    let (scope, graphs) = load_graphs(path)?;
    let (mut total, mut by_tail, mut five_point) = (0, BTreeMap::<usize, usize>::new(), 0);
    let mut chosen = None;
    let mut opposite_insertion = None;
    let mut seen = BTreeSet::new();
    for graph in graphs {
        if channel == "qqbar" && graph.id == "e5b7ba44f2f025620a19cae1719f3aed" {
            opposite_insertion = Some(graph.clone());
        }
        if !seen.insert(graph.id.clone()) {
            return Err(format!("duplicate graph {}", graph.id));
        }
        total += 1;
        let Some(b) = BubbleInsertion::identify(&graph) else {
            continue;
        };
        let n = b.other_outer_lines.len() + 1;
        *by_tail.entry(n).or_default() += 1;
        let unique: BTreeSet<_> = b
            .other_outer_lines
            .iter()
            .map(|line| (line.shift, line.massless))
            .chain([([0; 4], true)])
            .collect();
        if n != 5 || unique.len() != 5 || b.external_attachments != 5 || !b.tree_edges.is_empty() {
            continue;
        }
        five_point += 1;
        let massless = b
            .other_outer_lines
            .iter()
            .filter(|line| line.massless)
            .count();
        // This gg ordering is independently present in the archived two-loop
        // graph GL2029 and in the generated one-loop pentagon D098.
        let wanted = [[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, -1], [1, 1, 0, -1]]
            .into_iter()
            .collect::<BTreeSet<_>>();
        let archived = channel == "gg"
            && massless == 0
            && [-1, 1].into_iter().any(|s| {
                b.other_outer_lines
                    .iter()
                    .map(|l| l.shift.map(|x| s * x))
                    .collect::<BTreeSet<_>>()
                    == wanted
            });
        // The independent qqbar native numerator benchmark has the pentagon
        // with these two distinct massless spectators and two massive ones.
        let qq_control = channel == "qqbar" && graph.id == "5fc4953de640d93c3a63d5e6da35d5b3";
        let key = (
            !(archived || qq_control),
            massless,
            graph.name.clone(),
            graph.id.clone(),
        );
        if chosen.as_ref().is_none_or(|(k, _)| key < *k) {
            chosen = Some((key, graph));
        }
    }
    let graph = chosen
        .ok_or_else(|| format!("no irreducible dressed pentagon in {path}"))?
        .1;
    Ok(Witness {
        channel: channel.into(),
        inventory_scope: scope,
        inventory_graphs: total,
        nonfactorizing_bubble_graphs: by_tail.values().sum(),
        bubble_graphs_by_outer_propagator_count: by_tail,
        five_point_pentagon_graphs: five_point,
        graph,
        opposite_insertion,
    })
}

fn trace_metric(eps: f64, s: f64) -> C64 {
    // Independent unintegrated Feynman-parameter trace. (-s x(1-x)-i0)
    // determines the complex argument at each node, including the cut side.
    let mut coefficient = C64::new(0., 0.);
    for (t, w) in gauss(48) {
        let theta = 0.5 * std::f64::consts::PI * t;
        let x = theta.sin().powi(2);
        let cx = theta.cos().powi(2);
        let b = x * cx;
        let j = std::f64::consts::PI * theta.sin() * theta.cos();
        let re = -s * b;
        let arg = (-0.0f64).atan2(re);
        let ang = -eps * arg;
        coefficient += C64::new(ang.cos(), ang.sin()) * (w * j * b * re.abs().powf(-eps));
    }
    coefficient * (-8. * 0.5 * 5. * gamma(eps) / s)
}

fn check_cut(eps: f64, s: f64) -> Result<serde_json::Value, String> {
    let raw = trace_metric(eps, s);
    let device = dressed_gluon(eps, s, 5)?;
    let abs = |z: C64| z.re.hypot(z.im);
    let err = abs(device.metric - raw) / abs(raw);
    let ward = abs(device.metric + device.longitudinal * s) / abs(raw);
    if err > 2e-9 || ward > 2e-15 {
        return Err(format!(
            "fixed virtuality transverse tensor check failed {err:e}, {ward:e}"
        ));
    }
    Ok(
        json!({"epsilon":eps,"q_squared":s,"metric":device.metric,"longitudinal":device.longitudinal,
        "direct_trace_metric":raw,"relative_difference":err,"relative_ward_residual":ward,"effective_powers":device.effective_powers}),
    )
}

// Independently invert the affine native change of variables and evaluate
// the original directed edge momenta. Two spatial extra components test all
// three independent transverse scalar products of the original two loops.
fn original_propagators(
    graph: &TwoLoopGraphInfo,
    b: &BubbleInsertion,
    p: &[Vector; 4],
    q: [f64; 6],
    l: [f64; 6],
) -> BTreeMap<usize, f64> {
    let [lr, qr] = b.l_and_q_in_native_basis;
    let ext = |r: &[i16], i: usize| {
        if i < 4 {
            r.iter().zip(p).map(|(c, p)| f64::from(*c) * p[i]).sum()
        } else {
            0.
        }
    };
    let det = f64::from(lr[0] * qr[1] - lr[1] * qr[0]);
    let native: [[f64; 2]; 6] = std::array::from_fn(|i| {
        let l = l[i] - ext(&lr[2..], i);
        let q = q[i] - ext(&qr[2..], i);
        [
            (f64::from(qr[1]) * l - f64::from(lr[1]) * q) / det,
            (f64::from(lr[0]) * q - f64::from(qr[0]) * l) / det,
        ]
    });
    graph
        .edges
        .iter()
        .filter(|e| !e.external && e.loops != [0, 0])
        .map(|e| {
            let r: [f64; 6] = std::array::from_fn(|i| {
                f64::from(e.loops[0]) * native[i][0]
                    + f64::from(e.loops[1]) * native[i][1]
                    + ext(&e.shift, i)
            });
            let den = r[0] * r[0]
                - r[1..].iter().map(|a| a * a).sum::<f64>()
                - if e.massless { 0. } else { 1. };
            (e.edge, den)
        })
        .collect()
}

fn physical_integrands(
    graph: &TwoLoopGraphInfo,
    b: &BubbleInsertion,
) -> Result<Vec<serde_json::Value>, String> {
    use pp_tth::kinematics::PhaseSpacePoint;
    let archive: serde_json::Value =
        serde_json::from_str(include_str!("../benchmarks/one-loop-probes.json"))
            .map_err(|e| e.to_string())?;
    let rows = &archive["ttH_MadLoop"]["runs"][0]["momenta_E_px_py_pz_GeV"];
    let event = std::array::from_fn(|i| {
        std::array::from_fn(|j| rows[i][j].as_str().unwrap().parse::<f64>().unwrap())
    });
    let point = PhaseSpacePoint::new(event, 173.3, 125.).map_err(|e| e.to_string())?;
    let physical: [Vector; 4] =
        std::array::from_fn(|i| point.momenta()[i].map(|x| x / point.top_mass()));
    let mink = |a: Vector, b: Vector| a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    let mut out = vec![];
    for q6 in [
        [0.3, 0.4, 0.85, -0.1, 0., 0.],
        [1.8, -0.1, 0.4, 0.03, 0.19, -0.11],
    ] {
        let q = std::array::from_fn(|i| q6[i]);
        let l = [1.41, 0.25, 0.39, -0.53, -0.23, 0.17];
        let mu2 = q6[4] * q6[4] + q6[5] * q6[5];
        let s = mink(q, q) - mu2;
        let raw = original_propagators(graph, b, &physical, q6, l);
        let applied = b.physical_point(&physical, q, mu2, 1., 0.25, 5)?;
        let tail = b
            .other_outer_lines
            .iter()
            .map(|e| raw[&e.edge])
            .collect::<Vec<_>>();
        let inv_tail = 1. / tail.iter().product::<f64>();
        let square = |r: [f64; 6]| r[0] * r[0] - r[1..].iter().map(|x| x * x).sum::<f64>();
        let mut den_error = (raw[&b.light_edges[0]] - square(l))
            .abs()
            .max((raw[&b.light_edges[1]] - square(std::array::from_fn(|i| l[i] - q6[i]))).abs());
        for e in b.gluon_edges {
            den_error = den_error.max((raw[&e] - s).abs());
        }
        for (a, b) in applied.spectators.iter().zip(&tail) {
            den_error = den_error.max((a - b).abs());
        }
        let real_metric = mink(V, W);
        let real_long = mink(q, V) * mink(q, W);
        let tensor = applied.contract(C64::new(real_metric, 0.), C64::new(real_long, 0.));
        let independent = trace_metric(0.25, s) * ((real_metric - real_long / s) * inv_tail);
        let difference = tensor - independent;
        let err = difference.re.hypot(difference.im) / independent.re.hypot(independent.im);
        if !err.is_finite() || err > 2e-9 || den_error > 1e-12 {
            return Err("physical contracted insertion check failed".into());
        }
        out.push(json!({"archive_event":0,"epsilon":0.25,"q_in_top_units_with_transverse_components":q6,"q_squared":s,
            "native_propagators":raw,"spectator_denominators":tail,"maximum_original_routing_residual":den_error,
            "contracted_integrand":tensor,"direct_trace_integrand":independent,
            "relative_difference":err}));
    }
    Ok(out)
}

fn physical_t2_poles() -> Result<Vec<serde_json::Value>, String> {
    // Numerical AMFlow boundary and independent reference results from
    // arXiv:2312.08131v2, anc/T2/boundaries.m and benchmarks/s{1,2,3,4}.m,
    // master 18. Only the physical reference data are tabulated here.
    let controls = [
        (
            [
                562. / 11.,
                89. / 11.,
                -36. / 13.,
                305. / 3.,
                -52. / 21.,
                9. / 56.,
                360. / 197.,
            ],
            -7.659030263028581,
        ),
        (
            [
                19. / 3.,
                46. / 3.,
                -24. / 7.,
                383. / 5.,
                -61. / 28.,
                25. / 118.,
                97. / 896.,
            ],
            -4.931720030972495,
        ),
        (
            [
                124. / 3.,
                34. / 3.,
                -100. / 13.,
                518. / 5.,
                -36. / 5.,
                176. / 255.,
                37. / 9.,
            ],
            -6.833224881076399,
        ),
        (
            [47., 5., -25. / 12., 96., -23. / 49., 149. / 593., 62. / 61.],
            -5.931261032554329,
        ),
        (
            [73781., 74098., -82315., 307009., -76978., 29929., 15625.],
            -13.075149630101422,
        ),
    ];
    let reference_im = 4.7123889803846898577;
    controls.iter().enumerate().map(|(i,&(chart,re))|{
        let poles=penta_bubble_t2_poles(chart)?;
        let err=(poles.canonical_weight1.re-re).hypot(poles.canonical_weight1.im-reference_im);
        if poles.canonical_weight0!=C64::new(0.5,0.) || err>6e-15 {
            return Err(format!("published physical I18 disagrees at point {i}: {err:e}"));
        }
        Ok(json!({"point":format!("s{i}"),"chart":chart,"raw_measure_poles":poles,
            "published_weight0":[0.5,0.],"published_weight1":[re,reference_im],"weight1_absolute_difference":err}))
    }).collect()
}

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|x| x == "--inventory") {
        if args.len() != 3 {
            return Err("usage: --inventory QQ.jsonl GG.jsonl".into());
        }
        let input = [select("qqbar", &args[1])?, select("gg", &args[2])?];
        println!("{}", serde_json::to_string_pretty(&input).unwrap());
        return Ok(());
    }
    let fixture = args
        .first()
        .map(String::as_str)
        .unwrap_or("benchmarks/two-loop-bubble-graphs.json");
    let input: Vec<Witness> =
        serde_json::from_reader(File::open(fixture).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let checks = [0.125, 0.25, 0.4]
        .into_iter()
        .map(|e| [-3., 3.].map(|s| check_cut(e, s)))
        .flatten()
        .collect::<Result<Vec<_>, _>>()?;
    let mut channels = vec![];
    for witness in input {
        let b = BubbleInsertion::identify(&witness.graph)
            .ok_or("native graph does not contain an outer light-bubble insertion")?;
        if b.other_outer_lines
            .iter()
            .any(|line| !line.massless && line.pdg.abs() != 6)
        {
            return Err("expected only top or massless outer lines".into());
        }
        let r: Vec<Vector> = b
            .other_outer_lines
            .iter()
            .map(|line| {
                std::array::from_fn(|i| {
                    line.shift
                        .iter()
                        .zip(EXTERNAL)
                        .map(|(&s, v)| f64::from(s) * v[i])
                        .sum()
                })
            })
            .collect();
        let m2: Vec<_> = b
            .other_outer_lines
            .iter()
            .map(|line| if line.massless { 0. } else { 1. })
            .collect();
        let mut runs = vec![];
        let reversed_r = r.iter().copied().rev().collect::<Vec<_>>();
        let reversed_m2 = m2.iter().copied().rev().collect::<Vec<_>>();
        for eps in [0.25, 0.125] {
            let mid = quadrature::reduced(&r, &m2, eps, 20)?;
            let fine = quadrature::reduced(&r, &m2, eps, 30)?;
            let refined = quadrature::reduced(&r, &m2, eps, 48)?;
            let raw = quadrature::direct(&r, &m2, eps, 20, 12);
            // Reverse the simplex stick-breaking order for a second direct
            // comparison whose complete integration grids are independent.
            let independent = quadrature::direct(&reversed_r, &reversed_m2, eps, 26, 14);
            let errors = |a: &quadrature::Measurement, b: &quadrature::Measurement| {
                [
                    (a.metric - b.metric).abs() / b.metric.abs(),
                    (a.longitudinal - b.longitudinal).abs() / b.longitudinal.abs(),
                ]
            };
            let common = errors(&raw, &mid);
            let distinct = errors(&independent, &refined);
            let convergence = errors(&fine, &refined);
            if common.into_iter().any(|e| !e.is_finite() || e > 2e-6)
                || distinct
                    .into_iter()
                    .chain(convergence)
                    .any(|e| !e.is_finite() || e > 0.001)
            {
                return Err(format!(
                    "{} eps {eps} quadrature disagreement {common:?}, convergence {convergence:?}",
                    b.graph_id
                ));
            }
            runs.push(json!({"epsilon":eps,"reduced":[mid,fine,refined],"direct":raw,"direct_reversed_grid":independent,
                "same_outer_order_relative_difference":common,"order_30_to_48_relative_change":convergence,
                "independent_grids_relative_difference":distinct,
                "matched_outer_order_time_ratio":raw.wall_seconds/mid.wall_seconds}));
        }
        let physical = physical_integrands(&witness.graph, &b)?;
        channels.push(json!({"channel":witness.channel,"native_routing":b,"inventory_graphs":witness.inventory_graphs,"inventory_scope":witness.inventory_scope,
            "nonfactorizing_insertions":witness.nonfactorizing_bubble_graphs,"by_outer_propagator_count":witness.bubble_graphs_by_outer_propagator_count,
            "five_point_pentagons":witness.five_point_pentagon_graphs,"tail_euclidean_shifts":r,"tail_mass_squares":m2,
            "physical_subintegrated_tensor_controls":physical,"runs":runs}));
    }
    println!("{}",serde_json::to_string_pretty(&json!({"point":"Euclidean, four independent real external momenta, top mass = 1",
        "external_vectors":EXTERNAL,"test_currents":[V,W],"loop_measure":"d^Dq d^Dl/pi^D (Euclidean scalar integrals)",
        "metric_target":"1/[l^2(l-q)^2 q^2 product(P_i)]","longitudinal_target":"(q.v)(q.w)/[l^2(l-q)^2 (q^2)^2 product(P_i)]",
        "physical_sheet_tests":checks,"physical_penta_bubble_T2_I18":physical_t2_poles()?,"channels":channels})).unwrap());
    Ok(())
}
