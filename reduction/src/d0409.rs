//! Fixed-prime, ordinary momentum-space IBP for the eight-line native gg graph D0409.
pub mod e12;
mod extension;
mod reference;
mod top_sector;

use crate::two_loop_nf::GeneratedRows;
use reference::{Mod, Reference, Row};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::tensors::sparse::{LuLMode, SparseRowReducer};

const N: usize = 11;
type Powers = [i16; N];
type Sparse = Vec<(usize, u64)>;
const VARIABLES: [&str; 7] = ["d", "h", "s", "t13", "t14", "t23", "t24"];
const GRAPH: &str = include_str!("../fixtures/two-loop-gg-d0409-source.json");
const D: &str = "37/10";
const PRIME: u64 = 1_000_000_007;
const CHECK_PRIME: u64 = 1_000_000_009;
const SCALAR_NAMES: [&str; 11] = [
    "k^2", "l^2", "2k.l", "2k.p1", "2k.p2", "2k.t", "2k.tb", "2l.p1", "2l.p2", "2l.t", "2l.tb",
];
const VECTOR_NAMES: [&str; 6] = ["k", "l", "p1", "p2", "t", "tb"];

#[derive(Deserialize, Serialize, Clone)]
struct Edge {
    edge: usize,
    loops: [i64; 2],
    shift: [i64; 4],
    massless: bool,
    pdg: i64,
    source: Option<usize>,
    target: Option<usize>,
    external: bool,
}
#[derive(Deserialize)]
struct Graph {
    id: String,
    name: String,
    edges: Vec<Edge>,
}
#[derive(Deserialize, Serialize)]
struct Event {
    id: String,
    hash: String,
    chart: [String; 6],
    coordinates: [String; 6],
}
#[derive(Deserialize)]
struct Input {
    native_graph: Graph,
    physical_point: Event,
    native_record_sha256: String,
    numerator_sha256: String,
}
#[derive(Deserialize)]
struct Numerator {
    native_id: String,
    rows: Vec<Request>,
    helicity_index: usize,
    ordered_colour_index: usize,
    source_numerator_sha256: String,
    exact_kinematic_chart: [String; 6],
}
#[derive(Deserialize, Serialize, Clone)]
struct Request {
    powers: Powers,
    isp_monomial: [i16; 3],
    epsilon_coefficients: [[f64; 2]; 3],
}
#[derive(Clone, Serialize)]
struct Target {
    column: usize,
    free: Sparse,
}
struct Solved {
    pivots: Vec<usize>,
    targets: Vec<Target>,
    unresolved: Vec<Powers>,
    echelon_nonzeros: usize,
    seconds: f64,
}

fn source(edges: &[Edge]) -> Result<String, String> {
    let mut props = Vec::new();
    for (line, edge) in edges.iter().enumerate() {
        let mut momentum = String::new();
        for (&n, name) in edge.loops.iter().chain(&edge.shift).zip(VECTOR_NAMES) {
            for _ in 0..n.unsigned_abs() {
                if n < 0 {
                    momentum.push('-');
                } else if !momentum.is_empty() {
                    momentum.push('+');
                }
                momentum.push_str(name);
            }
        }
        if momentum.is_empty() {
            return Err("zero native momentum".into());
        }
        let mass = if edge.massless { "" } else { "-1" };
        props.push(format!("prop(P{},({momentum})^2{mass},1)", line + 1));
    }
    Ok(format!(
        concat!(
            "I(name(d0409),loops(k,l),externals(p1,p2,t,tb),parameters(d,h,s,t13,t14,t23,t24),dimension(d),{},",
            "prop(Z1,2*sp(l,p2),0),prop(Z2,2*sp(l,t),0),prop(Z3,2*sp(l,tb),0),",
            "gram(p1,p1,0),gram(p2,p2,0),gram(t,t,1),gram(tb,tb,1),gram(p1,p2,s/2),",
            "gram(p1,t,(1-t13)/2),gram(p1,tb,(1-t14)/2),gram(p2,t,(1-t23)/2),gram(p2,tb,(1-t24)/2),",
            "gram(t,tb,(h+2-s-t13-t14-t23-t24)/2))"
        ),
        props.join(",")
    ))
}

fn top(isp: [i16; 3]) -> Powers {
    let mut n = [1; N];
    n[8..].copy_from_slice(&isp.map(|v| -v));
    n
}
fn grid(degree: i16) -> Vec<Powers> {
    let mut out = vec![];
    for r in 0..=degree {
        for a in 0..=r {
            for b in 0..=r - a {
                out.push(top([a, b, r - a - b]));
            }
        }
    }
    out
}
fn seeds() -> Vec<Powers> {
    let mut out = grid(3);
    for j in 0..8 {
        for mut n in grid(1) {
            n[j] = 0;
            out.push(n);
        }
    }
    out
}
// Topology first, then dots, total numerator rank, and finally a fixed index tie break.
fn cost(n: Powers) -> (usize, i16, i16, Powers) {
    (
        n[..8].iter().filter(|&&a| a > 0).count(),
        n.iter().map(|a| (*a - 1).max(0)).sum(),
        n.iter().map(|a| (-*a).max(0)).sum(),
        n,
    )
}
fn column_order(rows: &[Row], priority: &[Powers]) -> Vec<Powers> {
    let mut cols = rows
        .iter()
        .flat_map(|r| r.keys().copied())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    cols.sort_by_key(|n| {
        (
            priority
                .iter()
                .position(|p| p == n)
                .unwrap_or(priority.len()),
            Reverse(cost(*n)),
        )
    });
    cols
}
fn columns_lookup(cols: &[Powers]) -> BTreeMap<Powers, usize> {
    cols.iter().enumerate().map(|(i, &n)| (n, i)).collect()
}
fn encode(r: &Row, index: &BTreeMap<Powers, usize>) -> Sparse {
    let mut v = r.iter().map(|(n, &c)| (index[n], c)).collect::<Vec<_>>();
    v.sort_unstable_by_key(|p| p.0);
    v
}

fn solve(
    p: u64,
    cols: &[Powers],
    rows: &[Sparse],
    requests: &[Powers],
    heldout: &[Sparse],
) -> Result<Solved, String> {
    let t = Instant::now();
    let f = Zp64::new(p);
    let mut r = SparseRowReducer::new(cols.len() as u32, f.clone(), LuLMode::None);
    for row in rows {
        let (js, cs): (Vec<_>, Vec<_>) = row
            .iter()
            .map(|&(j, c)| (j as u32, f.to_element(c)))
            .unzip();
        r.add_row(&cs, &js);
    }
    for row in heldout {
        let (js, cs): (Vec<_>, Vec<_>) = row
            .iter()
            .map(|&(j, c)| (j as u32, f.to_element(c)))
            .unzip();
        if r.add_row(&cs, &js).is_some() {
            return Err("held-out differential contraction has a nonzero residual".into());
        }
    }
    let echelon_nonzeros = r.u_nnz();
    r.back_substitute();
    let pivots = r
        .pivots()
        .iter()
        .enumerate()
        .filter_map(|(i, row)| row.map(|_| i))
        .collect::<Vec<_>>();
    let index = columns_lookup(cols);
    let mut targets = Vec::new();
    let mut unresolved = Vec::new();
    for n in requests {
        let Some(&col) = index.get(n) else {
            unresolved.push(*n);
            continue;
        };
        let Some(row) = r.pivots()[col] else {
            unresolved.push(*n);
            continue;
        };
        let u = r.u();
        let k = row as usize;
        let mut free = vec![];
        let mut normalized = false;
        for i in u.row_ptrs()[k]..u.row_ptrs()[k + 1] {
            let j = u.col_idcs()[i] as usize;
            let c = f.from_element(&u.values()[i]);
            if j == col {
                normalized = c == 1;
                continue;
            }
            if r.pivots()[j].is_some() {
                return Err("back substitution retained a pivot column".into());
            }
            free.push((j, p - c));
        }
        if !normalized {
            return Err("unexpected pivot normalization".into());
        }
        targets.push(Target { column: col, free });
    }
    Ok(Solved {
        pivots,
        targets,
        unresolved,
        echelon_nonzeros,
        seconds: t.elapsed().as_secs_f64(),
    })
}

struct Sample {
    rows: Vec<Row>,
    heldout: Vec<Row>,
    heldout_ids: Vec<Value>,
    point: [u64; 7],
    targets: Vec<Powers>,
    timing: Value,
}
fn sample(
    generator: &GeneratedRows<N>,
    e: &Event,
    edges: &[Edge],
    training: &[Powers],
    p: u64,
    targets: &[Powers],
) -> Result<Sample, String> {
    let f = Zp64::new(p);
    let arithmetic = Mod(p);
    let coordinates = std::iter::once(D)
        .chain(e.coordinates.iter().map(String::as_str))
        .map(|r| arithmetic.rational(r))
        .collect::<Result<Vec<_>, _>>()?;
    let point = <[u64; 7]>::try_from(coordinates).map_err(|_| "invalid coordinate rank")?;
    let z = point.map(|v| f.to_element(v));
    let direct = Reference::new(arithmetic, point, edges)?;
    let mut rows = vec![];
    let mut native_time = 0.;
    let mut independent_time = 0.;
    let mut generate = |seed: Powers, ord: usize| -> Result<Row, String> {
        let t = Instant::now();
        let r = generator
            .row(&f, &z, seed, &[(ord, 1)])?
            .into_iter()
            .map(|(n, c)| (n, f.from_element(&c)))
            .collect();
        native_time += t.elapsed().as_secs_f64();
        let t = Instant::now();
        let expected = direct.row(seed, ord);
        if r != expected {
            return Err(format!(
                "direct differentiation disagrees at p={p}, seed={seed:?}, operator={ord}: native={r:?}, independent={expected:?}"
            ));
        }
        independent_time += t.elapsed().as_secs_f64();
        Ok(r)
    };
    for &seed in training {
        for ord in 0..12 {
            rows.push(generate(seed, ord)?);
        }
    }
    // Distinct untrained seeds with one dot and up to four ISP powers.
    let mut fresh = vec![];
    for j in 0..8 {
        let mut n = top([1, (j % 3) as i16, 1]);
        n[j] = 2;
        fresh.push(n);
        for ord in 0..12 {
            generate(n, ord)?;
        }
    }
    // Held-out ordinary contractions along v1+2*v2 are assembled solely by the independent
    // derivative. They test the solved subspace; the fresh dotted seeds above test the generator.
    let mut heldout = vec![];
    let mut heldout_ids = vec![];
    for (i, &seed) in training.iter().step_by(5).enumerate() {
        let derivative = i % 2;
        let a = 2 * ((i + 1) % 6) + derivative;
        let b = 2 * ((i + 3) % 6) + derivative;
        let mut r = direct.row(seed, a);
        for (n, c) in direct.row(seed, b) {
            let x = r.entry(n).or_default();
            *x = (*x + 2 * c) % p;
        }
        r.retain(|_, c| *c != 0);
        heldout.push(r);
        heldout_ids.push(json!({"seed":seed,"ordinals_and_weights":[[a,1],[b,2]]}));
    }
    Ok(Sample {
        rows,
        heldout,
        heldout_ids,
        point,
        targets: targets.to_vec(),
        timing: json!({"rustred_native_generation_seconds_including_fresh_seeds":native_time,
        "independent_generation_and_comparison_seconds":independent_time,"independently_compared_training_rows":training.len()*12,
        "independently_compared_fresh_dotted_rows":fresh.len()*12,"fresh_dotted_seeds":fresh}),
    })
}

/// Produce the fixed-prime portable matrix and separate independent two-prime measurement.
pub fn campaign(numerator_json: &str) -> Result<(Value, Value, Value), String> {
    let total = Instant::now();
    let input: Input = serde_json::from_str(GRAPH).map_err(|e| e.to_string())?;
    let numer: Numerator = serde_json::from_str(numerator_json).map_err(|e| e.to_string())?;
    let g = input.native_graph;
    let mut edges = g
        .edges
        .into_iter()
        .filter(|e| !e.external)
        .collect::<Vec<_>>();
    edges.sort_by_key(|e| e.edge);
    if g.id != numer.native_id
        || g.name != "D0409"
        || input.physical_point.coordinates != numer.exact_kinematic_chart
        || edges.iter().map(|e| e.edge).ne(5..13)
        || input
            .physical_point
            .chart
            .iter()
            .map(String::as_str)
            .ne(VARIABLES[1..].iter().copied())
    {
        return Err("native D0409 graph, event or edge order mismatch".into());
    }
    let map = reference::linear_map(&edges);
    let det = reference::determinant(map);
    if det != 1 {
        return Err(format!(
            "expected a unimodular coordinate completion, determinant={det}"
        ));
    }
    let compact = source(&edges)?;
    let started = Instant::now();
    let gen_rows = GeneratedRows::<N>::compile(&compact, &VARIABLES, 12)?;
    let compile_time = started.elapsed().as_secs_f64();
    let selected = [[0, 1, 0], [0, 0, 1], [1, 0, 0], [0, 2, 0], [0, 1, 1]]
        .into_iter()
        .map(top)
        .collect::<Vec<_>>();
    let audited = selected
        .iter()
        .map(|n| {
            numer
                .rows
                .iter()
                .find(|r| {
                    &r.powers == n
                        && r.epsilon_coefficients[0][0].hypot(r.epsilon_coefficients[0][1]) > 1.
                })
                .ok_or("physical scalar projection absent or numerically zero")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let training = seeds();
    let s = sample(
        &gen_rows,
        &input.physical_point,
        &edges,
        &training,
        PRIME,
        &selected,
    )?;
    let independent = sample(
        &gen_rows,
        &input.physical_point,
        &edges,
        &training,
        CHECK_PRIME,
        &selected,
    )?;
    let cols = column_order(&s.rows, &[]);
    let index = columns_lookup(&cols);
    let encoded = s.rows.iter().map(|r| encode(r, &index)).collect::<Vec<_>>();
    let natural = solve(PRIME, &cols, &encoded, &selected, &[])?;
    // Requested-priority ordering is used only when the finite conventional seed box leaves
    // a requested integral free. Both ranks and surviving targets are reported.
    let use_priority = !natural.unresolved.is_empty();
    let cols = if use_priority {
        column_order(&s.rows, &selected)
    } else {
        cols
    };
    let lookup = columns_lookup(&cols);
    if s.rows
        .iter()
        .zip(&independent.rows)
        .any(|(r, v)| r.keys().ne(v.keys()))
    {
        return Err("second-prime row support changed".into());
    }
    let export = s
        .rows
        .iter()
        .map(|r| encode(r, &lookup))
        .collect::<Vec<_>>();
    let check = independent
        .rows
        .iter()
        .map(|r| encode(r, &lookup))
        .collect::<Vec<_>>();
    let hrows = s
        .heldout
        .iter()
        .map(|r| encode(r, &lookup))
        .collect::<Vec<_>>();
    let second_heldout = independent
        .heldout
        .iter()
        .map(|r| encode(r, &lookup))
        .collect::<Vec<_>>();
    let full = solve(PRIME, &cols, &export, &s.targets, &hrows)?;
    let second = solve(
        CHECK_PRIME,
        &cols,
        &check,
        &independent.targets,
        &second_heldout,
    )?;
    if full.pivots != second.pivots
        || full.targets.len() != second.targets.len()
        || full.unresolved != second.unresolved
        || full.targets.iter().zip(&second.targets).any(|(a, b)| {
            a.column != b.column || a.free.iter().map(|e| e.0).ne(b.free.iter().map(|e| e.0))
        })
    {
        return Err("second-prime pivot or target support mismatch".into());
    }
    if full.targets.is_empty() {
        return Err("no requested finite-system reduction found".into());
    }
    let target_detail=full.targets.iter().map(|t|json!({"powers":cols[t.column],"column":t.column,"terms":t.free.len(),
        "terms_with_all_eight_lines":t.free.iter().filter(|&&(j,_)|cols[j][..8].iter().all(|&a|a>0)).count(),
        "terms_above_target_complexity":t.free.iter().filter(|&&(j,_)|cost(cols[j])>cost(cols[t.column])).count()})).collect::<Vec<_>>();
    let mut by_lines = BTreeMap::new();
    for (j, n) in cols.iter().enumerate() {
        if full.pivots.binary_search(&j).is_err() {
            *by_lines.entry(cost(*n).0).or_insert(0) += 1;
        }
    }
    let target_support = second
        .targets
        .iter()
        .map(|t| json!({"column":t.column,"free":t.free}))
        .collect::<Vec<_>>();
    let rowids = training
        .iter()
        .flat_map(|n| (0..12).map(move |o| (n, o)))
        .collect::<Vec<_>>();
    let (extra, extra_stats) = extension::measure(
        &gen_rows,
        &edges,
        &training,
        &cols,
        &export,
        &check,
        &s,
        &independent,
    )?;
    let signed = json!({"native_name":g.name,"native_id":g.id,"internal_edges":edges,"native_record_sha256":input.native_record_sha256,
        "bound_numerator_file_sha256":input.numerator_sha256,"input_numerator_blake3":blake3::hash(numerator_json.as_bytes()).to_hex().to_string(),"native_cartesian_coefficient_sha256":numer.source_numerator_sha256,
        "numerator_input":"benchmarks/two-loop-D0409-scalar-requests.json","helicity_index":numer.helicity_index,"ordered_colour_index":numer.ordered_colour_index,
        "physical_isp_targets":audited,"metric":"+---","external_basis":["incoming p1","incoming p2","outgoing t","outgoing tb"],
        "mt_squared":1,"line_order":"Native edge 5 through edge 12 with q^2-m^2, followed by 2l.p2, 2l.t, 2l.tb.",
        "loop_scalar_basis":SCALAR_NAMES,"linear_coordinate_map":map,"linear_coordinate_determinant":det,"rustred_source":compact,
        "rustred_git":"af92d53d7db0a6c53e1b14c98bbce10569c8edd4","symbolica_git":"394f6e16d97823ac3920e95a5537741a26622dcd"});
    let fixture = json!({"schema":"pp-tth.d0409.sparse-ibp.v1","signed_provenance":signed,"prime":PRIME,"dimension":D,"physical_point":input.physical_point,
        "coordinate_order":VARIABLES,"coordinate_residues":s.point,"columns":cols,"rows":export,"row_seed_and_operator":rowids,
        "operator_order":"ordinal = 2 * contraction_index + differentiated_loop; contractions [k,l,p1,p2,t,tb]; derivatives [k,l]",
        "column_order":if use_priority {"Five requested numerator targets in the stated order, then descending (number of distinct physical lines, dots, total numerator degree, signed index tuple)."}else{"Descending (number of distinct physical lines, dots, total numerator degree, signed index tuple)."},
        "rank":full.pivots.len(),"pivot_columns":full.pivots,"targets":full.targets,"heldout_rows":hrows,"heldout_row_provenance":s.heldout_ids,
        "fixed_column_extension":extra,"relation":"For each target, I[columns[column]] equals the sum of free coefficients times the indexed integrals modulo prime. Each input/heldout row sums to zero.",
        "scope":"Finite seed system with all shifted integral terms retained. Free columns are unresolved integrals."});
    let metrics = json!({"schema":"pp-tth.d0409.sparse-ibp-evidence.v1","setup_seconds":compile_time,"rustred":"ParametricIbpGenerator::prepare_ordinary_ibp",
        "solver":"Symbolica SparseRowReducer<Zp64> forward elimination and full back substitution, the sparse elimination engine used by RustRed",
        "physical_point":input.physical_point,"dimension":D,"seeds":training.len(),"training_rows":export.len(),"columns":cols.len(),
        "nonzeros":export.iter().map(Vec::len).sum::<usize>(),"rank":full.pivots.len(),"free_columns_by_physical_line_count":by_lines,
        "seed_bounds":"All 20 eight-line undotted seeds with ISP degree <=3, and four undotted seeds of degree <=1 for each of the eight one-line pinches.",
        "conventional_order":{"rank":natural.pivots.len(),"solved_requests":natural.targets.len(),"unresolved_requests":natural.unresolved,"solve_seconds":natural.seconds},
        "first_prime":{"prime":PRIME,"point":s.point,"checks":s.timing,"elimination_seconds":full.seconds,"forward_nonzeros":full.echelon_nonzeros,"target_maps":target_detail,"unresolved_requests":full.unresolved},
        "second_prime":{"prime":CHECK_PRIME,"point":independent.point,"checks":independent.timing,"elimination_seconds":second.seconds,"rank":second.pivots.len(),
        "identical_pivots_and_target_support":true,"target_maps":target_support},
        "heldout_subspace_check":"Independent explicit derivative along a linear combination of two vector directions at a training seed. Fresh dotted seeds compare the two row generators separately, outside the training matrix.",
        "fixed_column_extension":extra_stats,"heldout_linear_combinations":hrows.len(),"selected_physical_requests":audited,"numerator_requests_in_input":numer.rows.len(),
        "elapsed_seconds_before_export":total.elapsed().as_secs_f64()});
    let top_pinch = top_sector::certify(&gen_rows, &edges, &input.physical_point, &numer)?;
    Ok((fixture, metrics, top_pinch))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signed_source_resolves_internal_edges_with_open_external_ends() {
        let input: Input = serde_json::from_str(GRAPH).unwrap();
        let internal: Vec<_> = input
            .native_graph
            .edges
            .iter()
            .filter(|e| !e.external)
            .collect();
        assert_eq!(internal.len(), 8);
        assert!(
            internal
                .iter()
                .all(|e| e.source.is_some() && e.target.is_some())
        );
        let external: Vec<_> = input
            .native_graph
            .edges
            .iter()
            .filter(|e| e.external)
            .collect();
        assert_eq!(external.len(), 5);
        assert!(
            external
                .iter()
                .all(|e| e.source.is_some() ^ e.target.is_some())
        );
        let numerator: Numerator = serde_json::from_str(include_str!(
            "../../benchmarks/two-loop-D0409-scalar-requests.json"
        ))
        .unwrap();
        assert_eq!(
            input.physical_point.coordinates,
            numerator.exact_kinematic_chart
        );
        assert_eq!(input.native_graph.id, numerator.native_id);
    }
}
