//! Exhaustive scalar denominator inclusions, including pinches of the
//! eight-line graphs. All masks refer to fixed, ordered propagator slots.
use pp_tth::families::Mass;
use pp_tth::two_loop::{
    published_families::PaperFamily,
    routing::{Family, Propagator, RoutedEdge, RoutedGraph, embed_subset},
};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

pub fn orbits(labelled: &str, symmetric: &str, output: &str) -> Result<(), String> {
    let raw = super::read_inventory(labelled)?;
    let reps = super::read_inventory(symmetric)?;
    if raw.selection != "full-labelled" || reps.selection != "full-symmetrized" {
        return Err(
            "orbits expects the labelled and externally symmetrized full gg inventories".into(),
        );
    }
    let raw: BTreeSet<_> = raw.routes.into_iter().map(|g| g.family).collect();
    let reps: BTreeSet<_> = reps.routes.into_iter().map(|g| g.family).collect();
    let mut all = reps.clone();
    let compare = |s: &BTreeSet<Family>| json!({"families":s.len(),"labelled_families_missing_from_orbit":raw.difference(s).count(),"orbit_families_missing_from_labelled":s.difference(&raw).count()});
    let mut result = BTreeMap::from([("fixed", compare(&reps))]);
    for (name, beam, top) in [
        ("beam", true, false),
        ("top", false, true),
        ("joint_beam_and_top", true, true),
    ] {
        let mut sheet = reps.clone();
        for f in &reps {
            let crossed = f
                .propagators
                .iter()
                .copied()
                .map(|mut p| {
                    if beam {
                        p.coeff.swap(2, 3);
                    }
                    if top {
                        p.coeff.swap(4, 5);
                    }
                    p
                })
                .collect::<Vec<_>>();
            sheet.insert(Family::canonicalize(&crossed)?.0);
        }
        result.insert(name, compare(&sheet));
        all.extend(sheet);
    }
    result.insert("all_independent_crossings", compare(&all));
    std::fs::write(
        output,
        serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())
}

struct Chart {
    name: &'static str,
    beam: bool,
    top: bool,
    lines: Vec<Propagator>,
}
type Index = BTreeMap<Family, Vec<(usize, usize)>>;

fn kept(mask: usize, n: usize) -> impl Iterator<Item = usize> {
    (0..n).filter(move |i| mask & (1 << i) != 0)
}

fn family(lines: &[Propagator], mask: usize) -> Option<Family> {
    let active = kept(mask, lines.len())
        .map(|i| lines[i])
        .collect::<Vec<_>>();
    Family::canonicalize(&active).ok().map(|(f, _)| f)
}

fn catalogue() -> (Vec<Chart>, Index) {
    let mut charts = Vec::new();
    let mut index = Index::new();
    for paper in [PaperFamily::PentaBox, PaperFamily::PentaBubble] {
        for beam in [false, true] {
            for top in [false, true] {
                let lines = paper.propagators()[..paper.physical_lines()]
                    .iter()
                    .copied()
                    .map(|mut p| {
                        if beam {
                            p.coeff.swap(2, 3);
                        }
                        if top {
                            p.coeff.swap(4, 5);
                        }
                        p
                    })
                    .collect::<Vec<_>>();
                let chart = charts.len();
                for mask in 1..(1usize << lines.len()) {
                    if let Some(f) = family(&lines, mask) {
                        index.entry(f).or_default().push((chart, mask));
                    }
                }
                charts.push(Chart {
                    name: paper.ancillary_name(),
                    beam,
                    top,
                    lines,
                });
            }
        }
    }
    (charts, index)
}

fn edge_basis(g: &RoutedGraph) -> Vec<&RoutedEdge> {
    (0..g.family.propagators.len())
        .map(|i| g.edges.iter().find(|e| e.slot == Some(i)).unwrap())
        .collect()
}

fn witness(edges: &[&RoutedEdge], mask: usize, chart: &Chart, paper_mask: usize) -> Value {
    let native_edges = kept(mask, edges.len())
        .map(|i| edges[i])
        .collect::<Vec<_>>();
    let native = native_edges
        .iter()
        .map(|e| Propagator {
            mass: e.mass,
            coeff: e.coeff,
        })
        .collect::<Vec<_>>();
    let paper_slots = kept(paper_mask, chart.lines.len()).collect::<Vec<_>>();
    let available = paper_slots
        .iter()
        .map(|&i| chart.lines[i])
        .collect::<Vec<_>>();
    let map = embed_subset(&native, &available)
        .expect("equal canonical families must give a signed embedding");
    let signed = native_edges
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let rho = paper_slots[map.slots[i]];
            let mapped = map.available_to_required.apply(chart.lines[rho].coeff);
            assert_eq!(mapped, e.coeff.map(|c| c * map.signs[i]));
            assert_eq!(e.mass, chart.lines[rho].mass);
            json!({"edge":e.edge,"rho":rho+1,"sign":map.signs[i]})
        })
        .collect::<Vec<_>>();
    json!({"parent":chart.name,"beam_exchange":chart.beam,"top_exchange":chart.top,
        "native_mask":mask,"paper_mask":paper_mask,"native_loops_in_paper":map.available_to_required,"edges":signed})
}

fn classify_eight(g: &RoutedGraph, charts: &[Chart], index: &Index, light_edges: usize) -> Value {
    let edges = edge_basis(g);
    let lines = edges
        .iter()
        .map(|e| Propagator {
            mass: e.mass,
            coeff: e.coeff,
        })
        .collect::<Vec<_>>();
    let n_heavy = lines.iter().filter(|p| p.mass == Mass::Top).count();
    let mut covered = BTreeMap::<u32, Vec<usize>>::new();
    let mut scaleless = BTreeMap::<u32, Vec<usize>>::new();
    let mut samples = BTreeMap::new();
    for mask in 1usize..=255 {
        let n = mask.count_ones();
        let Some(f) = family(&lines, mask) else {
            scaleless.entry(n).or_default().push(mask); // One loop momentum is unconstrained.
            continue;
        };
        if f.proven_scaleless() {
            scaleless.entry(n).or_default().push(mask);
        }
        let Some(entries) = index.get(&f) else {
            continue;
        };
        covered.entry(n).or_default().push(mask);
        if n >= 6 {
            for &(i, paper_mask) in entries {
                let c = &charts[i];
                let key = format!("{}_{}_lines", c.name, n);
                samples
                    .entry(key)
                    .or_insert_with(|| witness(&edges, mask, c, paper_mask));
            }
        }
    }
    let direct = covered.contains_key(&8);
    let class = match (direct, light_edges, n_heavy) {
        (true, 4, 2) => "T1_light_box_two_top_lines",
        (false, 3, 2) => "light_triangle_two_top_lines",
        (false, 3, 3) => "light_triangle_three_top_lines",
        (false, 4, 2) => "unmatched_light_box_two_top_lines",
        _ => "other",
    };
    let ordered = edges
        .iter()
        .map(|e| json!({"slot":e.slot,"edge":e.edge,"pdg":e.pdg,"coeff":e.coeff}))
        .collect::<Vec<_>>();
    json!({"name":g.name,"id":g.id,"class":class,"native_edges":ordered,
        "directly_covered_native_masks_by_line_count":covered,"proven_scaleless_native_masks_by_line_count":scaleless,
        "signed_witnesses":samples})
}

pub fn run(input: &str, output: &str) -> Result<(), String> {
    let source = super::read_inventory(input)?;
    let (charts, index) = catalogue();
    let mut examined = 0usize;
    let mut fixed = 0usize;
    let mut crossed = 0usize;
    let mut t2_pinches = 0usize;
    let mut proven_scaleless = 0usize;
    let mut highest = Vec::new();
    for g in &source.routes {
        let traces = g
            .fermions
            .iter()
            .filter(|c| c.external.is_empty())
            .collect::<Vec<_>>();
        if traces.len() != 1 || traces[0].pdg != 1 {
            continue;
        }
        let dirs = g
            .family
            .propagators
            .iter()
            .map(|p| [p.coeff[0], p.coeff[1]])
            .collect::<BTreeSet<_>>();
        if dirs.len() != 3 {
            continue;
        }
        examined += 1;
        if g.family.proven_scaleless() {
            proven_scaleless += 1;
        }
        if let Some(matches) = index.get(&g.family) {
            let t1 = matches
                .iter()
                .map(|(i, _)| &charts[*i])
                .filter(|c| c.name == "T1")
                .collect::<Vec<_>>();
            fixed += usize::from(t1.iter().any(|c| !c.beam && !c.top));
            crossed += usize::from(!t1.is_empty());
        }
        let n = g.family.propagators.len();
        if n > 6 {
            let proper = (1usize..(1 << n)).filter(|m| m.count_ones() == 6).any(|m| {
                family(&g.family.propagators, m)
                    .and_then(|f| index.get(&f))
                    .is_some_and(|matches| {
                        matches
                            .iter()
                            .any(|&(i, paper_mask)| charts[i].name == "T2" && paper_mask == 63)
                    })
            });
            t2_pinches += usize::from(proper);
        }
        if n == 8 {
            highest.push(classify_eight(g, &charts, &index, traces[0].edges.len()));
        }
    }
    let result = json!({"channel":source.channel,"selection":"one closed down trace, no closed top, three coupled loop directions",
        "examined":examined,"proven_scaleless":proven_scaleless,"direct_T1_fixed_labels":fixed,
        "direct_T1_any_beam_top_crossing":crossed,"proper_pinches_to_complete_T2_any_crossing":t2_pinches,
        "mask_convention":"Bit i refers to the native_edges slot i. rho indices in the published family start at one. The fixed matrices and their beam/top permutations were tested independently.",
        "eight_line_graphs":highest});
    std::fs::write(
        output,
        serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())
}
