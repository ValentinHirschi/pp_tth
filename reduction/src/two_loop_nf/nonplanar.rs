//! Uncut ordinary momentum-space IBPs on the nonplanar light box D0937/D0939.
mod lift;
pub mod mask223;
use super::{GeneratedRows, Zp, image};
use crate::routed::ROUTED_VARS;
pub use lift::moments::project;
use serde_json::{Value, json};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::prelude::Rational;
use symbolica::tensors::sparse::{LuLMode, SparseRowReducer};

type Integral = [i16; 11];
type Residues = BTreeMap<Integral, u64>;
type Chord = (String, [i16; 6]);
const GRAPH: &str = "9c3ea7907140e0a1bf78134d2919657a";

fn monomial(x: i16, y: i16, z: i16) -> Integral {
    [1, 1, 1, 1, 1, 1, 1, 1, -x, -y, -z]
}
fn top(n: &Integral) -> bool {
    n[..8].iter().all(|a| *a > 0)
}
fn basis() -> [Integral; 3] {
    [monomial(0, 0, 0), monomial(0, 0, 1), monomial(0, 0, 2)]
}
fn grid(degree: i16) -> impl Iterator<Item = Integral> {
    (0..=degree).flat_map(move |r| {
        (0..=r).flat_map(move |x| (0..=r - x).map(move |y| monomial(x, y, r - x - y)))
    })
}
fn family(chords: &[Chord]) -> Result<String, String> {
    if chords.len() != 8 {
        return Err("the nonplanar physical family must have eight propagators".into());
    }
    let mut denominators = Vec::new();
    for (idx, (mass, shifts)) in chords.iter().enumerate() {
        let mass = match mass.as_str() {
            "zero" => "",
            "top" => "-1",
            x => return Err(format!("unexpected internal mass {x}")),
        };
        let mut terms = Vec::new();
        for (&number, axis) in shifts.iter().zip(["k", "l", "p1", "p2", "t", "tb"]) {
            if number != 0 {
                terms.push(format!("({number})*{axis}"));
            }
        }
        if terms.is_empty() {
            return Err("vanishing physical propagator momentum".into());
        }
        denominators.push(format!(
            "prop(D{},({})^2{mass},1)",
            idx + 1,
            terms.join("+")
        ));
    }
    Ok(format!(
        concat!(
            "I(name(nonplanar_light_box),loops(k,l),externals(p1,p2,t,tb),parameters(d,h,s,t13,t14,t23,t24),dimension(d),{},",
            "prop(X,sp(k,t),0),prop(Y,sp(k,tb),0),prop(Z,sp(l,p2),0),",
            "gram(p1,p1,0),gram(p2,p2,0),gram(t,t,1),gram(tb,tb,1),gram(p1,p2,s/2),",
            "gram(p1,t,(1-t13)/2),gram(p1,tb,(1-t14)/2),gram(p2,t,(1-t23)/2),gram(p2,tb,(1-t24)/2),",
            "gram(t,tb,(h+2-s-t13-t14-t23-t24)/2))"
        ),
        denominators.join(",")
    ))
}
fn seeds(rank: i16, dotted_rank: i16) -> Vec<Integral> {
    let mut seeds: Vec<_> = grid(rank).collect();
    for i in 0..8 {
        for mut n in grid(dotted_rank) {
            n[i] += 1;
            seeds.push(n);
        }
        // All proper one-line pinches get their own twelve independent row sources.
        let mut pinch = monomial(0, 0, 0);
        pinch[i] = 0;
        seeds.push(pinch);
    }
    seeds
}
fn column_keys(rows: &[BTreeMap<Integral, Zp>]) -> Vec<Integral> {
    let three = basis();
    let mut keys: Vec<_> = rows
        .iter()
        .flat_map(|r| r.keys().copied())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    keys.sort_by_key(|n| {
        let group = if !top(n) {
            2
        } else if three.contains(n) {
            1
        } else {
            0
        };
        let lines = n[..8].iter().filter(|a| **a > 0).count();
        let dots = n[..8].iter().map(|a| (a - 1).max(0)).sum::<i16>();
        let numerator = n.iter().map(|a| (-a).max(0)).sum::<i16>();
        (group, Reverse(lines), Reverse(dots), Reverse(numerator), *n)
    });
    keys
}
fn tests(rank: i16) -> Vec<Integral> {
    let mut v = basis().to_vec();
    for n in grid(3) {
        if !v.contains(&n) {
            v.push(n);
        }
    }
    for r in 4..=rank.min(6) {
        v.push(monomial(0, 0, r));
    }
    for i in 0..8 {
        let mut t = monomial(0, 0, 0);
        t[i] += 1;
        v.push(t);
    }
    v
}

struct Solution {
    rank: usize,
    top_pivots: usize,
    echelon_nonzeros: usize,
    rows: Vec<Residues>,
    elapsed: f64,
}
fn solve(
    f: &Zp64,
    cells: &[Vec<(u32, Zp)>],
    cols: &[Integral],
    requested: &[Integral],
    reverse: bool,
) -> Result<Solution, String> {
    let start = Instant::now();
    let mut kernel = SparseRowReducer::new(cols.len() as u32, f.clone(), LuLMode::None);
    let schedule: Box<dyn Iterator<Item = &Vec<(u32, Zp)>>> = if reverse {
        Box::new(cells.iter().rev())
    } else {
        Box::new(cells.iter())
    };
    for r in schedule {
        let (columns, values): (Vec<_>, Vec<_>) = r.iter().copied().unzip();
        kernel.add_row(&values, &columns);
    }
    let echelon_nonzeros = kernel.u_nnz();
    kernel.back_substitute();
    let rank = kernel.pivots().iter().filter(|v| v.is_some()).count();
    let top_pivots = kernel
        .pivots()
        .iter()
        .zip(cols)
        .filter(|(v, n)| v.is_some() && top(n))
        .count();
    let lookup: BTreeMap<_, _> = cols
        .iter()
        .copied()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect();
    let mut rows = vec![];
    for key in requested {
        let col = *lookup
            .get(key)
            .ok_or_else(|| format!("target {key:?} absent at this seed bound"))?;
        let Some(row) = kernel.pivots()[col] else {
            rows.push(Residues::from([(*key, 1)]));
            continue;
        };
        let row = row as usize;
        let upper = kernel.u();
        let mut rhs = Residues::new();
        let mut normalized = false;
        for i in upper.row_ptrs()[row]..upper.row_ptrs()[row + 1] {
            let j = upper.col_idcs()[i] as usize;
            let c = f.from_element(&upper.values()[i]);
            if j == col {
                normalized = c == 1;
            } else {
                if kernel.pivots()[j].is_some() {
                    return Err("unresolved pivot after back substitution".into());
                }
                rhs.insert(cols[j], f.get_prime() - c);
            }
        }
        if !normalized {
            return Err("nonunit native pivot".into());
        }
        rows.push(rhs);
    }
    Ok(Solution {
        rank,
        top_pivots,
        echelon_nonzeros,
        rows,
        elapsed: start.elapsed().as_secs_f64(),
    })
}

/// Bind all eight labelled lines. The two zero-shift massless slots fix the two loop vectors up to signs.
fn native_maps(chords: &[Chord], graphs: &Value) -> Result<Vec<Value>, String> {
    let graphs = graphs
        .as_array()
        .ok_or("missing fixed-label physical graphs")?;
    let anchors: Vec<_> = [[1i16, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0]]
        .iter()
        .map(|axis| {
            chords
                .iter()
                .position(|(mass, r)| mass == "zero" && r == axis)
                .ok_or("missing unshifted native quadratic")
        })
        .collect::<Result<_, _>>()?;
    let mut results = vec![];
    for graph in graphs {
        let edges: Vec<(usize, i64, [i16; 6])> =
            serde_json::from_value(graph["edges_in_native_slot_order"].clone())
                .map_err(|e| e.to_string())?;
        if edges.len() != chords.len() {
            return Err("mismatched canonical/native denominator count".into());
        }
        let mut solutions = vec![];
        for sk in [1, -1] {
            for sl in [1, -1] {
                let k = edges[anchors[0]].2.map(|v| v * sk);
                let l = edges[anchors[1]].2.map(|v| v * sl);
                if (k[0] * l[1] - k[1] * l[0]).abs() != 1 {
                    continue;
                }
                let mut named = vec![];
                for ((mass, r), (edge, pdg, e)) in chords.iter().zip(&edges) {
                    if (pdg.abs() == 6) != (mass == "top") {
                        break;
                    }
                    let m: [i16; 6] = std::array::from_fn(|i| {
                        r[0] * k[i] + r[1] * l[i] + if i < 2 { 0 } else { r[i] }
                    });
                    let sign = if m == *e {
                        1
                    } else if m.map(|v| -v) == *e {
                        -1
                    } else {
                        break;
                    };
                    named.push(json!({"native_edge":edge,"canonical_over_native_momentum":sign}));
                }
                if named.len() == 8 {
                    solutions.push(json!({"name":graph["name"],"native_id":graph["id"],"canonical_k_in_native_basis":k,"canonical_l_in_native_basis":l,"native_basis":["k","l","p1","p2","pt","ptbar"],"line_order":named}));
                }
            }
        }
        if solutions.len() != 1 {
            return Err(format!(
                "expected unique exact eight-line native routing of {}",
                graph["name"]
            ));
        }
        results.extend(solutions);
    }
    Ok(results)
}

fn physical_family(classification: &Value) -> Result<(&Value, Vec<Chord>, Vec<Value>), String> {
    let selected = classification["eight_line_fixed_label_families"]
        .as_array()
        .ok_or("missing classified families")?
        .iter()
        .find(|v| {
            v["graphs"]
                .as_array()
                .is_some_and(|gs| gs.iter().any(|g| g["id"] == GRAPH))
        })
        .ok_or("missing D0937 family")?;
    let chords: Vec<Chord> =
        serde_json::from_value(selected["denominators"].clone()).map_err(|e| e.to_string())?;
    let maps = native_maps(&chords, &selected["graphs"])?;
    Ok((selected, chords, maps))
}

pub fn exact(
    classification: &Value,
    events: &[(String, [rug::Rational; 6])],
) -> Result<Value, String> {
    let (family, chords, maps) = physical_family(classification)?;
    let start = Instant::now();
    let mut samples = vec![];
    for (event, chart) in events {
        let proof = lift::exact(chart.clone(), &chords)?;
        samples.push(json!({"event":event,"chart":chart.iter().map(ToString::to_string).collect::<Vec<_>>(),"certificate":proof}));
    }
    Ok(
        json!({"schema":"pp-tth-D0937-D0939-exact-uncut-moments-v1","graphs":family["graphs"],"full_native_routings":maps,"denominators":chords,"isp_names":["k.pt","k.ptbar","l.p2"],"samples":samples,"total_seconds":start.elapsed().as_secs_f64()}),
    )
}

#[derive(Clone, Copy, PartialEq)]
pub enum Mode {
    Pilot,
    Verify,
    Certificate,
    MixedCertificate,
}

pub fn measure(
    classification: &Value,
    events: &[(String, [Rational; 6])],
    rank: i16,
    dotted_rank: i16,
    mode: Mode,
    physical_targets: Option<&[[i16; 11]]>,
) -> Result<Value, String> {
    if !(3..=8).contains(&rank) || !(-1..=4).contains(&dotted_rank) || events.len() < 2 {
        return Err("expected two physical events, rank 3..8, dotted seed rank -1..4".into());
    }
    let (selected, chords, maps) = physical_family(classification)?;
    let start = Instant::now();
    let source = family(&chords)?;
    let templates = GeneratedRows::<11>::compile(&source, &ROUTED_VARS, 12)?;
    let three = basis();
    let mut generated = seeds(rank, dotted_rank);
    let requested = if let Some(source) = physical_targets {
        if source.is_empty() || source.iter().any(|n| n[8..].iter().any(|&a| a > 0)) {
            return Err("a nonempty demand using three numerator ISP slots is required".into());
        }
        let mut targets = three.to_vec();
        for &key in source {
            if !targets.contains(&key) {
                targets.push(key);
            }
            if !generated.contains(&key) {
                generated.push(key);
            }
        }
        targets
    } else {
        tests(rank)
    };
    let setup = start.elapsed().as_secs_f64();
    let mut samples = vec![];
    let certificate_only = matches!(mode, Mode::Certificate | Mode::MixedCertificate);
    let configurations = if mode == Mode::Pilot {
        vec![(0, "37/10", 1_000_000_007u64)]
    } else if certificate_only {
        (0..2)
            .flat_map(|event| {
                ["37/10", "23/5"]
                    .into_iter()
                    .flat_map(move |d| [1_000_000_007, 1_000_000_009].map(move |p| (event, d, p)))
            })
            .collect()
    } else {
        vec![
            (0, "37/10", 1_000_000_007),
            (1, "23/5", 1_000_000_009),
            (0, "23/5", 1_000_000_009),
            (1, "37/10", 1_000_000_007),
        ]
    };
    for (event_id, dim, p) in configurations {
        let f = Zp64::new(p);
        let (event, chart) = &events[event_id];
        let dim_q = Rational::from(dim.parse::<rug::Rational>().map_err(|e| e.to_string())?);
        let coords: Vec<_> = std::iter::once(&dim_q)
            .chain(chart)
            .map(|v| image(&f, v))
            .collect::<Result<_, _>>()?;
        if mode == Mode::MixedCertificate {
            let proof = lift::moments::certificate(&templates, &f, &coords, chart, &chords)?;
            samples.push(json!({"event":event,"chart":chart.iter().map(ToString::to_string).collect::<Vec<_>>(),"d":dim,"prime":p,"rank_six_uncut_certificate":proof}));
            continue;
        }
        let certificate = lift::certificate(&templates, &f, &coords, chart, &chords)?;
        if mode == Mode::Certificate {
            samples.push(json!({"event":event,"chart":chart.iter().map(ToString::to_string).collect::<Vec<_>>(),"d":dim,"prime":p,"quartic_uncut_certificate":certificate}));
            continue;
        }
        let timer = Instant::now();
        let mut raw = Vec::new();
        for &s in &generated {
            for op in 0..12 {
                raw.push(templates.row(&f, &coords, s, &[(op, 1)])?);
            }
        }
        let row_seconds = timer.elapsed().as_secs_f64();
        let cols = column_keys(&raw);
        let lookup: BTreeMap<_, _> = cols
            .iter()
            .copied()
            .enumerate()
            .map(|(i, k)| (k, i as u32))
            .collect();
        let cells: Vec<Vec<_>> = raw
            .iter()
            .map(|r| {
                let mut v: Vec<_> = r.iter().map(|(n, c)| (lookup[n], *c)).collect();
                v.sort_by_key(|v| v.0);
                v
            })
            .collect();
        let primary = solve(&f, &cells, &cols, &requested, false)?;
        let check = solve(&f, &cells, &cols, &requested, true)?;
        if primary.rank != check.rank || primary.rows != check.rows {
            return Err("independent reversed row selection changed the uncut table".into());
        }
        let mut scope = BTreeSet::new();
        let mut outputs = vec![];
        let mut closed = 0;
        let mut quartic_checks = 0;
        for (n, coefficients) in requested.iter().zip(primary.rows.iter()) {
            let additional: Vec<_> = coefficients
                .keys()
                .filter(|t| top(t) && !three.contains(t))
                .collect();
            let daughters: Vec<_> = coefficients
                .iter()
                .filter(|(t, _)| !top(t))
                .map(|(t, &c)| (*t, c))
                .collect();
            let top_terms: Vec<_> = coefficients
                .iter()
                .filter(|(t, _)| top(t))
                .map(|(t, &c)| (*t, c))
                .collect();
            let z_power = -n[10];
            if additional.is_empty() && (3..=6).contains(&z_power) && *n == monomial(0, 0, z_power)
            {
                let expected = &certificate["reductions"][(z_power - 3) as usize]["top_terms"];
                if json!(top_terms) != *expected {
                    return Err(format!(
                        "the independent finite box and polynomial vector disagree on the z^{z_power} top coefficients"
                    ));
                }
                quartic_checks += 1;
            }
            for (t, _) in &daughters {
                scope.insert(*t);
            }
            closed += usize::from(additional.is_empty());
            outputs.push(json!({"target":n,"top_terms":top_terms,"proper_daughter_terms":daughters,"extra_top_columns":additional.len(),"closes_on_three_plus_daughters":additional.is_empty()}));
        }
        let top_cols = cols.iter().filter(|n| top(n)).count();
        let basis_free = primary.rows[..3]
            .iter()
            .zip(&three)
            .all(|(r, n)| r == &Residues::from([(*n, 1)]));
        let identities = raw.iter().map(BTreeMap::len).sum::<usize>();
        samples.push(json!({"event":event,"chart":chart.iter().map(ToString::to_string).collect::<Vec<_>>(),"d":dim,"prime":p,"candidate_rows":cells.len(),"terms":identities,"columns":cols.len(),"top_columns":top_cols,"proper_columns":cols.len()-top_cols,"rank":primary.rank,"top_rank":primary.top_pivots,"free_top_in_this_finite_box":top_cols-primary.top_pivots,"echelon_terms":primary.echelon_nonzeros,"basis_free":basis_free,"requested_closed_on_three_and_proper":closed,"unique_proper_daughters_in_requested_outputs":scope.len(),"top_vectors_matched_to_quartic_lift":quartic_checks,"row_generation_seconds":row_seconds,"reduction_seconds":primary.elapsed,"independent_reduction_seconds":check.elapsed,"outputs":outputs,"quartic_uncut_certificate":certificate}));
    }
    Ok(
        json!({"schema":"pp-tth-D0937-D0939-uncut-ordinary-v1","denominators":chords,"source":source,"candidate_master_powers":three,"isp_names":["k.pt","k.ptbar","l.p2"],"graphs":selected["graphs"],"full_native_routings":maps,"undotted_seed_rank":rank,"one_dot_seed_rank":dotted_rank,"source_demand_count":physical_targets.map(<[_]>::len),"finite_laporta_box_run":!certificate_only,"seeds":if certificate_only{0}else{generated.len()},"one_line_pinched_seeds":if certificate_only{0}else{8},"scope":"All terms and all generated daughters of the seeded ordinary row system are retained. Unresolved top columns are explicitly identified.","setup_seconds":setup,"samples":samples,"total_seconds":start.elapsed().as_secs_f64()}),
    )
}

/// The six contractions differentiating the first loop of the complete, routed
/// eleven-coordinate family. Proper daughters retain their signed propagators.
pub struct FirstLoopProbe {
    field: Zp64,
    point: Vec<Zp>,
    rules: GeneratedRows<11>,
}
impl FirstLoopProbe {
    pub fn new(
        classification: &Value,
        prime: u64,
        dimension: &rug::Rational,
        chart: &[rug::Rational; 6],
    ) -> Result<Self, String> {
        let (_, chords, _) = physical_family(classification)?;
        let field = Zp64::new(prime);
        let point = std::iter::once(dimension)
            .chain(chart)
            .map(|x| image(&field, &Rational::from(x.clone())))
            .collect::<Result<Vec<_>, _>>()?;
        let rules = GeneratedRows::compile(&family(&chords)?, &ROUTED_VARS, 12)?;
        Ok(Self {
            field,
            point,
            rules,
        })
    }
    pub fn row(
        &self,
        target: [i16; 11],
        direction: usize,
    ) -> Result<BTreeMap<[i16; 11], u64>, String> {
        if direction >= 6 {
            return Err("first-loop contraction must be k,l,p1,p2,t,tb".into());
        }
        let row = self
            .rules
            .row(&self.field, &self.point, target, &[(2 * direction, 1)])?;
        Ok(row
            .into_iter()
            .map(|(k, v)| (k, self.field.from_element(&v)))
            .collect())
    }
    pub fn residue(&self, value: &rug::Rational) -> Result<u64, String> {
        Ok(self
            .field
            .from_element(&image(&self.field, &Rational::from(value.clone()))?))
    }
}
