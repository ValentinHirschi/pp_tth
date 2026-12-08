//! Full five-invariant physical tensor reduction for D0937/D0496 native sector 215, paper S95.
#[path = "d0409_bubble/algebra.rs"]
#[allow(dead_code)]
mod algebra;
#[path = "two_loop_s95_fibre/control.rs"]
mod control;
#[path = "two_loop_s95_fibre/corners.rs"]
mod corners;
#[path = "two_loop_s95_fibre/expression.rs"]
mod expression;
#[path = "d0409_bubble/feynman.rs"]
#[allow(dead_code)]
mod feynman;
#[path = "two_loop_s95_fibre/fibre.rs"]
mod fibre;
#[path = "two_loop_s95_fibre/outer.rs"]
mod outer;
#[path = "two_loop_s95_fibre/packet.rs"]
mod packet;
#[path = "d0409_bubble/project.rs"]
#[allow(dead_code)]
mod project;
use fibre::{Fibre, Integral};
use pp_tth_reduction::two_loop_nf::nonplanar::FirstLoopProbe;
use rug::Rational as Q;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    io::{BufReader, Read},
    time::Instant,
};
fn read(path: &str) -> Result<Value, String> {
    let f = fs::File::open(path).map_err(|e| e.to_string())?;
    let z: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(flate2::read::GzDecoder::new(f))
    } else {
        Box::new(f)
    };
    serde_json::from_reader(BufReader::new(z)).map_err(|e| e.to_string())
}
fn read_chart(v: &Value) -> Result<[Q; 6], String> {
    let values = v
        .as_array()
        .ok_or("missing physical chart")?
        .iter()
        .map(|s| {
            s.as_str()
                .ok_or("rational required")?
                .parse()
                .map_err(|_| "invalid rational")
        })
        .collect::<Result<Vec<Q>, _>>()?;
    values
        .try_into()
        .map_err(|_| "six coordinates required".into())
}
fn powers(upper: &Value, seven: &Value) -> Result<Vec<Integral>, String> {
    if upper["source_graph"] != seven["graph"]
        || upper["chart"] != seven["chart"]
        || upper["helicity"] != seven["helicity"]
        || upper["colour"] != seven["colour"]
    {
        return Err("inconsistent physical graph or event in the upper-sector sources".into());
    }
    let mut all: BTreeSet<Integral> = seven["triangular_ledger"]["unweighted_terminal_labels"]
        .as_array()
        .ok_or("missing exact seven-line transfer")?
        .iter()
        .map(|r| serde_json::from_value(r.clone()).map_err(|e| e.to_string()))
        .collect::<Result<_, _>>()?;
    for r in
        upper["exact_uncut"]["uncut_physical_laurent"]["top_and_proper_laurent_weights_binary64"]
            .as_array()
            .ok_or("missing complete native weights")?
    {
        all.insert(serde_json::from_value(r[0].clone()).map_err(|e| e.to_string())?);
    }
    let result: Vec<_> = all
        .into_iter()
        .filter(|n| {
            n[..8]
                .iter()
                .enumerate()
                .fold(0u16, |m, (i, &w)| m | (u16::from(w > 0) << i))
                == 215
        })
        .collect();
    if result.is_empty() {
        return Err("empty physical S95 demand".into());
    }
    Ok(result)
}
fn lifted(row: &outer::Poly, v: &[Q]) -> BTreeMap<outer::Powers, Q> {
    row.iter()
        .filter_map(|(&k, &i)| (v[i] != 0).then(|| (k, v[i].clone())))
        .collect()
}
fn coords(c: &[Q; 6], d: &Q) -> [Q; 6] {
    [
        d.clone(),
        c[1].clone(),
        c[2].clone(),
        c[3].clone(),
        c[4].clone(),
        c[5].clone(),
    ]
}
fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args
        .first()
        .is_some_and(|s| s == "evaluate" || s == "digest")
    {
        if args.len() != 9 {
            return Err(
                "usage: evaluate|digest portable.json.gz D s t13 t14 t23 t24 output.json".into(),
            );
        }
        let c: Vec<Q> = args[2..8]
            .iter()
            .map(|x| {
                x.parse()
                    .map_err(|_| "invalid rational evaluation coordinate")
            })
            .collect::<Result<_, _>>()?;
        let t = Instant::now();
        let payload = read(&args[1])?;
        let reading = t.elapsed().as_secs_f64();
        let mut result = packet::evaluate(
            &payload,
            c.try_into()
                .map_err(|_| "six evaluation coordinates required")?,
            args[0] == "evaluate",
        )?;
        result["compressed_or_json_read_seconds"] = json!(reading);
        return fs::write(
            &args[8],
            serde_json::to_vec(&result).map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string());
    }
    if !(5..=6).contains(&args.len()) || args.get(5).is_some_and(|m| m != "native") {
        return Err("usage: family-classification.json complete-upper.json.gz mask223-physical.json.gz published-points.json output.json [native]".into());
    }
    let start = Instant::now();
    let class = read(&args[0])?;
    let upper = read(&args[1])?;
    let seven = read(&args[2])?;
    let targets = powers(&upper, &seven)?;
    let archived = read_chart(&upper["chart"])?;
    let paper = read(&args[3])?;
    let p = &paper["points"]["paper1"];
    let mut indices = vec![p["higgs_mass_squared_over_mt_squared"].clone()];
    indices.extend(
        p["native_chart"]
            .as_array()
            .ok_or("no published kinematics")?
            .iter()
            .cloned(),
    );
    let published = read_chart(&json!(indices))?;
    let mass = Q::from((1_562_500, 3_003_289));
    let source_s = start.elapsed().as_secs_f64();
    let at = Instant::now();
    let mut f = Fibre::new(mass.clone());
    let rows: Vec<_> = targets
        .iter()
        .map(|n| f.reduce(n))
        .collect::<Result<_, _>>()?;
    let solve_s = at.elapsed().as_secs_f64();
    let corner_support: BTreeSet<_> = rows
        .iter()
        .flat_map(|r| r.keys())
        .filter(|n| n[1..] == [1; 4])
        .map(|n| n[0])
        .collect();
    let lo = *corner_support
        .first()
        .ok_or("no physical full-spectator rows")?;
    let hi = *corner_support
        .last()
        .ok_or("no physical full-spectator rows")?;
    let at = Instant::now();
    let rules = corners::rules(&mut f, lo, hi)?;
    let descended: Vec<_> = rows
        .iter()
        .map(|r| corners::apply(r, &rules, &mut f.arena))
        .collect::<Result<_, _>>()?;
    let outer_s = at.elapsed().as_secs_f64();
    if descended
        .iter()
        .flat_map(|r| r.keys())
        .any(|n| n[1..] == [1; 4] && ![-1, 0].contains(&n[0]))
    {
        return Err("uneliminated full five-coordinate fractional corner".into());
    }

    let mut samples = vec![];
    let mut changed = None;
    let mut probes = vec![
        (
            "archived",
            archived.clone(),
            Q::from((37, 10)),
            998244353u64,
        ),
        ("paper1", published, Q::from((23, 5)), 1004535809u64),
    ];
    if args.len() == 6 {
        for (i, (tag, dimension, prime)) in [
            ("shift_s", (31, 7), 469762049u64),
            ("shift_t13", (43, 11), 167772161u64),
            ("shift_t14", (37, 8), 754974721u64),
            ("shift_t23", (61, 13), 1224736769u64),
            ("shift_t24", (55, 12), 2013265921u64),
        ]
        .into_iter()
        .enumerate()
        {
            let mut c = archived.clone();
            c[i + 1] += Q::from((i + 1, 131072));
            probes.push((tag, c, Q::from(dimension), prime));
        }
    }
    for (j, (tag, mut point, d, prime)) in probes.into_iter().enumerate() {
        let oldmass = point[0].to_string();
        point[0] = mass.clone();
        if !pp_tth_reduction::two_loop_nf::nonplanar::mask223::parametric::physical(&point) {
            return Err(format!(
                "selected external invariants have no real physical phase space at {tag}"
            ));
        }
        let at = Instant::now();
        let vars = coords(&point, &d);
        let values = f.arena.q_values(&vars)?;
        let image: Vec<_> = rows.iter().map(|r| lifted(r, &values)).collect();
        let rule_image: BTreeMap<_, _> = rules
            .iter()
            .map(|(&i, r)| (i, lifted(r, &values)))
            .collect();
        let final_image: Vec<_> = descended.iter().map(|r| lifted(r, &values)).collect();
        let eval_s = at.elapsed().as_secs_f64();
        let at = Instant::now();
        let modular_values = f.arena.modular_values(&vars, prime)?;
        let modular_raw: Vec<Vec<u64>> = rows
            .iter()
            .map(|r| r.values().map(|i| modular_values[*i]).collect())
            .collect();
        let modular_final: Vec<Vec<u64>> = descended
            .iter()
            .map(|r| r.values().map(|i| modular_values[*i]).collect())
            .collect();
        let warm_field_s = at.elapsed().as_secs_f64();
        let at = Instant::now();
        let mut checked = 0;
        for (r, m) in rows
            .iter()
            .chain(descended.iter())
            .zip(modular_raw.iter().chain(modular_final.iter()))
        {
            for (i, &z) in r.values().zip(m) {
                if expression::residue(&values[*i], prime)? != z {
                    return Err(
                        "standalone prime-field circuit differs from exact rational result".into(),
                    );
                }
                checked += 1;
            }
        }
        let q_to_field_s = at.elapsed().as_secs_f64();
        if j == 0 {
            let mut delta = vec![];
            for coordinate in 1..6 {
                let mut v = vars.clone();
                v[coordinate] += Q::from((1, 65536));
                let x = f.arena.q_values(&v)?;
                let count = rows
                    .iter()
                    .flat_map(|r| r.values())
                    .filter(|&&i| values[i] != x[i])
                    .count();
                if count == 0 {
                    return Err(format!(
                        "the proposed independent kinematic variable {coordinate} disappeared from every coefficient"
                    ));
                }
                delta.push(count);
            }
            changed = Some(delta);
        }
        let outer = if j == 0 {
            [13, 17, 29, 31, 43]
        } else {
            [19, 23, 37, 41, 53]
        }
        .map(|v| Q::from((v, 11)));
        let mut checker = control::Checker::new(point.clone(), d.clone(), outer.clone());
        let at = Instant::now();
        let mut compared = 0usize;
        let mut parameters = 0usize;
        for ((&n, actual), r) in targets.iter().zip(&image).zip(&rows) {
            let expected = checker.row(&n)?;
            if actual != &expected {
                return Err(format!(
                    "independent transverse coefficient row differs for {n:?}"
                ));
            }
            let val = checker.at_outer(actual);
            if val != checker.beta_value(n) {
                return Err(format!(
                    "independent scalar Feynman parameters differ on {n:?}"
                ));
            }
            compared += actual.len();
            parameters += r.len();
        }
        let mut composed_nonzero = 0;
        for (before, after) in image.iter().zip(&final_image) {
            let mut independent = BTreeMap::<outer::Powers, Q>::new();
            for (n, w) in before {
                if n[1..] == [1; 4] {
                    for (j, v) in &rule_image[&n[0]] {
                        *independent.entry(*j).or_default() += v.clone() * w;
                    }
                } else {
                    *independent.entry(*n).or_default() += w;
                }
            }
            independent.retain(|_, v| v != &0);
            if independent != *after {
                return Err("factorized scalar-matrix composition disagrees in Q".into());
            }
            composed_nonzero += after.len();
        }
        let independent_s = at.elapsed().as_secs_f64();
        let mut native = None;
        if args.len() == 6 {
            let at = Instant::now();
            let oracle = FirstLoopProbe::new(&class, prime, &d, &point)?;
            let build_s = at.elapsed().as_secs_f64();
            let mut terms = 0;
            let mut identities = 0;
            let mut atoms = BTreeMap::<Integral, u64>::new();
            let at = Instant::now();
            for &n in &targets {
                for direction in 0..6 {
                    let raw = oracle.row(n, direction)?;
                    let mut total = 0u64;
                    for (k, w) in raw {
                        let v = if let Some(&v) = atoms.get(&k) {
                            v
                        } else {
                            let z = oracle.residue(&checker.beta_value(k))?;
                            atoms.insert(k, z);
                            z
                        };
                        total = ((u128::from(total) + u128::from(w) * u128::from(v))
                            % u128::from(prime)) as u64;
                        terms += 1;
                    }
                    if total != 0 {
                        return Err(format!(
                            "ordinary two-loop first-loop derivative {direction} has residual {total} at {n:?}"
                        ));
                    }
                    identities += 1;
                }
            }
            let ordinary_s = at.elapsed().as_secs_f64();
            let (outer_native, outer_stats) =
                pp_tth_reduction::two_loop_nf::fractional::s95_native_corners(
                    prime,
                    &d,
                    &point,
                    i16::from(lo),
                    i16::from(hi),
                )?;
            let mut outer_nonzeros = 0;
            for (c, expected) in &outer_native {
                let actual: BTreeMap<_, _> = rule_image[&(*c as i8)]
                    .iter()
                    .map(|(n, v)| Ok((n.map(i16::from), oracle.residue(v)?)))
                    .collect::<Result<_, String>>()?;
                let actual = actual
                    .into_iter()
                    .filter(|(_, c)| *c != 0)
                    .collect::<BTreeMap<_, _>>();
                if &actual != expected {
                    return Err(format!(
                        "fractional ordinary finite-field row disagrees at c={c}"
                    ));
                }
                outer_nonzeros += actual.len();
            }
            let at = Instant::now();
            let mut final_native_cells = 0;
            for (before, expected) in image.iter().zip(&final_image) {
                let mut replay = BTreeMap::<[i16; 5], u64>::new();
                for (key, w) in before {
                    let w = oracle.residue(w)?;
                    if key[1..] == [1; 4] && ![-1, 0].contains(&key[0]) {
                        for (n, &z) in &outer_native[&i16::from(key[0])] {
                            let y = replay.entry(*n).or_default();
                            *y = ((u128::from(*y) + u128::from(w) * u128::from(z))
                                % u128::from(prime)) as u64;
                        }
                    } else {
                        let y = replay.entry(key.map(i16::from)).or_default();
                        *y = (*y + w) % prime;
                    }
                }
                replay.retain(|_, w| *w != 0);
                let actual: BTreeMap<_, _> = expected
                    .iter()
                    .map(|(k, v)| Ok((k.map(i16::from), oracle.residue(v)?)))
                    .collect::<Result<_, String>>()?;
                let actual = actual
                    .into_iter()
                    .filter(|(_, v)| *v != 0)
                    .collect::<BTreeMap<_, _>>();
                if replay != actual {
                    return Err(
                        "complete ordinary modular and fully symbolic outer reductions differ"
                            .into(),
                    );
                }
                final_native_cells += actual.len();
            }
            native = Some(
                json!({
                    "prime": prime,
                    "six_natural_contractions_verified": identities,
                    "raw_integral_coefficients": terms,
                    "distinct_subintegral_evaluations": atoms.len(),
                    "template_setup_seconds": build_s,
                    "row_generation_and_independent_integration_seconds": ordinary_s,
                    "outer_native_nonzero_coefficients": outer_nonzeros,
                    "outer_native": outer_stats,
                    "full_composed_nonzero_coefficients_checked": final_native_cells,
                    "composition_and_comparison_seconds": at.elapsed().as_secs_f64()
                }),
            );
        }
        samples.push(json!({
            "event_free_kinematics": tag,
            "mass_ratio_in_original_reference": oldmass,
            "rationalized_chart_used": point.each_ref().map(ToString::to_string),
            "D": d.to_string(),
            "arbitrary_outer_denominators": outer.each_ref().map(ToString::to_string),
            "archived_source_target_count": targets.len(),
            "raw_tensor_BLAKE3": packet::digest(&image),
            "composed_BLAKE3": packet::digest(&final_image),
            "exact_composed_nonzero_cells": composed_nonzero,
            "exact_transverse_nonzero_outer_cells": compared,
            "outer_coefficients_compared_including_circuit_zeros": parameters,
            "independent_full_space_beta_values": targets.len(),
            "circuit_Q_point_evaluation_seconds": eval_s,
            "standalone_warm_prime_field_matrix_seconds": warm_field_s,
            "all_exact_to_modular_coefficient_cells": checked,
            "exact_to_modular_comparison_seconds": q_to_field_s,
            "independent_Q_tensor_checks_seconds": independent_s,
            "native": native
        }));
    }
    let at = Instant::now();
    let (circuit, lookup) = f.arena.portable(
        rows.iter()
            .chain(descended.iter())
            .chain(rules.values())
            .flat_map(|r| r.values().copied()),
    );
    let all: BTreeSet<_> = rows.iter().flat_map(|r| r.keys().copied()).collect();
    let map: BTreeMap<_, _> = all.iter().enumerate().map(|(i, &n)| (n, i)).collect();
    let result: Vec<_> = rows
        .iter()
        .map(|r| {
            r.iter()
                .map(|(n, i)| (map[n], lookup[i]))
                .collect::<Vec<_>>()
        })
        .collect();
    let corners: BTreeSet<_> = all
        .iter()
        .filter(|n| n[1..] == [1; 4])
        .map(|n| n[0])
        .collect();
    let final_labels: BTreeSet<_> = descended
        .iter()
        .chain(rules.values())
        .flat_map(|r| r.keys().copied())
        .collect();
    let final_indices: BTreeMap<_, _> = final_labels
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, i))
        .collect();
    let encode = |r: &outer::Poly| {
        r.iter()
            .map(|(n, c)| (final_indices[n], lookup[c]))
            .collect::<Vec<_>>()
    };
    let final_rows: Vec<_> = descended.iter().map(encode).collect();
    let corner_rows: BTreeMap<_, _> = rules.iter().map(|(&c, r)| (c, encode(r))).collect();
    let report = json!({
        "schema": "pp-tth-S95-all-five-tensor-bubble-v1",
        "source_graph": upper["source_graph"],
        "rationalized_mass_ratio": mass.to_string(),
        "variables": ["D","s","t13","t14","t23","t24"],
        "factorized_master": "B11(T) with T=(p1-l)^2",
        "outer_basis": ["T=(p1-l)^2","T1=D7","T2=D8","T3=D1","T4=D2"],
        "loop_change": "K=p1-l, u=k-p1, A=u^2=D5, B=(u+K)^2=D3",
        "ordered_targets": targets,
        "outer_powers": all,
        "circuit": circuit,
        "ordered_rows_column_and_expression": result,
        "fractional_outer": {
            "basis_full_spectator_c": [-1,0],
            "ordered_lower_powers_and_two_full_spectators": final_labels,
            "seven_corner_rows": corner_rows,
            "composed_rows": final_rows
        },
        "metrics": {
            "symbolic_fractional_rule_and_all_input_substitution_seconds": outer_s,
            "final_distinct_outer_labels": final_labels.len(),
            "final_candidate_sparse_cells": descended.iter().map(|r|r.len()).sum::<usize>(),
            "source_preparation_seconds": source_s,
            "all_five_symbolic_subintegration_seconds": solve_s,
            "physical_targets": targets.len(),
            "distinct_outer_powers": map.len(),
            "full_four_spectator_integer_c": corners,
            "candidate_outer_coefficient_cells": rows.iter().map(|r|r.len()).sum::<usize>(),
            "portable_circuit_nodes": lookup.len(),
            "exact_changes_under_each_independent_invariant": changed,
            "samples": samples,
            "pack_circuit_seconds": at.elapsed().as_secs_f64(),
            "elapsed_before_serialization_seconds": start.elapsed().as_secs_f64()
        }
    });
    fs::write(
        &args[4],
        serde_json::to_vec(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())
}
