//! Three six-line daughters retain D1 and the three q-triangle lines. Their
//! physical sources contain native lower numerators as well as the induced ones.
use super::*;
const MASKS: [u16; 3] = [95, 159, 221];
const FIVE_LINE: [u16; 3] = [31, 93, 157];
pub const PACKED_SCHEMA: &str = "pp-tth-mask223-descendants-signed-all-five-matrix-v1";
pub const FOUR_LINE_SCHEMA: &str = "pp-tth-triangle-five-to-four-all-invariants-v1";
type Weighted = BTreeMap<Integral, Complex>;

/// Reduce every requested five-line word and its triangular closure over Q[D,t14,t23].
pub fn five_to_four(classification: &Value, demand: &Value) -> Result<Value, String> {
    let start = Instant::now();
    if demand["schema"] != "ttH-shared-five-line-triangle-demand-v1" {
        return Err("expected the joint native five-line triangle demand".into());
    }
    let coords: [String; 6] =
        serde_json::from_value(demand["chart"].clone()).map_err(|e| e.to_string())?;
    let chart = coords
        .map(|s| s.parse::<Q>())
        .into_iter()
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| e.to_string())?;
    let chart: [Q; 6] = chart.try_into().map_err(|_| "invalid triangle chart")?;
    let (_, chords, _) = physical_family(classification)?;
    let mut tables = BTreeMap::new();
    let mut checks = BTreeMap::new();
    for sector in FIVE_LINE {
        let requested: Vec<Integral> =
            serde_json::from_value(demand["targets"][sector.to_string()].clone())
                .map_err(|e| e.to_string())?;
        if requested.is_empty()
            || requested.iter().any(|w| mask(w) != sector)
            || requested.windows(2).any(|w| w[0] >= w[1])
        {
            return Err(format!(
                "invalid ordered native five-line requests for {sector}"
            ));
        }
        let mut result =
            certificate::exact_targets(classification, &chart, requested.clone(), Instant::now())?;
        let at = Instant::now();
        let system = System::new(&Triangle::new(&chords, &chart)?, &requested)?;
        let checks_at = [Q::from((37, 10)), Q::from((23, 5))];
        let mut off_shell = 0;
        for d in checks_at {
            off_shell += offcut::check(&system, &chords, &chart, &d)?;
        }
        tables.insert(sector, result["transfer"].take());
        checks.insert(sector, json!({
            "symbolic_build": result["metrics"], "polynomial_check": result["substitution_check"],
            "direct_off_shell_divergences": off_shell,
            "off_shell_including_system_setup_seconds": at.elapsed().as_secs_f64()
        }));
    }
    Ok(
        json!({"schema":FOUR_LINE_SCHEMA,"tables":tables,"checks":checks,"seconds":start.elapsed().as_secs_f64()}),
    )
}
fn full_at(data: &physical::Source, upper: &System, e: &Q) -> Result<Weighted, String> {
    let mut before = data.upper_at(e)?;
    before.retain(|n, _| mask(n) != SECTOR);
    let (_, replacement) = data.transferred_at(e, upper)?;
    for (k, w) in replacement {
        if w.iter().any(|z| z != &0) {
            before.insert(k, w);
        } else {
            before.remove(&k);
        }
    }
    Ok(before)
}
pub fn transfer(classification: &Value, upper: &Value, native: &Value) -> Result<Value, String> {
    let start = Instant::now();
    let (_, chords, _) = physical_family(classification)?;
    let data = physical::Source::new(upper, native)?;
    let upper_system = System::new(&Triangle::new(&chords, &data.chart)?, &data.targets()?)?;
    let mut labels = upper_system.terminal.clone();
    let upper_jets =
        upper["exact_uncut"]["uncut_physical_laurent"]["top_and_proper_laurent_weights_binary64"]
            .as_array()
            .ok_or("missing upper regulator support")?;
    for entry in upper_jets {
        labels.insert(serde_json::from_value(entry[0].clone()).map_err(|e| e.to_string())?);
    }
    let prepare = start.elapsed().as_secs_f64();
    let mut systems = BTreeMap::new();
    let mut outputs = BTreeMap::new();
    for m in MASKS {
        let demand: Vec<_> = labels.iter().filter(|n| mask(n) == m).copied().collect();
        let at = Instant::now();
        let exact = certificate::exact_targets(classification, &data.chart, demand.clone(), at)?;
        let sys = System::new(&Triangle::new(&chords, &data.chart)?, &demand)?;
        outputs.insert(m,json!({
            "native_mask": m,
            "paper_mask": match m{95=>123,159=>125,221=>119,_=>unreachable!()},
            "physically_requested": demand,
            "induced_from_upper_mask_count": upper_system.terminal.iter().filter(|n|mask(n)==m).count(),
            "exact": exact
        }));
        systems.insert(m, sys);
    }
    let mut samples = vec![];
    for e in [Q::from((3, 20)), Q::from((-3, 10)), Q::from((1, 11))] {
        let clock = Instant::now();
        let d = Q::from(4) - e.clone() * 2i32;
        let before = full_at(&data, &upper_system, &e)?;
        let mut accumulated = Weighted::new();
        let mut expected = Weighted::new();
        let mut source_counts = vec![];
        for (&m, sys) in &systems {
            let rows = sys.reduce(&d)?;
            let mut forward: Weighted = before
                .iter()
                .filter(|(k, _)| mask(k) == m)
                .map(|(&k, w)| (k, w.clone()))
                .collect();
            let actual = forward.len();
            let formal = outputs[&m]["physically_requested"]
                .as_array()
                .unwrap()
                .len();
            if actual > formal || forward.keys().any(|k| !rows.contains_key(k)) {
                return Err(
                    "physical six-line subset outside complete upper regulator support".into(),
                );
            }
            source_counts.push(json!({"native_mask":m,"requested_regulator_support":formal,"nonzero_at_this_D":actual}));
            for (n, w) in &forward {
                for (j, c) in &rows[n] {
                    add_weight(&mut accumulated, *j, w, c);
                }
            }
            for (seed, row) in &sys.equations {
                let Some(w) = forward.remove(seed) else {
                    continue;
                };
                let value = |z: &Affine| z[0].clone() + d.clone() * &z[1];
                let pivot = value(&row[seed]);
                if pivot == 0 {
                    return Err("exceptional daughter substitution dimension".into());
                }
                for (j, z) in row {
                    if j != seed {
                        add_weight(&mut forward, *j, &w, &(-value(z) / &pivot));
                    }
                }
            }
            for (j, w) in forward {
                add_weight(&mut expected, j, &w, &Q::from(1));
            }
        }
        accumulated.retain(|_, w| w.iter().any(|z| z != &0));
        expected.retain(|_, w| w.iter().any(|z| z != &0));
        if accumulated != expected || accumulated.keys().any(|n| mask(n).count_ones() != 5) {
            return Err(
                "five-line physical sum differs between target and weighted recurrences".into(),
            );
        }
        let mut after = before.clone();
        after.retain(|n, _| !MASKS.contains(&mask(n)));
        let overlap = accumulated
            .keys()
            .filter(|n| after.contains_key(*n))
            .count();
        for (n, w) in &accumulated {
            add_weight(&mut after, *n, w, &Q::from(1));
        }
        after.retain(|_, w| w.iter().any(|z| z != &0));
        let result: Vec<_> = accumulated
            .iter()
            .map(|(n, w)| {
                json!([
                    n,
                    w.each_ref().map(Q::to_f64),
                    after
                        .get(n)
                        .map(|v| v.each_ref().map(Q::to_f64))
                        .unwrap_or([0., 0.])
                ])
            })
            .collect();
        samples.push(json!({
            "epsilon": e.to_string(),
            "D": d.to_string(),
            "per_input_sector": source_counts,
            "complete_before": before.len(),
            "complete_after": after.len(),
            "surviving_five_line_labels": accumulated.len(),
            "overlaps_existing_lower": overlap,
            "columns": ["five_line_powers","induced_complex","recombined_complex"],
            "five_line_weights": result,
            "exact_target_vs_weighted_components": accumulated.len()*2,
            "seconds": clock.elapsed().as_secs_f64()
        }));
    }
    Ok(json!({
        "schema": "pp-tth-native-mask223-three-physical-six-line-descendants-v1",
        "graph": upper["source_graph"],
        "helicity": upper["helicity"],
        "colour": upper["colour"],
        "chart": upper["chart"],
        "preparation_seconds": prepare,
        "tables": outputs,
        "archived_weighted_values": samples,
        "seconds": start.elapsed().as_secs_f64()
    }))
}
fn add_weight(row: &mut Weighted, k: Integral, w: &Complex, c: &Q) {
    let out = row.entry(k).or_insert_with(|| [Q::new(), Q::new()]);
    for i in 0..2 {
        out[i] += w[i].clone() * c;
    }
}
fn evaluate(
    table: &Value,
    pivots: &BTreeMap<i16, usize>,
    d: &Q,
    chart: &[Q; 6],
    f: &Zp64,
) -> Result<SparseValues, String> {
    let p = f.get_prime();
    let vals = [
        residue(f, d)?,
        residue(f, &chart[3])?,
        residue(f, &chart[4])?,
    ];
    let divisor = residue(f, &cleared_value(pivots, d))?;
    if divisor == 0 {
        return Err("singular fitted denominator".into());
    }
    let inv = interpolation::pow(divisor, p - 2, p);
    let mut weights = BTreeMap::<[usize; 3], u64>::new();
    let mut out = SparseValues::new();
    for row in table["rows"]
        .as_array()
        .ok_or("missing persisted six-line reduction")?
    {
        let (i, j, t): (usize, usize, Vec<(usize, usize, usize, i64)>) =
            serde_json::from_value(row.clone()).map_err(|e| e.to_string())?;
        let mut value = 0;
        for (a, b, c, n) in t {
            let powers = [a, b, c];
            let w = weights.entry(powers).or_insert_with(|| {
                (0..3).fold(inv, |v, k| {
                    interpolation::mul(v, interpolation::pow(vals[k], powers[k] as u64, p), p)
                })
            });
            value = (value
                + interpolation::mul(*w, i128::from(n).rem_euclid(i128::from(p)) as u64, p))
                % p;
        }
        if value != 0 {
            out.insert((i, j), value);
        }
    }
    Ok(out)
}
pub fn verify(classification: &Value, report: &Value, paper: [Q; 6]) -> Result<Value, String> {
    if report["schema"] != "pp-tth-native-mask223-three-physical-six-line-descendants-v1" {
        return Err("expected a physical daughter report".into());
    }
    let archived: Vec<Q> = report["chart"]
        .as_array()
        .ok_or("missing chart")?
        .iter()
        .map(|v| {
            v.as_str()
                .ok_or("unparseable rational")?
                .parse()
                .map_err(|_| "unparseable rational")
        })
        .collect::<Result<_, _>>()?;
    let archived: [Q; 6] = archived.try_into().map_err(|_| "wrong chart length")?;
    verify_at_points(
        classification,
        report,
        [("archived", &archived), ("Agarwal-paper1", &paper)],
    )
}

/// Exact integer-polynomial substitution in each sector of the portable three-table file.
pub fn certify_packed(classification: &Value, report: &Value) -> Result<Value, String> {
    let mut certificates = BTreeMap::new();
    for m in if report["schema"] == FOUR_LINE_SCHEMA {
        FIVE_LINE
    } else {
        MASKS
    } {
        let table = &report["tables"][m.to_string()];
        if table["native_mask"] != m {
            return Err(format!("missing or mislabeled daughter table for mask {m}"));
        }
        certificates.insert(m, super::certify(classification, table)?);
    }
    Ok(json!({"schema":"pp-tth-mask223-three-polynomial-certificates-v1","tables":certificates}))
}

/// Re-select both native elimination orderings at each labelled reference point.
pub fn verify_at_points(
    classification: &Value,
    report: &Value,
    charts: [(&str, &[Q; 6]); 2],
) -> Result<Value, String> {
    let start = Instant::now();
    let (_, chords, _) = physical_family(classification)?;
    let four = report["schema"] == FOUR_LINE_SCHEMA;
    let packed = four || report["schema"] == PACKED_SCHEMA;
    let mut all = vec![];
    for m in if four { FIVE_LINE } else { MASKS } {
        let table = &report["tables"][m.to_string()];
        let fit = if packed {
            table
        } else {
            &table["exact"]["transfer"]
        };
        if fit["native_mask"] != m {
            return Err(format!("missing or mislabeled daughter table for mask {m}"));
        }
        let targets: Vec<Integral> =
            serde_json::from_value(fit["ordered_targets"].clone()).map_err(|e| e.to_string())?;
        let field = if four {
            "ordered_four_line_labels"
        } else {
            "ordered_five_line_labels"
        };
        let terminal: Vec<Integral> =
            serde_json::from_value(fit[field].clone()).map_err(|e| e.to_string())?;
        let clock = Instant::now();
        let plan = Plan::new(&chords, charts[0].1, targets)?;
        let setup = clock.elapsed().as_secs_f64();
        if plan.terminal != terminal {
            return Err(
                "stored daughter labels differ from independently generated support".into(),
            );
        }
        let mut probes = vec![];
        for (tag, c) in charts {
            for (d, p) in [
                (Q::from((37, 10)), 998_244_353u64),
                (Q::from((23, 5)), 1_004_535_809u64),
            ] {
                let f = Zp64::new(p);
                let at = Instant::now();
                let rev = plan.probe(&f, &d, c, true)?;
                let fwd = plan.probe(&f, &d, c, false)?;
                same(
                    &rev.table,
                    &fwd.table,
                    "two freshly selected ordinary row bases",
                )?;
                let native = at.elapsed().as_secs_f64();
                let at = Instant::now();
                let got = evaluate(fit, &plan.pivots, &d, c, &f)?;
                same(&got, &rev.table, "stored signed daughter coefficients")?;
                let replay = at.elapsed().as_secs_f64();
                probes.push(json!({
                    "event": tag,
                    "prime": p,
                    "D": d.to_string(),
                    "all_cells_checked": plan.targets.len()*plan.terminal.len(),
                    "nonzero": got.len(),
                    "raw_native_terms": rev.terms,
                    "native_two_schedules_seconds": native,
                    "replay_and_compare_seconds": replay
                }));
            }
        }
        all.push(json!({"mask":m,"template_and_support_seconds":setup,"rows":plan.seeds.len(),"columns":plan.columns.len(),"probes":probes}));
    }
    let schema = if four {
        "pp-tth-triangle-five-to-four-native-check-v1"
    } else {
        "pp-tth-mask223-six-to-five-native-check-v1"
    };
    Ok(json!({"schema":schema,"tables":all,"seconds":start.elapsed().as_secs_f64()}))
}
