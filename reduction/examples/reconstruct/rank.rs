use super::{
    Factor, Path, Value, compare_verified, degree_survey, fs, hypotheses, json, sector_factors,
};
// The native graph projection supplies the signed targets. The provider's
// observed modular table is used only to identify the routed propagator layout.
pub(super) fn rank_three(
    family_name: &str,
    ratio: (i64, i64),
) -> Result<(Value, Value, Value), String> {
    use pp_tth_reduction::routed::{Mass, RoutedFamily};
    use rustred::algebra::reconstruct::rational_image;
    use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
    use symbolica::prelude::Rational;
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let routes: Value = serde_json::from_slice(
        &fs::read(root.join("fixtures/routed-numerator-bank.json")).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    let record = routes["families"]
        .as_array()
        .ok_or("routed family bank missing")?
        .iter()
        .find(|v| {
            v["routes"]
                .as_array()
                .is_some_and(|rs| rs.iter().any(|r| r[0] == "gg" && r[1] == "D099"))
        })
        .ok_or("missing gg D099 family")?;
    let family: RoutedFamily =
        serde_json::from_value(record["family"].clone()).map_err(|e| e.to_string())?;
    let graph = fs::read_to_string(root.join("../benchmarks/numerator-targets.jsonl"))
        .map_err(|e| e.to_string())?;
    let mut targets = Vec::new();
    for line in graph.lines() {
        let v: Value = serde_json::from_str(line).map_err(|e| e.to_string())?;
        if v["channel"] == "gg" && v["graph"] == "D099" {
            targets = serde_json::from_value::<Vec<[i16; 5]>>(v["target_powers"].clone())
                .map_err(|e| e.to_string())?
                .into_iter()
                .filter(|t| t.contains(&-3))
                .collect();
            break;
        }
    }
    if targets.is_empty() || family.propagators.len() != 5 {
        return Err("missing genuine cubic projected D099 targets".into());
    }
    let probe = family.probe(&targets)?;
    let (hn, hd) = ratio;
    let vars = ["d", "s", "t13", "t14", "t23", "t24"];
    let mut upper = Vec::new();
    let mass = |m: &Mass| match m {
        Mass::Zero => 0,
        Mass::Top => hd,
        Mass::Higgs => hn,
    };
    for i in 0..5 {
        for j in i..5 {
            let a = &family.propagators[i];
            let b = &family.propagators[j];
            let u: [i64; 4] = std::array::from_fn(|k| i64::from(a.shift[k] - b.shift[k]));
            let [l, r, t, tb] = u;
            // Square the chord displacement from the two lightlike incoming and
            // two massive outgoing reference vectors on this invariant chart.
            let mut y = [0i64; 7];
            y[0] = mass(&a.mass) + mass(&b.mass)
                - hd * (t * t + tb * tb + (l + r) * (t + tb))
                - (hn + 2 * hd) * t * tb;
            y[2] = hd * (t * tb - l * r);
            y[3] = hd * (l * t + t * tb);
            y[4] = hd * (l * tb + t * tb);
            y[5] = hd * (r * t + t * tb);
            y[6] = hd * (r * tb + t * tb);
            upper.push(y);
        }
    }
    let mut factors = hypotheses(&vars, 7);
    factors.extend(sector_factors(
        "D099_modified_Cayley",
        6,
        &upper.iter().map(|v| v.as_slice()).collect::<Vec<_>>(),
        true,
    )?);
    let factors = Factor::deduplicate(factors);
    let idx = |v: &[i16]| v.iter().map(i16::to_string).collect::<Vec<_>>().join("_");
    let mut cols = targets
        .iter()
        .map(|t| {
            let corner = t.map(|n| if n > 0 { 1 } else { 0 });
            probe
                .laporta
                .masters
                .iter()
                .position(|m| *m == corner)
                .ok_or_else(|| format!("missing pinched-sector master {corner:?}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if family_name == "rank-three-first" {
        // Keep the common five-target Laporta system and project its first
        // cubic target onto the matching four-line master.
        cols.truncate(1);
    }
    let full = family_name.ends_with("survey");
    let names = if full {
        targets
            .iter()
            .flat_map(|t| {
                probe
                    .laporta
                    .masters
                    .iter()
                    .map(|m| format!("I{}_from_I{}", idx(t), idx(m)))
            })
            .collect::<Vec<_>>()
    } else {
        targets
            .iter()
            .zip(&cols)
            .map(|(t, &j)| format!("I{}_from_I{}", idx(t), idx(&probe.laporta.masters[j])))
            .collect()
    };
    let labels = names.iter().map(String::as_str).collect::<Vec<_>>();
    let coords = |p, x: &[u64]| -> Result<Vec<u64>, String> {
        let f = Zp64::new(p);
        let h = f.from_element(
            &rational_image(&Rational::from(ratio), &f).ok_or("bad fixed-mass prime")?,
        );
        let mut v = x.to_vec();
        v.insert(1, h);
        Ok(v)
    };
    let select = |v: Vec<Vec<u64>>| {
        if full {
            v.into_iter().flatten().collect()
        } else {
            v.iter().zip(&cols).map(|(r, &j)| r[j]).collect()
        }
    };
    let sample = |p, x: &[u64]| Ok(select(probe.laporta.table(p, &coords(p, x)?)?.values));
    let (map, mut report) = if full {
        degree_survey(&vars, &labels, &factors, sample)?
    } else {
        compare_verified(
            &vars,
            &labels,
            &factors,
            sample,
            |p, x| {
                let pt: Vec<_> = coords(p, x)?.into_iter().map(Rational::from).collect();
                let independent = probe.fresh_at_point(p, &pt)?;
                let table = independent.rational_table(p, &[], true)?;
                if table.masters != probe.laporta.masters || table.targets != targets {
                    return Err("fresh selection changed the target or master order".into());
                }
                Ok(select(table.values))
            },
            "new RustRed Laporta family and independent pivot search built at every held-out dimension and point",
        )?
    };
    report["graph"] = json!("gg D099");
    report["family_index"] = record["family_index"].clone();
    report["actual_projected_signed_targets"] = json!(targets);
    if !full {
        report["fitted_signed_targets"] = json!(&targets[..cols.len()]);
    }
    report["routed_propagators"] = record["family"].clone();
    report["master_order"] = json!(probe.laporta.masters);
    Ok((
        map,
        report,
        serde_json::to_value(probe.laporta.stats).map_err(|e| e.to_string())?,
    ))
}
