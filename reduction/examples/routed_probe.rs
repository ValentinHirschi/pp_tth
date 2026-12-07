//! Replay one labelled routed family at two independent physical rational samples in two primes.
//! routed_probe ROUTES.json [graph-ID|index|list] [check|envelope|PROJECTIONS.jsonl] [OUTPUT.json]
use pp_tth_reduction::routed::{ROUTED_VARS, RoutedFamily};
use rustred::algebra::reconstruct::{rational_image, reconstruction_primes};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    io::{BufRead, BufReader},
    time::Instant,
};
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::prelude::Rational;

#[derive(Deserialize)]
struct Route {
    id: String,
    name: String,
    family: RoutedFamily,
}
#[derive(Deserialize)]
struct Channel {
    routes: Vec<Route>,
}
#[derive(Deserialize)]
struct Graphs {
    channels: BTreeMap<String, Value>,
}

fn powers(n: usize) -> [i16; 5] {
    std::array::from_fn(|i| i16::from(i < n))
}
fn envelope(index: usize, remaining: i16, target: [i16; 5], out: &mut BTreeSet<[i16; 5]>) {
    if index == 5 {
        out.insert(target);
        return;
    }
    for multiplicity in 0..=remaining {
        let mut t = target;
        t[index] -= multiplicity;
        envelope(index + 1, remaining - multiplicity, t, out);
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let routes = args.next().ok_or("expected native routed inventory")?;
    let key = args.next().unwrap_or_else(|| "list".into());
    let mode = args.next().unwrap_or_else(|| "check".into());
    let output = args.next();
    let graphs: Graphs = serde_json::from_slice(&fs::read(routes)?)?;
    let mut families = BTreeMap::new();
    for channel in ["qqbar", "gg"] {
        let c: Channel = serde_json::from_value(graphs.channels[channel].clone())?;
        for r in c.routes {
            families
                .entry(r.family)
                .or_insert_with(Vec::new)
                .push((channel, r.name, r.id));
        }
    }
    let nfamilies = families.len();
    if key == "list" {
        for (i, (f, r)) in families.iter().enumerate() {
            println!("{i}\t{}\t{}\t{}", f.propagators.len(), r.len(), r[0].2);
        }
        return Ok(());
    }
    let selected = key.parse::<usize>().ok();
    let (index, (family, routes)) = families
        .into_iter()
        .enumerate()
        .find(|(i, (_, r))| selected == Some(*i) || r.iter().any(|(_, _, id)| id == &key))
        .ok_or("no matching routed family")?;
    let physical = family.propagators.len();
    let corner = powers(physical);
    let mut wanted = BTreeSet::new();
    let mut documents = 0;
    if mode == "envelope" {
        // Every linear loop contraction costs at least one numerator power. N physical
        // denominators bound the rank of a one-loop renormalizable ttH QCD graph.
        envelope(0, physical as i16, corner, &mut wanted);
    } else if mode != "check" {
        let ids: BTreeSet<_> = routes.iter().map(|(_, _, id)| id.as_str()).collect();
        for line in BufReader::new(fs::File::open(&mode)?).lines() {
            let line = line?;
            if !line.starts_with('{') {
                continue;
            }
            let doc: Value = serde_json::from_str(&line)?;
            if doc["id"].as_str().is_some_and(|v| ids.contains(v)) {
                let pp: Vec<[i16; 5]> = serde_json::from_value(doc["target_powers"].clone())?;
                wanted.extend(pp);
                documents += 1;
            }
        }
        if wanted.is_empty() {
            return Err("no completed graph projections for selected family".into());
        }
    }
    let physical_targets = wanted.len();
    wanted.insert(corner);
    for i in 0..physical {
        let mut dotted = corner;
        dotted[i] += 1;
        wanted.insert(dotted);
    }
    let mut tensor = corner;
    tensor[4] -= 2;
    wanted.insert(tensor);
    let mut mixed = corner;
    mixed[0] += 1;
    mixed[4] -= 1;
    wanted.insert(mixed);
    let targets: Vec<_> = wanted.into_iter().collect();
    let started = Instant::now();
    let prepared = family
        .probe(&targets)
        .map_err(|e| format!("setup family {index}: {e}"))?;
    let build = started.elapsed().as_secs_f64();
    let primes = reconstruction_primes(2);
    // Native denominator momenta are in (p1,p2,pt,ptbar) and t13,... are signed t-channel invariants.
    let q = |n, d| Rational::from((n, d));
    let papers = [
        (
            "numerator-physical",
            vec![
                q(13, 3),
                q(11, 30),
                q(20, 1),
                q(-22, 3),
                q(-3, 1),
                q(-17, 3),
                q(-29, 5),
            ],
        ),
        // paper bench: x23=-2p2.pt, x14=-2p1.ptbar and x35,x45 are recoil mass squares minus one.
        ("published-paper1", {
            let s = q(778, 21);
            let x23 = q(-119, 16);
            let x35 = q(232, 17);
            let x45 = q(111, 43);
            let x14 = q(-184, 25);
            let one = q(1, 1);
            vec![
                q(17, 5),
                q(12, 23),
                s.clone(),
                &one - &(&s - &x45 + &x23),
                &one + &x14,
                &one + &x23,
                &one - &(&s - &x35 + &x14),
            ]
        }),
    ];
    let mut tables = vec![];
    for (name, rational) in papers {
        for &prime in &primes {
            let field = Zp64::new(prime);
            let image: Vec<_> = rational
                .iter()
                .map(|r| {
                    rational_image(r, &field)
                        .map(|v| field.from_element(&v))
                        .ok_or("singular input fraction")
                })
                .collect::<Result<_, _>>()?;
            let start = Instant::now();
            let mut fresh = None;
            let (tab, selection) = match prepared.laporta.rational_table(prime, &rational, false) {
                Ok(t) => (t, "generic"),
                Err(e) if e.contains("unlucky") => {
                    let current = prepared
                        .fresh_at_point(prime, &rational)
                        .map_err(|x| format!("family {index} {name} {prime} reselect: {x}"))?;
                    let t = current.rational_table(prime, &[], false)?;
                    if t.masters != prepared.laporta.masters {
                        return Err(format!("specialized basis change in family {index} {name} {prime}: {:?} -> {:?}",prepared.laporta.masters,t.masters).into());
                    }
                    fresh = Some(current);
                    (t, "reselected_at_rational_point")
                }
                Err(e) => return Err(format!("family {index} {name} {prime}: {e}").into()),
            };
            let wall = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let independent = if let Some(p) = &fresh {
                p.rational_table(prime, &[], true)?
            } else {
                prepared.laporta.rational_table(prime, &rational, true)?
            };
            let checked = start.elapsed().as_secs_f64();
            if tab.values != independent.values {
                return Err("pivot replay mismatch".into());
            }
            tables.push(json!({"point":name,"coordinates":rational.iter().map(ToString::to_string).collect::<Vec<_>>(),"prime":prime,"residues":image,"values":tab.values,"sample_seconds":wall,"selection":selection,"independent_pivot_check_seconds":checked}));
        }
    }
    let result = json!({"schema":1,"family_index":index,"families_in_inventory":nfamilies,"family":family,"routes":routes,"mode":mode,"completed_graph_projections":documents,"physical_or_envelope_targets":physical_targets,"coordinate_chart":ROUTED_VARS,"integral_slots":prepared.coordinates,"targets":targets,"masters":prepared.laporta.masters,"setup":prepared.laporta.stats,"total_setup_seconds":build,"tables":tables});
    let result = serde_json::to_string(&result)?;
    if let Some(file) = output {
        fs::write(file, format!("{result}\n"))?;
    } else {
        println!("{result}");
    }
    Ok(())
}
