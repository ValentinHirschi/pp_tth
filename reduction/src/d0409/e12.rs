//! Independent ordinary RustRed sources of the rank-lowering sector-223 relation.
use super::reference::{Mod, Reference, Row};
use super::{GRAPH, Input, N, Powers, VARIABLES, source};
use crate::two_loop_nf::GeneratedRows;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{collections::BTreeSet, time::Instant};
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
#[derive(Deserialize)]
struct Bank {
    event: [String; 6],
    maps: Vec<Target>,
}
#[derive(Deserialize)]
struct Target {
    e12_seed: Powers,
}
pub fn audit(raw: &str) -> Result<Value, String> {
    let expected: Input = serde_json::from_str(GRAPH).map_err(|e| e.to_string())?;
    let bank: Bank = serde_json::from_str(raw).map_err(|e| e.to_string())?;
    if bank.event != expected.physical_point.coordinates {
        return Err("unexpected e12 route event".into());
    }
    let seeds = bank
        .maps
        .into_iter()
        .map(|t| t.e12_seed)
        .collect::<BTreeSet<_>>();
    let mut edges = expected
        .native_graph
        .edges
        .into_iter()
        .filter(|e| !e.external)
        .collect::<Vec<_>>();
    edges.sort_by_key(|e| e.edge);
    let t = Instant::now();
    let rows = GeneratedRows::<N>::compile(&source(&edges)?, &VARIABLES, 12)?;
    let compile = t.elapsed().as_secs_f64();
    let mut runs = vec![];
    for (p, d, small) in [
        (1_000_000_007, "37/10", false),
        (1_000_000_009, "29/7", false),
        (1_000_000_007, "4", true),
    ] {
        let f = Zp64::new(p);
        let arithmetic = Mod(p);
        let small_chart = ["12/23", "13", "-6", "-3", "-2", "-4"];
        let chart = if small {
            small_chart
        } else {
            bank.event.each_ref().map(String::as_str)
        };
        let coordinates = std::iter::once(d)
            .chain(chart)
            .map(|s| arithmetic.rational(s))
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "coordinate dimensions")?;
        let direct = Reference::new(arithmetic, coordinates, &edges)?;
        let point = coordinates.map(|x| f.to_element(x));
        let mut cells = 0;
        let mut zeros = 0;
        let t = Instant::now();
        for &n in &seeds {
            let native = rows
                .row(&f, &point, n, &[(3, 1), (5, 1)])?
                .into_iter()
                .map(|(key, c)| (key, f.from_element(&c)))
                .collect::<Row>();
            let mut reference = direct.row(n, 3);
            for (key, c) in direct.row(n, 5) {
                let x = reference.entry(key).or_default();
                *x = (*x + c) % p;
            }
            reference.retain(|_, c| *c != 0);
            if native != reference {
                return Err(format!("mismatching shifted Euler form {n:?} at {p}"));
            }
            let r: i16 = n[8..].iter().map(|x| -x).sum();
            let diagonal = (coordinates[0] + p + u64::try_from(r).unwrap() - 3 - n[6] as u64) % p;
            if native.get(&n).copied().unwrap_or(0) != diagonal {
                return Err("incorrect e12 diagonal".into());
            }
            if diagonal == 0 {
                zeros += 1;
            }
            cells += native.len();
        }
        runs.push(json!({"prime":p,"d":d,"chart":chart,"distinct_seeds":seeds.len(),"ordinary_rustred_coefficient_entries":cells,"zero_diagonals_in_undivided_rows":zeros,"seconds":t.elapsed().as_secs_f64()}));
    }
    Ok(
        json!({"schema":"pp-tth.d0409.e12-native-ibp.v1","generator":"RustRed prepare_ordinary_ibp; contracted vector l+p1 uses ordinals 3 and 5, both d/dl.","compile_seconds":compile,"runs":runs,"input_blake3":blake3::hash(raw.as_bytes()).to_hex().to_string()}),
    )
}
