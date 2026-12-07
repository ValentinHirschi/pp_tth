//! Certify common one-loop kinematic routes while varying mH²/mt².
//! Pass a JSON object of named paths. Each node holds six exact rational
//! strings ordered h, s12, t13, t14, t23, t24.
use pp_tth::{
    families::Inventory,
    master_bank::{BankPoint, SectorCatalog},
    transport::CausalDomain,
};
use serde_json::{Value, json};
use std::{array, collections::BTreeMap, error::Error, fs, time::Instant};
use symbolica::prelude::Rational;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

fn point(coords: &[String; 6]) -> Result<BankPoint> {
    let variables = coords
        .iter()
        .map(|v| v.parse::<rug::Rational>().map(Rational::from))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    Ok(BankPoint {
        higgs_mass_squared: variables[0].clone(),
        coordinates: array::from_fn(|j| variables[j + 1].clone()),
    })
}

fn main() -> Result<()> {
    let arg = std::env::args()
        .nth(1)
        .ok_or("expected a JSON file of named paths")?;
    let raw = fs::read_to_string(arg)?;
    let input: Value = serde_json::from_str(&raw)?;
    let paths: BTreeMap<String, Vec<[String; 6]>> =
        serde_json::from_value(input.get("nodes").unwrap_or(&input).clone())?;
    let inventory: Value =
        serde_json::from_str(include_str!("../benchmarks/one-loop-families.json"))?;
    let mut results = Vec::new();
    for channel in ["gg", "qqbar"] {
        let data: Inventory =
            serde_json::from_value(inventory["channels"][channel]["inventory"].clone())?;
        let then = Instant::now();
        let domain = CausalDomain::new(&SectorCatalog::new(&data))?;
        let prep = then.elapsed().as_secs_f64();
        for (label, nodes) in &paths {
            if nodes.len() < 2 {
                return Err("a path requires at least two physical nodes".into());
            }
            let points = nodes.iter().map(point).collect::<Result<Vec<_>>>()?;
            let mut segments = Vec::new();
            for pair in points.windows(2) {
                let then = Instant::now();
                let route = domain.certify_varying_mass_real(&pair[0], &pair[1]);
                match route {
                    Ok(route)=>segments.push(json!({"verified":true,"surfaces":route.checked_surfaces,"subdivisions":route.subdivisions,
                                                   "seconds":then.elapsed().as_secs_f64()})),
                    Err(error)=>segments.push(json!({"verified":false,"error":error.to_string(),"seconds":then.elapsed().as_secs_f64()})),
                }
            }
            results.push(json!({"channel":channel,"path":label,"domain_preparation_seconds":prep,"segments":segments}));
        }
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({"schema":"pp-tth-physical-changing-h-routes-v1",
        "variable_order":["h","s12","t13","t14","t23","t24"],"nodes":paths,"certificates":results}))?
    );
    Ok(())
}
