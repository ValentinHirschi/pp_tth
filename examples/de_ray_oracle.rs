//! Pointwise and direct exact 82-master directional differential equations.
use pp_tth::families::{Inventory, ScalarSector};
use pp_tth::kinematics::{Orientation, PhaseSpacePoint};
use pp_tth::master_bank::{CommonBank, SectorCatalog};
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    env, fs,
    io::{self, BufRead, Write},
    path::Path,
    time::Instant,
};
use symbolica::domains::{
    Field,
    finite_field::{FiniteFieldCore, Zp64},
    rational::Q,
};
use symbolica::prelude::*;

const ANCHOR: [i64; 5] = [13, -6, -3, -2, -4];
const VELOCITY: [(i64, i64); 5] = [(1, 1), (1, 3), (-1, 4), (1, 5), (-1, 6)];
fn rational(x: &str) -> Result<Rational, String> {
    x.parse::<rug::Rational>()
        .map(Rational::from)
        .map_err(|e| e.to_string())
}
fn matrix<F: Field>(
    catalog: &SectorCatalog,
    f: F,
    x: [F::Element; 7],
    d: F::Element,
    v: &[F::Element; 5],
    expected: Option<&[ScalarSector]>,
) -> Result<(Vec<ScalarSector>, BTreeMap<usize, F::Element>), String> {
    let mut bank = CommonBank::new(catalog, f.clone(), x, d)?;
    let basis: Vec<_> = bank.masters().cloned().collect();
    if basis.len() != 82 || expected.is_some_and(|b| b != basis) {
        return Err("directional master order or dimension changed".into());
    }
    let axes = bank.connection()?;
    let mut out = BTreeMap::new();
    for (axis, weight) in axes.iter().zip(v) {
        for (row, terms) in axis.iter().enumerate() {
            for (col, c) in terms {
                f.add_mul_assign(
                    out.entry(82 * row + col).or_insert_with(|| f.zero()),
                    weight,
                    c,
                );
            }
        }
    }
    out.retain(|_, v| !f.is_zero(v));
    Ok((basis, out))
}
fn chart<F: Field>(f: &F, z: &F::Element) -> ([F::Element; 7], [F::Element; 5]) {
    let v = VELOCITY.map(|(a, b)| f.div(&f.nth(a.into()), &f.nth(b.into())));
    let x = std::array::from_fn(|i| {
        if i == 0 {
            f.one()
        } else if i == 1 {
            f.div(&f.nth(12.into()), &f.nth(23.into()))
        } else {
            f.add(&f.nth(ANCHOR[i - 2].into()), &f.mul(&v[i - 2], z))
        }
    });
    (x, v)
}
fn query(catalog: &SectorCatalog, basis: &[ScalarSector], input: &Value) -> Result<Value, String> {
    let start = Instant::now();
    match input["op"].as_str() {
        Some("meta") => Ok(json!({
            "basis": basis,
            "anchor": ANCHOR,
            "h": "12/23",
            "velocity": ["1","1/3","-1/4","1/5","-1/6"],
            "coordinates": ["s12","t13","t14","t23","t24"],
            "physical_orientation": "negative",
        })),
        Some("mod") => {
            let p = input["prime"].as_u64().ok_or("bad prime")?;
            let f = Zp64::new(p);
            let z = f.to_element(input["z"].as_u64().ok_or("bad z")?);
            let (x, v) = chart(&f, &z);
            let mut samples = Vec::new();
            for e in input["eps"].as_array().ok_or("expected an eps array")? {
                let e = f.to_element(e.as_u64().ok_or("bad eps")?);
                let d = f.sub(&f.nth(4.into()), &f.mul(&f.nth(2.into()), &e));
                let sample = match matrix(catalog, f.clone(), x, d, &v, Some(basis)) {
                    Ok((_, a)) => json!(
                        a.into_iter()
                            .map(|(i, c)| (i, f.from_element(&c)))
                            .collect::<Vec<_>>()
                    ),
                    Err(error) => json!({"error":error}),
                };
                samples.push(sample);
            }
            Ok(json!({"samples":samples,"seconds":start.elapsed().as_secs_f64()}))
        }
        Some("exact") => {
            let z = rational(input["z"].as_str().ok_or("bad exact z")?)?;
            let e = rational(input["eps"].as_str().ok_or("bad exact eps")?)?;
            let (x, v) = chart(&Q, &z);
            let (_, a) = matrix(
                catalog,
                Q,
                x,
                Rational::from(4) - e * Rational::from(2),
                &v,
                Some(basis),
            )?;
            Ok(
                json!({"values":a.into_iter().map(|(i,c)|(i,c.to_string())).collect::<Vec<_>>(),"seconds":start.elapsed().as_secs_f64()}),
            )
        }
        _ => Err("unknown directional oracle request".into()),
    }
}
fn main() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let path = args
        .next()
        .ok_or("usage: de_ray_oracle INVENTORY.json [direct MAP.json REPORT.json]")?;
    let file: Value = serde_json::from_slice(&fs::read(&path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let inventory: Inventory = serde_json::from_value(file["channels"]["gg"]["inventory"].clone())
        .map_err(|e| e.to_string())?;
    let catalog = SectorCatalog::new(&inventory);
    PhaseSpacePoint::from_invariants(
        ANCHOR.map(|n| n as f64),
        1.,
        (12.0f64 / 23.).sqrt(),
        Orientation::Negative,
    )
    .map_err(|e| format!("unphysical anchor: {e}"))?;
    let f = Zp64::new(1000000007);
    let (x, _) = chart(&f, &f.zero());
    let anchor_bank = CommonBank::new(&catalog, f.clone(), x, f.nth(13.into()))
        .map_err(|s| format!("irregular anchor: {s}"))?;
    let basis: Vec<_> = anchor_bank.masters().cloned().collect();
    if basis.len() != 82 {
        return Err("unexpected basis rank".into());
    }
    if let Some(command) = args.next() {
        if command != "direct" {
            return Err("expected direct".into());
        }
        return direct::verify(
            &catalog,
            &basis,
            Path::new(&args.next().ok_or("missing map")?),
            Path::new(&args.next().ok_or("missing report")?),
        );
    }
    let mut stdout = io::BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let req: Value =
            serde_json::from_str(&line.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        let answer = query(&catalog, &basis, &req).unwrap_or_else(|e| json!({"error":e}));
        serde_json::to_writer(&mut stdout, &answer).map_err(|e| e.to_string())?;
        writeln!(stdout)
            .and_then(|_| stdout.flush())
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

#[path = "de_ray_oracle/direct.rs"]
mod direct;

#[path = "de_ray_oracle/bubbles.rs"]
mod bubbles;

#[path = "de_ray_oracle/subsectors.rs"]
mod subsectors;
