//! Streaming finite-field oracle for the physical four-top-propagator box.
use pp_tth::{
    families::{Family, Mass, Propagator},
    master_bank::{CommonBank, SectorCatalog},
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::io::{self, BufRead, Write};
use symbolica::prelude::*;

#[derive(Deserialize)]
struct Query {
    prime: u64,
    point: [u64; 4],
    #[serde(default)]
    targets: Vec<[u16; 4]>,
}

fn evaluate(family: &Family, catalog: &SectorCatalog, q: Query) -> Result<Value, String> {
    if q.prime < 3 || q.point.iter().any(|&v| v >= q.prime) {
        return Err("expected reduced coordinates in an odd prime field".into());
    }
    let f = Zp64::new(q.prime);
    let [d, s, a, b] = q.point.map(|v| f.to_element(v));
    let two = f.nth(2.into());
    let rho = f.div(&f.nth(12.into()), &f.nth(23.into()));
    // a=s−2+t13+t14, b=s−2+t23+t24. Restricted family depends only on s,a,b.
    let t14 = f.add(&f.sub(&a, &s), &two);
    let t24 = f.add(&f.sub(&b, &s), &two);
    let mut bank = CommonBank::new(
        catalog,
        f.clone(),
        [f.one(), rho, s, f.zero(), t14, f.zero(), t24],
        d,
    )?;
    let n = bank.masters().count();
    let mut basis = vec![None; n];
    for mask in 1..16 {
        let indices = (0..4)
            .map(|i| u16::from(mask & (1 << i) != 0))
            .collect::<Vec<_>>();
        let row = bank.reduce(family, &indices)?;
        if row.len() == 1 {
            let (&col, v) = row.first_key_value().unwrap();
            if f.is_one(v) && basis[col].is_none() {
                basis[col] = Some(indices);
            }
        }
    }
    let basis = basis
        .into_iter()
        .collect::<Option<Vec<_>>>()
        .ok_or("box basis not expressible as a corner")?;
    let projected = q
        .targets
        .iter()
        .map(|p| {
            bank.reduce(family, p).map(|row| {
                (0..n)
                    .map(|i| row.get(&i).map(|v| f.from_element(v)).unwrap_or(0))
                    .collect::<Vec<_>>()
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let matrix = bank.connection()?;
    let mut output = Vec::with_capacity(3 * n * n);
    for axis in [0, 1, 2] {
        for i in 0..n {
            for j in 0..n {
                let get = |k: usize| matrix[k][i].get(&j).cloned().unwrap_or_else(|| f.zero());
                let val = match axis {
                    0 => f.sub(&f.sub(&get(0), &get(2)), &get(4)),
                    1 => get(2),
                    _ => get(4),
                };
                output.push(f.from_element(&val));
            }
        }
    }
    Ok(json!({"basis":basis,"variables":["s","a","b"],"values":output,"targets":projected}))
}

pub fn stream() -> Result<(), String> {
    let family = Family {
        propagators: [[0; 4], [-1, 0, 0, 0], [0, 1, -1, -1], [0, 0, -1, -1]]
            .map(|shift| Propagator {
                shift,
                mass: Mass::Top,
            })
            .to_vec(),
    };
    let catalog = SectorCatalog::from_families([family.clone()]);
    let mut out = io::stdout().lock();
    for line in io::stdin().lock().lines() {
        let line = line.map_err(|e| e.to_string())?;
        let result = serde_json::from_str(&line)
            .map_err(|e| e.to_string())
            .and_then(|q| evaluate(&family, &catalog, q))
            .unwrap_or_else(|e| json!({"error":e}));
        serde_json::to_writer(&mut out, &result).map_err(|e| e.to_string())?;
        writeln!(out)
            .and_then(|()| out.flush())
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}
