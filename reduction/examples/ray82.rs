//! Reconstruct every raw entry of the physical gg directional connection on a ray.
use rustred::algebra::reconstruct::{
    Interpolator, Lift, RationalFunction, Shape, Zp, fit_known_shape, probe_points,
    reconstruction_primes,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    env, fs,
    path::Path,
    time::Instant,
};
use symbolica::{
    domains::finite_field::{FiniteFieldCore, Zp64},
    prelude::Rational,
};
#[path = "ray82/export.rs"]
mod export;
#[path = "ray82/fit.rs"]
mod fit;
#[path = "ray82/io.rs"]
mod io;
use io::{Counts, Oracle, hash, read, write};
const N: usize = 82;
const MAX_PRIMES: usize = 36;
const Z_CAP: usize = 110;
const E_CAP: usize = 25;
type Sparse = BTreeMap<usize, u64>;
#[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
struct Entry {
    cell: usize,
    num: usize,
    den: usize,
    low: usize,
}
impl Entry {
    fn shape(&self) -> Shape {
        Shape {
            numerator: self.num,
            denominator: self.den,
            low: self.low,
            zero: false,
        }
    }
    fn slots(&self) -> usize {
        self.num + 1 + self.den - self.low
    }
}
#[derive(Serialize, Deserialize)]
struct Profile {
    entries: Vec<Entry>,
    provenance: Value,
    runs: Vec<Value>,
}
#[derive(Serialize, Deserialize)]
struct PrimeImage {
    prime: u64,
    functions: Vec<(Vec<u64>, Vec<u64>)>,
    counts: Counts,
    z_used: usize,
    elapsed: f64,
}
fn record_stage(
    cache: &Path,
    out: &Path,
    seconds: f64,
    new_primes: usize,
    completed: bool,
) -> Result<(), String> {
    let path = cache.join("stages.json");
    let mut stages: Vec<Value> = if path.exists() {
        read(&path)?
    } else {
        Vec::new()
    };
    stages.push(
        json!({"process_wall_seconds":seconds,"new_primes":new_primes,"completed":completed}),
    );
    write(&path, &stages)?;
    if completed {
        let metrics = out.join("gg-directional-de-metrics.json");
        let mut r: Value = read(&metrics)?;
        r["actual_stage_wall_seconds_including_startup_and_checkpoint_replay"] = json!(
            stages
                .iter()
                .filter_map(|s| s["process_wall_seconds"].as_f64())
                .sum::<f64>()
        );
        r["process_stages"] = json!(stages);
        write(&metrics, &r)?;
    }
    Ok(())
}
fn main() -> Result<(), String> {
    let start = Instant::now();
    let args: Vec<_> = env::args().skip(1).collect();
    if args.len() != 5 {
        return Err(
            "usage: ray82 ORACLE INVENTORY.json CHECKPOINT_DIR OUTPUT_DIR MAX_NEW_PRIMES".into(),
        );
    }
    let exe = Path::new(&args[0]);
    let inventory = Path::new(&args[1]);
    let cache = Path::new(&args[2]);
    let out = Path::new(&args[3]);
    let budget: usize = args[4].parse::<usize>().map_err(|e| e.to_string())?;
    fs::create_dir_all(cache)
        .and_then(|_| fs::create_dir_all(out))
        .map_err(|e| e.to_string())?;
    let mut oracle = Oracle::new(exe, inventory)?;
    let basis_file = inventory
        .parent()
        .ok_or("inventory directory")?
        .join("master-bank-keys.json");
    let reference: Value = read(&basis_file)?;
    if reference["gg"] != oracle.meta["basis"] {
        return Err("82-column order differs from independent saved master keys".into());
    }
    let provenance = json!({
        "oracle_blake3": hash(exe)?,
        "fitter_blake3": hash(&env::current_exe().map_err(|e|e.to_string())?)?,
        "inventory_blake3": hash(inventory)?,
        "basis_blake3": hash(&basis_file)?,
        "anchor": oracle.meta["anchor"],
        "h": oracle.meta["h"],
        "velocity": oracle.meta["velocity"],
        "version": 1,
    });
    let primes = reconstruction_primes(80);
    let profile_path = cache.join("profile.json");
    let profile: Profile = if profile_path.exists() {
        let p: Profile = read(&profile_path)?;
        if p.provenance != provenance {
            return Err("checkpoint identity changed; use another checkpoint directory".into());
        }
        p
    } else {
        let p = fit::profile(&mut oracle, &primes[56..60], provenance)?;
        write(&profile_path, &p)?;
        p
    };
    let slots = profile.entries.iter().map(Entry::slots).sum::<usize>();
    let mut lifts = vec![Lift::carrying(); slots];
    let mut reports = Vec::new();
    let mut new = 0;
    for (i, &p) in primes.iter().take(MAX_PRIMES).enumerate() {
        let path = cache.join(format!("prime-{i:02}.json"));
        let image: PrimeImage = if path.exists() {
            read(&path)?
        } else {
            if new >= budget {
                break;
            }
            let image = match fit::train(&mut oracle, p, i, &profile.entries) {
                Ok(image) => image,
                Err(reason) => {
                    write(
                        &cache.join("bounded-failure.json"),
                        &json!({
                            "prime": p,
                            "prime_index": i,
                            "reason": reason,
                            "elapsed_seconds": start.elapsed().as_secs_f64(),
                            "previous_prime_reports": reports,
                        }),
                    )?;
                    return Err(reason);
                }
            };
            write(&path, &image)?;
            new += 1;
            image
        };
        if image.prime != p || image.functions.len() != slots {
            return Err("invalid prime checkpoint".into());
        }
        let field = Zp64::new(p);
        let t = Instant::now();
        for (known, (num, den)) in lifts.iter_mut().zip(&image.functions) {
            if known.result().is_none() {
                known.add(
                    &field,
                    &num.iter().map(|&x| field.to_element(x)).collect::<Vec<_>>(),
                    &den.iter().map(|&x| field.to_element(x)).collect::<Vec<_>>(),
                );
            }
        }
        let stable = lifts.iter().filter(|v| v.result().is_some()).count();
        let report = json!({
            "prime": p,
            "univariate_z_samples": image.z_used,
            "matrix_probes": image.counts,
            "training_seconds": image.elapsed,
            "crt_seconds": t.elapsed().as_secs_f64(),
            "stable_functions": stable,
            "coefficient_functions": slots,
        });
        eprintln!(
            "prime {i}: {stable}/{slots} stable; {} matrix evaluations, {:.3} s",
            image.counts.attempted, image.elapsed
        );
        reports.push(report);
        if stable == slots {
            let functions = lifts
                .into_iter()
                .map(|a| a.result().unwrap().clone())
                .collect::<Vec<_>>();
            export::finish(
                &mut oracle,
                out,
                &profile,
                &functions,
                &reports,
                &primes[72..75],
            )?;
            return record_stage(cache, out, start.elapsed().as_secs_f64(), new, true);
        }
    }
    write(
        &cache.join("progress.json"),
        &json!({
            "status": "partial",
            "eps_discovery": profile.runs,
            "training": reports,
            "limit_training_primes": MAX_PRIMES,
            "nonzero_entries": profile.entries.len(),
        }),
    )?;
    eprintln!("checkpointed {} primes", reports.len());
    record_stage(cache, out, start.elapsed().as_secs_f64(), new, false)?;
    Ok(())
}
