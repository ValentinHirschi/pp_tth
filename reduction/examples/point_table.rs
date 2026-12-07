//! Reconstruct, checkpoint or merge point-specific signed reductions for a DiagramProjector manifest.
use pp_tth_reduction::point_table::{Demand, FamilyDemand, Point, export_family};
use serde_json::{Value, json};
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
    time::Instant,
};

fn source_digest() -> String {
    let mut h = blake3::Hasher::new();
    for f in [
        include_bytes!("../src/point_table.rs").as_slice(),
        include_bytes!("../src/routed.rs").as_slice(),
        include_bytes!("../src/ibp.rs").as_slice(),
        include_bytes!("../Cargo.lock").as_slice(),
    ] {
        h.update(f);
        h.update(&[0]);
    }
    h.finalize().to_hex().to_string()
}
fn atomic_json(output: &Path, doc: &Value) -> Result<(), String> {
    let tmp = output.with_extension(format!("tmp-{}", std::process::id()));
    fs::write(&tmp, serde_json::to_vec(doc).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    fs::rename(tmp, output).map_err(|e| e.to_string())
}
fn from_checkpoint(
    path: &Path,
    point: &Point,
    channel: &str,
    demand: &FamilyDemand,
    digest: &str,
) -> Result<Value, String> {
    let doc: Value =
        serde_json::from_slice(&fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?)
            .map_err(|e| e.to_string())?;
    if doc["schema"] != "pp-tth-point-reduction-v1"
        || doc["variable"] != "epsilon"
        || doc["channel"] != channel
        || doc["point"] != point.document()
        || doc["source"]["exporter_digest"] != digest
    {
        return Err(format!(
            "checkpoint metadata mismatch in {}",
            path.display()
        ));
    }
    let families = doc["families"]
        .as_array()
        .ok_or("checkpoint has no family")?;
    if families.len() != 1 {
        return Err("individual checkpoint must describe exactly one family".into());
    }
    let row = &families[0];
    if serde_json::to_value(&demand.family).map_err(|e| e.to_string())? != row["family"]
        || serde_json::to_value(demand.coordinates).map_err(|e| e.to_string())?
            != row["coordinates"]
    {
        return Err("checkpoint geometry mismatch".into());
    }
    let rows = row["rows"]
        .as_array()
        .ok_or("checkpoint has no physical target rows")?;
    if rows.len() != demand.targets.len()
        || rows
            .iter()
            .zip(&demand.targets)
            .any(|(r, p)| r["powers"] != json!(p))
    {
        return Err("checkpoint target powers mismatch".into());
    }
    Ok(row.clone())
}
fn document(
    point: &Point,
    channel: &str,
    source: &Value,
    records: Vec<Value>,
    elapsed: f64,
) -> Value {
    json!({"schema":"pp-tth-point-reduction-v1","channel":channel,"point":point.document(),"variable":"epsilon","dimension":"d=4-2*epsilon","source":source,"families":records,"total_seconds":elapsed})
}

fn main() -> Result<(), String> {
    let mut args = std::env::args_os().skip(1);
    let input = PathBuf::from(
        args.next()
            .ok_or("expected point manifest and output file")?,
    );
    let output = PathBuf::from(args.next().ok_or("missing output path")?);
    let mut budget = 256usize;
    let mut subset = None;
    let mut merge = None;
    let mut checkpoints = None;
    while let Some(a) = args.next() {
        let arg = args.next().ok_or("missing option value")?;
        match a.to_str() {
            Some("--merge") => merge = Some(PathBuf::from(arg)),
            Some("--checkpoints") => checkpoints = Some(PathBuf::from(arg)),
            Some("--max-primes") | Some("--family") => {
                let n = arg
                    .into_string()
                    .map_err(|_| "invalid argument")?
                    .parse::<usize>()
                    .map_err(|e| e.to_string())?;
                if a == "--family" {
                    subset = Some(n);
                } else {
                    budget = n;
                }
            }
            _ => return Err("unknown option".into()),
        }
    }
    if (subset.is_some() || checkpoints.is_some()) && merge.is_some() {
        return Err("select one family or merge the complete manifest".into());
    }
    if let Some(dir) = &checkpoints {
        fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    }
    let manifest: Demand = serde_json::from_slice(&fs::read(&input).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let point = Point::new(&manifest.point)?;
    if subset.is_some_and(|i| i >= manifest.families.len()) || manifest.families.is_empty() {
        return Err("requested family does not exist".into());
    }
    let start = Instant::now();
    let mut records = Vec::new();
    let digest = source_digest();
    let revision = Command::new("git")
        .args(["-C", env!("CARGO_MANIFEST_DIR"), "rev-parse", "HEAD"])
        .output()
        .ok()
        .filter(|r| r.status.success())
        .and_then(|r| String::from_utf8(r.stdout).ok())
        .map(|s| s.trim().to_string());
    let source = json!({"project_revision":revision,"exporter_digest":digest,"rustred":"af92d53d7db0a6c53e1b14c98bbce10569c8edd4","symbolica":"394f6e16d97823ac3920e95a5537741a26622dcd"});
    for (i, fam) in manifest.families.iter().enumerate() {
        if subset.is_some_and(|j| j != i) {
            continue;
        }
        let checkpoint = checkpoints
            .as_ref()
            .map(|dir| dir.join(format!("family-{i}.json")));
        if let Some(dir) = &merge {
            records.push(from_checkpoint(
                &dir.join(format!("family-{i}.json")),
                &point,
                &manifest.channel,
                fam,
                &digest,
            )?);
        } else if let Some(path) = checkpoint.as_ref().filter(|p| p.exists()) {
            records.push(from_checkpoint(
                path,
                &point,
                &manifest.channel,
                fam,
                &digest,
            )?);
        } else {
            eprintln!("family {i}, {} signed targets", fam.targets.len());
            let at = Instant::now();
            let row = export_family(fam, &point, budget).map_err(|e| format!("family {i}: {e}"))?;
            if let Some(path) = checkpoint.as_ref() {
                atomic_json(
                    path,
                    &document(
                        &point,
                        &manifest.channel,
                        &source,
                        vec![row.clone()],
                        at.elapsed().as_secs_f64(),
                    ),
                )?;
            }
            records.push(row);
        }
    }
    atomic_json(
        &output,
        &document(
            &point,
            &manifest.channel,
            &source,
            records,
            start.elapsed().as_secs_f64(),
        ),
    )
}
