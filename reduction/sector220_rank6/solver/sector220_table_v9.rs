//! sector220_table v9 = v8 (sector220_table_v8.rs, unchanged next to this file) plus checkpoint/resume.
//!
//! Mathematics, primes, probe points and the table are those of v8: v9 only adds state on disk.
//! Native mask 220 (published T1 sector 118): ordinary Laporta reduction of every requested dotted and tensor
//! word at one fixed rational event, with the dimension free; each modular sample is rotated from RustRed's
//! masters into the literal T1 basis rows, so the reconstructed rational functions of epsilon multiply
//! literature masters.
//!
//! usage: sector220_table_v9 survey MANIFEST OUTPUT
//!        sector220_table_v9 select MANIFEST OUTPUT                (v9: selection + snapshot only; needs PP_TTH_CHECKPOINT)
//!        sector220_table_v9 table  MANIFEST OUTPUT [MAX_PRIMES]
//!        sector220_table_v9 check  MANIFEST TABLE OUTPUT
//!        sector220_table_v9 dump   MANIFEST OUTPUT
//!
//! Checkpointing (PP_TTH_CHECKPOINT=DIR on durable storage; without it v9 behaves like v8):
//! * DIR/INPUT: blake3 over the manifest bytes, PP_TTH_EXTRA_S, PP_TTH_TRUNCATE, the solver, RustRed and
//!   Symbolica versions. A directory stamped with another input is refused (exit 65), never reused.
//! * DIR/selection.rrsess + selection.json: the post-selection snapshot (RustRed session codec: selected rows
//!   and their identities, pivot order, masters, router-bound key; the sidecar carries the Kira box, the
//!   statistics and the checksum). Any later process (another node, another job, fewer cores, less memory)
//!   restores it and goes straight to sampling. `check` uses selection-reversed.*.
//! * DIR/selection-attempts.json: seed boxes already tried without the literal master count (skipped on resume).
//! * DIR/table-pMAX/: survey.json, checks.json, images-RRR-P.json (as v8), partial-RRR-P.jsonl (every
//!   completed sample of an unfinished prime round, appended and fsynced; a torn tail is dropped), verify-K.json
//!   and dump-Q.json. PP_TTH_SLICE=i/n works as in v8 inside this directory.
//! * Signals (only with PP_TTH_CHECKPOINT): SIGUSR1 or SIGTERM during sampling exits 75 at once (all completed
//!   work is on disk); during selection the process finishes the selection, writes the snapshot and exits 75.
//!   Rerun the same command to resume. SIGKILL at any time leaves a consistent directory.
//! * After the selection the modular elimination system is released (RustRed `release_modular`) unless
//!   PP_TTH_KEEP_MODULAR=1: sampling needs only the selection, so the sampling phase runs in less memory.
//! * OUTPUT as v8 (plus a "checkpoint" block) and OUTPUT.canonical.json: the deterministic content only (no
//!   timings, pids, seconds or checkpoint data), byte-identical across interrupted and uninterrupted runs.
use pp_tth_reduction::checkpoint::{self as ck, Dir, Phase};
use rustred::input::{Compiler, Limits, LoweringLimits};
use rustred::sector::CutConstraint;
use rustred::solver::sector_box::{
    BoxLaportaSession, BoxOptions, ExplicitSample, ExplicitTable, IdentityRouter, SectorRouter, Seeding,
};
use std::cell::RefCell;
use std::sync::Arc;
use rustred::algebra::reconstruct::{
    Interpolator, Lift, RationalFunction, Zp, fit_known_shape, probe_points, rational_image,
    reconstruction_primes,
};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;

const VARS: [&str; 1] = ["d"];
const SOLVER: &str = "sector220_table_v9";
type W = [i16; 11];

fn word(v: &Value) -> Result<W, String> {
    let a: Vec<i16> = v
        .as_array()
        .ok_or("word must be an array")?
        .iter()
        .map(|x| x.as_i64().map(|y| y as i16).ok_or("integer power"))
        .collect::<Result<_, _>>()?;
    a.try_into().map_err(|_| "expected eleven powers".into())
}
fn rational(v: &Value) -> Result<Rational, String> {
    let s = v.as_str().ok_or("rational strings expected")?;
    Ok(Rational::from(
        s.parse::<rug::Rational>().map_err(|e| e.to_string())?,
    ))
}

/// Family, router and options of one seed box (identical for a fresh selection and a restore).
struct Setup {
    family: Arc<rustred::family::IntegralFamily>,
    router: Arc<dyn SectorRouter<11>>,
    options: BoxOptions,
    kira: (u8, u8, u8),
}
fn setup(source: &str, targets: &[W], extra_s: u8, truncate: Option<i16>) -> Result<Setup, String> {
    let fail = |e: rustred::input::Error| e.to_string();
    let def = Compiler::new(Limits::default()).map_err(fail)?.compile_compact(source, None).map_err(fail)?;
    let family = Arc::new(def.into_lowered(LoweringLimits::default()).map_err(|e| e.to_string())?.into_family());
    let router: Arc<dyn SectorRouter<11>> = IdentityRouter::shared(&family).map_err(|e| e.to_string())?;
    let lines = |n: &W| n.iter().filter(|&&v| v > 0).count() as u8;
    let dots = |n: &W| n.iter().map(|&v| (v - 1).max(0) as u8).sum::<u8>();
    let rank = |n: &W| n.iter().map(|&v| (-v).max(0) as u8).sum::<u8>();
    let r = targets.iter().map(|n| lines(n) + dots(n)).max().unwrap_or(1);
    let s = targets.iter().map(rank).max().unwrap_or(0).max(1) + extra_s;
    let d = targets.iter().map(dots).max().unwrap_or(0).max(1);
    let workers: usize = std::env::var("PP_TTH_WORKERS").ok().and_then(|v| v.parse().ok()).unwrap_or(1);
    let options = BoxOptions { workers, seeding: Seeding::KiraBox { r, s, d }, truncate, ..BoxOptions::default() };
    Ok(Setup { family, router, options, kira: (r, s, d) })
}

/// RustRed session with the Kira box set from the demand of a two-loop family:
/// r = lines + dots of the hardest target, numerator rank s and dots d of the
/// demand, and the Kira-3 subsector numerator truncation l (PP_TTH_TRUNCATE).
struct Laporta {
    session: RefCell<BoxLaportaSession<11>>,
    targets: Vec<W>,
    masters: Vec<W>,
    stats: Value,
    /// Checkpoint facts of this process (not part of the canonical output).
    snapshot: Value,
}
impl Laporta {
    /// Grow the seed rank until the literal master count is reached (at most three steps); with a checkpoint
    /// directory restore a committed snapshot instead, skip attempts already known to fail, and snapshot the
    /// successful selection.
    fn grown(source: &str, targets: &[W], want: usize, dir: Option<&Dir>, snap: &str) -> Result<Self, String> {
        if let Some(d) = dir
            && let Some((bytes, meta)) = d.read_snapshot(snap)?
        {
            return Self::restore(source, targets, want, &bytes, meta);
        }
        ck::set_phase(Phase::Selection);
        ck::self_signal(Phase::Selection, 0);
        let first: u8 = std::env::var("PP_TTH_EXTRA_S").ok().map(|v| v.parse()).transpose().map_err(|e: std::num::ParseIntError| e.to_string())?.unwrap_or(1);
        let attempts_path = dir.map(|d| d.join(&format!("{snap}-attempts.json")));
        let mut tried: Vec<Value> = match &attempts_path {
            Some(p) => match std::fs::read(p) {
                Ok(raw) => serde_json::from_slice(&raw).map_err(|e| format!("{}: {e}", p.display()))?,
                Err(_) => vec![],
            },
            None => vec![],
        };
        let truncations: Vec<Option<i16>> = match std::env::var("PP_TTH_TRUNCATE") {
            Ok(v) => v.split(',').map(|x| x.parse::<i16>().map(Some).map_err(|e| e.to_string())).collect::<Result<_, _>>()?,
            Err(_) => vec![None],
        };
        for truncate in truncations {
            for extra in first..first + 3 {
                let known = tried.iter().find(|t| t["extra_s"] == json!(extra) && t["truncate"] == json!(truncate)).cloned();
                if let Some(t) = known {
                    eprintln!("seed rank +{extra}, truncate {truncate:?}: {} masters (recorded attempt, skipped)", t["master_count"]);
                } else {
                    let mut l = Self::new(source, targets, extra, truncate)?;
                    if l.masters.len() == want {
                        if let Some(d) = dir {
                            let t = Instant::now();
                            let bytes = l.session.borrow().to_native_bytes().map_err(|e| e.to_string())?;
                            let encode = t.elapsed().as_secs_f64();
                            let meta = json!({"solver": SOLVER, "rustred_rev": ck::RUSTRED_REV, "extra_s": extra,
                                "truncate": truncate, "masters": l.masters, "stats": l.stats,
                                "vm_hwm_kib_at_snapshot": ck::mem_kib("VmHWM:")});
                            let mut info = d.write_snapshot(snap, &bytes, meta)?;
                            info["encode_seconds"] = json!(encode);
                            l.snapshot = json!({"written": info, "restored": false});
                        }
                        l.release();
                        if dir.is_some() {
                            ck::flush_point("the selection snapshot");
                        }
                        return Ok(l);
                    }
                    eprintln!("seed rank +{extra}, truncate {truncate:?}: {} masters", l.masters.len());
                    tried.push(json!({"extra_s": extra, "truncate": truncate, "master_count": l.masters.len(), "masters": l.masters}));
                    if let Some(p) = &attempts_path {
                        ck::atomic_write(p, &serde_json::to_vec_pretty(&tried).map_err(|e| e.to_string())?)?;
                        ck::flush_point("the failed-attempt record");
                    }
                }
                if truncate.is_some() {
                    break; // a truncation failure is not cured by the top-sector rank
                }
            }
        }
        Err(format!("no seed box gave {want} masters: {tried:?}"))
    }
    fn restore(source: &str, targets: &[W], want: usize, bytes: &[u8], meta: Value) -> Result<Self, String> {
        let t = Instant::now();
        let extra = meta["extra_s"].as_u64().ok_or("snapshot: extra_s")? as u8;
        let truncate = meta["truncate"].as_i64().map(|x| x as i16);
        let st = setup(source, targets, extra, truncate)?;
        let session = BoxLaportaSession::from_native_bytes(bytes, st.family, st.router, st.options).map_err(|e| e.to_string())?;
        let masters: Vec<W> = serde_json::from_value(meta["masters"].clone()).map_err(|e| e.to_string())?;
        if masters.len() != want {
            return Err(format!("snapshot has {} masters, the literal basis {want}", masters.len()));
        }
        let secs = t.elapsed().as_secs_f64();
        eprintln!("checkpoint: selection restored from snapshot ({} bytes) in {secs:.2} s", bytes.len());
        Ok(Self {
            session: RefCell::new(session),
            targets: targets.to_vec(),
            masters,
            stats: meta["stats"].clone(),
            snapshot: json!({"restored": true, "bytes": bytes.len(), "restore_seconds": secs}),
        })
    }
    fn new(source: &str, targets: &[W], extra_s: u8, truncate: Option<i16>) -> Result<Self, String> {
        let start = Instant::now();
        let st = setup(source, targets, extra_s, truncate)?;
        let (r, s, d) = st.kira;
        let cuts = CutConstraint::none(11).map_err(|e| e.to_string())?;
        let mut session = BoxLaportaSession::new(st.family, &cuts, st.router, st.options).map_err(|e| e.to_string())?;
        let report = session.extend(targets, &[]).map_err(|e| e.to_string())?;
        let st = session.stats();
        let stats = json!({"kira_box": {"r": r, "s": s, "d": d, "truncate": truncate, "extra_s": extra_s},
            "seeds": st.seeds, "candidate_rows": st.rows, "nonzero_terms": st.terms, "columns": st.columns,
            "rank": st.rank, "selected_rows": report.selected_rows, "closure_pivots": report.closure_pivots,
            "zero_targets": report.zero_demand, "master_count": report.masters.len(),
            "selection_wall_seconds": start.elapsed().as_secs_f64()});
        Ok(Self { session: RefCell::new(session), targets: targets.to_vec(), masters: report.masters, stats, snapshot: Value::Null })
    }
    /// Drop the elimination system once only sampling follows (PP_TTH_KEEP_MODULAR=1 keeps it).
    fn release(&mut self) {
        if std::env::var("PP_TTH_KEEP_MODULAR").is_ok_and(|v| v == "1") {
            return;
        }
        let before = ck::mem_kib("VmRSS:");
        self.session.borrow_mut().release_modular();
        if self.snapshot.is_null() {
            self.snapshot = json!({});
        }
        self.snapshot["released_modular"] = json!({"vm_rss_kib_before": before, "vm_rss_kib_after": ck::mem_kib("VmRSS:")});
    }
    fn residue_table(&self, prime: u64, d: &[u64], reference: bool, words: &[W]) -> Result<ExplicitTable<11>, String> {
        let sample = ExplicitSample {
            prime,
            point: VARS.iter().zip(d).map(|(k, v)| (k.to_string(), Rational::from(symbolica::prelude::Integer::from(*v)))).collect(),
        };
        // Only the requested demanded words are back-substituted.
        let t = self.session.borrow_mut().probe_explicit_zp(words, &sample, reference).map_err(|e| e.to_string())?;
        if t.masters != self.masters {
            return Err("modular basis changed at the sample".into());
        }
        Ok(t)
    }
}

struct Engine {
    laporta: Laporta,
    ntarget: usize,
    dump_idx: Vec<usize>,
    rows: Vec<u32>,
    // (index into laporta targets, epsilon polynomial, ascending)
    basis: Vec<Vec<(usize, Vec<Rational>)>>,
    selection_seconds: f64,
}

impl Engine {
    fn new(m: &Value, dir: Option<&Dir>, snap: &str) -> Result<Self, String> {
        let start = Instant::now();
        let source = m["source"].as_str().ok_or("missing source")?;
        let mut words: Vec<W> = m["targets"]
            .as_array()
            .ok_or("missing targets")?
            .iter()
            .map(word)
            .collect::<Result<_, _>>()?;
        let ntarget = words.len();
        let mut index: HashMap<W, usize> = words.iter().enumerate().map(|(i, w)| (*w, i)).collect();
        if index.len() != ntarget {
            return Err("repeated target".into());
        }
        let mut rows = vec![];
        let mut basis = vec![];
        for b in m["basis"].as_array().ok_or("missing basis")? {
            rows.push(b["row"].as_u64().ok_or("row")? as u32);
            let mut terms = vec![];
            for t in b["terms"].as_array().ok_or("terms")? {
                let w = word(&t["word"])?;
                let i = *index.entry(w).or_insert_with(|| {
                    words.push(w);
                    words.len() - 1
                });
                let c = t["epsilon_polynomial"]
                    .as_array()
                    .ok_or("polynomial")?
                    .iter()
                    .map(rational)
                    .collect::<Result<Vec<_>, _>>()?;
                terms.push((i, c));
            }
            basis.push(terms);
        }
        // Optional extra words reduced in the same session (independent identity check).
        let mut dump_idx = vec![];
        if let Some(extra) = m["dump_words"].as_array() {
            for v in extra {
                let w = word(v)?;
                let i = *index.entry(w).or_insert_with(|| {
                    words.push(w);
                    words.len() - 1
                });
                dump_idx.push(i);
            }
        }
        let laporta = Laporta::grown(source, &words, basis.len(), dir, snap)?;
        if laporta.masters.len() != basis.len() {
            return Err(format!(
                "RustRed selected {} masters {:?}; the literal basis has {}",
                laporta.masters.len(),
                laporta.masters,
                basis.len()
            ));
        }
        ck::set_phase(Phase::Sampling);
        Ok(Self {
            laporta,
            ntarget,
            dump_idx,
            rows,
            basis,
            selection_seconds: start.elapsed().as_secs_f64(),
        })
    }

    /// Dense targets x literal-basis coefficients at d=4-2*eps modulo p.
    fn sample(&self, p: u64, eps: u64, reference: bool) -> Result<Vec<u64>, String> {
        let all: Vec<usize> = (0..self.ntarget).collect();
        self.sample_rows(p, eps, reference, &all)
    }
    fn sample_rows(&self, p: u64, eps: u64, reference: bool, which: &[usize]) -> Result<Vec<u64>, String> {
        let f = Zp64::new(p);
        let d = ((4u128 + 2 * u128::from(p) - 2 * u128::from(eps % p)) % u128::from(p)) as u64;
        let mut need: Vec<usize> = which.to_vec();
        for terms in &self.basis {
            for (t, _) in terms {
                need.push(*t);
            }
        }
        let mut pos: HashMap<usize, usize> = HashMap::new();
        let mut words = vec![];
        for i in need {
            pos.entry(i).or_insert_with(|| {
                words.push(self.laporta.targets[i]);
                words.len() - 1
            });
        }
        let tab = self.laporta.residue_table(p, &[d], reference, &words)?;
        let n = self.basis.len();
        let e = f.to_element(eps);
        let val = |t: usize, j: usize| f.to_element(tab.values[pos[&t]][j]);
        // B[i][j]: literal row i in RustRed master j.
        let mut b = vec![vec![f.zero(); n]; n];
        for (i, terms) in self.basis.iter().enumerate() {
            for (t, poly) in terms {
                let mut c = f.zero();
                for q in poly.iter().rev() {
                    c = f.mul(&c, &e);
                    c = f.add(&c, &rational_image(q, &f).ok_or("singular basis coefficient")?);
                }
                for j in 0..n {
                    b[i][j] = f.add(&b[i][j], &f.mul(&c, &val(*t, j)));
                }
            }
        }
        let inv = invert(&f, b).ok_or("singular change to the literal basis")?;
        let mut out = Vec::with_capacity(which.len() * n);
        for &t in which {
            for i in 0..n {
                let mut s = f.zero();
                for (j, row) in inv.iter().enumerate() {
                    s = f.add(&s, &f.mul(&val(t, j), &row[i]));
                }
                out.push(f.from_element(&s));
            }
        }
        Ok(out)
    }
}

fn invert(f: &Zp64, mut a: Vec<Vec<Zp>>) -> Option<Vec<Vec<Zp>>> {
    let n = a.len();
    let mut inv: Vec<Vec<Zp>> = (0..n)
        .map(|i| (0..n).map(|j| if i == j { f.one() } else { f.zero() }).collect())
        .collect();
    for c in 0..n {
        let p = (c..n).find(|&r| !f.is_zero(&a[r][c]))?;
        a.swap(c, p);
        inv.swap(c, p);
        let s = f.inv(&a[c][c]);
        for j in 0..n {
            a[c][j] = f.mul(&a[c][j], &s);
            inv[c][j] = f.mul(&inv[c][j], &s);
        }
        for r in 0..n {
            if r != c && !f.is_zero(&a[r][c]) {
                let k = a[r][c].clone();
                for j in 0..n {
                    let x = f.mul(&k, &a[c][j]);
                    a[r][j] = f.sub(&a[r][j], &x);
                    let y = f.mul(&k, &inv[c][j]);
                    inv[r][j] = f.sub(&inv[r][j], &y);
                }
            }
        }
    }
    Some(inv)
}

fn function(f: &RationalFunction) -> Value {
    json!({"numerator": f.numerator.iter().map(ToString::to_string).collect::<Vec<_>>(),
           "denominator": f.denominator.iter().map(ToString::to_string).collect::<Vec<_>>()})
}

type Held = (u64, Vec<(u64, Vec<u64>)>);

fn heldout(e: &Engine, primes: &[u64], count: usize, seed: u64, reference: bool) -> Result<Held, String> {
    let mut last = None;
    for &p in primes {
        let mut rows = vec![];
        for x in probe_points(seed, p, 12) {
            match e.sample(p, x, reference) {
                Ok(v) => rows.push((x, v)),
                Err(m) => last = Some(m),
            }
            if rows.len() == count {
                return Ok((p, rows));
            }
        }
    }
    Err(format!("no regular held-out prime: {last:?}"))
}

fn cached<T: serde::Serialize + serde::de::DeserializeOwned>(dir: Option<&Dir>, name: &str, make: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    match dir {
        Some(d) => d.cached(name, make),
        None => make(),
    }
}

#[allow(clippy::too_many_arguments)]
fn ingest(doc: &Value, round: usize, p: u64, lifts: &mut [Lift], accepted: &mut [bool], kept: &[usize],
          checks: &[(u64, Vec<u64>)], vf: &Zp64, training: &mut Vec<Value>, start: Instant) -> Result<(), String> {
    let f = Zp64::new(p);
    let stored: Vec<usize> = serde_json::from_value(doc["open"].clone()).map_err(|e| e.to_string())?;
    let imgs: Vec<Option<(Vec<u64>, Vec<u64>)>> = serde_json::from_value(doc["images"].clone()).map_err(|e| e.to_string())?;
    let conv = |v: &[u64]| v.iter().map(|x| f.to_element(*x)).collect::<Vec<Zp>>();
    let mut misfits = 0;
    let mut newly = 0;
    for (&g, o) in stored.iter().zip(&imgs) {
        if accepted[g] {
            continue;
        }
        let Some((a, b)) = o else { continue };
        lifts[g].add(&f, &conv(a), &conv(b));
        if let Some(r) = lifts[g].result() {
            if checks.iter().all(|(x, v)| r.evaluate(vf, &vf.to_element(*x)).is_some_and(|y| vf.from_element(&y) == v[kept[g]])) {
                accepted[g] = true;
                newly += 1;
            } else {
                misfits += 1;
            }
        }
    }
    let left = accepted.iter().filter(|a| !**a).count();
    eprintln!("prime {round}: {} samples, {left} of {} functions open, {:.1} s", doc["regular"], kept.len(), start.elapsed().as_secs_f64());
    training.push(json!({"round": round, "prime": p, "regular": doc["regular"], "singular": doc["singular"], "open_when_sampled": stored.len(),
        "accepted": newly, "misfits": misfits, "seconds": doc["seconds"], "pid": doc["pid"]}));
    Ok(())
}

/// Append-only log of the completed samples of one prime round: a header line {"open": [...]} and one line
/// {"x": x, "v": [values of the open functions] | null (singular point)} per probe point, each fsynced.
struct Partial {
    file: Option<std::fs::File>,
    open: Option<Vec<usize>>,
    replay: Vec<(u64, Option<Vec<u64>>)>,
}
impl Partial {
    fn open(path: Option<std::path::PathBuf>) -> Result<Self, String> {
        let Some(path) = path else { return Ok(Self { file: None, open: None, replay: vec![] }) };
        let raw = std::fs::read(&path).unwrap_or_default();
        let mut open = None;
        let mut replay = vec![];
        let mut good = 0usize;
        for line in raw.split_inclusive(|b| *b == b'\n') {
            if line.last() != Some(&b'\n') {
                break; // torn tail
            }
            let Ok(v) = serde_json::from_slice::<Value>(line) else { break };
            if open.is_none() {
                let Ok(o) = serde_json::from_value::<Vec<usize>>(v["open"].clone()) else { break };
                open = Some(o);
            } else {
                let Some(x) = v["x"].as_u64() else { break };
                let vals: Option<Vec<u64>> = if v["v"].is_null() {
                    None
                } else {
                    match serde_json::from_value(v["v"].clone()) {
                        Ok(a) => Some(a),
                        Err(_) => break,
                    }
                };
                replay.push((x, vals));
            }
            good += line.len();
        }
        if good != raw.len() {
            eprintln!("checkpoint: {}: dropping a torn tail of {} bytes", path.display(), raw.len() - good);
            ck::atomic_write(&path, &raw[..good])?;
        }
        if open.is_none() {
            replay.clear();
        }
        let file = std::fs::OpenOptions::new().create(true).append(true).open(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(Self { file: Some(file), open, replay })
    }
    fn line(&mut self, v: &Value) -> Result<(), String> {
        if let Some(f) = &mut self.file {
            let mut s = serde_json::to_vec(v).map_err(|e| e.to_string())?;
            s.push(b'\n');
            f.write_all(&s).map_err(|e| e.to_string())?;
            f.sync_data().map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}

fn table(e: &Engine, max_primes: usize, m_dump: &[Value], root: Option<&Dir>) -> Result<(Value, Value), String> {
    let start = Instant::now();
    let n = e.basis.len();
    let total = e.ntarget * n;
    let primes = reconstruction_primes(max_primes + 32);
    let audits = &primes[max_primes..];
    // Sampling state lives in DIR/table-pMAX (MAX changes the audit primes).
    let tdir = match root {
        Some(d) => {
            let path = d.join(&format!("table-p{max_primes}"));
            std::fs::create_dir_all(&path).map_err(|e| e.to_string())?;
            Some(Dir { path, input: d.input.clone() })
        }
        None => None,
    };
    let tdir = tdir.as_ref();
    let (slice, slices) = match std::env::var("PP_TTH_SLICE") {
        Ok(v) => {
            let (a, b) = v.split_once('/').ok_or("PP_TTH_SLICE=i/n")?;
            (a.parse::<usize>().map_err(|e| e.to_string())?, b.parse::<usize>().map_err(|e| e.to_string())?)
        }
        Err(_) => (0, 1),
    };
    let mut computed = 0usize; // samples computed (not replayed) by this process
    let mut replayed = 0usize;
    // Survey zero and repeated functions at three regulator values of one prime.
    let (_, survey): Held = cached(tdir, "survey.json", || heldout(e, &audits[0..4], 3, 0x220a, false))?;
    let mut groups: BTreeMap<Vec<u64>, usize> = BTreeMap::new();
    let mut kept = vec![];
    let mut assignment = vec![];
    for i in 0..total {
        let fp: Vec<_> = survey.iter().map(|(_, v)| v[i]).collect();
        if fp.iter().all(|v| *v == 0) {
            assignment.push(None);
            continue;
        }
        let g = *groups.entry(fp).or_insert_with(|| {
            kept.push(i);
            kept.len() - 1
        });
        assignment.push(Some(g));
    }
    let (vprime, checks): Held = cached(tdir, "checks.json", || heldout(e, &audits[4..8], 2, 0x220b, true))?;
    let vf = Zp64::new(vprime);
    let mut lifts = vec![Lift::carrying(); kept.len()];
    let mut accepted = vec![false; kept.len()];
    let mut training = vec![];
    let mut sample_seconds = 0.0;
    let mut samples = 0usize;
    let mut ingested = vec![false; max_primes];
    let mut next_own = slice;
    loop {
        if accepted.iter().all(|a| *a) {
            break;
        }
        // Ingest every image file present on disk that was not lifted yet.
        let mut progressed = false;
        for round in 0..max_primes {
            if ingested[round] {
                continue;
            }
            let p = primes[round];
            let Some(path) = tdir.map(|d| d.join(&format!("images-{round:03}-{p}.json"))) else { break };
            let Ok(raw) = std::fs::read(&path) else { continue };
            let doc: Value = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
            ingest(&doc, round, p, &mut lifts, &mut accepted, &kept, &checks, &vf, &mut training, start)?;
            ingested[round] = true;
            progressed = true;
        }
        if accepted.iter().all(|a| *a) {
            break;
        }
        while next_own < max_primes && ingested[next_own] {
            next_own += slices;
        }
        if next_own >= max_primes {
            if progressed {
                continue;
            }
            if slices > 1 && ingested.iter().any(|x| !*x) && tdir.is_some() {
                std::thread::sleep(std::time::Duration::from_secs(5));
                continue;
            }
            return Err("prime budget exhausted".into());
        }
        let round = next_own;
        let p = primes[round];
        let mut log = Partial::open(tdir.map(|d| d.join(&format!("partial-{round:03}-{p}.jsonl"))))?;
        // A resumed round keeps the open set it was started with (the image document records it either way).
        let open: Vec<usize> = match log.open.take() {
            Some(o) => o,
            None => {
                let o: Vec<usize> = (0..kept.len()).filter(|&i| !accepted[i]).collect();
                log.line(&json!({"open": o}))?;
                o
            }
        };
        let replay = std::mem::take(&mut log.replay);
        let at = Instant::now();
        let f = Zp64::new(p);
        let mut curves = vec![Interpolator::new(3); open.len()];
        let mut images: Vec<Option<(Vec<Zp>, Vec<Zp>)>> = vec![None; open.len()];
        let mut ys = vec![vec![]; open.len()];
        let mut xs = vec![];
        let mut rejected = 0;
        for (k, x) in probe_points(0x2200 ^ (round as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15), p, 160).into_iter().enumerate() {
            let vals: Option<Vec<u64>> = if let Some((rx, rv)) = replay.get(k) {
                if *rx != x {
                    return Err(format!("partial log of round {round} disagrees with the probe stream at point {k}"));
                }
                replayed += 1;
                rv.clone()
            } else {
                let s0 = Instant::now();
                let r = e.sample(p, x, false).ok().map(|v| open.iter().map(|&g| v[kept[g]]).collect::<Vec<u64>>());
                if r.is_some() {
                    sample_seconds += s0.elapsed().as_secs_f64();
                }
                log.line(&json!({"x": x, "v": r}))?;
                computed += 1;
                ck::self_signal(Phase::Sampling, computed);
                r
            };
            let Some(vals) = vals else {
                rejected += 1;
                if rejected > 12 && xs.is_empty() {
                    break;
                }
                continue;
            };
            samples += 1;
            let t = f.to_element(x);
            xs.push(t.clone());
            for (j, &g) in open.iter().enumerate() {
                if images[j].is_some() {
                    continue;
                }
                let y = f.to_element(vals[j]);
                ys[j].push(y.clone());
                if round >= 2 && let Some(shape) = lifts[g].shape() && xs.len() == shape.unknowns() + 2 {
                    images[j] = fit_known_shape(&f, &shape, &xs, &ys[j]);
                }
                if images[j].is_none() {
                    curves[j].feed(&f, &t, &y);
                    if curves[j].done() {
                        images[j] = curves[j].rational(&f);
                    }
                }
            }
            if images.iter().all(Option::is_some) {
                break;
            }
        }
        drop(log);
        let back = |v: &[Zp]| v.iter().map(|x| f.from_element(x)).collect::<Vec<u64>>();
        let doc = json!({"prime": p, "open": open, "regular": xs.len(), "singular": rejected,
            "seconds": at.elapsed().as_secs_f64(), "pid": std::process::id(),
            "images": images.iter().map(|o| o.as_ref().map(|(a, b)| (back(a), back(b)))).collect::<Vec<_>>()});
        if let Some(d) = tdir {
            ck::atomic_write(&d.join(&format!("images-{round:03}-{p}.json")), &serde_json::to_vec(&doc).map_err(|e| e.to_string())?)?;
        }
        ingest(&doc, round, p, &mut lifts, &mut accepted, &kept, &checks, &vf, &mut training, start)?;
        ingested[round] = true;
    }
    if accepted.iter().any(|a| !*a) {
        return Err("prime budget exhausted".into());
    }
    let funcs: Vec<RationalFunction> = lifts.into_iter().map(|l| l.result().unwrap().clone()).collect();
    let reconstruction_seconds = start.elapsed().as_secs_f64();
    // Every cell, including zeros, at fresh primes with repeated pivot selection.
    let verify = Instant::now();
    let mut verified = vec![];
    for (k, block) in audits[8..24].chunks(4).take(2).enumerate() {
        let (p, rows): Held = cached(tdir, &format!("verify-{k}.json"), || heldout(e, block, 3, 0x220c + k as u64, true))?;
        let f = Zp64::new(p);
        for (x, v) in &rows {
            for i in 0..total {
                let want = match assignment[i] {
                    None => 0,
                    Some(g) => funcs[g]
                        .evaluate(&f, &f.to_element(*x))
                        .map(|y| f.from_element(&y))
                        .ok_or("pole at verification sample")?,
                };
                if want != v[i] {
                    return Err(format!("verification mismatch at cell {i}, prime {p}"));
                }
            }
        }
        verified.push(json!({"prime": p, "epsilons": rows.iter().map(|r| r.0).collect::<Vec<_>>(), "cells": total, "repeated_pivot_selection": true}));
    }
    let dump_start = Instant::now();
    let mut dump_points = vec![];
    if !e.dump_idx.is_empty() {
        for (qi, q) in m_dump.iter().enumerate() {
            let p = q["prime"].as_u64().ok_or("prime")?;
            let reference = q["reference"].as_bool().unwrap_or(false);
            let xs: Vec<u64> = q["epsilons"].as_array().ok_or("epsilons")?.iter().map(|x| x.as_u64().ok_or("epsilon")).collect::<Result<_, _>>()?;
            let vals: Vec<Vec<u64>> = cached(tdir, &format!("dump-{qi}.json"), || {
                xs.iter().map(|&x| e.sample_rows(p, x, reference, &e.dump_idx)).collect()
            })?;
            for (x, v) in xs.iter().zip(&vals) {
                dump_points.push(json!({"prime": p, "epsilon": x, "reference": reference, "values": v.chunks(n).collect::<Vec<_>>()}));
            }
        }
    }
    let dump_seconds = dump_start.elapsed().as_secs_f64();
    let max_bits = funcs
        .iter()
        .flat_map(|r| r.numerator.iter().chain(&r.denominator))
        .map(|q| q.numerator().to_string().len().max(q.denominator().to_string().len()))
        .max()
        .unwrap_or(0);
    let max_degree = funcs.iter().map(|r| r.degrees()).fold((0, 0), |a, b| (a.0.max(b.0), a.1.max(b.1)));
    let targets: Vec<Value> = (0..e.ntarget)
        .map(|t| {
            let terms: Vec<Value> = (0..n)
                .filter_map(|i| assignment[t * n + i].map(|g| json!({"T1_row": e.rows[i], "function": function(&funcs[g])})))
                .collect();
            json!({"word": e.laporta.targets[t], "terms": terms})
        })
        .collect();
    let out = json!({
        "schema": "ttH-sector220-T1-basis-table-v1",
        "variable": "epsilon (d=4-2*epsilon)",
        "coefficient_order": "ascending powers of epsilon",
        "T1_rows": e.rows,
        "rustred_masters": e.laporta.masters,
        "selection": e.laporta.stats,
        "cells": total, "distinct_nonzero_functions": kept.len(),
        "max_decimal_digits": max_bits, "max_numerator_denominator_degree": max_degree,
        "targets": targets,
        "training": training, "verification": verified,
        "timings": {"selection_seconds": e.selection_seconds, "modular_samples": samples,
            "modular_sample_seconds": sample_seconds,
            "reconstruction_seconds": reconstruction_seconds,
            "verification_seconds": verify.elapsed().as_secs_f64(), "same_session_dump_seconds": dump_seconds},
        "same_session_dump": if e.dump_idx.is_empty() { Value::Null } else {
            json!({"schema": "ttH-sector220-dump-v1", "T1_rows": e.rows,
                   "targets": e.dump_idx.iter().map(|&i| e.laporta.targets[i]).collect::<Vec<_>>(),
                   "rustred_masters": e.laporta.masters, "points": dump_points})}
    });
    Ok((out, json!({"samples_computed_this_process": computed, "samples_replayed": replayed})))
}

/// Independent session: reversed target order, fresh RustRed selection, fresh primes, pivot reselection.
fn check(m: &Value, t: &Value, dir: Option<&Dir>) -> Result<Value, String> {
    let start = Instant::now();
    let mut rev = m.clone();
    let mut list = m["targets"].as_array().ok_or("targets")?.clone();
    list.reverse();
    rev["targets"] = Value::Array(list);
    let e = Engine::new(&rev, dir, "selection-reversed")?;
    let n = e.basis.len();
    let rows: HashMap<W, &Value> = t["targets"].as_array().ok_or("table")?.iter().map(|r| Ok::<_, String>((word(&r["word"])?, r))).collect::<Result<_, _>>()?;
    let primes = reconstruction_primes(400);
    let mut checked = 0usize;
    let mut points = vec![];
    for k in 0..3 {
        let (p, samples) = heldout(&e, &primes[360 + 8 * k..368 + 8 * k], 2, 0x5e2 + k as u64, k == 0)?;
        let f = Zp64::new(p);
        for (x, v) in &samples {
            let xx = f.to_element(*x);
            for (ti, w) in e.laporta.targets.iter().take(e.ntarget).enumerate() {
                let r = rows.get(w).ok_or("target missing from the table")?;
                let mut want = vec![0u64; n];
                for term in r["terms"].as_array().ok_or("terms")? {
                    let i = e.rows.iter().position(|q| u64::from(*q) == term["T1_row"].as_u64().unwrap()).ok_or("row")?;
                    let parse = |k: &str| -> Result<Zp, String> {
                        let mut acc = f.zero();
                        for c in term["function"][k].as_array().ok_or("poly")?.iter().rev() {
                            acc = f.mul(&acc, &xx);
                            acc = f.add(&acc, &rational_image(&rational(c)?, &f).ok_or("bad coefficient")?);
                        }
                        Ok(acc)
                    };
                    let (a, b) = (parse("numerator")?, parse("denominator")?);
                    want[i] = f.from_element(&f.mul(&a, &f.inv(&b)));
                }
                if want[..] != v[ti * n..(ti + 1) * n] {
                    return Err(format!("independent session disagrees for {w:?} at prime {p}"));
                }
                checked += n;
            }
        }
        points.push(json!({"prime": p, "epsilons": samples.iter().map(|s| s.0).collect::<Vec<_>>(), "repeated_pivot_selection": k == 0}));
    }
    Ok(json!({"schema": "ttH-sector220-independent-session-v1", "reversed_target_order": true,
        "selection": e.laporta.stats, "rustred_masters": e.laporta.masters, "cells_compared": checked,
        "points": points, "seconds": start.elapsed().as_secs_f64()}))
}

/// The deterministic content of an output: timings, pids, seconds and checkpoint data removed, training sorted
/// by round.
fn canonical(out: &Value) -> Value {
    fn strip(v: &mut Value) {
        match v {
            Value::Object(o) => {
                for k in ["timings", "checkpoint", "seconds", "pid", "selection_wall_seconds", "selection_seconds",
                          "sample_seconds", "reference_sample_seconds", "vm_hwm_kib_at_snapshot"] {
                    o.remove(k);
                }
                o.values_mut().for_each(strip);
            }
            Value::Array(a) => a.iter_mut().for_each(strip),
            _ => {}
        }
    }
    let mut c = out.clone();
    strip(&mut c);
    if let Some(t) = c.get_mut("training").and_then(Value::as_array_mut) {
        t.sort_by_key(|r| r["round"].as_u64());
    }
    c
}

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let read = |p: &str| -> Result<Value, String> {
        serde_json::from_slice(&std::fs::read(p).map_err(|e| format!("{p}: {e}"))?).map_err(|e| e.to_string())
    };
    let usage = "usage: survey MANIFEST OUT | select MANIFEST OUT | table MANIFEST OUT [MAX_PRIMES] | check MANIFEST TABLE OUT | dump MANIFEST OUT";
    if a.len() < 3 {
        return Err(usage.into());
    }
    let raw = std::fs::read(&a[1]).map_err(|e| format!("{}: {e}", a[1]))?;
    let env = |k: &str| std::env::var(k).unwrap_or_default();
    let input = ck::input_hash(&[
        ("solver", SOLVER.as_bytes()),
        ("rustred", ck::RUSTRED_REV.as_bytes()),
        ("manifest", &raw),
        ("PP_TTH_EXTRA_S", env("PP_TTH_EXTRA_S").as_bytes()),
        ("PP_TTH_TRUNCATE", env("PP_TTH_TRUNCATE").as_bytes()),
    ]);
    let dir = Dir::from_env(input)?;
    if dir.is_some() {
        ck::install_signal_handlers();
    }
    let dir = dir.as_ref();
    let m: Value = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let started = Instant::now();
    let mut extra = Value::Null;
    let (out, snapshot) = match (a[0].as_str(), a.len()) {
        ("survey", 3) => {
            let e = Engine::new(&m, dir, "selection")?;
            let p = reconstruction_primes(1)[0];
            let mut times = vec![];
            for x in probe_points(7, p, 3) {
                let s = Instant::now();
                e.sample(p, x, false)?;
                times.push(s.elapsed().as_secs_f64());
            }
            let s = Instant::now();
            e.sample(p, 12345, true)?;
            (json!({"selection": e.laporta.stats, "masters": e.laporta.masters, "selection_seconds": e.selection_seconds,
                   "sample_seconds": times, "reference_sample_seconds": s.elapsed().as_secs_f64()}), e.laporta.snapshot)
        }
        ("select", 3) => {
            if dir.is_none() {
                return Err("select needs PP_TTH_CHECKPOINT=DIR".into());
            }
            let e = Engine::new(&m, dir, "selection")?;
            (json!({"schema": "ttH-sector220-selection-v1", "selection": e.laporta.stats, "rustred_masters": e.laporta.masters,
                    "T1_rows": e.rows}), e.laporta.snapshot)
        }
        ("table", 3 | 4) => {
            let e = Engine::new(&m, dir, "selection")?;
            let max = a.get(3).map(|s| s.parse().map_err(|_| "max primes")).transpose()?.unwrap_or(160);
            let dump = m["dump"].as_array().cloned().unwrap_or_default();
            let (out, x) = table(&e, max, &dump, dir)?;
            extra = x;
            (out, e.laporta.snapshot)
        }
        ("check", 4) => {
            let t = read(&a[2])?;
            (check(&m, &t, dir)?, Value::Null)
        }
        ("dump", 3) => {
            // Fresh session on an arbitrary word list; residues in the literal basis.
            let start = Instant::now();
            let e = Engine::new(&m, dir, "selection")?;
            let selection = start.elapsed().as_secs_f64();
            let mut points = vec![];
            for q in m["dump"].as_array().ok_or("dump points")? {
                let p = q["prime"].as_u64().ok_or("prime")?;
                let reference = q["reference"].as_bool().unwrap_or(false);
                for x in q["epsilons"].as_array().ok_or("epsilons")? {
                    let x = x.as_u64().ok_or("epsilon residue")?;
                    let s = Instant::now();
                    let v = e.sample(p, x, reference)?;
                    points.push(json!({"prime": p, "epsilon": x, "reference": reference,
                        "seconds": s.elapsed().as_secs_f64(), "values": v.chunks(e.basis.len()).collect::<Vec<_>>()}));
                }
            }
            (json!({"schema": "ttH-sector220-dump-v1", "T1_rows": e.rows, "targets": &e.laporta.targets[..e.ntarget],
                   "rustred_masters": e.laporta.masters, "selection": e.laporta.stats,
                   "selection_seconds": selection, "points": points}), e.laporta.snapshot)
        }
        _ => return Err(usage.into()),
    };
    ck::set_phase(Phase::Finishing);
    let mut out = out;
    if let Some(d) = dir {
        out["checkpoint"] = json!({"solver": SOLVER, "dir": d.path, "input": d.input, "selection": snapshot,
            "table": extra, "process_wall_seconds": started.elapsed().as_secs_f64(),
            "vm_hwm_kib": ck::mem_kib("VmHWM:"), "rustred_rev": ck::RUSTRED_REV});
    }
    let path = if a[0] == "check" { &a[3] } else { &a[2] };
    let path = std::path::Path::new(path);
    ck::atomic_write(path, &serde_json::to_vec(&out).map_err(|e| e.to_string())?)?;
    let cpath = std::path::PathBuf::from(format!("{}.canonical.json", path.display()));
    ck::atomic_write(&cpath, &serde_json::to_vec_pretty(&canonical(&out)).map_err(|e| e.to_string())?)
}
