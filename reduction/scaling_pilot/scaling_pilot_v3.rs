//! scaling_pilot v3 = v2 (scaling_pilot_v2.rs, unchanged next to this file) plus checkpoint/resume.
//!
//! v3 (PP_TTH_CHECKPOINT=DIR on durable storage; without it v3 behaves like v2 apart from the release below):
//! * DIR/INPUT: blake3 over the manifest bytes and the solver/RustRed/Symbolica versions; another input is refused (exit 65).
//! * DIR/selection.rrsess + selection.json: post-selection snapshot (RustRed session codec). A rerun, or another
//!   job on a smaller node, restores it and skips the selection. `scaling_pilot_v3 select MANIFEST OUTPUT` stops
//!   after writing it. PP_TTH_WORKERS overrides the manifest "workers" (not part of the binding).
//! * ff: FfOptions.checkpoint_dir = DIR/ff-probes (RustRed appends every round of probe values per prime and replays
//!   them on resume; the files are bound to the selection, the request and the point stream).
//! * points: DIR/points/NNNNN.json per completed point.
//! * After the selection the elimination system is released (release_modular) unless PP_TTH_KEEP_MODULAR=1.
//! * SIGUSR1/SIGTERM: during sampling exit 75 at once; during selection exit 75 right after the snapshot.
//! * OUTPUT as v2 plus a "checkpoint" block, and OUTPUT.canonical.json without timings, memory or checkpoint data.
//!
//! Family-reduction scaling pilot driver (new; the frozen v8 sector220_rank5_table stays the reference).
//!
//! One RustRed sector-box session per manifest: the family source may carry symbolic parameters
//! (e.g. parameters(d,s,t13,t14,t23,t24) with h fixed), ONE modular selection (extend), then explicit
//! probes `probe_explicit_zp` at points that fix every parameter, along the frozen pivots.
//!
//! usage: scaling_pilot survey MANIFEST OUTPUT   selection + 3 timed probes at manifest "point" (+1 reference probe)
//!        scaling_pilot select MANIFEST OUTPUT   (v3) selection + snapshot only (needs PP_TTH_CHECKPOINT)
//!        scaling_pilot points MANIFEST OUTPUT   selection once, then one probe per entry of manifest "points"
//!                                               (refused probes are recorded, not fatal); residues optional
//!
//! Manifest: {"source": str, "targets": [[11 ints]...],
//!            "seeding": {"kind": "kirabox", "r","s","d"} | {"kind": "demand", "extra_r","extra_s","max_growth"}
//!                       | {"kind": "staircase", "s_pad","d_pad","max_growth", "tubes": {"min_rank","halo"}?},
//!            "truncate": int|null, "workers": int, "prime_index": int (default 0),
//!            "point": {name: "p/q"}, "points": [{"label": str, "values": {name: "p/q"}}...],
//!            "store_residues": bool, "reference_every": int (0 = never),
//!            "combination": [[c0, c1, c2] integer strings per target]?   (v2)}
//! v2: a "points" entry may carry its own "prime_index"; a refused probe is retried once at "retry_prime_index"
//!     (manifest key) to separate unlucky primes from structural failures; with "combination" every probe also
//!     reports the projected combination sum_t (c0 + c1 eps + c2 eps^2) values[t][m] mod p, eps = (4 - d)/2.
//! v2: scaling_pilot ff MANIFEST OUTPUT: selection, then RustRed's finite-field lane (materialize_ff) at the manifest
//!     "fixed" values (every parameter but d), options "ff": {bunch, max_primes, max_points_per_prime, verify_points,
//!     max_verifications, confirmations, denominator_first, seed}; writes the report, per-cell degrees and coefficient
//!     bit sizes, and (with "dump_coefficients") every coefficient as numerator/denominator coefficient strings.
use rustred::algebra::reconstruct::{RationalFunction, reconstruction_primes};
use rustred::family::IntegralFamily;
use rustred::input::{Compiler, Limits, LoweringLimits};
use rustred::sector::CutConstraint;
use rustred::solver::sector_box::{
    BoxLaportaSession, BoxOptions, ExplicitSample, FfOptions, IdentityRouter, SectorRouter, Seeding,
};
use pp_tth_reduction::checkpoint::{self as ck, Dir, Phase};
use serde_json::{Value, json};
use std::sync::Arc;
use std::time::Instant;
use symbolica::prelude::Rational;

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

fn rational(s: &str) -> Result<Rational, String> {
    Ok(Rational::from(s.parse::<rug::Rational>().map_err(|e| e.to_string())?))
}

fn point(v: &Value) -> Result<Vec<(String, Rational)>, String> {
    v.as_object()
        .ok_or("point must be an object")?
        .iter()
        .map(|(k, x)| Ok((k.clone(), rational(x.as_str().ok_or("rational strings expected")?)?)))
        .collect()
}

fn rational_mod(s: &str, p: u64) -> Result<u64, String> {
    let q = s.parse::<rug::Rational>().map_err(|e| e.to_string())?;
    let pp = rug::Integer::from(p);
    let n = rug::Integer::from(q.numer() % &pp);
    let d = rug::Integer::from(q.denom() % &pp);
    let di = d.invert(&pp).map_err(|_| format!("denominator of {s} vanishes mod {p}"))?;
    let r = (n * di) % &pp;
    let r = if r < 0 { r + &pp } else { r };
    r.to_u64().ok_or("residue".into())
}

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

/// sum_t (c0 + c1 eps + c2 eps^2) values[t][m] mod p, eps = (4 - d)/2.
fn combine(comb: &[[String; 3]], values: &[Vec<u64>], d: &str, p: u64) -> Result<Vec<u64>, String> {
    let dq = d.parse::<rug::Rational>().map_err(|e| e.to_string())?;
    let eps = (rug::Rational::from(4) - dq) / rug::Rational::from(2);
    let e = rational_mod(&eps.to_string(), p)?;
    let e2 = mulmod(e, e, p);
    let n = values.first().map_or(0, |v| v.len());
    let mut out = vec![0u64; n];
    for (c, row) in comb.iter().zip(values) {
        let w = (rational_mod(&c[0], p)? as u128 + mulmod(rational_mod(&c[1], p)?, e, p) as u128
            + mulmod(rational_mod(&c[2], p)?, e2, p) as u128) % p as u128;
        let w = w as u64;
        for (o, &v) in out.iter_mut().zip(row) {
            *o = ((*o as u128 + mulmod(w, v, p) as u128) % p as u128) as u64;
        }
    }
    Ok(out)
}

fn bits(q: &Rational) -> u64 {
    let r: rug::Rational = q.to_string().parse().unwrap_or_default();
    r.numer().significant_bits() as u64 + r.denom().significant_bits() as u64
}

fn function(f: &RationalFunction) -> Value {
    json!([f.numerator.iter().map(ToString::to_string).collect::<Vec<_>>(),
           f.denominator.iter().map(ToString::to_string).collect::<Vec<_>>()])
}

fn mem_kib(key: &str) -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with(key))
                .and_then(|l| l.split_whitespace().nth(1)?.parse().ok())
        })
        .unwrap_or(0)
}

fn u8f(v: &Value, k: &str, default: u8) -> u8 {
    v[k].as_u64().map(|x| x as u8).unwrap_or(default)
}

const SOLVER: &str = "scaling_pilot_v3";

struct Pilot {
    session: BoxLaportaSession<11>,
    targets: Vec<W>,
    masters: Vec<W>,
    stats: Value,
    snapshot: Value,
}

impl Pilot {
    fn new(m: &Value, dir: Option<&Dir>) -> Result<Self, String> {
        let start = Instant::now();
        let source = m["source"].as_str().ok_or("missing source")?;
        let targets: Vec<W> = m["targets"]
            .as_array()
            .ok_or("missing targets")?
            .iter()
            .map(word)
            .collect::<Result<_, _>>()?;
        let fail = |e: rustred::input::Error| e.to_string();
        let def = Compiler::new(Limits::default())
            .map_err(fail)?
            .compile_compact(source, None)
            .map_err(fail)?;
        let family = Arc::new(
            def.into_lowered(LoweringLimits::default())
                .map_err(|e| e.to_string())?
                .into_family(),
        );
        let router: Arc<dyn SectorRouter<11>> =
            IdentityRouter::shared(&family).map_err(|e| e.to_string())?;
        let lines = |n: &W| n.iter().filter(|&&v| v > 0).count() as u8;
        let dots = |n: &W| n.iter().map(|&v| (v - 1).max(0) as u8).sum::<u8>();
        let rank = |n: &W| n.iter().map(|&v| (-v).max(0) as u8).sum::<u8>();
        let sd = &m["seeding"];
        let seeding = match sd["kind"].as_str().unwrap_or("kirabox") {
            "kirabox" => Seeding::KiraBox {
                r: u8f(sd, "r", targets.iter().map(|n| lines(n) + dots(n)).max().unwrap_or(1)),
                s: u8f(sd, "s", targets.iter().map(rank).max().unwrap_or(0).max(1)),
                d: u8f(sd, "d", targets.iter().map(dots).max().unwrap_or(0).max(1)),
            },
            "demand" => Seeding::Demand {
                extra_r: u8f(sd, "extra_r", 0),
                extra_s: u8f(sd, "extra_s", 0),
                max_growth: u8f(sd, "max_growth", 2),
            },
            "staircase" => Seeding::Staircase {
                s_pad: u8f(sd, "s_pad", 0),
                d_pad: u8f(sd, "d_pad", 0),
                max_growth: u8f(sd, "max_growth", 2),
            },
            k => return Err(format!("unknown seeding {k}")),
        };
        let workers = match std::env::var("PP_TTH_WORKERS").ok().and_then(|v| v.parse().ok()) {
            Some(w) => w,
            None => m["workers"].as_u64().unwrap_or(1) as usize,
        };
        let mut options = BoxOptions {
            workers,
            seeding,
            truncate: m["truncate"].as_i64().map(|x| x as i16),
            ..BoxOptions::default()
        };
        if let Some(t) = sd.get("tubes").filter(|t| t.is_object()) {
            options.tubes = Some(rustred::solver::sector_box::TubeOptions {
                min_rank: u8f(t, "min_rank", 5),
                halo: u8f(t, "halo", 1),
                subsector_halo: t["subsector_halo"].as_u64().map(|x| x as u8),
            });
        }
        if let Some(d) = dir
            && let Some((bytes, meta)) = d.read_snapshot("selection")?
        {
            return Self::restore(family, router, options, targets, &bytes, meta, start);
        }
        ck::set_phase(Phase::Selection);
        ck::self_signal(Phase::Selection, 0);
        let cuts = CutConstraint::none(11).map_err(|e| e.to_string())?;
        let mut session =
            BoxLaportaSession::new(family, &cuts, router, options).map_err(|e| e.to_string())?;
        let report = session.extend(&targets, &[]).map_err(|e| e.to_string())?;
        let st = session.stats();
        let stats = json!({"seeding": format!("{seeding:?}"), "truncate": m["truncate"],
            "seeds": st.seeds, "candidate_rows": st.rows, "nonzero_terms": st.terms, "columns": st.columns,
            "rank": st.rank, "selected_rows": report.selected_rows, "closure_pivots": report.closure_pivots,
            "zero_targets": report.zero_demand, "master_count": report.masters.len(),
            "selection_wall_seconds": start.elapsed().as_secs_f64(),
            "vm_hwm_kib_after_selection": mem_kib("VmHWM:"), "vm_rss_kib_after_selection": mem_kib("VmRSS:")});
        let mut p = Self { session, targets, masters: report.masters, stats, snapshot: Value::Null };
        if let Some(d) = dir {
            let t = Instant::now();
            let bytes = p.session.to_native_bytes().map_err(|e| e.to_string())?;
            let encode = t.elapsed().as_secs_f64();
            let meta = json!({"solver": SOLVER, "rustred_rev": ck::RUSTRED_REV, "masters": p.masters, "stats": p.stats});
            let mut info = d.write_snapshot("selection", &bytes, meta)?;
            info["encode_seconds"] = json!(encode);
            p.snapshot = json!({"written": info, "restored": false});
        }
        p.release();
        if dir.is_some() {
            ck::flush_point("the selection snapshot");
        }
        ck::set_phase(Phase::Sampling);
        Ok(p)
    }

    #[allow(clippy::too_many_arguments)]
    fn restore(family: Arc<IntegralFamily>, router: Arc<dyn SectorRouter<11>>, options: BoxOptions, targets: Vec<W>,
               bytes: &[u8], meta: Value, start: Instant) -> Result<Self, String> {
        let session = BoxLaportaSession::from_native_bytes(bytes, family, router, options).map_err(|e| e.to_string())?;
        let masters: Vec<W> = serde_json::from_value(meta["masters"].clone()).map_err(|e| e.to_string())?;
        let secs = start.elapsed().as_secs_f64();
        eprintln!("checkpoint: selection restored from snapshot ({} bytes) in {secs:.2} s", bytes.len());
        ck::set_phase(Phase::Sampling);
        Ok(Self { session, targets, masters, stats: meta["stats"].clone(),
                  snapshot: json!({"restored": true, "bytes": bytes.len(), "restore_seconds": secs,
                                   "vm_rss_kib_after_restore": ck::mem_kib("VmRSS:")}) })
    }

    /// Drop the elimination system once only materialisation follows (PP_TTH_KEEP_MODULAR=1 keeps it).
    fn release(&mut self) {
        if std::env::var("PP_TTH_KEEP_MODULAR").is_ok_and(|v| v == "1") {
            return;
        }
        let before = ck::mem_kib("VmRSS:");
        self.session.release_modular();
        if self.snapshot.is_null() {
            self.snapshot = json!({});
        }
        self.snapshot["released_modular"] = json!({"vm_rss_kib_before": before, "vm_rss_kib_after": ck::mem_kib("VmRSS:")});
    }

    /// One probe at an explicit point modulo `prime`; Err carries RustRed's refusal text.
    fn probe(&mut self, prime: u64, pt: Vec<(String, Rational)>, reference: bool) -> Result<(f64, Vec<Vec<u64>>), String> {
        let s = Instant::now();
        let sample = ExplicitSample { prime, point: pt };
        let t = self
            .session
            .probe_explicit_zp(&self.targets, &sample, reference)
            .map_err(|e| e.to_string())?;
        if t.masters != self.masters {
            return Err(format!("master set changed at the point: {:?}", t.masters));
        }
        Ok((s.elapsed().as_secs_f64(), t.values))
    }
}

/// The deterministic content of an output: timings, memory and checkpoint data removed.
fn canonical(out: &Value) -> Value {
    fn strip(v: &mut Value) {
        match v {
            Value::Object(o) => {
                o.retain(|k, _| !(k.ends_with("seconds") || k.starts_with("vm_") || k == "checkpoint"));
                o.values_mut().for_each(strip);
            }
            Value::Array(a) => a.iter_mut().for_each(strip),
            _ => {}
        }
    }
    let mut c = out.clone();
    strip(&mut c);
    c
}

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("usage: scaling_pilot_v3 survey|select|points|ff MANIFEST OUTPUT".into());
    }
    let raw = std::fs::read(&a[1]).map_err(|e| e.to_string())?;
    let m: Value = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let input = ck::input_hash(&[("solver", SOLVER.as_bytes()), ("rustred", ck::RUSTRED_REV.as_bytes()), ("manifest", &raw)]);
    let dir = Dir::from_env(input)?;
    if dir.is_some() {
        ck::install_signal_handlers();
    }
    let dir = dir.as_ref();
    let t0 = Instant::now();
    let mut p = Pilot::new(&m, dir)?;
    let mut ckinfo = json!({});
    let prime = reconstruction_primes(m["prime_index"].as_u64().unwrap_or(0) as usize + 1)
        .last()
        .copied()
        .ok_or("no prime")?;
    let out = match a[0].as_str() {
        "survey" => {
            let pt = point(&m["point"])?;
            let mut times = vec![];
            for _ in 0..3 {
                times.push(p.probe(prime, pt.clone(), false)?.0);
            }
            let (tr, _) = p.probe(prime, pt, true)?;
            json!({"mode": "survey", "prime": prime, "selection": p.stats, "masters": p.masters,
                   "targets": p.targets.len(), "probe_seconds": times, "reference_probe_seconds": tr,
                   "vm_hwm_kib_end": mem_kib("VmHWM:"), "wall_seconds": t0.elapsed().as_secs_f64()})
        }
        "select" => {
            if dir.is_none() {
                return Err("select needs PP_TTH_CHECKPOINT=DIR".into());
            }
            json!({"mode": "select", "selection": p.stats, "masters": p.masters, "targets": p.targets.len(),
                   "vm_hwm_kib_end": mem_kib("VmHWM:"), "wall_seconds": t0.elapsed().as_secs_f64()})
        }
        "points" => {
            let every = m["reference_every"].as_u64().unwrap_or(0) as usize;
            let store = m["store_residues"].as_bool().unwrap_or(false);
            let retry = m["retry_prime_index"].as_u64().map(|x| x as usize);
            let comb: Option<Vec<[String; 3]>> = m.get("combination").filter(|c| c.is_array()).map(|c| {
                c.as_array().unwrap().iter().map(|r| {
                    let r = r.as_array().expect("combination row");
                    [0, 1, 2].map(|j| r[j].as_str().expect("integer string").to_string())
                }).collect()
            });
            if let Some(c) = &comb {
                if c.len() != p.targets.len() {
                    return Err("combination length differs from targets".into());
                }
            }
            let prime_at = |i: usize| -> Result<u64, String> {
                reconstruction_primes(i + 1).last().copied().ok_or("no prime".into())
            };
            let mut res = vec![];
            let pdir = match dir {
                Some(d) => {
                    let path = d.join("points");
                    std::fs::create_dir_all(&path).map_err(|e| e.to_string())?;
                    Some(path)
                }
                None => None,
            };
            let mut replayed = 0usize;
            let mut computed = 0usize;
            for (i, q) in m["points"].as_array().ok_or("missing points")?.iter().enumerate() {
                let cache = pdir.as_ref().map(|d| d.join(format!("{i:05}.json")));
                if let Some(c) = &cache
                    && let Ok(raw) = std::fs::read(c)
                {
                    res.push(serde_json::from_slice::<Value>(&raw).map_err(|e| format!("{}: {e}", c.display()))?);
                    replayed += 1;
                    continue;
                }
                let reference = every > 0 && i % every == 0;
                let pi = q["prime_index"].as_u64().map(|x| x as usize).unwrap_or(m["prime_index"].as_u64().unwrap_or(0) as usize);
                let pr = prime_at(pi)?;
                let mut attempt = p.probe(pr, point(&q["values"])?, reference).map(|x| (pi, pr, x));
                let mut first_refusal = None;
                if let (Err(e), Some(ri)) = (&attempt, retry) {
                    first_refusal = Some(e.clone());
                    let rp = prime_at(ri)?;
                    attempt = p.probe(rp, point(&q["values"])?, reference).map(|x| (ri, rp, x));
                }
                let r = match attempt {
                    Ok((pi, pr, (t, v))) => {
                        let mut rec = json!({"label": q["label"], "ok": true, "seconds": t, "reference": reference,
                                             "prime_index": pi, "prime": pr, "first_refusal": first_refusal});
                        if let Some(c) = &comb {
                            let d = q["values"]["d"].as_str().ok_or("combination needs d in the point")?;
                            rec["combined"] = json!(combine(c, &v, d, pr)?);
                        }
                        if store {
                            rec["residues"] = json!(v);
                        }
                        rec
                    }
                    Err(e) => json!({"label": q["label"], "ok": false, "refusal": e, "first_refusal": first_refusal,
                                     "reference": reference}),
                };
                eprintln!("{} {}", q["label"], r["ok"]);
                if let Some(c) = &cache {
                    ck::atomic_write(c, &serde_json::to_vec(&r).map_err(|e| e.to_string())?)?;
                }
                res.push(r);
                computed += 1;
                ck::self_signal(Phase::Sampling, computed);
            }
            ckinfo["points_replayed"] = json!(replayed);
            ckinfo["points_computed"] = json!(computed);
            json!({"mode": "points", "prime": prime, "selection": p.stats, "masters": p.masters,
                   "targets": p.targets.len(), "points": res,
                   "vm_hwm_kib_end": mem_kib("VmHWM:"), "wall_seconds": t0.elapsed().as_secs_f64()})
        }
        "ff" => {
            let o = &m["ff"];
            let mut opt = FfOptions::default();
            if let Some(x) = o["bunch"].as_u64() { opt.bunch = x as usize; }
            if let Some(x) = o["seed"].as_u64() { opt.seed = x; }
            if let Some(x) = o["max_primes"].as_u64() { opt.max_primes = x as usize; }
            if let Some(x) = o["max_points_per_prime"].as_u64() { opt.max_points_per_prime = x as usize; }
            if let Some(x) = o["verify_points"].as_u64() { opt.verify_points = x as usize; }
            if let Some(x) = o["max_verifications"].as_u64() { opt.max_verifications = x as usize; }
            if let Some(x) = o["confirmations"].as_u64() { opt.confirmations = x as u32; }
            if let Some(x) = o["denominator_first"].as_bool() { opt.denominator_first = x; }
            // v2 reports the options without the checkpoint directory (canonical output).
            let shown = format!("{opt:?}");
            if let Some(d) = dir {
                opt.checkpoint_dir = Some(d.join("ff-probes"));
            }
            let fixed = point(&m["fixed"])?;
            let targets = p.targets.clone();
            let s = Instant::now();
            let sol = p.session.materialize_ff(&targets, &fixed, &opt).map_err(|e| e.to_string())?;
            let ff_seconds = s.elapsed().as_secs_f64();
            let rep = &sol.report;
            ckinfo["ff_probe_dir"] = json!(opt.checkpoint_dir);
            ckinfo["ff_resumed_probes"] = json!(rep.resumed_probes);
            ckinfo["ff_replayed_per_prime"] = json!(rep.reconstruction.primes.iter().map(|q| q.replayed).collect::<Vec<_>>());
            let rr = &rep.reconstruction;
            let cells: Vec<Value> = sol.coefficients.iter().map(|row| {
                json!(row.iter().map(|f| {
                    if f.is_zero() { json!(null) } else {
                        let (a, b) = f.degrees();
                        let h = f.numerator.iter().chain(&f.denominator).map(bits).max().unwrap_or(0);
                        json!([a, b, h])
                    }
                }).collect::<Vec<_>>())
            }).collect();
            let mut out = json!({"mode": "ff", "selection": p.stats, "masters": sol.masters, "targets": sol.targets,
                "free": sol.free, "fixed": m["fixed"], "ff_options": shown, "ff_seconds": ff_seconds,
                "report": {"rows": rep.rows, "terms": rep.terms, "columns": rep.columns, "entries": rep.entries,
                    "nonzero_entries": rep.nonzero_entries, "unlucky": rep.unlucky, "build_seconds": rep.build_seconds,
                    "seconds": rep.seconds, "functions": rr.functions, "zero_functions": rr.zero_functions,
                    "primes": rr.primes.iter().map(|q| json!({"prime": q.prime, "open": q.open, "interpolated": q.interpolated,
                        "points": q.points, "good_points": q.good_points, "accepted": q.accepted, "misfits": q.misfits,
                        "failures": q.failures})).collect::<Vec<_>>(),
                    "skipped_primes": rr.skipped_primes, "verifications": rr.verifications.len(),
                    "verification_debug": format!("{:?}", rr.verifications),
                    "recovered": rr.recovered, "shape_changes": rr.shape_changes,
                    "max_numerator_degree": rr.max_numerator_degree, "max_denominator_degree": rr.max_denominator_degree,
                    "max_primes_per_function": rr.max_primes_per_function, "known_denominators": rr.known_denominators,
                    "probe_seconds": rr.probe_seconds, "reconstruction_seconds": rr.reconstruction_seconds,
                    "verification_seconds": rr.verification_seconds},
                "cells_numdeg_dendeg_maxbits": cells,
                "vm_hwm_kib_end": mem_kib("VmHWM:"), "wall_seconds": t0.elapsed().as_secs_f64()});
            if m["dump_coefficients"].as_bool().unwrap_or(false) {
                out["coefficients"] = json!(sol.coefficients.iter().map(|row| row.iter().map(function).collect::<Vec<_>>()).collect::<Vec<_>>());
            }
            out
        }
        x => return Err(format!("unknown mode {x}")),
    };
    ck::set_phase(Phase::Finishing);
    let mut out = out;
    if let Some(d) = dir {
        ckinfo["solver"] = json!(SOLVER);
        ckinfo["dir"] = json!(d.path);
        ckinfo["input"] = json!(d.input);
        ckinfo["selection"] = p.snapshot.clone();
        ckinfo["rustred_rev"] = json!(ck::RUSTRED_REV);
        ckinfo["vm_hwm_kib"] = json!(mem_kib("VmHWM:"));
        out["checkpoint"] = ckinfo;
    } else if !p.snapshot.is_null() {
        out["checkpoint"] = json!({"selection": p.snapshot});
    }
    let path = std::path::Path::new(&a[2]);
    ck::atomic_write(path, &serde_json::to_vec_pretty(&out).map_err(|e| e.to_string())?)?;
    let cpath = std::path::PathBuf::from(format!("{}.canonical.json", a[2]));
    ck::atomic_write(&cpath, &serde_json::to_vec_pretty(&canonical(&out)).map_err(|e| e.to_string())?)
}
