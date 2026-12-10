//! Exact Born-projected two-loop numerators of the planar T1 family.
//!
//! usage:
//!   t1_exact_numerators map [NAME...]
//!       chart, line powers and sample counts of each listed graph
//!   t1_exact_numerators crosscheck POINT [NAME...]
//!       exact sampler (320-bit ring) against the binary64 helicity path
//!   t1_exact_numerators prime POINT THREADS [NAME...]
//!       one prime: per-graph timing
//!   t1_exact_numerators run POINT OUTDIR THREADS [NAME...]
//!       exact tables, checks C1, C2, Born Ward identities, negative controls
//!   t1_exact_numerators loops OUT.json
//!       closed-loop content of every q q̄ graph joined with the dashboard
//!       family assignment (for the Agarwal et al. coefficient mapping)
//!   t1_exact_numerators fit POINT OUT.json THREADS [--tables graphs.json] [--chart C] [NAME...]
//!       C3: binary64 fit against the exact tables (read from a `run`
//!       output, or reconstructed here, optionally in a forced chart)
//!   t1_exact_numerators c4 POINT OUT.json [NAME...]
//!       C4: exact one-loop Born-density network against the numerator.rs
//!       scalar targets (WeightContraction) and GraphContraction
//!   t1_exact_numerators cells RUNDIR
//!       family tables per cell (channel, n_l power) and chart, summed exactly
//!       from RUNDIR/graphs.json, with C1 and a ×9/8 control on each
//!   t1_exact_numerators line POINT_A POINT_B OUT.json COUNT THREADS [NAME...]
//!       tables mod one prime at COUNT points of the straight line between two
//!       points in invariant space, each coefficient fitted as a rational
//!       function of the line parameter (Thiele, two held-out points)
//!
//! THREADS is capped at 8 (exact sampling and `fit`); larger values run
//! on eight threads without a warning.
//!
//! Family files: C_a is the Born interference in top-mass units; the
//! stage-1/stage-2 `out/requests` coefficients equal C_a / binary64(m_t/GeV),
//! i.e. C_a / 173.3 (`exact::family::FAMILY_FILE_CONVENTION`).
//!
//! NAME is a graph name (D0540) or id; names repeat across cells, so a name
//! selects all graphs carrying it. POINT is paper1, paper2, paper3, fresh or
//! archived or tev.
use pp_tth::{
    amplitude::C64,
    contraction::{ExactBinding, ExactGraph, ExactPointData, SPIN_DIMENSIONS, TwoLoopNumerator},
    exact::{
        checks::{
            Rng, abs, born_projection, born_ward, c1_family, c1_graph, c2_graph, c4_one_loop,
            fit_comparison,
        },
        driver::{
            Exact3, Job, Perturbation, PointRings, gauss_string, graph_tables, image, parse_gauss,
            peak_rss_mib, prepare_jobs, prepare_jobs_in, process_cpu_seconds, reconstruct,
            family_tables, run_prime,
        },
        family::{Chart, FAMILY_FILE_CONVENTION, GraphMap, YBasis, rho_sites, t1_ranks},
        field::{Fp2Ring, HighPrecision, Ring, height_bits, primes},
        graphs::t1_graphs,
        point::ExactPoint,
    },
    families::Channel,
};
use rug::Rational;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

fn main() {
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(String::as_str) {
        Some("crosscheck") if a.len() >= 2 => crosscheck(&a[1], &a[2..]),
        Some("map") => map(&a[1..]),
        Some("prime") if a.len() >= 3 => prime(&a[1], &a[2], &a[3..]),
        Some("run") if a.len() >= 4 => family(&a[1], &a[2], &a[3], &a[4..]),
        Some("fit") if a.len() >= 4 => fit(&a[1], &a[2], &a[3], &a[4..]),
        Some("loops") if a.len() == 2 => loops(&a[1]),
        Some("cells") if a.len() == 2 => cells(&a[1]),
        Some("c4") if a.len() >= 3 => c4(&a[1], &a[2], &a[3..]),
        Some("line") if a.len() >= 6 => line(&a[1], &a[2], &a[3], &a[4], &a[5], &a[6..]),
        _ => Err("usage: t1_exact_numerators map [NAME...] | crosscheck POINT [NAME...] | prime POINT THREADS [NAME...] | run POINT OUTDIR THREADS [NAME...] | fit POINT OUT.json THREADS [--tables graphs.json] [--chart direct|bank] [NAME...] | c4 POINT OUT.json [NAME...] | line POINT_A POINT_B OUT.json COUNT THREADS [NAME...] | cells RUNDIR".into()),
    }
}

fn names(a: &[String]) -> Option<BTreeSet<String>> {
    (!a.is_empty()).then(|| a.iter().cloned().collect())
}

fn groups(map: &GraphMap) -> [u8; 11] {
    map.chart.lines().map(|p| match (p.coeff[0] != 0, p.coeff[1] != 0) {
        (true, false) => 0u8,
        (false, true) => 1,
        _ => 2,
    })
}

fn map(a: &[String]) -> Result<(), String> {
    let jobs = prepare_jobs(None, names(a).as_ref())?;
    for j in &jobs {
        let t1 = t1_ranks(&j.graph, &j.map)?;
        let g = groups(&j.map);
        println!(
            "{}",
            json!({"cell": j.entry.cell, "name": j.entry.name, "class": j.entry.class,
                   "chart": j.map.chart, "powers": j.map.powers, "native_ranks": j.graph.ranks,
                   "t1_ranks": t1, "rho_sites": rho_sites(&g, t1).len(),
                   "y_sites": YBasis::new(g)?.sites(t1).len(),
                   "cartesian_sites": j.graph.sites().len(),
                   "native_in_t1": j.map.native_in_t1.new_from_native})
        );
    }
    Ok(())
}

fn prime(point: &str, threads: &str, a: &[String]) -> Result<(), String> {
    let point = ExactPoint::by_name(point)?;
    let threads: usize = threads.parse().map_err(|_| "threads")?;
    let t = Instant::now();
    let jobs = prepare_jobs(None, names(a).as_ref())?;
    let prepare = t.elapsed().as_secs_f64();
    let refs: Vec<&Job> = jobs.iter().collect();
    let cpu = process_cpu_seconds();
    let run = run_prime(&refs, &point, primes(1, 0)[0], threads, &Perturbation::default())?;
    for t in &run.timings {
        println!("{}", serde_json::to_string(t).map_err(|e| e.to_string())?);
    }
    println!(
        "{}",
        json!({"prepare_seconds": prepare, "prime_wall_seconds": run.wall_seconds,
               "prime_cpu_seconds": process_cpu_seconds() - cpu, "peak_rss_mib": peak_rss_mib(),
               "family_requests": run.families.iter().map(|((cell, c), f)| (format!("{cell}/{}", c.name()), f.len())).collect::<BTreeMap<_, _>>()})
    );
    Ok(())
}

fn crosscheck(point: &str, a: &[String]) -> Result<(), String> {
    let point = ExactPoint::by_name(point)?;
    let f64_point = point.f64_point()?;
    let hp = HighPrecision::default();
    let graphs = t1_graphs(None, names(a).as_ref())?;
    let mut data: Vec<(Channel, ExactPointData<HighPrecision>)> = Vec::new();
    let x: [f64; 11] = [0.25, -0.5, 0.75, 1.25, -0.375, 0.625, 0.5, -1.5, 1.75, 0.375, 2.25];
    let xe: [_; 11] = std::array::from_fn(|i| hp.complex(x[i], 0.));
    let mut worst = 0f64;
    for (entry, channel, g) in &graphs {
        let t = Instant::now();
        let eg = ExactGraph::new(g, *channel)?;
        if !data.iter().any(|(c, _)| c == channel) {
            data.push((*channel, ExactPointData::new(&hp, &point, *channel)?));
        }
        let pd = &data.iter().find(|(c, _)| c == channel).expect("inserted").1;
        let bind = ExactBinding::new(&eg, &hp, pd)?;
        let mut rows = Vec::new();
        for (dim, &d) in SPIN_DIMENSIONS.iter().enumerate() {
            let (k, l) = bind.realize(dim, &xe)?;
            let exact = HighPrecision::to_f64(&bind.value(dim, &k, &l)?);
            let exact = C64::new(exact.0, exact.1);
            let direct = TwoLoopNumerator::direct_at_transverse_grams(g, *channel, &f64_point, d, &[x])?;
            let reference = born_projection(*channel, &f64_point, &direct[0])?;
            let err = abs(exact - reference) / (1. + abs(reference));
            worst = worst.max(err);
            rows.push(json!({"D_s": d, "exact": [exact.re, exact.im], "binary64": [reference.re, reference.im], "scaled_error": err}));
        }
        println!(
            "{}",
            json!({"name": entry.name, "cell": entry.cell, "class": entry.class, "ranks": eg.ranks,
                   "seconds": t.elapsed().as_secs_f64(), "rows": rows})
        );
    }
    println!("{}", json!({"worst_scaled_error": worst}));
    Ok(())
}

fn exact_json(c: &Exact3) -> Value {
    json!(c.iter().map(gauss_string).collect::<Vec<_>>())
}

struct Heights {
    max_numerator_bits: u32,
    max_denominator_bits: u32,
    max_height_bits: u32,
    total_bits: u64,
    entries: u64,
    nonzero: u64,
    real_parts_zero: bool,
}

fn heights<'a>(it: impl Iterator<Item = &'a Exact3>) -> Value {
    let mut h = Heights {
        max_numerator_bits: 0,
        max_denominator_bits: 0,
        max_height_bits: 0,
        total_bits: 0,
        entries: 0,
        nonzero: 0,
        real_parts_zero: true,
    };
    for c in it {
        h.entries += 1;
        for (re, im) in c {
            for q in [re, im] {
                if *q != 0 {
                    h.nonzero += 1;
                    h.total_bits += u64::from(height_bits(q));
                    h.max_numerator_bits = h.max_numerator_bits.max(q.numer().significant_bits());
                    h.max_denominator_bits = h.max_denominator_bits.max(q.denom().significant_bits());
                    h.max_height_bits = h.max_height_bits.max(height_bits(q));
                }
            }
            if *re != 0 {
                h.real_parts_zero = false;
            }
        }
    }
    json!({"entries": h.entries, "nonzero_rationals": h.nonzero,
           "max_numerator_bits": h.max_numerator_bits,
           "max_denominator_bits": h.max_denominator_bits,
           "max_height_bits": h.max_height_bits,
           "mean_height_bits": h.total_bits as f64 / h.nonzero.max(1) as f64,
           "all_real_parts_zero": h.real_parts_zero})
}

fn requests_of(job: &Job, words: &BTreeMap<[u8; 11], Exact3>) -> BTreeMap<[i32; 11], Exact3> {
    words
        .iter()
        .map(|(w, c)| {
            (
                std::array::from_fn(|j| job.map.powers[j] as i32 - i32::from(w[j])),
                c.clone(),
            )
        })
        .collect()
}

fn write(path: &std::path::Path, v: &Value) -> Result<(), String> {
    std::fs::write(path, serde_json::to_vec(v).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())
}

type Residues = BTreeMap<[i32; 11], [<Fp2Ring as Ring>::E; 3]>;

fn add_scaled(r: &Fp2Ring, into: &mut Residues, from: &Residues, w: i64) {
    let f = r.int(w);
    for (k, c) in from {
        let e = into
            .entry(*k)
            .or_insert_with(|| [r.zero(), r.zero(), r.zero()]);
        for (x, y) in e.iter_mut().zip(c) {
            *x = r.mul_add(x, &f, y);
        }
    }
}

fn family(point: &str, out: &str, threads: &str, a: &[String]) -> Result<(), String> {
    let point = ExactPoint::by_name(point)?;
    let threads: usize = threads.parse().map_err(|_| "threads")?;
    let out = std::path::Path::new(out);
    std::fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let start = Instant::now();
    let cpu0 = process_cpu_seconds();
    let mut log = |s: String| eprintln!("[{:8.1}s] {s}", start.elapsed().as_secs_f64());
    let jobs = prepare_jobs(None, names(a).as_ref())?;
    let refs: Vec<&Job> = jobs.iter().collect();
    let prepare_seconds = start.elapsed().as_secs_f64();
    log(format!("{} graphs compiled and mapped", jobs.len()));
    let rec = reconstruct(&refs, &point, threads, 40, &mut log)?;
    let construction_seconds = start.elapsed().as_secs_f64();
    let construction_cpu = process_cpu_seconds() - cpu0;
    log(format!(
        "reconstructed with {} primes (+1 stability, +1 verification)",
        rec.primes.len()
    ));

    // Tables.
    let mut graph_rows = Vec::new();
    for (i, job) in jobs.iter().enumerate() {
        let t = &rec.timings[i];
        let requests = requests_of(job, &rec.graphs[i]);
        let degree = rec.graphs[i]
            .keys()
            .map(|w| w.iter().map(|&n| usize::from(n)).sum::<usize>())
            .max()
            .unwrap_or(0);
        graph_rows.push(json!({
            "name": job.entry.name, "id": job.entry.id, "cell": job.entry.cell, "class": job.entry.class,
            "chart": job.map.chart, "powers": job.map.powers,
            "native_in_t1": job.map.native_in_t1.new_from_native,
            "native_ranks": job.graph.ranks, "t1_ranks": t.t1_ranks,
            "network_samples_per_spin_dimension": t.sites,
            "first_prime_wall_seconds": t.wall_seconds, "first_prime_cpu_seconds": t.cpu_seconds,
            "words": requests.len(), "max_numerator_degree_in_rho": degree,
            "heights": heights(requests.values()),
            "requests": requests.iter().map(|(k, c)| json!([k, exact_json(c)])).collect::<Vec<_>>(),
        }));
    }
    write(
        &out.join("graphs.json"),
        &json!({"point": point.name, "graphs": graph_rows}),
    )?;
    let mut family_summary = BTreeMap::new();
    for ((cell, chart), table) in &rec.families {
        let isp = |k: &[i32; 11]| k[8..].iter().map(|&n| (-n).max(0)).sum::<i32>();
        let dots = |k: &[i32; 11]| k[..8].iter().map(|&n| (n - 1).max(0)).sum::<i32>();
        let sectors: BTreeSet<Vec<bool>> = table
            .keys()
            .map(|k| k[..8].iter().map(|&n| n > 0).collect())
            .collect();
        family_summary.insert(
            format!("{cell}/{}", chart.name()),
            json!({"graphs": jobs.iter().filter(|j| j.map.chart == *chart && j.entry.cell == *cell).count(),
                   "distinct_scalars": table.len(), "sectors": sectors.len(),
                   "max_total_numerator_power": table.keys().map(|k| k.iter().map(|&n| (-n).max(0)).sum::<i32>()).max(),
                   "max_isp_rank": table.keys().map(isp).max(), "max_dots": table.keys().map(dots).max(),
                   "heights": heights(table.values())}),
        );
        write(
            &out.join(format!("family_{cell}_{}.json", chart.name())),
            &json!({"point": point.name, "cell": cell, "chart": chart, "lines": chart.lines(),
                    "convention": FAMILY_FILE_CONVENTION,
                    "requests": table.iter().map(|(k, c)| json!([k, exact_json(c)])).collect::<Vec<_>>()}),
        )?;
    }

    // C1 at a prime not used by the construction.
    let used: BTreeSet<u64> = rec
        .primes
        .iter()
        .copied()
        .chain([rec.stability_prime, rec.verification_prime])
        .collect();
    let check_prime = primes(1, 200)[0];
    if used.contains(&check_prime) {
        return Err("check prime was used by the construction".into());
    }
    let ring = Fp2Ring::new(check_prime)?;
    let rings = PointRings::new(&ring, &point, &Perturbation::default())?;
    let mut rng = Rng(0x5eed_7171_0000_0001);
    let mut c1_graphs = Vec::new();
    let mut c1_fail = 0;
    for (i, job) in jobs.iter().enumerate() {
        let c = c1_graph(&ring, job, &rings, &rec.graphs[i], 3, &mut rng)?;
        if !c.passed() {
            c1_fail += 1;
        }
        c1_graphs.push(json!({"name": job.entry.name, "cell": job.entry.cell, "check": c}));
    }
    log(format!("C1 per graph: {c1_fail} failures"));
    let mut c1_fam = BTreeMap::new();
    let mut controls = Vec::new();
    for ((cell, chart), table) in &rec.families {
        let img = image(&ring, table)?;
        let key = (Some(cell.as_str()), *chart);
        let c = c1_family(&ring, &refs, &rings, key, &img, 4, &mut rng)?;
        c1_fam.insert(format!("{cell}/{}", chart.name()), json!(c));
        // Negative controls on the first member graph of each channel.
        for ch in [Channel::Qqbar, Channel::Gg] {
            let Some(gi) = jobs
                .iter()
                .position(|j| j.map.chart == *chart && j.entry.cell == *cell && j.channel == ch)
            else {
                continue;
            };
            let job = &jobs[gi];
            let own = image(&ring, &requests_of(job, &rec.graphs[gi]))?;
            let mut flipped = img.clone();
            add_scaled(&ring, &mut flipped, &own, -2);
            let mut dropped = img.clone();
            add_scaled(&ring, &mut dropped, &own, -1);
            // Wrong colour factor: one colour-pivot density scaled by 9/8.
            let pert = Perturbation {
                pivot_scale: Some((ch, 0, Rational::from((9, 8)))),
                ..Default::default()
            };
            let wrong_rings = PointRings::new(&ring, &point, &pert)?;
            let (wrong, _) = graph_tables(&ring, &[job], &wrong_rings, threads)?;
            let wrong_requests: Residues = wrong[0].requests().map(|(k, c)| (k, c.clone())).collect();
            let mut recoloured = dropped.clone();
            add_scaled(&ring, &mut recoloured, &wrong_requests, 1);
            for (label, t) in [
                ("flipped sign of one graph", flipped),
                ("dropped graph", dropped),
                ("wrong colour factor (first colour-pivot density x 9/8)", recoloured),
            ] {
                let c = c1_family(&ring, &refs, &rings, key, &t, 2, &mut rng)?;
                controls.push(json!({"chart": chart, "graph": job.entry.name, "cell": job.entry.cell,
                    "perturbation": label, "named_check": "C1 family sum",
                    "detected": c.samples > 0 && c.mismatches == c.samples, "check": c}));
            }
        }
    }
    log("C1 family sums and negative controls done".into());

    // C2: binary64 helicity path at real loop momenta.
    let mut c2 = Vec::new();
    let mut c2_worst = 0f64;
    for (i, job) in jobs.iter().enumerate() {
        let c = c2_graph(job, &point, &rec.graphs[i], 2, &mut rng)?;
        c2_worst = c2_worst.max(c.max_scaled_error);
        c2.push(json!({"name": job.entry.name, "cell": job.entry.cell, "check": c}));
    }
    log(format!("C2 worst scaled error {c2_worst:.2e}"));

    // Born Ward identities, exactly.
    let (ward_checked, ward_nonzero, ward_physical) = born_ward(&ring, &point)?;

    let summary = json!({
        "point": {"name": point.name,
                  "invariants_s12_t13_t14_t23_t24": point.invariants.iter().map(|q| q.to_string()).collect::<Vec<_>>(),
                  "higgs_mass_squared": point.higgs_mass_squared.to_string(), "provenance": point.provenance},
        "graphs": jobs.len(),
        "primes": rec.primes, "stability_prime": rec.stability_prime, "verification_prime": rec.verification_prime,
        "prime_wall_seconds": rec.prime_seconds,
        "prepare_wall_seconds": prepare_seconds,
        "construction_wall_seconds": construction_seconds, "construction_cpu_seconds": construction_cpu,
        "threads": threads, "peak_rss_mib": peak_rss_mib(),
        "family": family_summary,
        "graph_heights": jobs.iter().enumerate().map(|(i, j)| json!({"name": j.entry.name, "cell": j.entry.cell, "heights": heights(rec.graphs[i].values())})).collect::<Vec<_>>(),
        "c1": {"prime": check_prime, "graph_failures": c1_fail, "graphs": c1_graphs, "family": c1_fam},
        "negative_controls": controls,
        "c2": {"worst_scaled_error": c2_worst, "graphs": c2},
        "born_ward": {"amplitudes_checked": ward_checked, "nonzero": ward_nonzero,
                      "physical_polarization_amplitudes_nonzero": ward_physical},
        "total_wall_seconds": start.elapsed().as_secs_f64(),
        "total_cpu_seconds": process_cpu_seconds() - cpu0,
    });
    write(&out.join("summary.json"), &summary)?;
    log("done".into());
    Ok(())
}

fn load_tables(path: &str) -> Result<BTreeMap<(String, String), BTreeMap<[u8; 11], Exact3>>, String> {
    let v: Value = serde_json::from_slice(&std::fs::read(path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let mut out = BTreeMap::new();
    for g in v["graphs"].as_array().ok_or("graphs")? {
        let powers: Vec<i64> = serde_json::from_value(g["powers"].clone()).map_err(|e| e.to_string())?;
        let mut words = BTreeMap::new();
        for r in g["requests"].as_array().ok_or("requests")? {
            let a: Vec<i64> = serde_json::from_value(r[0].clone()).map_err(|e| e.to_string())?;
            let c: Vec<String> = serde_json::from_value(r[1].clone()).map_err(|e| e.to_string())?;
            let w: [u8; 11] = std::array::from_fn(|j| (powers[j] - a[j]) as u8);
            words.insert(
                w,
                [parse_gauss(&c[0])?, parse_gauss(&c[1])?, parse_gauss(&c[2])?],
            );
        }
        let chart = g["chart"].as_str().ok_or("chart")?.to_string();
        out.insert((g["id"].as_str().ok_or("id")?.to_string(), chart), words);
    }
    Ok(out)
}

fn fit(point: &str, out: &str, threads: &str, a: &[String]) -> Result<(), String> {
    let point = ExactPoint::by_name(point)?;
    let threads: usize = threads.parse().map_err(|_| "threads")?;
    let mut tables_path = None;
    let mut chart = None;
    let mut rest = Vec::new();
    let mut it = a.iter();
    while let Some(x) = it.next() {
        match x.as_str() {
            "--tables" => tables_path = Some(it.next().ok_or("--tables needs a path")?.clone()),
            "--chart" => {
                chart = Some(match it.next().map(String::as_str) {
                    Some("direct") => Chart::Direct,
                    Some("bank") => Chart::Bank,
                    _ => return Err("--chart direct|bank".into()),
                })
            }
            _ => rest.push(x.clone()),
        }
    }
    let start = Instant::now();
    let mut log = |s: String| eprintln!("[{:8.1}s] {s}", start.elapsed().as_secs_f64());
    let jobs = prepare_jobs_in(None, names(&rest).as_ref(), chart)?;
    let refs: Vec<&Job> = jobs.iter().collect();
    let (words, primes_used): (Vec<BTreeMap<[u8; 11], Exact3>>, Value) = match &tables_path {
        Some(p) => {
            let t = load_tables(p)?;
            let w = jobs
                .iter()
                .map(|j| {
                    let key = (j.entry.id.clone(), format!("{:?}", j.map.chart));
                    t.get(&key)
                        .cloned()
                        .ok_or_else(|| format!("{} {:?} not in {p}", j.entry.name, j.map.chart))
                })
                .collect::<Result<_, _>>()?;
            (w, json!(format!("tables from {p}")))
        }
        None => {
            let rec = reconstruct(&refs, &point, threads, 160, &mut log)?;
            let p = json!({"primes": rec.primes.len(), "stability": rec.stability_prime, "verification": rec.verification_prime});
            (rec.graphs, p)
        }
    };
    log("exact tables ready".into());
    // Fits in parallel over graphs, on at most eight threads (THREADS is
    // silently capped at 8, as in the exact sampler).
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results: std::sync::Mutex<Vec<Option<Value>>> = std::sync::Mutex::new(vec![None; jobs.len()]);
    std::thread::scope(|s| {
        for _ in 0..threads.clamp(1, 8) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= jobs.len() {
                    break;
                }
                let j = &jobs[i];
                let v = match fit_comparison(j, &point, &words[i]) {
                    Ok(r) => json!({"name": j.entry.name, "id": j.entry.id, "cell": j.entry.cell,
                                    "class": j.entry.class, "chart": j.map.chart, "report": r}),
                    Err(e) => json!({"name": j.entry.name, "id": j.entry.id, "cell": j.entry.cell,
                                     "class": j.entry.class, "error": e}),
                };
                eprintln!("[{:8.1}s] fit {} {}", start.elapsed().as_secs_f64(), j.entry.cell, j.entry.name);
                results.lock().expect("no poisoned workers")[i] = Some(v);
            });
        }
    });
    let rows: Vec<Value> = results
        .into_inner()
        .map_err(|e| e.to_string())?
        .into_iter()
        .map(|v| v.unwrap_or(Value::Null))
        .collect();
    // Aggregate per class: worst scaled error per ε power (Cartesian and words).
    let mut classes: BTreeMap<String, Value> = BTreeMap::new();
    for r in &rows {
        let Some(rep) = r.get("report") else { continue };
        let key = format!("{} / {}", r["cell"].as_str().unwrap_or(""), r["class"].as_str().unwrap_or(""));
        let e = classes.entry(key).or_insert_with(|| json!({"graphs": 0, "cartesian_max_scaled": [0.0, 0.0, 0.0], "words_max_scaled": [0.0, 0.0, 0.0], "cartesian_median_scaled_max": [0.0, 0.0, 0.0], "noise_words": 0, "words_max_scaled_noise": [0.0, 0.0, 0.0]}));
        e["graphs"] = json!(e["graphs"].as_u64().unwrap_or(0) + 1);
        for o in 0..3 {
            for (field, src, name) in [
                ("cartesian_max_scaled", "cartesian", "max_scaled_error"),
                ("words_max_scaled", "words", "max_scaled_error"),
                ("cartesian_median_scaled_max", "cartesian", "median_scaled_error"),
                ("words_max_scaled_noise", "words", "max_scaled_noise"),
            ] {
                let x = rep[src][o][name].as_f64().unwrap_or(f64::NAN);
                let y = e[field][o].as_f64().unwrap_or(0.);
                e[field][o] = json!(y.max(x));
            }
            let n = e["noise_words"].as_u64().unwrap_or(0) + rep["words"][o]["noise_coefficients"].as_u64().unwrap_or(0);
            e["noise_words"] = json!(n);
        }
    }
    write(
        std::path::Path::new(out),
        &json!({"point": point.name, "exact_tables": primes_used, "chart": chart.map(|c| format!("{c:?}")),
                "definition": "scaled error = |Born-projected binary64 fit coefficient - exact coefficient| / max_k |exact coefficient k| at the same eps power; Cartesian = native (k,l) components and mu_ij monomials of TwoLoopNumerator; words = the same polynomial re-expanded in the chart's rho monomials; noise = coefficients that vanish exactly",
                "classes": classes, "graphs": rows, "wall_seconds": start.elapsed().as_secs_f64()}),
    )?;
    log("done".into());
    Ok(())
}

/// Family tables per cell (channel, light-flavour power) and chart, summed
/// exactly from the per-graph tables of a `run` output, each checked by C1
/// at a prime unused by the construction. Writes family_<cell>_<chart>.json
/// and cells_summary.json into RUNDIR.
fn cells(dir: &str) -> Result<(), String> {
    let dir = std::path::Path::new(dir);
    let run: Value = serde_json::from_slice(&std::fs::read(dir.join("summary.json")).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let point = ExactPoint::by_name(run["point"]["name"].as_str().ok_or("point name")?)?;
    let graphs_path = dir.join("graphs.json");
    let tables = load_tables(graphs_path.to_str().ok_or("path")?)?;
    let jobs = prepare_jobs(None, None)?;
    let refs: Vec<&Job> = jobs.iter().collect();
    let mut families: BTreeMap<(String, Chart), BTreeMap<[i32; 11], Exact3>> = BTreeMap::new();
    for job in &jobs {
        let words = tables
            .get(&(job.entry.id.clone(), format!("{:?}", job.map.chart)))
            .ok_or_else(|| format!("{} missing from graphs.json", job.entry.name))?;
        let fam = families.entry((job.entry.cell.clone(), job.map.chart)).or_default();
        for (a, c) in requests_of(job, words) {
            let slot = fam.entry(a).or_insert_with(|| std::array::from_fn(|_| (Rational::new(), Rational::new())));
            for e in 0..3 {
                slot[e].0 += &c[e].0;
                slot[e].1 += &c[e].1;
            }
        }
    }
    for f in families.values_mut() {
        f.retain(|_, c| c.iter().any(|(re, im)| *re != 0 || *im != 0));
    }
    let check_prime = primes(1, 200)[0];
    let ring = Fp2Ring::new(check_prime)?;
    let rings = PointRings::new(&ring, &point, &Perturbation::default())?;
    let mut rng = Rng(0x5eed_ce11_0000_0001);
    let mut rows = BTreeMap::new();
    for ((cell, chart), table) in &families {
        let isp = |k: &[i32; 11]| k[8..].iter().map(|&n| (-n).max(0)).sum::<i32>();
        let dots = |k: &[i32; 11]| k[..8].iter().map(|&n| (n - 1).max(0)).sum::<i32>();
        let sectors: BTreeSet<Vec<bool>> = table.keys().map(|k| k[..8].iter().map(|&n| n > 0).collect()).collect();
        let img = image(&ring, table)?;
        let c1 = c1_family(&ring, &refs, &rings, (Some(cell.as_str()), *chart), &img, 4, &mut rng)?;
        let mut wrong = img.clone();
        let nine_eighths = ring.rational(&Rational::from((9, 8)))?;
        for c in wrong.values_mut() {
            for x in c.iter_mut() {
                *x = ring.mul(x, &nine_eighths);
            }
        }
        let control = c1_family(&ring, &refs, &rings, (Some(cell.as_str()), *chart), &wrong, 2, &mut rng)?;
        rows.insert(
            format!("{cell}/{}", chart.name()),
            json!({"graphs": jobs.iter().filter(|j| j.map.chart == *chart && j.entry.cell == *cell).count(),
                   "distinct_scalars": table.len(), "sectors": sectors.len(),
                   "max_total_numerator_power": table.keys().map(|k| k.iter().map(|&n| (-n).max(0)).sum::<i32>()).max(),
                   "max_isp_rank": table.keys().map(isp).max(), "max_dots": table.keys().map(dots).max(),
                   "heights": heights(table.values()),
                   "c1": c1, "c1_passed": c1.passed(),
                   "control_whole_table_x9/8_detected": control.samples > 0 && control.mismatches == control.samples}),
        );
        write(
            &dir.join(format!("family_{cell}_{}.json", chart.name())),
            &json!({"point": point.name, "cell": cell, "chart": chart, "lines": chart.lines(),
                    "convention": FAMILY_FILE_CONVENTION,
                    "requests": table.iter().map(|(k, c)| json!([k, exact_json(c)])).collect::<Vec<_>>()}),
        )?;
        eprintln!("{cell}/{}: {} requests, C1 {}", chart.name(), table.len(), c1.passed());
    }
    write(
        &dir.join("cells_summary.json"),
        &json!({"point": point.name, "source": "graphs.json of this directory", "c1_prime": check_prime, "families": rows}),
    )?;
    Ok(())
}

/// Requirement test for symbolic use: the tables of the named graphs at
/// COUNT points t = j/(COUNT+1) on the line from POINT_A to POINT_B, modulo
/// one prime, each coefficient reconstructed as a rational function of t.
fn line(a: &str, b: &str, out: &str, count: &str, threads: &str, rest: &[String]) -> Result<(), String> {
    use pp_tth::exact::line::{fit_line, on_line};
    let (pa, pb) = (ExactPoint::by_name(a)?, ExactPoint::by_name(b)?);
    let count: usize = count.parse().map_err(|_| "count")?;
    let threads: usize = threads.parse().map_err(|_| "threads")?;
    let jobs = prepare_jobs(None, names(rest).as_ref())?;
    let refs: Vec<&Job> = jobs.iter().collect();
    let p = primes(1, 400)[0];
    let ring = Fp2Ring::new(p)?;
    let start = Instant::now();
    let mut xs = Vec::new();
    let mut per_graph: Vec<Vec<BTreeMap<([i32; 11], usize), pp_tth::exact::field::Fp2>>> =
        vec![Vec::new(); jobs.len()];
    let mut family: Vec<BTreeMap<(String, [i32; 11], usize), pp_tth::exact::field::Fp2>> = Vec::new();
    let mut seconds = vec![0f64; jobs.len()];
    let mut point_seconds = Vec::new();
    for j in 1..=count {
        let t = Rational::from((j as i64, count as i64 + 1));
        let point = on_line(&pa, &pb, &t);
        let wall = Instant::now();
        let rings = PointRings::new(&ring, &point, &Perturbation::default())?;
        let (tables, timings) = graph_tables(&ring, &refs, &rings, threads)?;
        let fam = family_tables(&ring, &refs, &tables, &Perturbation::default());
        point_seconds.push(wall.elapsed().as_secs_f64());
        for (i, (table, timing)) in tables.iter().zip(&timings).enumerate() {
            seconds[i] += timing.wall_seconds;
            per_graph[i].push(
                table
                    .requests()
                    .flat_map(|(a, c)| (0..3).map(move |e| ((a, e), c[e])))
                    .collect(),
            );
        }
        family.push(
            fam.iter()
                .flat_map(|(chart, m)| {
                    m.iter().flat_map(move |(a, c)| {
                        (0..3).map(move |e| ((format!("{}/{}", chart.0, chart.1.name()), *a, e), c[e]))
                    })
                })
                .collect(),
        );
        xs.push(ring.rational(&t)?);
        eprintln!("[{:8.1}s] t = {t}", start.elapsed().as_secs_f64());
    }
    let summarize = |fits: Vec<Option<pp_tth::exact::line::LineFit>>| {
        let done: Vec<_> = fits.iter().flatten().collect();
        let max = |f: fn(&pp_tth::exact::line::LineFit) -> usize| done.iter().map(|x| f(x)).max().unwrap_or(0);
        json!({
            "coefficients": fits.len(),
            "reconstructed": done.len(),
            "not_reconstructed_within_points": fits.len() - done.len(),
            "max_points": max(|x| x.points),
            "max_numerator_degree": max(|x| x.numerator_degree),
            "max_denominator_degree": max(|x| x.denominator_degree),
            "max_total_degree": max(|x| x.numerator_degree + x.denominator_degree),
        })
    };
    let mut graphs = Vec::new();
    for (i, job) in jobs.iter().enumerate() {
        let fits = fit_line(&ring, &xs, &per_graph[i], 2);
        let mut v = summarize(fits.into_values().collect());
        v["graph"] = json!(job.entry.name);
        v["id"] = json!(job.entry.id);
        v["cell"] = json!(job.entry.cell);
        v["seconds_per_point_per_prime"] = json!(seconds[i] / count as f64);
        graphs.push(v);
    }
    let fam = summarize(fit_line(&ring, &xs, &family, 2).into_values().collect());
    let report = json!({
        "line": {"from": pa, "to": pb, "parameter": "t = j/(COUNT+1), j = 1..COUNT", "count": count},
        "prime": p, "threads": threads,
        "family_sum_of_selected_graphs": fam,
        "graphs": graphs,
        "seconds_per_point": point_seconds,
        "wall_seconds": start.elapsed().as_secs_f64(),
    });
    write(std::path::Path::new(out), &report)?;
    println!("{}", json!({"family": report["family_sum_of_selected_graphs"], "wall_seconds": report["wall_seconds"]}));
    Ok(())
}

/// C4 over the one-loop graphs of both channels (all, or the named ones).
fn c4(point: &str, out: &str, a: &[String]) -> Result<(), String> {
    let point = ExactPoint::by_name(point)?;
    let want = names(a);
    let model = pp_tth::families::tt_h_model()?;
    let mut rng = Rng(0xc4c4_0001);
    let mut rows = Vec::new();
    let (mut worst_targets, mut worst_native, mut failures) = (0f64, 0f64, 0usize);
    let mut worst_vanishing = 0f64;
    let start = Instant::now();
    for channel in [Channel::Qqbar, Channel::Gg] {
        let generated = pp_tth::families::generate_diagrams(channel, 1, model.clone())?;
        for g in &generated.diagrams {
            if want.as_ref().is_some_and(|w| !w.contains(g.name())) {
                continue;
            }
            let t = Instant::now();
            let row = match c4_one_loop(g, channel, &point, 6, &mut rng) {
                Ok(r) => {
                    // The exact Born projection vanishes (|value| < 1e-60 in the
                    // 320-bit ring): relative errors are meaningless; the binary64
                    // magnitudes are reported instead.
                    let vanishes = r.largest_value < 1e-60;
                    if vanishes {
                        worst_vanishing = worst_vanishing.max(r.largest_target_term.max(r.largest_native_value));
                    } else {
                        worst_targets = worst_targets.max(r.targets_max_scaled_error);
                        worst_native = worst_native.max(r.native_max_scaled_error);
                    }
                    let mut v = json!(r);
                    v["exact_vanishes"] = json!(vanishes);
                    v["channel"] = json!(channel);
                    v["seconds"] = json!(t.elapsed().as_secs_f64());
                    v
                }
                Err(e) => {
                    failures += 1;
                    json!({"graph": g.name(), "channel": channel, "error": e})
                }
            };
            eprintln!("{row}");
            rows.push(row);
        }
    }
    let summary = json!({
        "point": point.name, "graphs": rows.len(), "errors": failures,
        "targets_max_scaled_error": worst_targets, "native_max_scaled_error": worst_native,
        "vanishing_graphs_largest_binary64_magnitude": worst_vanishing,
        "seconds": start.elapsed().as_secs_f64(), "rows": rows,
    });
    write(std::path::Path::new(out), &summary)?;
    println!("{}", json!({"graphs": summary["graphs"], "errors": failures, "targets_max_scaled_error": worst_targets, "native_max_scaled_error": worst_native}));
    Ok(())
}

fn loops(out: &str) -> Result<(), String> {
    use pp_tth::contraction::TwoLoopGraphInfo;
    use pp_tth::exact::graphs::{generate_cell, graph_id};
    let mut rows = Vec::new();
    let mut summary: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    for cell in ["qqbar-two_loop_born-0", "qqbar-two_loop_born-1"] {
        let items: BTreeMap<String, Value> = std::fs::read_to_string(format!("dashboard/remaining/{cell}-items.jsonl"))
            .map_err(|e| e.to_string())?
            .lines()
            .map(|l| -> Result<_, String> {
                let v: Value = serde_json::from_str(l).map_err(|e| e.to_string())?;
                Ok((v["graph_id"].as_str().unwrap_or("").to_string(), v))
            })
            .collect::<Result<_, _>>()?;
        for g in generate_cell(cell)? {
            let id = graph_id(&g);
            let Some(item) = items.get(&id) else { continue };
            let info = TwoLoopGraphInfo::from_diagram(&g)?;
            let mut flav: Vec<i64> = info.closed_quark_flavours.iter().map(|f| f.abs()).collect();
            flav.sort();
            let content = match (flav.iter().filter(|&&f| f == 6).count(), flav.iter().filter(|&&f| f < 6).count()) {
                (0, 0) => "no closed quark loop",
                (_, 0) => "closed top loop only",
                (0, _) => "closed light loop only",
                _ => "closed light and top loops",
            };
            let fam = item["integral_family"].as_str().unwrap_or("none").to_string();
            let key = format!("{cell} | {content}");
            *summary.entry(key).or_default().entry(format!("{} / {}", item["group"].as_str().unwrap_or(""), fam)).or_default() += 1;
            rows.push(json!({"cell": cell, "name": item["name"], "id": id, "class": item["family"],
                             "group": item["group"], "integral_family": fam, "status": item["status"],
                             "closed_quark_flavours": flav, "content": content}));
        }
    }
    write(std::path::Path::new(out), &json!({"summary": summary, "graphs": rows}))
}
