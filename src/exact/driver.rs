//! Multi-prime construction of the T1 scalar-request tables.
use crate::{
    contraction::{ExactBinding, ExactGraph, ExactPointData},
    exact::{
        family::{
            Chart, ChartData, GraphMap, GraphTable, accumulate, graph_table, map_graph, map_graph_in,
        },
        field::{Crt, Fp2, Fp2Ring, Ring, primes},
        graphs::{GraphEntry, t1_graphs},
        point::ExactPoint,
    },
    families::Channel,
};
use feynkit_graph::FeynmanDiagram;
use rug::Rational;
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

pub struct Job {
    pub entry: GraphEntry,
    pub channel: Channel,
    pub diagram: FeynmanDiagram,
    pub graph: ExactGraph,
    pub map: GraphMap,
}

/// Regenerate, compile and map the listed graphs.
pub fn prepare_jobs(
    cells: Option<&BTreeSet<String>>,
    names: Option<&BTreeSet<String>>,
) -> Result<Vec<Job>, String> {
    prepare_jobs_in(cells, names, None)
}

/// As `prepare_jobs`, in a forced chart (graphs that do not embed there
/// are an error).
pub fn prepare_jobs_in(
    cells: Option<&BTreeSet<String>>,
    names: Option<&BTreeSet<String>>,
    chart: Option<Chart>,
) -> Result<Vec<Job>, String> {
    t1_graphs(cells, names)?
        .into_iter()
        .map(|(entry, channel, diagram)| {
            let graph = ExactGraph::new(&diagram, channel)?;
            let map = match chart {
                None => map_graph(&graph.info)?,
                Some(c) => map_graph_in(&graph.info, c)?,
            }
            .ok_or_else(|| format!("{} {} is not a T1 subsector in this chart", entry.cell, entry.name))?;
            Ok(Job {
                entry,
                channel,
                diagram,
                graph,
                map,
            })
        })
        .collect()
}

/// Deliberate errors for negative controls.
#[derive(Clone, Debug, Default)]
pub struct Perturbation {
    /// Graph id → weight (default 1).
    pub weights: BTreeMap<String, i64>,
    /// Scale one colour-pivot density of a channel.
    pub pivot_scale: Option<(Channel, usize, Rational)>,
}

impl Perturbation {
    pub fn weight(&self, id: &str) -> i64 {
        self.weights.get(id).copied().unwrap_or(1)
    }
}

/// CPU seconds of the calling thread.
pub fn thread_cpu_seconds() -> f64 {
    proc_cpu("/proc/thread-self/stat")
}

/// CPU seconds of the process.
pub fn process_cpu_seconds() -> f64 {
    proc_cpu("/proc/self/stat")
}

fn proc_cpu(path: &str) -> f64 {
    let Ok(s) = std::fs::read_to_string(path) else {
        return f64::NAN;
    };
    let Some(rest) = s.rsplit(')').next() else {
        return f64::NAN;
    };
    let f: Vec<&str> = rest.split_whitespace().collect();
    // Fields 14, 15 (utime, stime) are 12, 13 after the command name.
    let ticks: f64 = [11, 12]
        .iter()
        .filter_map(|&i| f.get(i).and_then(|v| v.parse::<f64>().ok()))
        .sum();
    ticks / 100.
}

/// Peak resident set size of the process in MiB.
pub fn peak_rss_mib() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("VmHWM:"))
                .and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok())
        })
        .map_or(f64::NAN, |kb| kb / 1024.)
}

#[derive(Clone, Debug, Serialize)]
pub struct GraphTiming {
    pub name: String,
    pub cell: String,
    pub wall_seconds: f64,
    pub cpu_seconds: f64,
    pub sites: usize,
    pub words: usize,
    pub t1_ranks: [usize; 3],
}

/// A family table per graph cell (channel and light-flavour power) and chart.
pub type FamilyKey = (String, Chart);

pub struct PrimeRun {
    pub ring: Fp2Ring,
    pub graphs: Vec<GraphTable<Fp2>>,
    pub timings: Vec<GraphTiming>,
    pub families: BTreeMap<FamilyKey, BTreeMap<[i32; 11], [Fp2; 3]>>,
    pub wall_seconds: f64,
}

pub struct PointRings<R: Ring> {
    pub data: Vec<(Channel, ExactPointData<R>)>,
    pub charts: Vec<ChartData<R::E>>,
}

impl<R: Ring> PointRings<R> {
    pub fn new(r: &R, point: &ExactPoint, pert: &Perturbation) -> Result<Self, String> {
        let mut data = Vec::new();
        for ch in [Channel::Gg, Channel::Qqbar] {
            let mut d = ExactPointData::new(r, point, ch)?;
            if let Some((c, pivot, f)) = &pert.pivot_scale
                && *c == ch
            {
                d.scale_pivot(r, *pivot, f)?;
            }
            data.push((ch, d));
        }
        let charts = Chart::ALL
            .iter()
            .map(|&c| ChartData::new(r, c, point, &data[0].1))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self { data, charts })
    }
    pub fn data(&self, ch: Channel) -> &ExactPointData<R> {
        &self.data.iter().find(|(c, _)| *c == ch).expect("both channels").1
    }
    pub fn chart(&self, c: Chart) -> &ChartData<R::E> {
        self.charts.iter().find(|x| x.chart == c).expect("both charts")
    }
}

/// Per-graph tables of the selected jobs in one ring; each graph's samples
/// are spread over the threads.
pub fn graph_tables<R: Ring>(
    r: &R,
    jobs: &[&Job],
    rings: &PointRings<R>,
    threads: usize,
) -> Result<(Vec<GraphTable<R::E>>, Vec<GraphTiming>), String> {
    let mut tables = Vec::new();
    let mut timings = Vec::new();
    for job in jobs {
        let wall = Instant::now();
        let cpu = process_cpu_seconds();
        let bind = ExactBinding::new(&job.graph, r, rings.data(job.channel))?;
        let table = graph_table(r, &bind, &job.map, rings.chart(job.map.chart), threads)?;
        timings.push(GraphTiming {
            name: job.entry.name.clone(),
            cell: job.entry.cell.clone(),
            wall_seconds: wall.elapsed().as_secs_f64(),
            cpu_seconds: process_cpu_seconds() - cpu,
            sites: table.sites,
            words: table.words.len(),
            t1_ranks: table.ranks,
        });
        tables.push(table);
    }
    Ok((tables, timings))
}

pub fn family_tables<R: Ring>(
    r: &R,
    jobs: &[&Job],
    tables: &[GraphTable<R::E>],
    pert: &Perturbation,
) -> BTreeMap<FamilyKey, BTreeMap<[i32; 11], [R::E; 3]>> {
    let mut families: BTreeMap<FamilyKey, BTreeMap<[i32; 11], [R::E; 3]>> = BTreeMap::new();
    for (job, table) in jobs.iter().zip(tables) {
        let w = pert.weight(&job.entry.id);
        if w == 0 {
            continue;
        }
        accumulate(
            r,
            families
                .entry((job.entry.cell.clone(), job.map.chart))
                .or_default(),
            table,
            &r.int(w),
        );
    }
    for f in families.values_mut() {
        f.retain(|_, c| !c.iter().all(|x| r.is_zero(x)));
    }
    families
}

pub fn run_prime(
    jobs: &[&Job],
    point: &ExactPoint,
    p: u64,
    threads: usize,
    pert: &Perturbation,
) -> Result<PrimeRun, String> {
    let wall = Instant::now();
    let ring = Fp2Ring::new(p)?;
    let rings = PointRings::new(&ring, point, pert)?;
    let (graphs, timings) = graph_tables(&ring, jobs, &rings, threads)?;
    let families = family_tables(&ring, jobs, &graphs, pert);
    Ok(PrimeRun {
        ring,
        graphs,
        timings,
        families,
        wall_seconds: wall.elapsed().as_secs_f64(),
    })
}

/// An exact Gaussian rational per ε power.
pub type Exact3 = [(Rational, Rational); 3];

/// Rational reconstruction of a family of residue maps over several primes.
pub fn lift<K: Ord + Clone>(maps: &[(&Fp2Ring, &BTreeMap<K, [Fp2; 3]>)]) -> Option<BTreeMap<K, Exact3>> {
    let keys: BTreeSet<K> = maps.iter().flat_map(|(_, m)| m.keys().cloned()).collect();
    let mut out = BTreeMap::new();
    for k in keys {
        let mut parts: Vec<Option<Crt>> = vec![None; 6];
        for (ring, m) in maps {
            let p = ring.prime();
            for e in 0..3 {
                let (re, im) = m.get(&k).map_or((0, 0), |c| ring.residues(&c[e]));
                for (j, v) in [re, im].into_iter().enumerate() {
                    match &mut parts[2 * e + j] {
                        Some(c) => c.push(v, p),
                        slot @ None => *slot = Some(Crt::new(v, p)),
                    }
                }
            }
        }
        let q: Vec<Rational> = parts
            .iter()
            .map(|c| c.as_ref().and_then(Crt::reconstruct))
            .collect::<Option<_>>()?;
        if q.iter().all(|x| *x == 0) {
            continue;
        }
        out.insert(
            k,
            [
                (q[0].clone(), q[1].clone()),
                (q[2].clone(), q[3].clone()),
                (q[4].clone(), q[5].clone()),
            ],
        );
    }
    Some(out)
}

/// Image of an exact map in a ring.
pub fn image<R: Ring, K: Ord + Clone>(
    r: &R,
    m: &BTreeMap<K, Exact3>,
) -> Result<BTreeMap<K, [R::E; 3]>, String> {
    m.iter()
        .map(|(k, c)| {
            Ok((
                k.clone(),
                [
                    r.gauss(&c[0].0, &c[0].1)?,
                    r.gauss(&c[1].0, &c[1].1)?,
                    r.gauss(&c[2].0, &c[2].1)?,
                ],
            ))
        })
        .collect()
}

pub struct Reconstruction {
    pub primes: Vec<u64>,
    pub stability_prime: u64,
    pub verification_prime: u64,
    pub graphs: Vec<BTreeMap<[u8; 11], Exact3>>,
    pub families: BTreeMap<FamilyKey, BTreeMap<[i32; 11], Exact3>>,
    /// Timings of the first prime.
    pub timings: Vec<GraphTiming>,
    pub prime_seconds: Vec<f64>,
}

type Lifted = (
    Vec<BTreeMap<[u8; 11], Exact3>>,
    BTreeMap<FamilyKey, BTreeMap<[i32; 11], Exact3>>,
);

fn lift_all(runs: &[PrimeRun], jobs: usize) -> Option<Lifted> {
    let graphs = (0..jobs)
        .map(|g| lift(&runs.iter().map(|r| (&r.ring, &r.graphs[g].words)).collect::<Vec<_>>()))
        .collect::<Option<Vec<_>>>()?;
    let charts: BTreeSet<FamilyKey> = runs.iter().flat_map(|r| r.families.keys().cloned()).collect();
    let empty = BTreeMap::new();
    let mut families = BTreeMap::new();
    for c in charts {
        let maps: Vec<_> = runs
            .iter()
            .map(|r| (&r.ring, r.families.get(&c).unwrap_or(&empty)))
            .collect();
        families.insert(c, lift(&maps)?);
    }
    Some((graphs, families))
}

fn agrees<K: Ord + Clone>(ring: &Fp2Ring, exact: &BTreeMap<K, Exact3>, residues: &BTreeMap<K, [Fp2; 3]>) -> Result<bool, String> {
    let img = image(ring, exact)?;
    let keys: BTreeSet<&K> = img.keys().chain(residues.keys()).collect();
    let zero = [ring.zero(), ring.zero(), ring.zero()];
    Ok(keys.into_iter().all(|k| img.get(k).unwrap_or(&zero) == residues.get(k).unwrap_or(&zero)))
}

/// Add primes until the rational images built from the first n primes
/// agree with prime n+1 (stability) and with prime n+2 (fresh verification).
pub fn reconstruct(
    jobs: &[&Job],
    point: &ExactPoint,
    threads: usize,
    max_primes: usize,
    log: &mut dyn FnMut(String),
) -> Result<Reconstruction, String> {
    let pert = Perturbation::default();
    let list = primes(max_primes + 2, 0);
    let mut runs: Vec<PrimeRun> = Vec::new();
    let mut held: Vec<PrimeRun> = Vec::new();
    let mut previous: Option<Lifted> = None;
    let mut seconds = Vec::new();
    for (i, &p) in list.iter().enumerate() {
        let run = run_prime(jobs, point, p, threads, &pert)?;
        log(format!("prime {i} ({p}): {:.1}s", run.wall_seconds));
        seconds.push(run.wall_seconds);
        if let Some((graphs, families)) = &previous {
            let mut ok = true;
            for g in 0..jobs.len() {
                ok &= agrees(&run.ring, &graphs[g], &run.graphs[g].words)?;
            }
            let empty = BTreeMap::new();
            for (c, f) in families {
                ok &= agrees(&run.ring, f, run.families.get(c).unwrap_or(&empty))?;
            }
            for c in run.families.keys() {
                ok &= families.contains_key(c);
            }
            if ok && held.len() == 1 {
                let (graphs, families) = previous.take().expect("checked");
                return Ok(Reconstruction {
                    primes: runs.iter().map(|r| r.ring.prime()).collect(),
                    stability_prime: held[0].ring.prime(),
                    verification_prime: p,
                    graphs,
                    families,
                    timings: runs[0].timings.clone(),
                    prime_seconds: seconds,
                });
            }
            held.push(run);
            if ok {
                log(format!("stable over {} primes; verifying on a fresh prime", runs.len()));
                continue;
            }
            log("a new prime disagrees; adding it".into());
        } else {
            held.push(run);
        }
        runs.append(&mut held);
        previous = lift_all(&runs, jobs.len());
        if previous.is_none() {
            log(format!("{} primes: reconstruction incomplete", runs.len()));
        }
    }
    Err(format!("no stable reconstruction within {max_primes} primes"))
}

/// Inverse of `gauss_string`.
pub fn parse_gauss(s: &str) -> Result<(Rational, Rational), String> {
    let q = |t: &str| crate::exact::field::parse_rational(t);
    if let Some(body) = s.strip_suffix("*I") {
        // re+im*I or im*I; the separator is the last '+' not at the start.
        match body.char_indices().rev().find(|&(i, c)| c == '+' && i > 0) {
            Some((i, _)) => Ok((q(&body[..i])?, q(&body[i + 1..])?)),
            None => Ok((Rational::new(), q(body)?)),
        }
    } else {
        Ok((q(s)?, Rational::new()))
    }
}

/// Gaussian rational as a string.
pub fn gauss_string((re, im): &(Rational, Rational)) -> String {
    match (*re == 0, *im == 0) {
        (true, true) => "0".into(),
        (false, true) => re.to_string(),
        (true, false) => format!("{im}*I"),
        (false, false) => format!("{re}+{im}*I"),
    }
}
