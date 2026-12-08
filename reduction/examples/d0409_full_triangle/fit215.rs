//! Campaign-local copy of d0409_e12/fit215.rs for the full light-triangle class: the sector-215
//! plan may resolve any number of supplied words instead of exactly the 90 edge-12 daughters.
//! Reconstruct the four physical coefficients of the two actual sector-215 masters over Q(epsilon).
use super::{Bank, Edge, Powers, Source, algebra, corner, mu, poly, reference, seeds, sparse};
use rug::{Integer, Rational as Q};
use serde_json::{Value, json};
use std::{
    cmp::Reverse,
    collections::{BTreeMap, BTreeSet},
    path::Path,
    time::Instant,
};
#[path = "../d0409_e12/regulator.rs"]
mod regulator;
use regulator::*;
struct Weight {
    n: Powers,
    coeff: [Vec<Q>; 3],
}
struct Inputs {
    edges: Vec<Edge>,
    event: [String; 6],
    targets: Vec<Weight>,
    masters: Vec<BTreeMap<Powers, Q>>,
    active: Vec<usize>,
    daughter: Option<u16>,
    published_rows: Vec<u16>,
    seeds: Vec<Powers>,
    sources: Vec<usize>,
}
struct Probe {
    p: u64,
    raw: Vec<(sparse::Row, Option<usize>)>,
    weights: Vec<(usize, [V; 3])>,
    m0: usize,
    nmasters: usize,
    lower: Vec<Powers>,
    lower_rows: Vec<sparse::Row>,
}
fn image(q: &Q, p: u64) -> u64 {
    let n = u64::from(q.numer().mod_u(p as u32));
    let d = u64::from(q.denom().mod_u(p as u32));
    n * sparse::inverse(d, p) % p
}
impl Inputs {
    fn read(input: &str, plan: &str) -> Result<Self, String> {
        let v: Value = serde_json::from_slice(&std::fs::read(plan).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        let src: Source =
            serde_json::from_str(include_str!("../../fixtures/two-loop-gg-d0409-source.json"))
                .map_err(|e| e.to_string())?;
        let mut edges = src
            .native_graph
            .edges
            .into_iter()
            .filter(|e| !e.external)
            .collect::<Vec<_>>();
        edges.sort_by_key(|e| e.edge);
        if let Some(sec) = v["paper_sector"].as_u64() {
            #[derive(serde::Deserialize)]
            struct F {
                numerator: Vec<String>,
                denominator: Vec<String>,
            }
            #[derive(serde::Deserialize)]
            struct Entry {
                powers: Powers,
                coefficient: [F; 2],
            }
            #[derive(serde::Deserialize)]
            struct Lower {
                event: [String; 6],
                terms: Vec<Entry>,
            }
            if v["target_count_resolved"] != v["physical_targets"]
                || v["target_count_unresolved"] != 0
            {
                return Err("unresolved lower sector plan".into());
            }
            let lower: Lower =
                serde_json::from_slice(&std::fs::read(input).map_err(|e| e.to_string())?)
                    .map_err(|e| e.to_string())?;
            let paper = [2, 3, 1, 4, 7, 8, 5];
            let active = paper
                .iter()
                .enumerate()
                .filter(|(_, k)| sec & (1 << (**k - 1)) != 0)
                .map(|(i, _)| i)
                .collect::<Vec<_>>();
            let mut targets = vec![];
            for t in lower.terms {
                if t.powers[7] > 0 {
                    return Err("positive e12 index outside the routed e12 daughter".into());
                }
                let mask = paper
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| t.powers[*i] > 0)
                    .fold(0u64, |a, (_, k)| a | 1 << (k - 1));
                if mask != sec {
                    continue;
                }
                let [re, im] = t.coefficient;
                let dre = poly::from_strings(&re.denominator)?;
                let dim = poly::from_strings(&im.denominator)?;
                let d = poly::lcm(&dre, &dim)?;
                let nr = poly::mul(&poly::from_strings(&re.numerator)?, &poly::exact(&d, &dre)?);
                let ni = poly::mul(&poly::from_strings(&im.numerator)?, &poly::exact(&d, &dim)?);
                targets.push(Weight {
                    n: t.powers,
                    coeff: [nr, ni, d],
                });
            }
            if targets.len() != v["physical_targets"].as_u64().unwrap() as usize {
                return Err("lower weight count mismatch".into());
            }
            let mut masters = vec![];
            let mut published_rows = vec![];
            for m in v["published_definitions"]
                .as_array()
                .ok_or("missing master definitions")?
            {
                let n: Powers = serde_json::from_value(m["raw_native_indices"].clone())
                    .map_err(|e| e.to_string())?;
                masters.push(BTreeMap::from([(n, Q::from(1))]));
                published_rows.push(m["published_T1_row"].as_u64().unwrap() as u16);
            }
            let rows: Vec<(Powers, usize)> =
                serde_json::from_value(v["selected_ordinary_seed_and_operator"].clone())
                    .map_err(|e| e.to_string())?;
            let nm = masters.len();
            let mut sources = (0..nm).collect::<Vec<_>>();
            sources.extend(rows.iter().enumerate().map(|(i, x)| nm + 12 * i + x.1));
            let seeds = rows.into_iter().map(|x| x.0).collect();
            return Ok(Self {
                edges,
                event: lower.event,
                targets,
                masters,
                active,
                daughter: Some(sec as u16),
                published_rows,
                seeds,
                sources,
            });
        }
        let roots: Vec<usize> =
            serde_json::from_value(v["selected_sources"].clone()).map_err(|e| e.to_string())?;
        if v["unresolved_target_count"] != 0 || v["resolved_target_count"].as_u64().is_none() {
            return Err("supply a verified sector-215 source plan".into());
        }
        let bank: Bank = serde_json::from_slice(&std::fs::read(input).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        let mut targets = vec![];
        for t in bank.terms.into_iter().filter(|t| t.paper_sector == 215) {
            targets.push(Weight {
                n: t.powers,
                coeff: [
                    poly::from_strings(&t.real_numerator)?,
                    poly::from_strings(&t.imaginary_numerator)?,
                    poly::from_strings(&t.denominator)?,
                ],
            });
        }
        // Campaign-local generalisation: the plan must resolve exactly the supplied sector-215 words.
        if v["resolved_target_count"].as_u64() != Some(targets.len() as u64) {
            return Err("sector-215 plan and weighted words differ in number".into());
        }
        let chart = bank.event.each_ref().map(|s| algebra::q(s).unwrap());
        Ok(Self {
            edges,
            event: bank.event,
            targets,
            masters: vec![BTreeMap::from([(corner(), Q::from(1))]), mu(&chart)?],
            active: super::ACTIVE.to_vec(),
            daughter: None,
            published_rows: vec![85, 86],
            seeds: seeds(
                v["dots"].as_i64().unwrap() as i16,
                v["isp_degree"].as_i64().unwrap() as i16,
            ),
            sources: roots,
        })
    }
    fn field(&self, p: u64) -> Result<Probe, String> {
        let f = reference::Mod(p);
        let mut point = [0; 7];
        for (i, s) in self.event.iter().enumerate() {
            point[i + 1] = f.rational(s)?;
        }
        let oracle = reference::Reference::new(f, point, &self.edges)?;
        let nmasters = self.masters.len();
        let on_cut = |n: Powers| self.active.iter().all(|&i| n[i] > 0);
        let mut ids = self.targets.iter().map(|w| w.n).collect::<BTreeSet<_>>();
        for def in &self.masters {
            ids.extend(def.keys().copied().filter(|n| on_cut(*n)));
        }
        let mut r = vec![];
        let mut low = self
            .masters
            .iter()
            .map(|def| {
                def.iter()
                    .filter(|(n, _)| !on_cut(**n))
                    .map(|(n, q)| (*n, image(q, p)))
                    .collect::<BTreeMap<_, _>>()
            })
            .collect::<Vec<_>>();
        for &source in self.sources.iter().filter(|i| **i >= nmasters) {
            let u = source - nmasters;
            let ord = u % 12;
            let seed = self.seeds[u / 12];
            let mut row = oracle.row(seed, ord);
            low.push(
                row.iter()
                    .filter(|(n, _)| !on_cut(**n))
                    .map(|(n, c)| (*n, *c))
                    .collect(),
            );
            row.retain(|n, _| on_cut(*n));
            let diverges = ord / 2 == ord % 2;
            if diverges {
                row.entry(seed).or_default();
            }
            ids.extend(row.keys().copied());
            r.push((row, diverges.then_some(seed)));
        }
        let mut cols = ids.into_iter().collect::<Vec<_>>();
        cols.sort_by_key(|&n| {
            let d: i16 = self.active.iter().map(|&i| n[i] - 1).sum();
            let g: i16 = (0..n.len())
                .filter(|i| !self.active.contains(i))
                .map(|i| -n[i])
                .sum();
            Reverse((d, g, n))
        });
        let ids = cols
            .iter()
            .enumerate()
            .map(|(i, &n)| (n, i))
            .collect::<BTreeMap<_, _>>();
        let m0 = cols.len();
        let mut raw = vec![];
        for (j, def) in self.masters.iter().enumerate() {
            let mut bound = def
                .iter()
                .filter(|(n, _)| on_cut(**n))
                .map(|(n, c)| (ids[n], image(c, p)))
                .collect::<sparse::Row>();
            bound.sort_unstable_by_key(|x| x.0);
            bound.push((m0 + j, p - 1));
            raw.push((bound, None));
        }
        for (row, div) in r {
            let mut v = row
                .into_iter()
                .map(|(n, c)| (ids[&n], c))
                .collect::<sparse::Row>();
            v.sort_unstable_by_key(|x| x.0);
            let offset = div.map(|n| v.binary_search_by_key(&ids[&n], |x| x.0).unwrap());
            raw.push((v, offset));
        }
        let weights = self
            .targets
            .iter()
            .map(|w| {
                (
                    ids[&w.n],
                    w.coeff
                        .each_ref()
                        .map(|v| v.iter().map(|c| image(c, p)).collect()),
                )
            })
            .collect();
        let lower = low
            .iter()
            .flat_map(|r| r.keys().copied())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let li = lower
            .iter()
            .enumerate()
            .map(|(j, &n)| (n, j))
            .collect::<BTreeMap<_, _>>();
        let lower_rows = low
            .into_iter()
            .map(|r| r.into_iter().map(|(n, c)| (li[&n], c)).collect())
            .collect();
        Ok(Probe {
            p,
            raw,
            weights,
            m0,
            nmasters,
            lower,
            lower_rows,
        })
    }
}
impl Probe {
    fn solve(&self, e: u64, with_lower: bool) -> Result<([u64; 4], Vec<[u64; 2]>), String> {
        let p = self.p;
        let d = (p + 4 - 2 * e % p) % p;
        let mut elim = sparse::Echelon::new(self.m0 + self.nmasters, p);
        for (j, (v, at)) in self.raw.iter().enumerate() {
            if let Some(i) = at {
                let mut r = v.clone();
                r[*i].1 = (r[*i].1 + d) % p;
                elim.insert(j, &r);
            } else {
                elim.insert(j, v);
            }
        }
        if elim.rank != self.raw.len() {
            return Err("specialized row plan lost rank".into());
        }
        let mut w = [vec![], vec![]];
        for (j, c) in &self.weights {
            let den = val(&c[2], e, p);
            if den == 0 {
                return Err("pole in input weights".into());
            }
            let q = sparse::inverse(den, p);
            for k in 0..2 {
                w[k].push((*j, val(&c[k], e, p) * q % p));
            }
        }
        let mut out = [0; 4];
        let mut tail = if with_lower {
            vec![[0; 2]; self.lower.len()]
        } else {
            vec![]
        };
        for (i, z) in w.iter().enumerate() {
            let (normal, trace) = elim.normal_trace(z);
            if with_lower {
                for (sid, alpha) in elim.certificate(&trace) {
                    for &(j, b) in &self.lower_rows[sid] {
                        tail[j][i] = (tail[j][i] + (p - alpha) * b) % p;
                    }
                }
            }
            for (k, a) in normal {
                if k < self.m0 {
                    return Err("input outside the two canonical directions".into());
                }
                out[2 * (k - self.m0) + i] = a;
            }
        }
        Ok((out, tail))
    }
    fn at(&self, e: u64) -> Result<[u64; 4], String> {
        Ok(self.solve(e, false)?.0)
    }
}
fn evalrat(r: &QQ, p: u64, x: u64) -> Option<u64> {
    let n = r.0.iter().map(|c| image(c, p)).collect();
    let d = r.1.iter().map(|c| image(c, p)).collect();
    let den = val(&d, x, p);
    (den != 0).then(|| val(&n, x, p) * sparse::inverse(den, p) % p)
}
fn write(path: &str, v: &Value) -> Result<(), String> {
    let mut s = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    s.push(b'\n');
    std::fs::write(Path::new(path), s).map_err(|e| e.to_string())
}
fn test_points(oracle: &Probe, n: usize, offset: u64) -> Result<(V, Vec<[u64; 4]>, usize), String> {
    let mut x = vec![];
    let mut y = vec![];
    let mut failed = 0;
    for j in 0..n + 16 {
        let e = (offset + ((j as u64 + 1) * 7919)) % oracle.p;
        match oracle.at(e) {
            Ok(a) => {
                x.push(e);
                y.push(a)
            }
            Err(_) => failed += 1,
        };
        if x.len() == n {
            return Ok((x, y, failed));
        }
    }
    Err("too many singular training samples".into())
}
pub(super) fn main(args: &[String]) -> Result<(), String> {
    if args.len() != 4 {
        return Err(
            "usage: d0409_e12_cut fit daughters.json source-plan.json max-primes output.json"
                .into(),
        );
    }
    let start = Instant::now();
    let inputs = Inputs::read(&args[0], &args[1])?;
    let max = args[2].parse::<usize>().map_err(|e| e.to_string())?;
    let out = &args[3];
    let mut bounds = 33;
    let mut p = 1_000_000_007;
    let mut m = Integer::from(1);
    let mut lifted: Vec<(Vec<Integer>, Vec<Integer>)> = vec![];
    let mut primes = vec![];
    let mut attempts = 0;
    let mut singular = 0;
    let mut training = 0;
    let mut controls = 0;
    let mut first_shape = None;
    for idx in 0..max {
        p = next_prime(p);
        let oracle = inputs.field(p)?;
        let mut trial;
        loop {
            let (x, y, bad) = test_points(&oracle, bounds + 3, 37 + idx as u64 * 167)?;
            attempts += x.len() + bad;
            singular += bad;
            let train = x[..bounds].to_vec();
            trial = vec![];
            for j in 0..4 {
                let yy = y[..bounds].iter().map(|v| v[j]).collect();
                trial.push(fit(&train, &yy, p)?);
            }
            let valid = (bounds..bounds + 3).all(|i| {
                (0..4).all(|j| {
                    let (n, d) = &trial[j];
                    let den = val(d, x[i], p);
                    den != 0 && val(n, x[i], p) == y[i][j] * den % p
                })
            });
            if valid {
                training += bounds;
                controls += 3;
                break;
            }
            if idx > 0 || bounds >= 97 {
                return Err(format!(
                    "failed rational-degree control prime {p} (bound {bounds})"
                ));
            }
            bounds += 16;
        }
        let shape = trial
            .iter()
            .map(|(n, d)| (n.len(), d.len()))
            .collect::<Vec<_>>();
        if let Some(s) = &first_shape {
            if s != &shape {
                return Err(format!("degrees vary over primes {shape:?} vs {s:?}"));
            }
        } else {
            first_shape = Some(shape.clone());
            let deg = shape.iter().map(|(n, d)| n.max(d)).max().unwrap();
            bounds = (2 * deg + 1).max(9);
            lifted = shape
                .iter()
                .map(|(n, d)| (vec![Integer::new(); *n], vec![Integer::new(); *d]))
                .collect();
        }
        let inv = sparse::inverse(u64::from(m.mod_u(p as u32)), p);
        for ((n, d), (mn, md)) in lifted.iter_mut().zip(&trial) {
            for (dst, &a) in n.iter_mut().zip(mn).chain(d.iter_mut().zip(md)) {
                crt(dst, &m, a, p, inv);
            }
        }
        m *= p;
        primes.push(p);
        p += 2;
        if idx < 7 || (idx + 1) % 8 != 0 {
            continue;
        }
        let rec = lifted
            .iter()
            .map(|(n, d)| Some((pol_from(n, &m)?, pol_from(d, &m)?)))
            .collect::<Option<Vec<QQ>>>();
        if let Some(rec) = rec {
            let mut fresh = vec![];
            let mut passed = true;
            let mut qs = next_prime(p + 1009);
            for k in 0..2 {
                qs = next_prime(qs);
                let field = inputs.field(qs)?;
                let (x, y, bad) = test_points(&field, 5, 702131 + 99197 * k)?;
                attempts += x.len() + bad;
                singular += bad;
                let ok = x.iter().zip(&y).all(|(&x, ys)| {
                    rec.iter()
                        .zip(ys)
                        .all(|(r, &y)| evalrat(r, qs, x) == Some(y))
                });
                fresh.push(json!({"prime":qs,"epsilon_residues":x,"outputs":y,"match":ok}));
                passed &= ok;
                qs += 2;
            }
            if passed {
                let terms=rec.into_iter().enumerate().map(|(i,(n,d))|json!({"raw_basis":if let Some(sec)=inputs.daughter{format!("{}_{}",if i<2{"undotted"}else{"rho5_dot"},sec)}else if i<2{"undotted_215".into()}else{"paper_mu11_over_D7_215".into()},"component":if i%2==0{"real"}else{"imaginary"},"numerator":poly::text(&n),"denominator":poly::text(&d),"pole_order_at_zero":d.iter().position(|v|v!=&0).unwrap()})).collect::<Vec<_>>();
                let mut report = json!({"schema":"pp-tth.d0409.e12.215.physical-coefficients.v1","complete":true,"event":inputs.event,"physical_source":"all supplied sector-215 weighted integrals (full light-triangle campaign)","terms":terms,"variable":"epsilon","d":"4-2*epsilon","raw_master_convention":"undotted=canonical T1[85]/(epsilon^4 sqrtR3); mu11/D7=canonical T1[86]/(epsilon^3 sqrtDelta5)","signed_source_closure":inputs.sources.len(),"crt_primes":primes,"crt_modulus_bits":m.significant_bits(),"num_den_lengths":shape,"training_evaluations":training,"per_prime_off_fit_verifications":controls,"attempted_evaluations":attempts,"singular_or_rank_changed_points":singular,"heldout_fresh_primes":fresh,"seconds":start.elapsed().as_secs_f64()});
                if let Some(sec) = inputs.daughter {
                    report["schema"] = json!("pp-tth.d0409.below215.master-coefficients.v1");
                    report["paper_sector"] = json!(sec);
                    report["published_rows"] = json!(inputs.published_rows);
                    report["physical_source"] = json!(format!(
                        "{} signed sector {} proper integrals from D0409",
                        inputs.targets.len(),
                        sec
                    ));
                    report["raw_master_convention"] = json!(
                        "undotted and one additional rho5=D7 propagator, with canonical normalization applied separately"
                    );
                }
                write(out, &report)?;
                println!(
                    "exact four coefficients lifted from {} primes / {} bits; {attempts} probes; {:.3}s",
                    primes.len(),
                    m.significant_bits(),
                    start.elapsed().as_secs_f64()
                );
                return Ok(());
            }
        }
        if (idx + 1) % 32 == 0 {
            eprintln!(
                "{} primes ({} CRT bits), {attempts} probes, {:.1}s",
                idx + 1,
                m.significant_bits(),
                start.elapsed().as_secs_f64()
            );
        }
    }
    write(
        out,
        &json!({"complete":false,"reason":"specified CRT prime budget reached","crt_primes":primes,"num_den_lengths":first_shape,"crt_bits":m.significant_bits(),"attempted_evaluations":attempts,"seconds":start.elapsed().as_secs_f64()}),
    )?;
    Err("specified number of primes did not yet lift all coefficients over Q".into())
}

/// Determine epsilon depth individually for every uncut proper residual, keeping field fits and tests.
pub(super) fn tails(args: &[String]) -> Result<(), String> {
    if args.len() != 3 {
        return Err(
            "usage: d0409_e12_cut tails daughters.json source-plan.json output.json".into(),
        );
    }
    let start = Instant::now();
    let input = Inputs::read(&args[0], &args[1])?;
    let mut fields = vec![];
    let mut expected = None;
    for (j, p) in [1_000_000_007, 1_000_000_009, 1_000_000_021]
        .into_iter()
        .enumerate()
    {
        let field = input.field(p)?;
        let (mut x, mut values) = (vec![], vec![]);
        let train = 33usize;
        let mut bad = 0;
        for k in 0..train + 15 {
            let e = (91283 + 953 * j as u64 + 11071 * k as u64) % p;
            if let Ok((_, v)) = field.solve(e, true) {
                x.push(e);
                values.push(v);
            } else {
                bad += 1;
            }
            if x.len() == train + 4 {
                break;
            }
        }
        if x.len() < train + 4 {
            return Err("too many singular regulator assignments".into());
        }
        let fitx = x[..train].to_vec();
        let mut terms = vec![];
        let mut profiles = BTreeMap::new();
        let mut hist = BTreeMap::new();
        for (col, &n) in field.lower.iter().enumerate() {
            let mut coefficients = Vec::new();
            let mut shape = Vec::new();
            for z in 0..2 {
                let y = values[..train].iter().map(|v| v[col][z]).collect();
                let (num, den) = fit(&fitx, &y, p)?;
                let pole = den.iter().position(|v| *v != 0).unwrap();
                for t in train..x.len() {
                    let d = val(&den, x[t], p);
                    if d == 0 || val(&num, x[t], p) != values[t][col][z] * d % p {
                        return Err(format!("proper residual held-out mismatch: {n:?}"));
                    }
                }
                shape.push((num.len(), den.len(), pole));
                coefficients
                    .push(json!({"numerator":num,"denominator":den,"pole_order_at_zero":pole}));
            }
            if shape.iter().all(|s| s.0 == 0) {
                continue;
            }
            let max = shape.iter().filter(|s| s.0 > 0).map(|s| s.2).max().unwrap();
            *hist.entry(max).or_insert(0usize) += 1;
            profiles.insert(n, shape);
            terms.push(json!({"powers":n,"needed_epsilon_power_for_finite":max,"coefficient":coefficients}));
        }
        if let Some(a) = &expected {
            if a != &profiles {
                return Err(
                    "lower-sector regulator degree profiles differ across independent primes"
                        .into(),
                );
            }
        } else {
            expected = Some(profiles);
        }
        fields.push(json!({"prime":p,"training_regulators":fitx,"heldout_regulators":x[train..],"rejected":bad,"nonzero_columns":terms.len(),"required_depth_histogram":hist,"terms":terms}));
    }
    let mut report = json!({"schema":"pp-tth.d0409.e12.sector215-proper-profiles.v1","event":input.event,"d":"4-2*epsilon","source":"914-source ordinary cut elimination with fully restored uncut original-row tails; both weighted components fitted independently in epsilon at three primes. Coefficient arrays are ascending integer residues. Poles at epsilon zero specify the highest needed raw integral coefficient.","fields":fields,"seconds":start.elapsed().as_secs_f64()});
    if let Some(sec) = input.daughter {
        report["schema"] = json!("pp-tth.d0409.below215.proper-profiles.v1");
        report["paper_sector"] = json!(sec);
        report["source"] = json!(
            "Restored original ordinary momentum IBP tails for the retained source seeds and operators. The complex weighted coefficients are fitted separately over three fields."
        );
    }
    println!(
        "{} proper integrals, {:?}, {:.3}s",
        report["fields"][0]["nonzero_columns"],
        report["fields"][0]["required_depth_histogram"],
        start.elapsed().as_secs_f64()
    );
    write(&args[2], &report)
}

#[path = "../d0409_e12/proper_lift.rs"]
mod proper_lift;
pub(super) use proper_lift::exact as exact_tails;

#[path = "../d0409_e12/sunset.rs"]
mod sunset;
pub(super) use sunset::run as sunset209;
