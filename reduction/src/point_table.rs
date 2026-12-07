//! Reconstruct signed IBP target rows as rational functions of epsilon at one fixed physical point.
use crate::ibp::Laporta;
use crate::routed::{Coordinate, ROUTED_VARS, RoutedFamily};
use rustred::algebra::reconstruct::{
    Interpolator, Lift, RationalFunction, Zp, fit_known_shape, probe_points, reconstruction_primes,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::prelude::Rational;

#[derive(Clone, Debug, Deserialize)]
pub struct PointInput {
    pub id: Option<String>,
    pub chart: Option<Vec<String>>,
    pub coordinates: Vec<Value>,
}
#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct FamilyDemand {
    pub family: RoutedFamily,
    pub coordinates: [Coordinate; 5],
    #[serde(alias = "target_powers")]
    pub targets: Vec<[i16; 5]>,
}
#[derive(Clone, Debug, Deserialize)]
pub struct Demand {
    pub channel: String,
    pub point: PointInput,
    pub families: Vec<FamilyDemand>,
}
#[derive(Clone, Debug)]
pub struct Point {
    pub id: Option<String>,
    pub coordinates: Vec<Rational>,
    pub hash: String,
}

impl Point {
    pub fn new(input: &PointInput) -> Result<Self, String> {
        if input
            .chart
            .as_ref()
            .is_some_and(|chart| chart.as_slice() != &ROUTED_VARS[1..])
            || input.coordinates.len() != 6
        {
            return Err("expected chart h,s,t13,t14,t23,t24".into());
        }
        let coords = input
            .coordinates
            .iter()
            .map(|v| {
                let r = match v {
                    Value::String(n) => n
                        .parse::<rug::Rational>()
                        .map_err(|_| format!("invalid rational coordinate {n}"))?,
                    Value::Number(n) if n.is_i64() => rug::Rational::from(n.as_i64().unwrap()),
                    Value::Number(n) if n.is_u64() => rug::Rational::from(n.as_u64().unwrap()),
                    Value::Number(n) => n
                        .as_f64()
                        .and_then(rug::Rational::from_f64)
                        .ok_or("invalid binary64 point")?,
                    _ => return Err("expected a rational string or binary64 number".into()),
                };
                Ok(Rational::from(r))
            })
            .collect::<Result<Vec<_>, String>>()?;
        let mut digest = blake3::Hasher::new();
        digest.update(b"pp-tth-point-v1\n");
        for c in &coords {
            digest.update(c.to_string().as_bytes());
            digest.update(b"\n");
        }
        Ok(Self {
            id: input.id.clone(),
            coordinates: coords,
            hash: digest.finalize().to_hex().to_string(),
        })
    }
    pub fn document(&self) -> Value {
        json!({"id":self.id,"chart":&ROUTED_VARS[1..],"coordinates":self.coordinates.iter().map(ToString::to_string).collect::<Vec<_>>(),"hash":self.hash})
    }
}

fn dimension(eps: u64, p: u64) -> u64 {
    ((4u128 + 2 * u128::from(p) - 2 * u128::from(eps)) % u128::from(p)) as u64
}

fn progress(message: &str) {
    if std::env::var_os("PP_TTH_POINT_PROGRESS").is_some() {
        eprintln!("{message}");
    }
}

fn dense(l: &Laporta<5>, prime: u64, x: u64, reference: bool) -> Result<Vec<u64>, String> {
    Ok(l.residue_table(prime, &[dimension(x, prime)], reference)?
        .values
        .into_iter()
        .flatten()
        .collect())
}

fn exact_term(master: usize, f: &RationalFunction) -> Value {
    json!({"master":master,"numerator":f.numerator.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator":f.denominator.iter().map(ToString::to_string).collect::<Vec<_>>()})
}

/// After degree discovery, share a single set of dimension probes among all open entries.
fn fit_images(
    laporta: &Laporta<5>,
    p: u64,
    round: usize,
    kept: &[usize],
    open: &[usize],
    lifts: &[Lift],
    failures: &mut BTreeMap<String, usize>,
) -> (Vec<Option<(Vec<Zp>, Vec<Zp>)>>, Vec<u64>, usize) {
    let field = Zp64::new(p);
    let mut curves = vec![Interpolator::new(3); open.len()];
    let mut images = vec![None; open.len()];
    let mut ys = vec![Vec::new(); open.len()];
    let mut xs = Vec::new();
    let mut raw_xs = Vec::new();
    let mut rejected = 0;
    let seed = 0x5a1c78e14b3d ^ (round as u64).wrapping_mul(0x9e3779b97f4a7c15);
    for x in probe_points(seed, p, 96) {
        let table = match dense(laporta, p, x, false) {
            Ok(table) => table,
            Err(message) => {
                *failures.entry(message).or_default() += 1;
                rejected += 1;
                if rejected >= 12 && xs.is_empty() {
                    break;
                }
                continue;
            }
        };
        let t = field.to_element(x);
        raw_xs.push(x);
        xs.push(t);
        for (j, &g) in open.iter().enumerate() {
            if images[j].is_some() {
                continue;
            }
            let y = field.to_element(table[kept[g]]);
            ys[j].push(y);
            // An extra two independent equations confirm the known shape. If the
            // old image lost degree, keep feeding the degree-discovery interpolator.
            if round >= 2
                && let Some(shape) = lifts[g].shape()
                && xs.len() == shape.unknowns() + 2
            {
                images[j] = fit_known_shape(&field, &shape, &xs, &ys[j]);
            }
            if images[j].is_none() {
                curves[j].feed(&field, &t, &y);
                if curves[j].done() {
                    images[j] = curves[j].rational(&field);
                }
            }
        }
        if images.iter().all(Option::is_some) {
            break;
        }
    }
    (images, raw_xs, rejected)
}

/// The direct callers run on one thread, so IBP and interpolation can use the
/// same licensed Symbolica session without nested worker-pool scheduling.
fn lift_functions(
    laporta: &Laporta<5>,
    kept: &[usize],
    primes: &[u64],
    verification_prime: u64,
    checks: &[(u64, Vec<u64>)],
) -> Result<(Vec<RationalFunction>, Vec<Value>, BTreeMap<String, usize>), String> {
    let mut lifts = vec![Lift::carrying(); kept.len()];
    let mut accepted = vec![false; kept.len()];
    let mut training = Vec::new();
    let mut failures = BTreeMap::new();
    let verify = Zp64::new(verification_prime);
    for (round, &p) in primes.iter().enumerate() {
        let open: Vec<_> = (0..kept.len()).filter(|&i| !accepted[i]).collect();
        if open.is_empty() {
            break;
        }
        let at = Instant::now();
        let (images, xs, rejected) =
            fit_images(laporta, p, round, kept, &open, &lifts, &mut failures);
        let field = Zp64::new(p);
        let mut unfinished = 0;
        let mut misfits = 0;
        for (&g, image) in open.iter().zip(images) {
            let Some((n, d)) = image else {
                unfinished += 1;
                continue;
            };
            lifts[g].add(&field, &n, &d);
            if let Some(f) = lifts[g].result() {
                if checks.iter().all(|(x, tab)| {
                    f.evaluate(&verify, &verify.to_element(*x))
                        .is_some_and(|v| verify.from_element(&v) == tab[kept[g]])
                }) {
                    accepted[g] = true;
                } else {
                    misfits += 1;
                }
            }
        }
        let remaining = accepted.iter().filter(|&&is_ready| !is_ready).count();
        training.push(json!({"prime":p,"epsilons":xs,"regular":xs.len(),"singular":rejected,"open":open.len(),"accepted":open.len()-remaining,"misfits":misfits,"unfinished":unfinished,"seconds":at.elapsed().as_secs_f64()}));
        if round == 0 || (round + 1) % 8 == 0 || remaining == 0 {
            progress(&format!(
                "  prime {}: {} of {} functions left",
                round + 1,
                remaining,
                kept.len()
            ));
        }
    }
    if let Some(g) = accepted.iter().position(|v| !*v) {
        return Err(format!(
            "{} primes exhausted; first unchanged or unverified coefficient group {g} (entry {}), {} open, sample failures {failures:?}",
            primes.len(),
            kept[g],
            accepted.iter().filter(|&&a| !a).count()
        ));
    }
    let functions = lifts
        .into_iter()
        .map(|l| l.result().cloned().ok_or("missing accepted lift"))
        .collect::<Result<_, _>>()?;
    Ok((functions, training, failures))
}

/// Skip primes where the point or every candidate dimension falls on a bad minor.
fn heldout_rows(
    laporta: &Laporta<5>,
    candidates: &[u64],
    count: usize,
    seed: u64,
    reference: bool,
    rejected: &mut usize,
) -> Result<(u64, Vec<(u64, Vec<u64>)>), String> {
    let mut first_error = None;
    for &prime in candidates {
        let mut rows = Vec::new();
        for x in probe_points(seed, prime, 16) {
            match dense(laporta, prime, x, reference) {
                Ok(row) => rows.push((x, row)),
                Err(reason) => {
                    *rejected += 1;
                    first_error.get_or_insert(reason);
                }
            }
            if rows.len() == count {
                return Ok((prime, rows));
            }
        }
    }
    Err(format!(
        "no regular prime in held-out group: {first_error:?}"
    ))
}

/// Survey equivalent modular columns, interpolate representatives, then check every entry, including omitted zeroes.
pub fn export_family(
    demand: &FamilyDemand,
    point: &Point,
    max_primes: usize,
) -> Result<Value, String> {
    let started = Instant::now();
    if demand.coordinates != demand.family.coordinates()? {
        return Err("manifest ISP layout differs from native family".into());
    }
    let unique: BTreeSet<_> = demand.targets.iter().copied().collect();
    if unique.len() != demand.targets.len() || unique.is_empty() {
        return Err("target list is empty or contains duplicates".into());
    }
    if !(4..=2048).contains(&max_primes) {
        return Err("prime budget must lie in 4..=2048".into());
    }
    progress("  building point-specialized IBP rows");
    let l = demand
        .family
        .at_kinematics(&demand.targets, &point.coordinates)?;
    let masters = l.masters.clone();
    let columns = masters.len();
    let total = columns * demand.targets.len();
    let setup = l.stats.clone();
    let setup_wall = started.elapsed().as_secs_f64();
    progress(&format!(
        "  selected {} masters in {setup_wall:.3} s",
        columns
    ));
    let primes = reconstruction_primes(max_primes + 64);
    let audits = &primes[max_primes..];
    let mut probes = Vec::new();
    let mut survey = Vec::new();
    let mut rejected = 0;
    for block in audits[..16].chunks_exact(8) {
        let (prime, rows) = heldout_rows(&l, block, 3, 0x86a5, false, &mut rejected)?;
        survey
            .push(json!({"prime":prime,"epsilons":rows.iter().map(|(x,_)|x).collect::<Vec<_>>()}));
        probes.extend(rows.into_iter().map(|(_, r)| r));
    }
    let mut groups: BTreeMap<Vec<u64>, usize> = BTreeMap::new();
    let mut kept = Vec::new();
    let mut assignment = Vec::with_capacity(total);
    for i in 0..total {
        let fingerprint: Vec<_> = probes.iter().map(|v| v[i]).collect();
        if fingerprint.iter().all(|v| *v == 0) {
            assignment.push(None);
            continue;
        }
        let group = *groups.entry(fingerprint).or_insert_with(|| {
            kept.push(i);
            kept.len() - 1
        });
        assignment.push(Some(group));
    }
    let nfunc = kept.len();
    progress(&format!(
        "  {} distinct nonzero functions in {total} entries",
        nfunc
    ));
    // Validate tentative Wang/MQRR results before taking their functions out of the lift.
    let (validation_prime, check_samples) =
        heldout_rows(&l, &audits[16..24], 2, 0x0e5acf83, true, &mut rejected)?;
    let (functions, outcomes, separate_failures) = lift_functions(
        &l,
        &kept,
        &primes[..max_primes],
        validation_prime,
        &check_samples,
    )?;
    let used: Vec<_> = outcomes.iter().map(|v| &v["prime"]).collect();
    let verification = json!([{"prime":validation_prime,"epsilons":check_samples.iter().map(|(x,_)|x).collect::<Vec<_>>(),"independent_pivots":true}]);
    let max_num = functions
        .iter()
        .map(|f| f.numerator.len() - 1)
        .max()
        .unwrap_or(0);
    let max_den = functions
        .iter()
        .map(|f| f.denominator.len() - 1)
        .max()
        .unwrap_or(0);
    let fit_done = started.elapsed().as_secs_f64();
    let mut audits_out = Vec::new();
    for block in audits[24..40].chunks_exact(8) {
        let mut audit = None;
        for &p in block {
            let field = Zp64::new(p);
            let mut checked_x = Vec::new();
            let mut reselected_stats = None;
            for x in probe_points(0x71a6, p, 16) {
                let image = match dense(&l, p, x, true) {
                    Ok(v) => v,
                    Err(_) => {
                        rejected += 1;
                        continue;
                    }
                };
                let eps = field.to_element(x);
                let expected: Option<Vec<_>> = functions
                    .iter()
                    .map(|f| f.evaluate(&field, &eps).map(|v| field.from_element(&v)))
                    .collect();
                let Some(expected) = expected else {
                    rejected += 1;
                    continue;
                };
                for (index, group) in assignment.iter().enumerate() {
                    if image[index] != group.map_or(0, |g| expected[g]) {
                        return Err(format!(
                            "held-out dense table mismatch at entry {index}, p={p}, eps={x}"
                        ));
                    }
                }
                if reselected_stats.is_none() {
                    let fixed = demand.family.reselect_at_dimension(
                        &demand.targets,
                        &point.coordinates,
                        Rational::from(symbolica::prelude::Integer::from(dimension(x, p))),
                        p,
                    )?;
                    if fixed.masters != masters {
                        rejected += 1;
                        continue;
                    }
                    let fresh = fixed.residue_table(p, &[], true)?;
                    if fresh.values.into_iter().flatten().ne(image.iter().copied()) {
                        return Err(format!(
                            "fresh full-system IBP row selection disagrees at p={p}, eps={x}"
                        ));
                    }
                    reselected_stats = Some(fixed.stats);
                }
                checked_x.push(x);
                if checked_x.len() == 3 {
                    break;
                }
            }
            if checked_x.len() == 3 {
                audit = Some(
                    json!({"prime":p,"epsilons":checked_x,"epsilon_points":checked_x.len(),"entries_per_point":total,"independent_pivots":true,"full_row_reselection_at_epsilon":checked_x[0],"reselection":reselected_stats}),
                );
                break;
            }
        }
        audits_out
            .push(audit.ok_or("unable to complete full-system independent row/pivot audits")?);
    }
    let height = functions
        .iter()
        .flat_map(|f| f.numerator.iter().chain(&f.denominator))
        .map(|r| {
            r.numerator()
                .significant_bits()
                .max(r.denominator().significant_bits())
        })
        .max()
        .unwrap_or(0);
    let rows: Vec<_> = demand
        .targets
        .iter()
        .enumerate()
        .map(|(r, powers)| {
            let terms = (0..columns)
                .filter_map(|c| assignment[r * columns + c].map(|g| exact_term(c, &functions[g])))
                .collect::<Vec<_>>();
            json!({"powers":powers,"terms":terms})
        })
        .collect();
    Ok(
        json!({"family":demand.family,"coordinates":demand.coordinates,"masters":masters,"rows":rows,"evidence":{"setup":setup,"setup_wall_seconds":setup_wall,"interpolation_lifting_and_survey_seconds":fit_done-setup_wall,"total_wall_seconds":started.elapsed().as_secs_f64(),"dense_entries":total,"nonzero_entries":assignment.iter().filter(|g|g.is_some()).count(),"unique_nonzero_functions":nfunc,"max_numerator_degree":max_num,"max_denominator_degree":max_den,"prime_budget":max_primes,"max_rational_coefficient_bits":height,"survey":survey,"training_primes":used,"training":outcomes,"verification":verification,"surveys_or_audits_rejected":rejected,"sample_failures":separate_failures,"all_entries_checked":audits_out}}),
    )
}
