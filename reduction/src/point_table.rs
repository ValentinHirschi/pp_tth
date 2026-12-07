//! Reconstruct signed IBP target rows as rational functions of epsilon at one fixed physical point.
use crate::ibp::Laporta;
use crate::routed::{Coordinate, ROUTED_VARS, RoutedFamily};
use rustred::algebra::reconstruct::{
    BlackBox, PrimeBlackBox, ProbeFailure, ProbeResult, RationalFunction, UnivariateOptions,
    probe_points, reconstruct_univariate, reconstruction_primes,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex};
use std::time::Instant;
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

#[derive(Clone)]
struct Oracle {
    session: Arc<Mutex<Laporta<5>>>,
    kept: Arc<Vec<usize>>,
    reference: bool,
    traces: Arc<Mutex<BTreeMap<String, usize>>>,
}
struct PrimeOracle {
    oracle: Oracle,
    p: u64,
}
impl BlackBox for Oracle {
    type Prime = PrimeOracle;
    fn outputs(&self) -> usize {
        self.kept.len()
    }
    fn at_prime(&self, p: u64) -> Option<Self::Prime> {
        Some(PrimeOracle {
            oracle: self.clone(),
            p,
        })
    }
}
fn dimension(eps: u64, p: u64) -> u64 {
    ((4u128 + 2 * u128::from(p) - 2 * u128::from(eps)) % u128::from(p)) as u64
}
impl PrimeBlackBox for PrimeOracle {
    fn probe(&self, xs: &[u64]) -> Vec<ProbeResult> {
        let l = self.oracle.session.lock().expect("point IBP lock");
        xs.iter()
            .map(|&x| {
                l.residue_table(self.p, &[dimension(x, self.p)], self.oracle.reference)
                    .map(|tab| {
                        let columns = tab.masters.len();
                        self.oracle
                            .kept
                            .iter()
                            .map(|&i| tab.values[i / columns][i % columns])
                            .collect()
                    })
                    .map_err(|e| {
                        *self
                            .oracle
                            .traces
                            .lock()
                            .expect("diagnostic lock")
                            .entry(e)
                            .or_default() += 1;
                        ProbeFailure("unusable pointwise reduction")
                    })
            })
            .collect()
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

/// Survey equivalent modular columns, interpolate representatives, then check every entry, including omitted zeroes.
pub fn export_family(
    demand: &FamilyDemand,
    point: &Point,
    max_primes: usize,
) -> Result<Value, String> {
    use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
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
    let l = demand
        .family
        .at_kinematics(&demand.targets, &point.coordinates)?;
    let masters = l.masters.clone();
    let columns = masters.len();
    let total = columns * demand.targets.len();
    let setup = l.stats.clone();
    let setup_wall = started.elapsed().as_secs_f64();
    let primes = reconstruction_primes(max_primes + 64);
    let audits = &primes[max_primes + 40..max_primes + 46];
    let mut probes = Vec::new();
    let mut rejected = 0;
    for &p in &audits[..2] {
        let mut count = 0;
        for x in probe_points(0x86a5, p, 20) {
            match dense(&l, p, x, false) {
                Ok(v) => {
                    probes.push(v);
                    count += 1;
                    if count == 3 {
                        break;
                    }
                }
                Err(_) => {
                    rejected += 1;
                }
            }
        }
        if count != 3 {
            return Err(format!("unable to survey three regular points in {p}"));
        }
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
    let l = Arc::new(Mutex::new(l));
    let mut outcomes = vec![];
    let mut used = vec![];
    let mut max_num = 0;
    let mut max_den = 0;
    let mut verification = vec![];
    let mut separate_failures = BTreeMap::new();
    let functions = if nfunc > 0 {
        let o = Oracle {
            session: l.clone(),
            kept: Arc::new(kept),
            reference: false,
            traces: Default::default(),
        };
        let v = Oracle {
            reference: true,
            ..o.clone()
        };
        let options = UnivariateOptions {
            max_primes,
            verify_points: 3,
            check_points: 2,
            bunch: 2,
            parallel_bunches: 1,
            carry_denominators: true,
            split_denominators: true,
            ..Default::default()
        };
        let reconstructed = reconstruct_univariate(&o, &v, &options, None).map_err(|e| {
            format!(
                "RustRed univariate reconstruction: {e:?}; sample failures {:?}",
                o.traces.lock().unwrap()
            )
        })?;
        let r = &reconstructed.report;
        for pr in &r.primes {
            used.push(pr.prime);
            outcomes.push(json!({"prime":pr.prime,"eps_samples":pr.points,"regular":pr.good_points,"singular":pr.failures,"open":pr.open,"accepted":pr.accepted,"misfits":pr.misfits,"unfinished":pr.unfinished}));
        }
        for v in &r.verifications {
            verification.push(json!({"prime":v.prime,"points":v.points,"failed_points":v.failed_points,"failed_functions":v.failed_functions}));
        }
        max_num = r.max_numerator_degree;
        max_den = r.max_denominator_degree;
        separate_failures = o.traces.lock().unwrap().clone();
        reconstructed.functions
    } else {
        vec![]
    };
    let fit_done = started.elapsed().as_secs_f64();
    let mut audits_out = Vec::new();
    for &p in &audits[2..4] {
        let field = Zp64::new(p);
        let mut count = 0;
        for x in probe_points(0x71a6, p, 24) {
            let image = match dense(&l.lock().unwrap(), p, x, true) {
                Ok(v) => v,
                Err(_) => {
                    rejected += 1;
                    continue;
                }
            };
            let eps = field.to_element(x);
            let expected: Option<Vec<u64>> = functions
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
            count += 1;
            if count == 3 {
                break;
            }
        }
        if count != 3 {
            return Err(format!(
                "unable to complete all-entry independent pivot audit at {p}"
            ));
        }
        audits_out.push(json!({"prime":p,"epsilon_points":count,"entries_per_point":total,"independent_pivots":true}));
    }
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
        json!({"family":demand.family,"coordinates":demand.coordinates,"masters":masters,"rows":rows,"evidence":{"setup":setup,"setup_wall_seconds":setup_wall,"interpolation_lifting_and_survey_seconds":fit_done-setup_wall,"total_wall_seconds":started.elapsed().as_secs_f64(),"dense_entries":total,"nonzero_entries":assignment.iter().filter(|g|g.is_some()).count(),"unique_nonzero_functions":nfunc,"max_numerator_degree":max_num,"max_denominator_degree":max_den,"prime_budget":max_primes,"training_primes":used,"training":outcomes,"verification":verification,"surveys_or_audits_rejected":rejected,"sample_failures":separate_failures,"all_entries_checked":audits_out}}),
    )
}
