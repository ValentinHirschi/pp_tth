use super::*;
use symbolica::domains::Field;
#[derive(Serialize, Deserialize)]
struct Coefficient {
    column: usize,
    epsilon_numerator: Vec<usize>,
    epsilon_denominator: Vec<usize>,
}
#[derive(Serialize, Deserialize)]
struct ZFunction {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Serialize, Deserialize)]
struct Matrix {
    schema: String,
    variables: [String; 2],
    dimension: String,
    coordinates: Value,
    origin: Value,
    direction: Value,
    higgs_mass_squared: Value,
    master_basis: Value,
    rows: Vec<Vec<Coefficient>>,
    z_functions: Vec<ZFunction>,
}
fn rational(s: &str) -> Result<Rational, String> {
    s.parse::<rug::Rational>()
        .map(Rational::from)
        .map_err(|e| e.to_string())
}
fn values<F: Field>(
    m: &Matrix,
    field: &F,
    z_values: &[F::Element],
    e: &F::Element,
) -> Result<BTreeMap<usize, F::Element>, String> {
    let mut a = BTreeMap::new();
    for (row, cs) in m.rows.iter().enumerate() {
        for c in cs {
            let at = |ids: &[usize]| {
                ids.iter().rev().fold(field.zero(), |s, &id| {
                    field.add(&field.mul(&s, e), &z_values[id])
                })
            };
            let den = at(&c.epsilon_denominator);
            if field.is_zero(&den) {
                return Err("pole in reconstructed epsilon function".into());
            }
            let y = field.div(&at(&c.epsilon_numerator), &den);
            if !field.is_zero(&y) {
                a.insert(row * N + c.column, y);
            }
        }
    }
    Ok(a)
}
fn build(meta: &Value, entries: &[Entry], functions: &[RationalFunction]) -> Matrix {
    let mut library = Vec::new();
    let mut table = HashMap::new();
    let mut intern = |v: &RationalFunction| {
        *table.entry(v.clone()).or_insert_with(|| {
            let id = library.len();
            library.push(ZFunction {
                numerator: v.numerator.iter().map(ToString::to_string).collect(),
                denominator: v.denominator.iter().map(ToString::to_string).collect(),
            });
            id
        })
    };
    let zero = intern(&RationalFunction::zero());
    let one = intern(&RationalFunction::constant(Rational::one()));
    let mut rows: Vec<Vec<Coefficient>> = (0..N).map(|_| Vec::new()).collect();
    let mut start = 0;
    for e in entries {
        let pieces = &functions[start..start + e.slots()];
        start += e.slots();
        let n = pieces[..=e.num].iter().map(&mut intern).collect();
        let mut d = vec![zero; e.low];
        d.push(one);
        d.extend(pieces[e.num + 1..].iter().map(&mut intern));
        rows[e.cell / N].push(Coefficient {
            column: e.cell % N,
            epsilon_numerator: n,
            epsilon_denominator: d,
        });
    }
    Matrix {
        schema: "pp-tth-directional-rational-matrix-v1".into(),
        variables: ["z".into(), "epsilon".into()],
        dimension: "D=4-2*epsilon".into(),
        coordinates: meta["coordinates"].clone(),
        origin: meta["anchor"].clone(),
        direction: meta["velocity"].clone(),
        higgs_mass_squared: meta["h"].clone(),
        master_basis: meta["basis"].clone(),
        rows,
        z_functions: library,
    }
}
fn analytic(
    oracle: &Oracle,
    z: &Rational,
    e: &Rational,
    a: &BTreeMap<usize, Rational>,
) -> Result<usize, String> {
    let read = |v: &Value| rational(v.as_str().ok_or("missing rational")?);
    let v: Vec<_> = oracle.meta["velocity"]
        .as_array()
        .unwrap()
        .iter()
        .map(read)
        .collect::<Result<_, _>>()?;
    let mut x = vec![Rational::one(), read(&oracle.meta["h"])?];
    for (i, dx) in v.iter().enumerate() {
        x.push(Rational::from(oracle.meta["anchor"][i].as_i64().unwrap()) + z * dx)
    }
    let mut checked = 0;
    for (row, key) in oracle.meta["basis"].as_array().unwrap().iter().enumerate() {
        let masses = key["masses"].as_array().unwrap();
        let expected = if masses.len() == 1 {
            Rational::zero()
        } else if masses.len() == 2 && masses.iter().all(|m| m == "zero") {
            let interval = key["intervals"][0]
                .as_array()
                .unwrap()
                .iter()
                .map(|w| Rational::from(w.as_i64().unwrap()))
                .collect::<Vec<_>>();
            let q2 = interval
                .iter()
                .zip(&x)
                .fold(Rational::zero(), |s, (w, t)| s + w * t);
            let dq = interval[2..]
                .iter()
                .zip(&v)
                .fold(Rational::zero(), |s, (w, t)| s + w * t);
            -(e * &dq) / q2
        } else {
            continue;
        };
        for col in 0..N {
            let y = a
                .get(&(row * N + col))
                .cloned()
                .unwrap_or_else(Rational::zero);
            if (col != row && !y.is_zero()) || (col == row && y != expected) {
                return Err(format!(
                    "independent massless-bubble/tadpole derivative mismatch at {row},{col}"
                ));
            }
        }
        checked += 1;
    }
    Ok(checked)
}
pub fn finish(
    oracle: &mut Oracle,
    out: &Path,
    profile: &Profile,
    functions: &[RationalFunction],
    training: &[Value],
    primes: &[u64],
) -> Result<(), String> {
    let target = out.join("gg-directional-de.json");
    let m = build(&oracle.meta, &profile.entries, functions);
    let temporary = out.join(".gg-directional-verification.json");
    write(&temporary, &m)?;
    let m: Matrix = read(&temporary)?;
    let fns = m
        .z_functions
        .iter()
        .map(|v| {
            Ok(RationalFunction {
                numerator: v
                    .numerator
                    .iter()
                    .map(|x| rational(x))
                    .collect::<Result<_, _>>()?,
                denominator: v
                    .denominator
                    .iter()
                    .map(|x| rational(x))
                    .collect::<Result<_, _>>()?,
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let mut hold = Vec::new();
    for (i, &p) in primes.iter().enumerate() {
        let validation_start = Instant::now();
        let f = Zp64::new(p);
        let mut counts = Counts::default();
        let mut used = Vec::new();
        for (z, ep) in probe_points(0x18a21 + i as u64, p, 12)
            .into_iter()
            .zip(probe_points(0x473bc + i as u64, p, 12))
        {
            let Some(result) = oracle.sample(p, z, &[ep], &mut counts)? else {
                continue;
            };
            let x = f.to_element(z);
            let Some(z_values) = fns
                .iter()
                .map(|s| s.evaluate(&f, &x))
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let a = values(&m, &f, &z_values, &f.to_element(ep))?;
            let raw: Sparse = a
                .into_iter()
                .map(|(k, n)| (k, f.from_element(&n)))
                .collect();
            if raw != result[0] {
                return Err(format!("held-out mismatch p={p},z={z},eps={ep}"));
            }
            used.push([z, ep]);
            if used.len() == 4 {
                break;
            }
        }
        if used.len() != 4 {
            return Err("insufficient fresh verification points".into());
        }
        hold.push(json!({
            "prime": p,
            "z_epsilon": used,
            "matrix_probes": counts,
            "entries_per_point": N*N,
            "validation_wall_seconds": validation_start.elapsed().as_secs_f64(),
        }));
    }
    let mut exact = Vec::new();
    for (z, eps) in [("0", "3/11"), ("2/17", "-2/13"), ("-3/29", "7/19")] {
        let s = Instant::now();
        let x = rational(z)?;
        let e = rational(eps)?;
        let z_values = fns
            .iter()
            .map(|f| f.evaluate_rational(&x))
            .collect::<Option<Vec<_>>>()
            .ok_or("pole at exact control point")?;
        let a = values(&m, &symbolica::domains::rational::Q, &z_values, &e)?;
        let native = oracle.call(json!({"op":"exact","z":z,"eps":eps}))?;
        let rows: Vec<(usize, String)> =
            serde_json::from_value(native["values"].clone()).map_err(|e| e.to_string())?;
        let expected: BTreeMap<_, _> = rows
            .into_iter()
            .map(|(k, v)| Ok((k, rational(&v)?)))
            .collect::<Result<_, String>>()?;
        if expected != a {
            return Err(format!("exact rational bank mismatch at {z},{eps}"));
        }
        let n = analytic(oracle, &x, &e, &a)?;
        exact.push(json!({
            "z": z,
            "epsilon": eps,
            "matrix_entries": N*N,
            "independent_analytic_massless_bubble_and_tadpole_rows": n,
            "exact_bank_seconds": native["seconds"],
            "total_seconds": s.elapsed().as_secs_f64(),
        }));
    }
    let mut e_degrees = BTreeMap::<String, usize>::new();
    for q in &profile.entries {
        *e_degrees.entry(format!("{}/{}", q.num, q.den)).or_default() += 1
    }
    let mut z_degrees = BTreeMap::<String, usize>::new();
    for f in &fns {
        let (n, d) = f.degrees();
        *z_degrees.entry(format!("{n}/{d}")).or_default() += 1
    }
    let denoms = fns.iter().map(|f| &f.denominator).collect::<BTreeSet<_>>();
    let stages = |v: &[Value]| {
        v.iter()
            .map(|a| a["matrix_probes"]["attempted"].as_u64().unwrap())
            .sum::<u64>()
    };
    let probes = stages(&profile.runs) + stages(training) + stages(&hold);
    let mut sectors = BTreeMap::new();
    for (row, k) in m.master_basis.as_array().unwrap().iter().enumerate() {
        let power = k["masses"].as_array().unwrap().len();
        let entry = sectors.entry(power).or_insert((0, 0));
        entry.0 += 1;
        entry.1 += m.rows[row].len();
    }
    let report = json!({
        "schema": "pp-tth-directional-reconstruction-report-v1",
        "provenance": profile.provenance,
        "method": "Two independently sampled fixed-z epsilon profiles; RustRed known-shape epsilon fits with an extra check at every z; RustRed Newton/Thiele in z and carried CRT/Wang/MQRR; actual five-axis projective Feynman-parameter IBP connection projected to the fixed 82-master basis and contracted with the direction at each oracle evaluation.",
        "masters": N,
        "matrix_entries": N*N,
        "nonzero_entries": profile.entries.len(),
        "sector_size_to_master_and_nonzero_counts": sectors,
        "epsilon_numerator_denominator_degrees": e_degrees,
        "z_coefficient_numerator_denominator_degrees": z_degrees,
        "unique_z_functions": fns.len(),
        "distinct_z_denominators": denoms.len(),
        "largest_z_denominator_degree": denoms.iter().map(|d|d.len()-1).max(),
        "profile": profile.runs,
        "training": training,
        "fresh_prime_validation": hold,
        "exact_rational_validation": exact,
        "attempted_prime_field_matrix_probes": probes,
        "independent_phase_costs": {"epsilon_profile":stages(&profile.runs),"univariate_fitting_and_lifting":stages(training),"fresh_prime_validation":stages(&hold),"exact_rational_matrices":exact.len()},
        "limits": {"epsilon_samples_per_profile":E_CAP,"z_samples_per_prime":Z_CAP,"training_primes":MAX_PRIMES},
        "artifact_blake3": hash(&temporary)?,
    });
    fs::rename(&temporary, &target).map_err(|e| e.to_string())?;
    write(&out.join("gg-directional-de-metrics.json"), &report)?;
    println!(
        "verified {}/{} explicit entries with {probes} prime-field matrix probes",
        profile.entries.len(),
        N * N
    );
    Ok(())
}
