//! Recover shared monic regulator denominators even when their coefficients depend on the physical event.
use super::*;
type Residues = BTreeMap<V, V>;
struct Profile {
    powers: Powers,
    component: usize,
    fields: Vec<V>,
    crt: Vec<Integer>,
}
fn extract_profiles(
    inputs: &Inputs,
    profiles: &BTreeMap<V, Profile>,
    prime: u64,
    offset: u64,
) -> Result<(Residues, usize), String> {
    let field = inputs.field(prime)?;
    let col = field
        .lower
        .iter()
        .enumerate()
        .map(|(i, &n)| (n, i))
        .collect::<BTreeMap<_, _>>();
    let train = 41;
    let mut xs = Vec::new();
    let mut values = Vec::new();
    let mut attempted = 0;
    for i in 0..train + 20 {
        let e = (offset + 6361 * (1 + i as u64)) % prime;
        attempted += 1;
        if let Ok((_, zs)) = field.solve(e, true) {
            xs.push(e);
            values.push(zs);
        }
        if xs.len() == train + 3 {
            break;
        }
    }
    if xs.len() != train + 3 {
        return Err(format!("too many singular denominator probes at {prime}"));
    }
    let mut out = BTreeMap::new();
    let fitx = xs[..train].to_vec();
    for (key, r) in profiles {
        let j = col[&r.powers];
        let y = values[..train]
            .iter()
            .map(|z| z[j][r.component])
            .collect::<V>();
        let (n, d) = fit(&fitx, &y, prime)?;
        if d.len() != key.len() {
            return Err(format!(
                "bad denominator degree at {prime} for {:?} component {}",
                r.powers, r.component
            ));
        }
        for i in train..xs.len() {
            let q = val(&d, xs[i], prime);
            if q == 0 || val(&n, xs[i], prime) != q * values[i][j][r.component] % prime {
                return Err("denominator profile failed independent regulator check".into());
            }
        }
        out.insert(key.clone(), d);
    }
    Ok((out, attempted))
}
fn matches(q: &[Q], p: u64, d: &V) -> bool {
    q.len() == d.len()
        && q.iter()
            .zip(d)
            .all(|(a, &b)| a.denom().mod_u(p as u32) != 0 && image(a, p) == b)
}
pub(super) fn recover(
    inputs: &Inputs,
    fields: &[Value],
    budget: usize,
) -> Result<(BTreeMap<V, Vec<Q>>, usize, Value), String> {
    let primes = fields
        .iter()
        .map(|r| r["prime"].as_u64().unwrap())
        .collect::<Vec<_>>();
    let mut profiles: BTreeMap<V, Profile> = BTreeMap::new();
    for (i, t) in fields[0]["terms"].as_array().unwrap().iter().enumerate() {
        let powers: Powers =
            serde_json::from_value(t["powers"].clone()).map_err(|e| e.to_string())?;
        for z in 0..2 {
            let ds = fields
                .iter()
                .map(|f| {
                    let row = &f["terms"][i];
                    if row["powers"] != t["powers"] {
                        return Err("inconsistent column order across discovery primes".to_owned());
                    }
                    serde_json::from_value::<V>(row["coefficient"][z]["denominator"].clone())
                        .map_err(|e| e.to_string())
                })
                .collect::<Result<Vec<_>, _>>()?;
            let key = ds[0].clone();
            if ds
                .iter()
                .any(|d| d.len() != key.len() || d.last() != Some(&1))
            {
                return Err("inconsistent or nonmonic denominator degree".into());
            }
            if let Some(other) = profiles.get(&key) {
                if other.fields != ds {
                    return Err("collision among denominator profiles at first prime".into());
                }
            } else {
                profiles.insert(
                    key.clone(),
                    Profile {
                        powers,
                        component: z,
                        fields: ds,
                        crt: vec![Integer::new(); key.len()],
                    },
                );
            }
        }
    }
    let distinct = profiles.len();
    let mut result = BTreeMap::new();
    profiles.retain(|key, r| {
        let m = Integer::from(primes[0]);
        let Some(q) = key
            .iter()
            .map(|&c| rr(&Integer::from(c), &m))
            .collect::<Option<Vec<_>>>()
        else {
            return true;
        };
        if primes
            .iter()
            .zip(&r.fields)
            .all(|(&p, d)| matches(&q, p, d))
        {
            result.insert(key.clone(), q);
            false
        } else {
            true
        }
    });
    let hard = profiles.len();
    if hard == 0 {
        return Ok((
            result,
            0,
            json!({"profiles":distinct,"required_extra_lifting":0}),
        ));
    }
    let held = next_prime(1_235_283_761);
    let (reference, mut attempted) = extract_profiles(inputs, &profiles, held, 756121)?;
    let mut modulus = Integer::from(1);
    for (i, &p) in primes.iter().enumerate() {
        let iv = sparse::inverse(u64::from(modulus.mod_u(p as u32)), p);
        for r in profiles.values_mut() {
            for (x, &c) in r.crt.iter_mut().zip(&r.fields[i]) {
                crt(x, &modulus, c, p, iv);
            }
        }
        modulus *= p;
    }
    let mut extra = Vec::new();
    let mut p = next_prime(1_100_010_551);
    loop {
        profiles.retain(|key, r| {
            let Some(q) = pol_from(&r.crt, &modulus) else {
                return true;
            };
            if matches(&q, held, &reference[key]) {
                result.insert(key.clone(), q);
                false
            } else {
                true
            }
        });
        if profiles.is_empty() {
            break;
        }
        if extra.len() >= budget {
            return Err(format!(
                "denominator lifting reached {budget} additional primes, {} profiles pending",
                profiles.len()
            ));
        }
        let (values, n) =
            extract_profiles(inputs, &profiles, p, 19031 + 79 * (extra.len() as u64))?;
        attempted += n;
        let iv = sparse::inverse(u64::from(modulus.mod_u(p as u32)), p);
        for (key, r) in &mut profiles {
            for (x, &c) in r.crt.iter_mut().zip(&values[key]) {
                crt(x, &modulus, c, p, iv);
            }
        }
        modulus *= p;
        extra.push(p);
        p = next_prime(p + 2);
    }
    let stats = json!({"profiles":distinct,"required_extra_lifting":hard,"additional_CRT_primes":extra,"heldout_prime":held,"CRT_bits":modulus.significant_bits(),"training_and_heldout_regulators_per_field":[41,3],"additional_regulator_attempts":attempted});
    Ok((result, attempted, stats))
}
