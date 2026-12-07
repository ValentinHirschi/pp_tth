//! Lift all sector-215 lower-sector weights. Regulator denominators are discovered in three prime fields.
use super::*;
struct Entry {
    powers: Powers,
    component: usize,
    degree: usize,
    den: Vec<Q>,
    crt: Vec<Integer>,
    reference: V,
    exact: Option<Vec<Q>>,
}
fn ip(p: u64, x: &V) -> Vec<V> {
    // Lagrange coefficient matrix. Each column interpolates a unit vector of evaluated values.
    (0..x.len())
        .map(|i| {
            let mut v = vec![1];
            let mut scale = 1;
            for (j, &z) in x.iter().enumerate() {
                if i != j {
                    v = product(&v, &vec![p - z, 1], p);
                    scale = scale * (p + x[i] - z) % p;
                }
            }
            let inv = sparse::inverse(scale, p);
            for a in &mut v {
                *a = *a * inv % p;
            }
            v
        })
        .collect()
}
fn numerator_samples(
    inputs: &Inputs,
    entries: &[Entry],
    p: u64,
    offset: u64,
) -> Result<(Vec<V>, usize), String> {
    let field = inputs.field(p)?;
    let ids = field
        .lower
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, i))
        .collect::<BTreeMap<_, _>>();
    let max = entries.iter().map(|r| r.degree).max().unwrap() + 1;
    let mut x = vec![];
    let mut v = vec![];
    let mut attempted = 0;
    for i in 0..max + 16 {
        let e = (offset + 6529 * (i as u64 + 1)) % p;
        attempted += 1;
        if let Ok((_, y)) = field.solve(e, true) {
            x.push(e);
            v.push(y);
        }
        if x.len() == max + 2 {
            break;
        }
    }
    if x.len() != max + 2 {
        return Err("too many singular uncut probes".into());
    }
    let degrees = entries.iter().map(|r| r.degree).collect::<BTreeSet<_>>();
    let matrices = degrees
        .into_iter()
        .map(|d| (d, ip(p, &x[..=d].to_vec())))
        .collect::<BTreeMap<_, _>>();
    let nums = entries
        .iter()
        .map(|r| {
            let k = ids[&r.powers];
            let den = r.den.iter().map(|c| image(c, p)).collect::<V>();
            let matrix = &matrices[&r.degree];
            let mut n = vec![0; r.degree + 1];
            for (t, row) in matrix.iter().enumerate() {
                let b = val(&den, x[t], p) * v[t][k][r.component] % p;
                for (i, c) in row.iter().enumerate() {
                    n[i] = (n[i] + b * c) % p;
                }
            }
            for i in r.degree + 1..x.len() {
                let d = val(&den, x[i], p);
                if d == 0 || val(&n, x[i], p) != v[i][k][r.component] * d % p {
                    return Err(format!(
                        "uncut numerator interpolation failed for {:?} in prime {p}",
                        r.powers
                    ));
                }
            }
            Ok(n)
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok((nums, attempted))
}
pub(in super::super) fn exact(args: &[String]) -> Result<(), String> {
    if args.len() != 5 {
        return Err("usage: d0409_e12_cut exact-tails daughters.json source-plan.json proper-profiles.json max-primes exact.json".into());
    }
    let start = Instant::now();
    let inputs = Inputs::read(&args[0], &args[1])?;
    let max = args[3].parse::<usize>().map_err(|e| e.to_string())?;
    let data: Value = serde_json::from_slice(&std::fs::read(&args[2]).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let fields = data["fields"]
        .as_array()
        .ok_or("missing proper coefficient shape discovery")?;
    if fields.len() < 3 || data["event"] != json!(inputs.event) {
        return Err("proper profiles need a common event and three fields".into());
    }
    let p0 = fields[0]["prime"].as_u64().unwrap();
    let m0 = Integer::from(p0);
    let mut entries = vec![];
    for (i, t) in fields[0]["terms"].as_array().unwrap().iter().enumerate() {
        let k: Powers = serde_json::from_value(t["powers"].clone()).map_err(|e| e.to_string())?;
        for z in 0..2 {
            let c = &t["coefficient"][z];
            let d =
                serde_json::from_value::<V>(c["denominator"].clone()).map_err(|e| e.to_string())?;
            let den = d
                .iter()
                .map(|a| rr(&Integer::from(*a), &m0))
                .collect::<Option<Vec<Q>>>()
                .ok_or("a denominator needs a larger CRT bound")?;
            for f in &fields[1..] {
                let p = f["prime"].as_u64().unwrap();
                let q = &f["terms"][i];
                if q["powers"] != t["powers"]
                    || q["coefficient"][z]["denominator"]
                        != json!(den.iter().map(|v| image(v, p)).collect::<V>())
                {
                    return Err("failed exact denominator cross-prime verification".into());
                }
            }
            let degree = c["numerator"]
                .as_array()
                .ok_or("missing modular numerator")?
                .len()
                .checked_sub(1)
                .ok_or("unexpected zero component")?;
            entries.push(Entry {
                powers: k,
                component: z,
                degree,
                den,
                crt: vec![Integer::new(); degree + 1],
                reference: vec![],
                exact: None,
            });
        }
    }
    let known = next_prime(1_091_010_987);
    let (refnums, nref) = numerator_samples(&inputs, &entries, known, 20961)?;
    for (r, n) in entries.iter_mut().zip(refnums) {
        r.reference = n;
    }
    let mut m = Integer::from(1);
    let mut primes = vec![];
    let mut p = 1_000_000_007;
    let mut probes = nref;
    let mut bins = vec![];
    let mut remaining = entries.len();
    for i in 0..max {
        p = next_prime(p);
        let (values, attempted) = numerator_samples(&inputs, &entries, p, 77621 + 31 * i as u64)?;
        probes += attempted;
        let iv = sparse::inverse(u64::from(m.mod_u(p as u32)), p);
        for (r, v) in entries.iter_mut().zip(values) {
            if r.exact.is_none() {
                for (x, a) in r.crt.iter_mut().zip(v) {
                    crt(x, &m, a, p, iv);
                }
            }
        }
        m *= p;
        primes.push(p);
        p += 2;
        if (i + 1) % 24 != 0 {
            continue;
        }
        for r in entries.iter_mut().filter(|r| r.exact.is_none()) {
            let mut qs = vec![];
            for (v, &want) in r.crt.iter().zip(&r.reference) {
                let Some(q) = rr(v, &m) else { break };
                if q.denom().mod_u(known as u32) == 0 || image(&q, known) != want {
                    break;
                }
                qs.push(q);
            }
            if qs.len() == r.crt.len() {
                r.exact = Some(qs);
                remaining -= 1;
            }
        }
        bins.push((i + 1, remaining));
        eprintln!(
            "{} primes, {} complex scalar components remaining, {:.2}s",
            i + 1,
            remaining,
            start.elapsed().as_secs_f64()
        );
        if remaining == 0 {
            break;
        }
    }
    if remaining > 0 {
        return Err(format!(
            "lift budget reached: {remaining} scalar components still unlifted"
        ));
    }
    let fresh = next_prime(1_190_021_133);
    let (fresh_out, extra) = numerator_samples(&inputs, &entries, fresh, 409031)?;
    probes += extra;
    for (r, v) in entries.iter().zip(fresh_out) {
        if r.exact
            .as_ref()
            .unwrap()
            .iter()
            .map(|x| image(x, fresh))
            .ne(v)
        {
            return Err("final independently held-out prime failed".into());
        }
    }
    let mut terms = vec![];
    for pair in entries.chunks(2) {
        assert_eq!(pair[0].powers, pair[1].powers);
        let c=pair.iter().map(|r|json!({"numerator":poly::text(r.exact.as_ref().unwrap()),"denominator":poly::text(&r.den),"pole_order_at_zero":r.den.iter().position(|v|v!=&0).unwrap()})).collect::<Vec<_>>();
        terms.push(json!({"powers":pair[0].powers,"coefficient":c}));
    }
    let result = json!({"schema":"pp-tth.d0409.e12.sector215-exact-proper.v1","event":inputs.event,"variable":"epsilon","dimension":"4-2*epsilon","integral_order":"native D1,...,D8,Z1,Z2,Z3","coefficient_order":["real","imaginary"],"terms":terms,"proper_integrals":entries.len()/2,"three_field_discovery_primes":fields.iter().map(|v|&v["prime"]).collect::<Vec<_>>(),"lifting_primes":primes,"crt_bits":m.significant_bits(),"two_unused_primes":[known,fresh],"probes_beyond_discovery":probes,"progress_components_remaining":bins,"seconds":start.elapsed().as_secs_f64()});
    write(&args[4], &result)?;
    println!(
        "{} fully lifted lower integrals, {} primes, {probes} probes, {:.3}s",
        entries.len() / 2,
        primes.len(),
        start.elapsed().as_secs_f64()
    );
    Ok(())
}
