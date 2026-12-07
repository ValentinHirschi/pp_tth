use super::*;
pub fn profile(oracle: &mut Oracle, primes: &[u64], provenance: Value) -> Result<Profile, String> {
    let mut previous = Vec::new();
    let mut runs = Vec::new();
    for (run, &p) in primes.iter().enumerate() {
        let field = Zp64::new(p);
        let z = probe_points(0xcd1bcc13 + run as u64, p, 1)[0];
        let es = probe_points(0xac619d07 + run as u64, p, E_CAP);
        let mut counts = Counts::default();
        let mut values = Vec::new();
        let mut profile = None;
        let start = Instant::now();
        for batch in es.chunks(5) {
            let Some(mut probes) = oracle.sample(p, z, batch, &mut counts)? else {
                break;
            };
            values.append(&mut probes);
            if values.len() < 5 {
                continue;
            }
            let active = values
                .iter()
                .flat_map(|s| s.keys().copied())
                .collect::<BTreeSet<_>>();
            let mut entries = Vec::new();
            for cell in active {
                let mut curve = Interpolator::new(3);
                for (&ep, row) in es.iter().zip(&values) {
                    curve.feed(
                        &field,
                        &field.to_element(ep),
                        &field.to_element(*row.get(&cell).unwrap_or(&0)),
                    );
                }
                let Some((n, d)) = curve.rational(&field) else {
                    break;
                };
                let shape = Shape::of(&field, &n, &d);
                if !shape.zero {
                    entries.push(Entry {
                        cell,
                        num: shape.numerator,
                        den: shape.denominator,
                        low: shape.low,
                    })
                }
            }
            if entries.len()
                == values
                    .iter()
                    .flat_map(|s| s.keys())
                    .collect::<BTreeSet<_>>()
                    .len()
            {
                profile = Some(entries);
                break;
            }
        }
        runs.push(json!({
            "prime": p,
            "z": z,
            "eps_points": &es[..values.len()],
            "matrix_probes": counts,
            "wall_seconds": start.elapsed().as_secs_f64(),
            "found_profile": profile.is_some(),
        }));
        if let Some(next) = profile {
            if previous.iter().any(|old| old == &next) {
                return Ok(Profile {
                    entries: next,
                    provenance,
                    runs,
                });
            }
            previous.push(next)
        }
    }
    Err(format!(
        "dimension profile did not repeat at two independent points: {}",
        json!(runs)
    ))
}
fn coefficients(
    field: &Zp64,
    entries: &[Entry],
    active: &BTreeSet<usize>,
    eps: &[Zp],
    rows: &[Sparse],
) -> Option<Vec<Zp>> {
    if rows.iter().any(|r| r.keys().any(|k| !active.contains(k))) {
        return None;
    }
    let mut out = Vec::new();
    for e in entries {
        let ys = rows
            .iter()
            .map(|v| field.to_element(*v.get(&e.cell).unwrap_or(&0)))
            .collect::<Vec<_>>();
        let (n, d) = fit_known_shape(field, &e.shape(), eps, &ys)?;
        out.extend(n);
        out.extend_from_slice(&d[e.low + 1..]);
    }
    Some(out)
}
pub fn train(
    oracle: &mut Oracle,
    p: u64,
    index: usize,
    entries: &[Entry],
) -> Result<PrimeImage, String> {
    let start = Instant::now();
    let field = Zp64::new(p);
    let points = probe_points(0x591e4320 + index as u64, p, Z_CAP);
    let eps = probe_points(
        0xdfa03124 + index as u64,
        p,
        entries.iter().map(|e| e.shape().unknowns()).max().unwrap() + 1,
    );
    let ep = eps.iter().map(|&x| field.to_element(x)).collect::<Vec<_>>();
    let active = entries.iter().map(|e| e.cell).collect::<BTreeSet<_>>();
    let mut counts = Counts::default();
    let mut curves = vec![Interpolator::new(3); entries.iter().map(Entry::slots).sum()];
    let mut n = 0;
    for z in points {
        let Some(rows) = oracle.sample(p, z, &eps, &mut counts)? else {
            counts.discarded_z += 1;
            continue;
        };
        let Some(y) = coefficients(&field, entries, &active, &ep, &rows) else {
            counts.discarded_z += 1;
            continue;
        };
        n += 1;
        let x = field.to_element(z);
        for (c, v) in curves.iter_mut().zip(y) {
            c.feed(&field, &x, &v);
        }
        if curves.iter().all(Interpolator::done) {
            let fns = curves
                .into_iter()
                .map(|c| {
                    let (a, b) = c.rational(&field).ok_or("unusable z interpolation")?;
                    let raw =
                        |a: Vec<Zp>| a.iter().map(|v| field.from_element(v)).collect::<Vec<_>>();
                    Ok((raw(a), raw(b)))
                })
                .collect::<Result<_, String>>()?;
            return Ok(PrimeImage {
                prime: p,
                functions: fns,
                counts,
                z_used: n,
                elapsed: start.elapsed().as_secs_f64(),
            });
        }
    }
    Err(format!(
        "z interpolation exceeded {Z_CAP} points at p={p}; accepted {n}; converged {}/{}; {}",
        curves.iter().filter(|x| x.done()).count(),
        curves.len(),
        json!(counts)
    ))
}
