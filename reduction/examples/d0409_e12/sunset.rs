//! Complete the four-line, one-scale S209 branch by keeping its nonzero S145 sunset daughter in the same ordinary IBP system.
use super::*;
use serde::Deserialize;
const TENSOR_TEST: Powers = [0, 0, 1, 0, 1, 1, 2, 0, 0, 0, 0];
const SUNSET: Powers = [0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0];
fn mask(n: &Powers) -> u16 {
    [2, 3, 1, 4, 7, 8, 5]
        .into_iter()
        .zip(n)
        .filter(|(_, c)| **c > 0)
        .fold(0, |m, (k, _)| m | 1 << (k - 1))
}
fn kept(n: &Powers) -> Result<bool, String> {
    let m = mask(n);
    if n[7] > 0 || m & !209 != 0 {
        return Err(format!(
            "unexpected positive native sector in sunset branch {n:?}"
        ));
    }
    match m {
        145 | 209 => Ok(true),
        // S81 has only the massless external difference p2 in its scalar propagators. S193 has the on-shell l pair, and S208 has a k tadpole.
        81 | 193 | 208 => Ok(false),
        _ if m.count_ones() <= 2 => Ok(false),
        _ => Err(format!("unclassified massless proper mask {m}")),
    }
}
#[derive(Deserialize)]
struct Plan {
    event: [String; 6],
    paper_sector: u16,
    selected_ordinary_seed_and_operator: Vec<(Powers, usize)>,
    physical_targets: usize,
    target_count_resolved: usize,
}
struct Oracle {
    p: u64,
    columns: usize,
    raw: Vec<(sparse::Row, Option<usize>)>,
    weights: Vec<(usize, [V; 3])>,
    test: usize,
    s: u64,
}
impl Oracle {
    fn new(inputs: &Inputs, rows: &[(Powers, usize)], p: u64) -> Result<Self, String> {
        let f = reference::Mod(p);
        let mut chart = [0; 7];
        for (i, v) in inputs.event.iter().enumerate() {
            chart[i + 1] = f.rational(v)?;
        }
        let dynamic = reference::Reference::new(f, chart, &inputs.edges)?;
        let mut ids = inputs.targets.iter().map(|x| x.n).collect::<BTreeSet<_>>();
        ids.extend([SUNSET, TENSOR_TEST]);
        let mut original = vec![];
        for &(n, op) in rows {
            let mut row = dynamic.row(n, op);
            let div = op / 2 == op % 2;
            if div {
                row.entry(n).or_default();
            }
            let mut r = vec![];
            for (k, c) in row {
                if kept(&k)? {
                    ids.insert(k);
                    r.push((k, c));
                }
            }
            original.push((r, div.then_some(n)));
        }
        let mut columns = ids.into_iter().collect::<Vec<_>>();
        columns.sort_by_key(|n| {
            let m = mask(n);
            let dots: i16 = n.iter().filter(|c| **c > 0).map(|c| *c - 1).sum();
            let rank: i16 = n.iter().filter(|c| **c < 0).map(|c| -c).sum();
            Reverse((m, dots, rank, *n))
        });
        let ids = columns
            .iter()
            .enumerate()
            .map(|(i, &n)| (n, i))
            .collect::<BTreeMap<_, _>>();
        let end = ids.len();
        let mut raw = vec![(vec![(ids[&SUNSET], 1), (end, p - 1)], None)];
        for (r, div) in original {
            let mut row = r.iter().map(|(n, c)| (ids[n], *c)).collect::<sparse::Row>();
            row.sort_unstable_by_key(|x| x.0);
            let at = div.map(|n| row.binary_search_by_key(&ids[&n], |x| x.0).unwrap());
            raw.push((row, at));
        }
        let weights = inputs
            .targets
            .iter()
            .map(|w| {
                (
                    ids[&w.n],
                    w.coeff
                        .each_ref()
                        .map(|v| v.iter().map(|q| image(q, p)).collect()),
                )
            })
            .collect();
        Ok(Self {
            p,
            columns: end,
            raw,
            weights,
            test: ids[&TENSOR_TEST],
            s: chart[2],
        })
    }
    fn at(&self, e: u64) -> Result<[u64; 2], String> {
        let p = self.p;
        let d = (4 + p - 2 * e % p) % p;
        let mut solve = sparse::Echelon::new(self.columns + 1, p);
        for (i, (r, at)) in self.raw.iter().enumerate() {
            if let Some(j) = *at {
                let mut v = r.clone();
                v[j].1 = (v[j].1 + d) % p;
                solve.insert(i, &v);
            } else {
                solve.insert(i, r);
            }
        }
        if solve.rank != self.raw.len() {
            return Err("specialized two-sector IBP system lost rank".into());
        }
        let mut scalar = |r: &sparse::Row| -> Result<u64, String> {
            let (y, _) = solve.normal_trace(r);
            match y.as_slice() {
                [] => Ok(0),
                [(j, v)] if *j == self.columns => Ok(*v),
                _ => Err("unresolved signed one-scale tensor normal form".into()),
            }
        };
        // The unit numerator with an e11 dot is T1[4]/(s epsilon^3) by two explicit bubble/triangle parameter integrations.
        let den = self.s * self.s % p * e % p * e % p;
        if den == 0 {
            return Err("singular unit check".into());
        }
        let s3 = (p + 1 - 3 * e % p) % p;
        let t3 = (p + 2 - 3 * e % p) % p;
        let s2 = (p + 1 - 2 * e % p) % p;
        if scalar(&vec![(self.test, 1)])? != s3 * t3 % p * s2 % p * sparse::inverse(den, p) % p {
            return Err("unit scalar failed independent gamma normalization".into());
        }
        let mut w = [vec![], vec![]];
        for (j, v) in &self.weights {
            let den = val(&v[2], e, p);
            if den == 0 {
                return Err("source weight pole".into());
            }
            let q = sparse::inverse(den, p);
            for k in 0..2 {
                w[k].push((*j, val(&v[k], e, p) * q % p));
            }
        }
        Ok([scalar(&w[0])?, scalar(&w[1])?])
    }
}
fn probes(oracle: &Oracle, n: usize, offset: u64) -> Result<(V, Vec<[u64; 2]>, usize), String> {
    let mut xs = vec![];
    let mut ys = vec![];
    let mut attempts = 0;
    for i in 0..n + 18 {
        attempts += 1;
        let e = (offset + 1597 * (i as u64 + 1)) % oracle.p;
        match oracle.at(e) {
            Ok(y) => {
                xs.push(e);
                ys.push(y);
            }
            Err(s)
                if s.starts_with("specialized")
                    || s.ends_with("pole")
                    || s.starts_with("singular") => {}
            Err(s) => return Err(s),
        }
        if xs.len() == n {
            return Ok((xs, ys, attempts));
        }
    }
    Err("excess singular regulator points in the two-sector system".into())
}
pub(in super::super) fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 5 {
        return Err("usage: d0409_e12_cut sunset209 merged-raw.json plan209.json plan145.json max-primes output.json".into());
    }
    let started = Instant::now();
    let bank = Inputs::read(&args[0], &args[1])?;
    let load = |k: usize| -> Result<Plan, String> {
        serde_json::from_slice(&std::fs::read(&args[k]).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())
    };
    let first = load(1)?;
    let second = load(2)?;
    if (first.paper_sector, second.paper_sector) != (209, 145)
        || bank.event != first.event
        || bank.event != second.event
        || first.physical_targets != first.target_count_resolved
        || second.physical_targets != second.target_count_resolved
    {
        return Err("invalid two-sector source plan".into());
    }
    let counts = [
        first.selected_ordinary_seed_and_operator.len(),
        second.selected_ordinary_seed_and_operator.len(),
    ];
    let rows = first
        .selected_ordinary_seed_and_operator
        .into_iter()
        .chain(second.selected_ordinary_seed_and_operator)
        .collect::<Vec<_>>();
    let max = args[3].parse::<usize>().map_err(|e| e.to_string())?;
    let mut p = 1000000007;
    let mut m = Integer::from(1);
    let mut crts: Vec<(Vec<Integer>, Vec<Integer>)> = vec![];
    let mut primes = vec![];
    let mut checks = vec![];
    let mut attempts = 0;
    let mut training = 0;
    let mut checks_regulator = 0;
    let mut shape = None;
    let mut bounds = 41;
    for i in 0..max {
        p = next_prime(p);
        let field = Oracle::new(&bank, &rows, p)?;
        let mut fit_pair;
        loop {
            let (xs, ys, n) = probes(&field, bounds + 4, 49237 + i as u64 * 199)?;
            attempts += n;
            fit_pair = (0..2)
                .map(|k| {
                    fit(
                        &xs[..bounds].to_vec(),
                        &ys[..bounds].iter().map(|v| v[k]).collect(),
                        p,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            let good = (bounds..xs.len()).all(|j| {
                fit_pair.iter().enumerate().all(|(k, (n, d))| {
                    let den = val(d, xs[j], p);
                    den != 0 && val(n, xs[j], p) == ys[j][k] * den % p
                })
            });
            if good {
                training += bounds;
                checks_regulator += 4;
                break;
            }
            if i > 0 || bounds >= 103 {
                return Err("one-scale regulator fit reached the degree limit".into());
            }
            bounds += 16;
        }
        let lens = fit_pair
            .iter()
            .map(|(n, d)| (n.len(), d.len()))
            .collect::<Vec<_>>();
        if let Some(prev) = &shape {
            if &lens != prev {
                return Err("unstable one-scale regulator degree profile".into());
            }
        } else {
            shape = Some(lens.clone());
            bounds = 2 * lens.iter().map(|(n, d)| n.max(d)).max().unwrap() + 1;
            crts = lens
                .iter()
                .map(|(a, b)| (vec![Integer::new(); *a], vec![Integer::new(); *b]))
                .collect();
        }
        let iv = sparse::inverse(u64::from(m.mod_u(p as u32)), p);
        for ((n, d), (a, b)) in crts.iter_mut().zip(fit_pair) {
            for (x, y) in n.iter_mut().zip(a).chain(d.iter_mut().zip(b)) {
                crt(x, &m, y, p, iv);
            }
        }
        m *= p;
        primes.push(p);
        p += 2;
        if (i + 1) % 16 != 0 {
            continue;
        }
        let Some(exact) = crts
            .iter()
            .map(|(n, d)| Some((pol_from(n, &m)?, pol_from(d, &m)?)))
            .collect::<Option<Vec<QQ>>>()
        else {
            continue;
        };
        checks.clear();
        let mut passed = true;
        for (j, hp) in [1190021137, 1235283809].into_iter().enumerate() {
            let hp = next_prime(hp);
            let field = Oracle::new(&bank, &rows, hp)?;
            let (x, y, n) = probes(&field, 5, 907001 + 707 * j as u64)?;
            attempts += n;
            let good = x.iter().zip(&y).all(|(&e, z)| {
                exact
                    .iter()
                    .zip(z)
                    .all(|(r, &b)| evalrat(r, hp, e) == Some(b))
            });
            checks.push(json!({"prime":hp,"epsilon_residues":x,"reference_two_sector_ordinary_rows":y,"match":good}));
            passed &= good;
        }
        if !passed {
            continue;
        }
        let weights=exact.iter().map(|(n,d)|json!({"numerator":poly::text(n),"denominator":poly::text(d),"raw_sunset_weight_pole":d.iter().position(|a|a!=&0).unwrap()})).collect::<Vec<_>>();
        let hprime = 1210039931;
        let e = image(&Q::from((13, 41)), hprime);
        let independent = Oracle::new(&bank, &rows, hprime)?.at(e)?;
        if exact
            .iter()
            .zip(independent)
            .any(|(r, c)| evalrat(r, hprime, e) != Some(c))
        {
            return Err("agreed reference prime failed final 209 validation".into());
        }
        let s = algebra::q(&bank.event[1])?;
        let mut report = json!({"schema":"pp-tth.d0409.below215.massless-209.v1","event":bank.event,"source_targets":bank.targets.len(),"raw_sunset_145":SUNSET,"control_dotted_209":TENSOR_TEST,"control_analytic":"I(00101120000)=T1[4]/(s epsilon^3) verified from the augmented ordinary equations on every probe","raw_sunset_source_coefficients":weights,"canonical_T1_4_conversion":"I145/T1[4]=s/[(1-3 epsilon)(2-3 epsilon)(1-2 epsilon) epsilon]","s":s.to_string(),"native_routing":"Set K=k+p1+p2 and L=l+p1. The three sunset denominators [D3,D6,D7] are [K^2,L^2,(K+L-p1-p2)^2]. Both shifts have unit Jacobian. The published unit sunset mask56 has the same invariant v45=s and multiplies exactly this scalar by (1-3epsilon)(2-3epsilon)(1-2epsilon)epsilon/s.","uncut_proper_sectors_of_209":{"145":"massless sunset; all three denominators retained in the combined ordinary system","81":"massless three-line sunset with sole external invariant p2^2=0; all tensor insertions vanish by scalelessness","193":"on-shell p1 massless l subloop","208":"single translated massless k denominator"},"selected_ordinary_sources_209_145":counts,"column_count_with_sunset_label":field.columns+1,"rank_with_sunset_definition":rows.len()+1,"CRT_primes":primes,"CRT_bits":m.significant_bits(),"regulator_training_points":training,"per_prime_heldout_regulators":checks_regulator,"all_regulator_attempts":attempts+1,"fresh_primes":checks,"independent_field":{"prime":hprime,"epsilon":"13/41","raw_145_weights":independent},"seconds":started.elapsed().as_secs_f64()});
        report["fit_numerator_denominator_lengths"] = json!(shape);
        write(&args[4], &report)?;
        println!(
            "{} full signed targets, {} primes, {} bits, {:.3} s",
            bank.targets.len(),
            primes.len(),
            m.significant_bits(),
            started.elapsed().as_secs_f64()
        );
        return Ok(());
    }
    Err(format!(
        "one-scale CRT exhausted {max} primes, {} CRT bits after {attempts} regulator probes",
        m.significant_bits()
    ))
}
