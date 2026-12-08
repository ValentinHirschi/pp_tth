//! Reconstruct the ordinary daughter coefficients in the regulator, including their lower sectors.
use super::*;
use crate::regulator::{QQ, V, crt, fit, next_prime, pol_from, val};
use rug::Integer;
use sparse::Row;
type Indices = BTreeMap<Powers, (usize, usize)>;
struct Equation {
    row: Row,
    divergence: Option<usize>,
    proper: Vec<(usize, usize, u64)>,
}
struct Block {
    sec: u16,
    columns: usize,
    labels: Vec<String>,
    rows: Vec<Equation>,
}
struct Oracle {
    p: u64,
    blocks: Vec<Block>,
    weights: Vec<(usize, usize, [(V, V); 2])>,
}
struct Data {
    plan: Campaign,
    input: Vec<(Powers, [(Vec<Q>, Vec<Q>); 2])>,
}
impl Data {
    fn new(bank: &str, plan: &str) -> Result<Self, String> {
        let mut source: Input = load(bank)?;
        let plan: Campaign = load(plan)?;
        if plan.event != source.event
            || plan.sectors.len()
                != if plan.family == Family::T2 {
                    T2_SECTORS.len()
                } else if plan.s95 {
                    S95_SECTORS.len()
                } else if plan.all_proper {
                    ALL_PROPER_SECTORS.len()
                } else {
                    SECTORS.len()
                }
        {
            return Err("incomplete multi-sector plan or wrong event".into());
        }
        let mut input = vec![];
        for t in source.terms.drain(..) {
            let m = mask(&t.powers, plan.family)?;
            if is_zero(m, plan.family) || (m == 209 && !plan.all_proper) {
                continue;
            }
            let [a, b] = t.coefficient;
            let pol = |rr: Weight| -> Result<(Vec<Q>, Vec<Q>), String> {
                Ok((
                    rr.numerator
                        .iter()
                        .map(|s| q(s))
                        .collect::<Result<_, _>>()?,
                    rr.denominator
                        .iter()
                        .map(|s| q(s))
                        .collect::<Result<_, _>>()?,
                ))
            };
            input.push((t.powers, [pol(a)?, pol(b)?]));
        }
        if input.len() != plan.input_targets {
            return Err("wrong number of physical terms".into());
        }
        Ok(Self { plan, input })
    }
    fn at_prime(&self, p: u64) -> Result<Oracle, String> {
        let dynamic = oracle(&self.plan.event, p, 2)?; // D=0 reference; add the divergence at every eval.
        let mut all = Indices::new();
        let mut blocks = vec![];
        for (sec_index, sp) in self.plan.sectors.iter().enumerate() {
            let sec = sp.paper_sector;
            let mut cols = sp.incoming_targets.iter().copied().collect::<BTreeSet<_>>();
            for d in &sp.definitions {
                cols.extend(d.terms.iter().map(|(n, _)| *n));
            }
            let mut rr = vec![];
            for &(seed, op) in &sp.selected_ordinary_seed_and_operator {
                let mut row = dynamic.row(seed, op);
                let div = op / 2 == op % 2;
                if div {
                    row.entry(seed).or_default();
                }
                let mut top = vec![];
                let mut proper = vec![];
                for (n, c) in row {
                    let m = mask(&n, self.plan.family)?;
                    if m == sec {
                        cols.insert(n);
                        top.push((n, c));
                    } else if !is_zero(m, self.plan.family) {
                        proper.push((n, c));
                    }
                }
                rr.push((top, div.then_some(seed), proper));
            }
            let mut ordered = cols.into_iter().collect::<Vec<_>>();
            ordered.sort_by_key(|n| {
                let d: i16 = n.iter().filter(|x| **x > 0).map(|v| v - 1).sum();
                let r: i16 = n.iter().filter(|x| **x < 0).map(|v| -v).sum();
                Reverse((d, r, *n))
            });
            let ids = ordered
                .iter()
                .enumerate()
                .map(|(j, &n)| (n, j))
                .collect::<BTreeMap<_, _>>();
            all.extend(
                ordered
                    .iter()
                    .enumerate()
                    .map(|(j, &n)| (n, (sec_index, j))),
            );
            blocks.push((sec, ordered.len(), &sp.definitions, ids, rr));
        }
        let mut templates = vec![];
        for (sec, nc, defs, ids, raw) in blocks {
            let mut rows = vec![];
            for (i, df) in defs.iter().enumerate() {
                let mut top = df
                    .terms
                    .iter()
                    .map(|(n, c)| (ids[n], (p as i64 + i64::from(*c)) as u64 % p))
                    .collect::<Row>();
                top.sort_unstable_by_key(|x| x.0);
                top.push((nc + i, p - 1));
                rows.push(Equation {
                    row: top,
                    divergence: None,
                    proper: vec![],
                });
            }
            for (top, div, proper) in raw {
                let mut top = top.into_iter().map(|(n, c)| (ids[&n], c)).collect::<Row>();
                top.sort_unstable_by_key(|r| r.0);
                let divergence = div.map(|n| top.binary_search_by_key(&ids[&n], |r| r.0).unwrap());
                let proper = proper
                    .into_iter()
                    .map(|(n, c)| {
                        all.get(&n)
                            .map(|&(i, j)| (i, j, c))
                            .ok_or_else(|| format!("missing uncut proper {n:?} in {sec}"))
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                rows.push(Equation {
                    row: top,
                    divergence,
                    proper,
                });
            }
            templates.push(Block {
                sec,
                columns: nc,
                labels: defs.iter().map(|d| d.key.clone()).collect(),
                rows,
            });
        }
        let mut weights = vec![];
        for (n, cc) in &self.input {
            let (sec, col) = all[n];
            let calc = |v: &[Q]| v.iter().map(|a| image(a, p)).collect::<Result<V, _>>();
            let scalar =
                |(n, d): &(Vec<Q>, Vec<Q>)| -> Result<(V, V), String> { Ok((calc(n)?, calc(d)?)) };
            weights.push((sec, col, [scalar(&cc[0])?, scalar(&cc[1])?]));
        }
        Ok(Oracle {
            p,
            blocks: templates,
            weights,
        })
    }
}
impl Oracle {
    fn names(&self) -> Vec<String> {
        self.blocks.iter().flat_map(|s| s.labels.clone()).collect()
    }
    fn at(&self, e: u64) -> Result<V, String> {
        let p = self.p;
        let d = (4 + p - 2 * e % p) % p;
        let mut weights = self
            .blocks
            .iter()
            .map(|r| vec![[0u64; 2]; r.columns])
            .collect::<Vec<_>>();
        for (s, i, c) in &self.weights {
            for l in 0..2 {
                let den = val(&c[l].1, e, p);
                if den == 0 {
                    return Err("source pole".into());
                }
                weights[*s][*i][l] = val(&c[l].0, e, p) * sparse::inverse(den, p) % p;
            }
        }
        let mut out = vec![];
        for (si, b) in self.blocks.iter().enumerate() {
            let mut elim = sparse::Echelon::new(b.columns + b.labels.len(), p);
            for (i, r) in b.rows.iter().enumerate() {
                if let Some(j) = r.divergence {
                    let mut top = r.row.clone();
                    top[j].1 = (top[j].1 + d) % p;
                    elim.insert(i, &top);
                } else {
                    elim.insert(i, &r.row);
                }
            }
            if elim.rank != b.rows.len() {
                return Err(format!("rank changed in {}", b.sec));
            }
            let mut values = vec![[0u64; 2]; b.labels.len()];
            for l in 0..2 {
                let entry = weights[si]
                    .iter()
                    .enumerate()
                    .filter_map(|(j, c)| (c[l] != 0).then_some((j, c[l])))
                    .collect::<Row>();
                let (nf, trace) = elim.normal_trace(&entry);
                for (j, c) in nf {
                    if j < b.columns {
                        return Err(format!("unresolved weighted source in {}", b.sec));
                    }
                    values[j - b.columns][l] = c;
                }
                for (i, k) in elim.certificate(&trace) {
                    let fac = p - k;
                    for &(target, col, c) in &b.rows[i].proper {
                        weights[target][col][l] = (weights[target][col][l] + fac * c) % p;
                    }
                }
            }
            for row in values {
                out.extend(row);
            }
        }
        Ok(out)
    }
}
fn probe(oracle: &Oracle, size: usize, offset: u64) -> Result<(V, Vec<V>, usize), String> {
    let mut xs = vec![];
    let mut ys = vec![];
    let mut attempted = 0;
    for i in 0..size + 18 {
        attempted += 1;
        let x = (offset + 7057 * (i + 1) as u64) % oracle.p;
        match oracle.at(x) {
            Ok(y) => {
                xs.push(x);
                ys.push(y);
            }
            Err(z) if z == "source pole" || z.starts_with("rank changed") => {}
            Err(e) => return Err(e),
        }
        if xs.len() == size {
            return Ok((xs, ys, attempted));
        }
    }
    Err("too many singular inputs in probe".into())
}
pub(super) fn at(bank: &str, plan: &str, p: u64, ep: &str, out: &str) -> Result<(), String> {
    let t = Instant::now();
    let data = Data::new(bank, plan)?;
    let field = data.at_prime(p)?;
    let val = field.at(image(&q(ep)?, p)?)?;
    let result = json!({"prime":p,"epsilon":ep,"event":data.plan.event,"names":field.names(),"weights_real_imaginary":val,"source_targets":data.input.len(),"seconds":t.elapsed().as_secs_f64()});
    write(out, &result)?;
    println!("field sample {}", result);
    Ok(())
}
fn eval(c: &QQ, p: u64, e: u64) -> Result<Option<u64>, String> {
    let mods = |x: &[Q]| x.iter().map(|a| image(a, p)).collect::<Result<V, _>>();
    let den = val(&mods(&c.1)?, e, p);
    Ok((den != 0).then(|| val(&mods(&c.0).unwrap(), e, p) * sparse::inverse(den, p) % p))
}
pub(super) fn run(bank: &str, plan: &str, budget: usize, out: &str) -> Result<(), String> {
    let begin = Instant::now();
    let data = Data::new(bank, plan)?;
    let mut p = 1000000007;
    let mut modulus = Integer::from(1);
    let mut crts: Vec<(Vec<Integer>, Vec<Integer>)> = vec![];
    let mut candidates: Vec<Option<QQ>> = vec![];
    let mut bounds = 49;
    let (mut attempted, mut training, mut heldouts) = (0, 0, 0);
    let mut shape = None;
    let mut primes = vec![];
    let mut progress = vec![];
    let control1 = next_prime(1190021137);
    let first = data.at_prime(control1)?;
    let (check_x, check_y, a) = probe(&first, 5, 305893)?;
    attempted += a;
    let names = first.names();
    let noutputs = 2 * names.len();
    drop(first);
    for idx in 0..budget {
        p = next_prime(p);
        let oracle = data.at_prime(p)?;
        let mut trial;
        loop {
            let (x, y, a) = probe(&oracle, bounds + 3, 25039 + 239 * idx as u64)?;
            attempted += a;
            let train = x[..bounds].to_vec();
            trial = (0..noutputs)
                .map(|j| fit(&train, &y[..bounds].iter().map(|v| v[j]).collect(), p))
                .collect::<Result<Vec<_>, _>>()?;
            let good = (bounds..x.len()).all(|i| {
                trial.iter().enumerate().all(|(j, (n, d))| {
                    let den = val(d, x[i], p);
                    den != 0 && val(n, x[i], p) == y[i][j] * den % p
                })
            });
            if good {
                training += bounds;
                heldouts += 3;
                break;
            }
            if idx > 0 || bounds >= 113 {
                return Err("unstable rational bounds in full transfer".into());
            }
            bounds += 16;
        }
        let lengths = trial
            .iter()
            .map(|(n, d)| (n.len(), d.len()))
            .collect::<Vec<_>>();
        if let Some(s) = &shape {
            if s != &lengths {
                return Err("unlucky prime altered reconstructed degrees".into());
            }
        } else {
            bounds = 2 * lengths.iter().map(|(n, d)| n.max(d)).max().unwrap() + 1;
            crts = lengths
                .iter()
                .map(|(n, d)| (vec![Integer::new(); *n], vec![Integer::new(); *d]))
                .collect();
            candidates = vec![None; noutputs];
            eprintln!(
                "{} scalar outputs; subsequent prime training size {bounds}; shapes {lengths:?}",
                noutputs
            );
            shape = Some(lengths);
        }
        let iv = sparse::inverse(u64::from(modulus.mod_u(p as u32)), p);
        for (j, ((n, d), (nn, dd))) in crts.iter_mut().zip(trial).enumerate() {
            if candidates[j].is_some() {
                continue;
            }
            for (a, b) in n.iter_mut().zip(nn).chain(d.iter_mut().zip(dd)) {
                crt(a, &modulus, b, p, iv);
            }
        }
        modulus *= p;
        primes.push(p);
        p += 2;
        if (idx + 1) % 16 != 0 {
            continue;
        }
        for (j, ((n, d), target)) in crts.iter().zip(&mut candidates).enumerate() {
            if target.is_some() {
                continue;
            }
            let Some(n) = pol_from(n, &modulus) else {
                continue;
            };
            let Some(d) = pol_from(d, &modulus) else {
                continue;
            };
            let rat = (n, d);
            if check_x
                .iter()
                .zip(&check_y)
                .all(|(&x, y)| eval(&rat, control1, x).ok().flatten() == Some(y[j]))
            {
                *target = Some(rat);
            }
        }
        let left = candidates.iter().filter(|q| q.is_none()).count();
        progress.push((idx + 1, left));
        eprintln!(
            "{} primes, {} remaining scalar weights, {} probes, {:.2} s",
            idx + 1,
            left,
            attempted,
            begin.elapsed().as_secs_f64()
        );
        if left > 0 {
            continue;
        }
        let mut test = vec![];
        for hp in [next_prime(1235283761), 1210039931] {
            let field = data.at_prime(hp)?;
            let (xs, ys, a) = if hp == 1210039931 {
                let e = image(&q("13/41")?, hp)?;
                (vec![e], vec![field.at(e)?], 1)
            } else {
                probe(&field, 6, 710803)?
            };
            attempted += a;
            for (&e, ys) in xs.iter().zip(&ys) {
                for (j, q) in candidates.iter().enumerate() {
                    if eval(q.as_ref().unwrap(), hp, e)? != Some(ys[j]) {
                        return Err("final full-transfer holdout failed".into());
                    }
                }
            }
            test.push(json!({"prime":hp,"epsilon_residues":xs,"weights":ys}));
        }
        let terms=candidates.into_iter().enumerate().map(|(i,q)|{let(n,d)=q.unwrap();json!({"raw_master":names[i/2],"component":if i%2==0{"real"}else{"imaginary"},"numerator":n.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator":d.iter().map(ToString::to_string).collect::<Vec<_>>(),"pole_order_at_zero":d.iter().position(|c|c!=&0).unwrap()})}).collect::<Vec<_>>();
        let mut report = json!({"schema":"pp-tth.d0409.deeper-ordinary-weights.v1","all_original_S215_proper":data.plan.all_proper,"event":data.plan.event,"source_targets":data.input.len(),"raw_labels":names,"terms":terms,"primes":primes,"CRT_bits":modulus.significant_bits(),"num_den_lengths":shape,"training_regulators":training,"off_training_regulators":heldouts,"all_regulator_attempts":attempted,"initial_independent_constraint":{"prime":control1,"epsilon_residues":check_x,"weights":check_y},"final_independent_fields":test,"remaining_by_batch":progress,"seconds":begin.elapsed().as_secs_f64()});
        if data.plan.s95 {
            report["complete_S95_proper"] = json!(true);
        }
        if data.plan.family == Family::T2 {
            report["full_e9_T2_projection"] = json!(true);
        }
        write(out, &report)?;
        return Ok(());
    }
    write(
        &format!("{out}.progress"),
        &json!({"primes":primes,"CRT_bits":modulus.significant_bits(),"all_regulator_attempts":attempted,"remaining_by_batch":progress}),
    )?;
    Err(format!(
        "full-transfer reconstruction exhausted cap {budget}"
    ))
}
