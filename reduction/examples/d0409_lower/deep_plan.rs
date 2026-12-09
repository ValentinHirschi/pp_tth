use super::*;
const TRY: [(i16, i16, i16); 6] = [
    (2, 5, 6),
    (3, 5, 6),
    (3, 6, 7),
    (4, 6, 7),
    (4, 7, 8),
    (5, 7, 8),
];
fn active(m: u16, family: Family) -> Vec<usize> {
    family
        .rhos()
        .iter()
        .enumerate()
        .filter(|(_, r)| **r != 0 && m & (1 << (**r - 1)) != 0)
        .map(|(j, _)| j)
        .collect()
}
fn corner(m: u16, family: Family) -> Powers {
    let mut n = [0; 11];
    for j in active(m, family) {
        n[j] = 1;
    }
    n
}
fn dotted(c: Powers, dots: &[usize], family: Family) -> Powers {
    let mut n = c;
    for &d in dots {
        let j = family.rhos().iter().position(|&k| k == d).unwrap();
        assert!(n[j] > 0);
        n[j] += 1;
    }
    n
}
fn defs(m: u16, family: Family) -> Vec<Def> {
    let c = corner(m, family);
    let d = |k: &str, words: &[&[usize]]| Def {
        key: format!("S{m}_{k}"),
        terms: words.iter().map(|ds| (dotted(c, ds, family), 1)).collect(),
    };
    if family == Family::T2 {
        return match m {
            51 => vec![],
            50 | 55 | 56 | 59 => vec![d("unit", &[&[]])],
            52 => vec![d("36", &[&[3, 6]]), d("56", &[&[5, 6]])],
            53 | 54 | 57 => vec![d("5", &[&[5]])],
            58 => vec![d("5", &[&[5]]), d("4", &[&[4]])],
            60 => vec![d("5", &[&[5]]), d("3plus4", &[&[3], &[4]])],
            61 | 62 => vec![d("unit", &[&[]]), d("5", &[&[5]])],
            63 => {
                let mut numerator = c;
                numerator[3] = -1;
                vec![
                    d("unit", &[&[]]),
                    Def {
                        key: "S63_X".into(),
                        terms: vec![(numerator, 1)],
                    },
                ]
            }
            _ => unreachable!(),
        };
    }
    match m {
        83 | 92 | 209 | 210 | 212 => vec![],
        87 | 91 | 93 | 94 | 151 | 211 | 213 | 214 => vec![d("unit", &[&[]]), d("5", &[&[5]])],
        82 => vec![d("27", &[&[2, 7]]), d("57", &[&[5, 7]])],
        84 => vec![d("37", &[&[3, 7]]), d("57", &[&[5, 7]])],
        146 => vec![d("28", &[&[2, 8]]), d("58", &[&[5, 8]])],
        89 | 145 | 148 => vec![d("unit", &[&[]])],
        85 | 90 | 147 => vec![d("5", &[&[5]])],
        86 | 150 => vec![d("5", &[&[5]]), d("2plus3", &[&[2], &[3]])],
        149 => vec![d("5", &[&[5]]), d("3", &[&[3]])],
        _ => unreachable!(),
    }
}
fn bounds(n: Powers, idx: &[usize], lim: i16, sign: i16, out: &mut Vec<Powers>) {
    if let Some((&j, tail)) = idx.split_first() {
        for k in 0..=lim {
            let mut x = n;
            x[j] += k * sign;
            bounds(x, tail, lim - k, sign, out);
        }
    } else {
        out.push(n);
    }
}
fn grade(n: &Powers) -> (i16, i16) {
    (
        n.iter().filter(|z| **z > 0).map(|z| z - 1).sum(),
        n.iter().filter(|z| **z < 0).map(|z| -*z).sum(),
    )
}
fn seeds(m: u16, d: i16, r: i16, total: i16, family: Family) -> Vec<Powers> {
    let a = active(m, family);
    let isp = (0..11).filter(|i| !a.contains(i)).collect::<Vec<_>>();
    let mut pos = vec![];
    bounds(corner(m, family), &a, d, 1, &mut pos);
    let mut out = vec![];
    for n in pos {
        let dots = grade(&n).0;
        if dots <= total {
            bounds(n, &isp, r.min(total - dots), -1, &mut out);
        }
    }
    out.sort_by_key(|n| {
        let (d, r) = grade(n);
        (d + r, d, r, *n)
    });
    out
}
struct Candidate {
    selected: Vec<(Powers, usize)>,
    metadata: Value,
    missing: Vec<Powers>,
}
fn seek(
    targets: &BTreeSet<Powers>,
    oracle: &reference::Reference,
    p: u64,
    sec: u16,
    definitions: &[Def],
    bounds: (i16, i16, i16),
    cap: usize,
    family: Family,
) -> Result<Candidate, String> {
    let t = Instant::now();
    let nm = definitions.len();
    let mut cols = targets.clone();
    for r in definitions {
        cols.extend(r.terms.iter().map(|(n, _)| *n));
    }
    let mut rows = vec![];
    let seeds = seeds(sec, bounds.0, bounds.1, bounds.2, family);
    for (i, &seed) in seeds.iter().enumerate() {
        for op in 0..12 {
            let raw = oracle.row(seed, op);
            let mut row = vec![];
            for (n, c) in raw {
                if mask(&n, family)? == sec {
                    cols.insert(n);
                    row.push((n, c));
                }
            }
            if !row.is_empty() {
                rows.push((nm + 12 * i + op, row));
            }
        }
    }
    let mut ordered = cols.into_iter().collect::<Vec<_>>();
    ordered.sort_by_key(|n| Reverse((grade(n), *n)));
    let ids = ordered
        .iter()
        .enumerate()
        .map(|(j, &n)| (n, j))
        .collect::<BTreeMap<_, _>>();
    let end = ids.len();
    let mut elim = sparse::Echelon::new(end + nm, p);
    for (i, def) in definitions.iter().enumerate() {
        let mut r = def
            .terms
            .iter()
            .map(|(n, v)| (ids[n], (p as i64 + i64::from(*v)) as u64 % p))
            .collect::<sparse::Row>();
        r.sort_unstable_by_key(|x| x.0);
        r.push((end + i, p - 1));
        elim.insert(i, &r);
    }
    let generated = rows.len();
    let mut consumed = 0;
    for (i, r) in rows {
        let mut row = r
            .into_iter()
            .map(|(n, c)| (ids[&n], c))
            .collect::<sparse::Row>();
        row.sort_unstable_by_key(|u| u.0);
        elim.insert(i, &row);
        consumed += 1;
        if elim.nnz >= cap {
            break;
        }
    }
    let mut selected = BTreeSet::new();
    let mut missing = vec![];
    for &n in targets {
        let (nf, trace) = elim.normal_trace(&vec![(ids[&n], 1)]);
        if nf.iter().any(|&(i, _)| i < end) {
            missing.push(n);
        } else {
            selected.extend(trace.into_iter().map(|(r, _)| r));
        }
    }
    let selected = elim
        .source_closure(&selected)
        .into_iter()
        .filter(|&j| j >= nm)
        .map(|j| (seeds[(j - nm) / 12], (j - nm) % 12))
        .collect::<Vec<_>>();
    let metadata = json!({"limits":bounds,"seeds":seeds.len(),"generated_nonempty_ordinary":generated,"used_ordinary":consumed,"rank_with_definitions":elim.rank,"forward_nnz":elim.nnz,"cap":cap,"columns":end+nm,"missing_targets":missing.len(),"seconds":t.elapsed().as_secs_f64()});
    Ok(Candidate {
        selected,
        missing,
        metadata,
    })
}
pub(super) fn discover(
    path: &str,
    p: u64,
    epsilon: &str,
    cap: usize,
    out: &str,
    all_proper: bool,
    s95: bool,
    family: Family,
    extra_limits: &[(i16, i16, i16)],
) -> Result<(), String> {
    let started = Instant::now();
    let input: Input = load(path)?;
    let oracle = oracle(&input.event, p, image(&q(epsilon)?, p)?)?;
    let sectors = if family == Family::T2 {
        &T2_SECTORS[..]
    } else if s95 {
        &S95_SECTORS[..]
    } else if all_proper {
        &ALL_PROPER_SECTORS[..]
    } else {
        &SECTORS[..]
    };
    let mut incoming = sectors
        .iter()
        .copied()
        .map(|k| (k, BTreeSet::new()))
        .collect::<BTreeMap<_, _>>();
    let mut remaining = 0;
    let mut scaleless = 0;
    let mut solved209 = 0;
    for t in input.terms {
        let s = mask(&t.powers, family)?;
        if is_zero(s, family) {
            scaleless += 1;
            continue;
        }
        if s == 209 && !all_proper {
            solved209 += 1;
            continue;
        }
        incoming
            .get_mut(&s)
            .ok_or_else(|| format!("unclassified original source {s}"))?
            .insert(t.powers);
        remaining += 1;
    }
    let mut report = Campaign {
        family,
        all_proper,
        s95,
        event: input.event,
        prime: p,
        epsilon: epsilon.into(),
        input_targets: remaining,
        scaleless,
        other_completed_209: solved209,
        sectors: vec![],
        seconds: 0.,
    };
    for &sector in sectors {
        let targets = incoming.remove(&sector).unwrap();
        if targets.is_empty() {
            continue;
        }
        let definitions = defs(sector, family);
        let mut attempts = vec![];
        let mut solved = None;
        let mut missing = vec![];
        for limits in TRY.into_iter().chain(extra_limits.iter().copied()) {
            let r = seek(
                &targets,
                &oracle,
                p,
                sector,
                &definitions,
                limits,
                cap,
                family,
            )?;
            eprintln!(
                "S{sector} {} input, {} missing: {}",
                targets.len(),
                r.missing.len(),
                r.metadata
            );
            attempts.push(r.metadata);
            if r.missing.is_empty() {
                solved = Some(r.selected);
                break;
            }
            missing = r.missing;
        }
        let Some(selected) = solved else {
            write(
                &format!("{out}.unresolved"),
                &json!({"paper_sector":sector,"targets":targets.len(),"missing":missing,"attempts":attempts}),
            )?;
            return Err(format!("bounded seed pool exhausted for {sector}"));
        };
        let mut proper = BTreeSet::new();
        for (n, op) in &selected {
            for (k, _) in oracle.row(*n, *op) {
                let s = mask(&k, family)?;
                if s == sector || is_zero(s, family) {
                    continue;
                }
                if s & !sector != 0 {
                    return Err("out-of-lattice ordinary row".into());
                }
                incoming
                    .get_mut(&s)
                    .ok_or_else(|| format!("unwitnessed nonzero daughter {s} of {sector}"))?
                    .insert(k);
                proper.insert(k);
            }
        }
        report.sectors.push(SectorPlan {
            paper_sector: sector,
            definitions,
            incoming_targets: targets.into_iter().collect(),
            selected_ordinary_seed_and_operator: selected,
            all_selected_raw_proper_columns: proper.into_iter().collect(),
            attempts,
        });
        report.seconds = started.elapsed().as_secs_f64();
        write(out, &report)?;
    }
    println!(
        "{} physical sources, {} sectors, {} s",
        remaining,
        report.sectors.len(),
        report.seconds
    );
    Ok(())
}
