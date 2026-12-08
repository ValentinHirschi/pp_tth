//! Full light-triangle campaign: ordinary momentum IBP in sector 215 (copy of d0409_e12_cut with the
//! fixed 90-target count generalised), with full proper-sector tails restored by row certificates.
use rug::{Integer, Rational as Q, ops::RemRounding};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    cmp::Reverse,
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    time::Instant,
};
#[allow(dead_code)]
#[path = "d0409_bubble/algebra.rs"]
mod algebra;
#[path = "d0409_full_triangle/fit215.rs"]
mod fit215;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "../src/d0409/reference.rs"]
mod reference;
#[path = "d0409_e12/sparse.rs"]
mod sparse;
const N: usize = 11;
type Powers = [i16; N];
const ACTIVE: [usize; 6] = [0, 1, 2, 4, 5, 6];
const ISP: [usize; 5] = [3, 7, 8, 9, 10];
#[derive(Deserialize)]
struct Edge {
    edge: usize,
    loops: [i64; 2],
    shift: [i64; 4],
    massless: bool,
    external: bool,
}
#[derive(Deserialize)]
struct Bank {
    event: [String; 6],
    terms: Vec<Weighted>,
}
#[derive(Deserialize)]
struct Weighted {
    powers: Powers,
    paper_sector: u16,
    denominator: Vec<String>,
    real_numerator: Vec<String>,
    imaginary_numerator: Vec<String>,
}
#[derive(Deserialize)]
struct Source {
    native_graph: Graph,
}
#[derive(Deserialize)]
struct Graph {
    edges: Vec<Edge>,
}
fn on_cut(n: Powers) -> bool {
    ACTIVE.iter().all(|&i| n[i] > 0)
}
fn corner() -> Powers {
    let mut n = [0; N];
    for &i in &ACTIVE {
        n[i] = 1;
    }
    n
}
fn degree(n: Powers) -> (i16, i16) {
    (
        ACTIVE.iter().map(|&i| n[i] - 1).sum(),
        ISP.iter().map(|&i| -n[i]).sum(),
    )
}
fn bounded(dims: &[usize], n: Powers, b: i16, sign: i16, output: &mut Vec<Powers>) {
    let Some((&i, rest)) = dims.split_first() else {
        output.push(n);
        return;
    };
    for v in 0..=b {
        let mut x = n;
        x[i] += sign * v;
        bounded(rest, x, b - v, sign, output);
    }
}
fn seeds(dots: i16, rank: i16) -> Vec<Powers> {
    let mut pp = vec![];
    bounded(&ACTIVE, corner(), dots, 1, &mut pp);
    let mut out = vec![];
    for n in pp {
        bounded(&ISP, n, rank, -1, &mut out);
    }
    out.sort_by_key(|&n| {
        let (d, r) = degree(n);
        (d + r, d, r, n)
    });
    out
}
fn image(q: &Q, prime: u64) -> u64 {
    let p = Integer::from(prime);
    let a = q.numer().clone().rem_euc(&p).to_u64().unwrap();
    let b = q.denom().clone().rem_euc(p).to_u64().unwrap();
    assert_ne!(b, 0);
    a * sparse::inverse(b, prime) % prime
}
fn mu(chart: &[Q; 6]) -> Result<BTreeMap<Powers, Q>, String> {
    use algebra::*;
    let [h, s, t13, t14, t23, t24] = chart;
    let v = |t: &Q| (Q::from(1) - t) / 2;
    let ttb: Q = (h.clone() + 2 - s - t13 - t14 - t23 - t24) / 2;
    let g = [
        [Q::new(), s.clone() / 2, v(t13), v(t14)],
        [s.clone() / 2, Q::new(), v(t23), v(t24)],
        [v(t13), v(t23), Q::from(1), ttb.clone()],
        [v(t14), v(t24), ttb, Q::from(1)],
    ];
    let mut a = g;
    let mut b: [[Q; 4]; 4] =
        std::array::from_fn(|i| std::array::from_fn(|j| Q::from(i32::from(i == j))));
    for i in 0..4 {
        let j = (i..4).find(|&j| a[j][i] != 0).ok_or("singular Gram")?;
        a.swap(i, j);
        b.swap(i, j);
        let z = a[i][i].clone();
        for k in 0..4 {
            a[i][k] /= &z;
            b[i][k] /= &z;
        }
        for j in 0..4 {
            if i == j {
                continue;
            }
            let c = a[j][i].clone();
            for k in 0..4 {
                let x = a[i][k].clone() * &c;
                let y = b[i][k].clone() * &c;
                a[j][k] -= x;
                b[j][k] -= y;
            }
        }
    }
    let x = atom(0, 1);
    let y = atom(1, 1);
    let d1 = atom(2, 1);
    let d2 = atom(3, 1);
    let d3 = atom(4, 1);
    let ks = [
        sum(&[(&y, 1), (&x, -1)]),
        sum(&[(&d3, 1), (&y, -1), (&term(ZERO, s.clone()), -1)]),
        sum(&[(&d2, 1), (&x, -1)]),
        sum(&[(&d3, 1), (&d1, -1), (&term(ZERO, t14.clone() + t24 - 2), 1)]),
    ];
    let mut m = x;
    for i in 0..4 {
        for j in 0..4 {
            add_into(
                &mut m,
                &product(&ks[i], &ks[j], [1, 1]),
                &(-b[i][j].clone() / 4),
            );
        }
    }
    Ok(m.into_iter()
        .map(|(k, c)| {
            let mut p = corner();
            for (i, j) in [3, 7, 0, 1, 2].into_iter().enumerate() {
                p[j] -= i16::from(k[i]);
            }
            p[6] += 1;
            (p, c)
        })
        .collect())
}
fn run(
    prime: u64,
    bank: Bank,
    edges: &[Edge],
    dots: i16,
    rank: i16,
    eps: &str,
    cap: usize,
    select: Option<&BTreeSet<usize>>,
) -> Result<Value, String> {
    let t = Instant::now();
    let f = reference::Mod(prime);
    let e = f.rational(eps)?;
    let mut point = [0; 7];
    point[0] = (prime + 4 - 2 * e % prime) % prime;
    for (i, x) in bank.event.iter().enumerate() {
        point[i + 1] = f.rational(x)?;
    }
    let chart = bank.event.each_ref().map(|x| algebra::q(x).unwrap());
    let mu = mu(&chart)?;
    let targets = bank
        .terms
        .into_iter()
        .filter(|r| r.paper_sector == 215)
        .collect::<Vec<_>>();
    let reference = reference::Reference::new(f, point, edges)?;
    let seeds = seeds(dots, rank);
    let mut cols = BTreeSet::new();
    let mut rows = vec![];
    for (idx, &n) in seeds.iter().enumerate() {
        for i in 0..12 {
            let source = 2 + 12 * idx + i;
            if select.is_some_and(|s| !s.contains(&source)) {
                continue;
            }
            let mut row = reference.row(n, i);
            row.retain(|p, _| on_cut(*p));
            if !row.is_empty() {
                cols.extend(row.keys().copied());
                rows.push((source, row.into_iter().collect::<Vec<_>>()));
            }
        }
    }
    cols.extend(targets.iter().map(|r| r.powers));
    cols.extend(mu.keys().copied().filter(|n| on_cut(*n)));
    cols.insert(corner());
    let mut cols = cols.into_iter().collect::<Vec<_>>();
    cols.sort_by_key(|&n| {
        let (d, r) = degree(n);
        Reverse((d, r, n))
    });
    let ids = cols
        .iter()
        .enumerate()
        .map(|(i, &p)| (p, i))
        .collect::<BTreeMap<_, _>>();
    let (m0, mmu) = (cols.len(), cols.len() + 1);
    let mut elim = sparse::Echelon::new(cols.len() + 2, prime);
    let bind = |v: &[(Powers, u64)]| {
        let mut r = v.iter().map(|(n, c)| (ids[n], *c)).collect::<sparse::Row>();
        r.sort_unstable_by_key(|x| x.0);
        r
    };
    elim.insert(0, &vec![(ids[&corner()], 1), (m0, prime - 1)]);
    let mut mur = bind(
        &mu.iter()
            .filter(|(n, _)| on_cut(**n))
            .map(|(n, c)| (*n, image(c, prime)))
            .collect::<Vec<_>>(),
    );
    mur.push((mmu, prime - 1));
    elim.insert(1, &mur);
    let gen_s = t.elapsed().as_secs_f64();
    let begin = Instant::now();
    let mut processed = 0;
    let mut input_nnz = 0;
    for (source, row) in &rows {
        let r = bind(row);
        input_nnz += r.len();
        elim.insert(*source, &r);
        processed += 1;
        if elim.nnz > cap {
            break;
        }
    }
    let seconds = begin.elapsed().as_secs_f64();
    let mut solved = vec![];
    let mut unresolved = vec![];
    let mut weight = [vec![], vec![]];
    let pad = algebra::q(eps)?;
    let mut supports = BTreeMap::<Powers, usize>::new();
    let mut wanted = BTreeSet::new();
    for r in &targets {
        let i = ids[&r.powers];
        let (normal, path) = elim.normal_trace(&vec![(i, 1)]);
        wanted.extend(path.iter().map(|x| x.0));
        let free = normal
            .iter()
            .filter(|(j, _)| *j < m0)
            .map(|(j, _)| cols[*j])
            .collect::<Vec<_>>();
        for &k in &free {
            *supports.entry(k).or_default() += 1;
        }
        if free.is_empty() {
            solved.push(json!({"powers":r.powers,"coefficients":normal.iter().map(|(j,c)|(j-m0,c)).collect::<Vec<_>>()}));
        } else {
            unresolved.push(json!({"powers":r.powers,"extra_free":free.len()}));
        }
        let den = image(
            &poly::eval(&poly::from_strings(&r.denominator)?, &pad),
            prime,
        );
        let iden = sparse::inverse(den, prime);
        for (j, n) in [&r.real_numerator, &r.imaginary_numerator]
            .iter()
            .enumerate()
        {
            let c = image(&poly::eval(&poly::from_strings(n)?, &pad), prime) * iden % prime;
            if c != 0 {
                weight[j].push((i, c));
            }
        }
    }
    let proof_time = Instant::now();
    let mut physical = vec![];
    for w in &weight {
        let (nf, trace) = elim.normal_trace(w);
        let proof = elim.certificate(&trace);
        let mut full = BTreeMap::<Powers, u64>::new();
        let mut labels = [0; 2];
        let mut add = |n, c| {
            let v = full.entry(n).or_default();
            *v = (*v + c) % prime;
        };
        for &(source, c) in &proof {
            if source == 0 {
                add(corner(), c);
                labels[0] = (labels[0] + prime - c) % prime;
            } else if source == 1 {
                for (n, x) in &mu {
                    add(*n, c * image(x, prime) % prime);
                }
                labels[1] = (labels[1] + prime - c) % prime;
            } else {
                let u = source - 2;
                for (n, x) in reference.row(seeds[u / 12], u % 12) {
                    add(n, c * x % prime);
                }
            }
        }
        for &(i, c) in w {
            add(cols[i], prime - c);
        }
        for &(i, c) in &nf {
            if i < m0 {
                add(cols[i], c);
            } else {
                labels[i - m0] = (labels[i - m0] + c) % prime;
            }
        }
        full.retain(|_, c| *c != 0);
        if labels != [0, 0] || full.keys().any(|n| on_cut(*n)) {
            return Err("full signed row certificate did not reproduce the physical target".into());
        }
        let proper = full
            .into_iter()
            .map(|(n, c)| (n, prime - c))
            .collect::<Vec<_>>();
        physical.push(json!({"free_unresolved":nf.iter().filter(|(j,_)|*j<m0).count(),"normalized_corners":nf.iter().filter(|(j,_)|*j>=m0).map(|(j,c)|(j-m0,c)).collect::<Vec<_>>(),"proper_terms":proper,"raw_row_multipliers":proof}));
    }
    let closure = elim.source_closure(&wanted);
    let mut frequent = supports.into_iter().collect::<Vec<_>>();
    frequent.sort_by_key(|(p, n)| (Reverse(*n), *p));
    frequent.truncate(24);
    Ok(
        json!({"schema":"pp-tth.d0409.e12.sector215.v2","prime":prime,"epsilon":eps,"dots":dots,"isp_degree":rank,"seeds":seeds.len(),"nonempty_rows":rows.len(),"processed_rows":processed,"columns_with_two_canonical_labels":cols.len()+2,
        "input_nonzeros":input_nnz,"rank":elim.rank,"forward_nonzeros":elim.nnz,"entry_limit":cap,"cap_reached":processed<rows.len(),"generation_seconds":gen_s,"elimination_seconds":seconds,
        "raw_canonical_basis":["215 undotted scalar I0","215 Mu11/D7"],"cut_definition":"D1,D2,D3,D5,D6,D7 present. Full proper-sector terms are restored with signed raw row multipliers for each physical weight. The mu master numerator uses the uncut external Gram projector.","source_convention":"0=undotted binding, 1=mu binding, 2+12*seed_index+ordinal=ordinary equation; seeds sorted by total grade,dots,ISP grade,eleven powers.","selected_sources":closure,"certificate_seconds":proof_time.elapsed().as_secs_f64(),
        "resolved_target_count":solved.len(),"resolved_targets":solved,"unresolved_target_count":unresolved.len(),"unresolved_targets":unresolved,"physical_weight_normal_forms":physical,"frequent_unresolved_free_integrals":frequent}),
    )
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.first().is_some_and(|s| s == "sunset209") {
        return fit215::sunset209(&args[1..]);
    }
    if args.first().is_some_and(|s| s == "fit") {
        return fit215::main(&args[1..]);
    }
    if args.first().is_some_and(|s| s == "tails") {
        return fit215::tails(&args[1..]);
    }
    if args.first().is_some_and(|s| s == "exact-tails") {
        return fit215::exact_tails(&args[1..]);
    }
    if !(7..=8).contains(&args.len()) {
        return Err("usage: d0409_full_triangle_s215 weighted.json max-dots max-isp-degree prime epsilon nnz-cap report.json [source-plan.json]".into());
    }
    let source: Source =
        serde_json::from_str(include_str!("../fixtures/two-loop-gg-d0409-source.json"))
            .map_err(|e| e.to_string())?;
    let mut ed = source
        .native_graph
        .edges
        .into_iter()
        .filter(|e| !e.external)
        .collect::<Vec<_>>();
    ed.sort_by_key(|e| e.edge);
    let bank: Bank =
        serde_json::from_slice(&std::fs::read(Path::new(&args[0])).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let d = args[1].parse::<i16>().map_err(|e| e.to_string())?;
    let r = args[2].parse::<i16>().map_err(|e| e.to_string())?;
    let cap = args[5].parse::<usize>().map_err(|e| e.to_string())?;
    let selector = if let Some(p) = args.get(7) {
        let x: Value = serde_json::from_slice(&std::fs::read(p).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        Some(
            serde_json::from_value::<BTreeSet<usize>>(x["selected_sources"].clone())
                .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };
    let prime = args[3].parse::<u64>().map_err(|e| e.to_string())?;
    if prime > 2_147_483_647
        || prime < 3
        || (2..).take_while(|i| i * i <= prime).any(|i| prime % i == 0)
    {
        return Err("a prime between 3 and 2^31−1 is required".into());
    }
    let result = run(prime, bank, &ed, d, r, &args[4], cap, selector.as_ref())?;
    let mut b = serde_json::to_vec(&result).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(PathBuf::from(&args[6]), b).map_err(|e| e.to_string())?;
    println!(
        "{} rows, rank {}, {} resolved, {} forward entries, {} s",
        result["processed_rows"],
        result["rank"],
        result["resolved_target_count"],
        result["forward_nonzeros"],
        result["elimination_seconds"]
    );
    Ok(())
}
