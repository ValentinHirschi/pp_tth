//! Sector-by-sector transfer of the uncut T1-215 proper D0409 weights.
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    cmp::Reverse,
    collections::{BTreeMap, BTreeSet},
    time::Instant,
};
#[allow(dead_code)]
#[path = "../src/d0409/reference.rs"]
mod reference;
#[path = "d0409_e12/sparse.rs"]
mod sparse;
const N: usize = 11;
type Powers = [i16; N];
const PAPER: [usize; 7] = [2, 3, 1, 4, 7, 8, 5];
#[derive(Deserialize)]
struct Edge {
    edge: usize,
    loops: [i64; 2],
    shift: [i64; 4],
    massless: bool,
    external: bool,
}
#[derive(Deserialize)]
struct Graph {
    edges: Vec<Edge>,
}
#[derive(Deserialize)]
struct Source {
    native_graph: Graph,
}
#[derive(Deserialize)]
struct R {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Deserialize)]
struct W {
    powers: Powers,
    coefficient: [R; 2],
}
#[derive(Deserialize)]
struct Bank {
    event: [String; 6],
    terms: Vec<W>,
}
struct Sector {
    paper: u16,
    active: Vec<usize>,
    isp: Vec<usize>,
    corner: Powers,
    definitions: Vec<(u16, Powers)>,
}
struct Input {
    point: [String; 6],
    edges: Vec<Edge>,
    weights: Vec<W>,
}
fn mask(n: Powers) -> u16 {
    PAPER
        .iter()
        .enumerate()
        .filter(|(j, _)| n[*j] > 0)
        .fold(0, |a, (_, i)| a | 1 << (i - 1))
}
fn read(path: &str) -> Result<Vec<u8>, String> {
    std::fs::read(path).map_err(|e| format!("{path}: {e}"))
}
fn write(path: &str, v: &Value) -> Result<(), String> {
    let mut bytes = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    std::fs::write(path, bytes).map_err(|e| e.to_string())
}
fn image(s: &str, p: u64) -> Result<u64, String> {
    let q = Q::parse(s).map(Q::from).map_err(|e| e.to_string())?;
    let den = q.denom().mod_u(p as u32) as u64;
    if den == 0 {
        return Err("denominator vanishes in prime".into());
    }
    Ok(q.numer().mod_u(p as u32) as u64 * sparse::inverse(den, p) % p)
}
fn eval(v: &[String], e: u64, p: u64) -> Result<u64, String> {
    let mut c = 0;
    for s in v.iter().rev() {
        c = (c * e + image(s, p)?) % p;
    }
    Ok(c)
}
fn bounds(n: Powers, dims: &[usize], limit: i16, sign: i16, out: &mut Vec<Powers>) {
    if let Some((&j, rest)) = dims.split_first() {
        for k in 0..=limit {
            let mut v = n;
            v[j] += sign * k;
            bounds(v, rest, limit - k, sign, out);
        }
    } else {
        out.push(n);
    }
}
impl Sector {
    fn new(paper: u16) -> Result<Self, String> {
        let rows = match paper {
            87 => Some([39, 40]),
            151 => Some([53, 54]),
            211 => Some([68, 69]),
            213 => Some([70, 71]),
            214 => Some([72, 73]),
            145 | 209 | 210 | 212 => None,
            _ => return Err("unsupported D0409 proper sector".into()),
        };
        let active = PAPER
            .iter()
            .enumerate()
            .filter(|(_, n)| paper & (1 << (*n - 1)) != 0)
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let isp = (0..N).filter(|i| !active.contains(i)).collect::<Vec<_>>();
        let mut corner = [0; N];
        for &j in &active {
            corner[j] = 1;
        }
        let mut dot = corner;
        dot[6] += 1;
        let definitions = if paper == 145 {
            vec![(4, corner)]
        } else {
            rows.map(|r| vec![(r[0], corner), (r[1], dot)]).unwrap_or_default()
        };
        Ok(Self {
            paper,
            active,
            isp,
            corner,
            definitions,
        })
    }
    fn degree(&self, n: &Powers) -> (i16, i16) {
        (
            self.active.iter().map(|&i| n[i] - 1).sum(),
            self.isp.iter().map(|&i| -n[i]).sum(),
        )
    }
    fn cut(&self, n: &Powers) -> bool {
        self.active.iter().all(|&i| n[i] > 0)
    }
    fn seeds(&self, dots: i16, rank: i16, total: i16) -> Vec<Powers> {
        let mut ds = vec![];
        bounds(self.corner, &self.active, dots, 1, &mut ds);
        let mut v = vec![];
        for n in ds {
            let d = self.degree(&n).0;
            if d <= total {
                bounds(n, &self.isp, rank.min(total - d), -1, &mut v);
            }
        }
        v.sort_by_key(|n| {
            let (d, r) = self.degree(n);
            (d + r, d, r, *n)
        });
        v
    }
}
impl Input {
    fn new(path: &str) -> Result<Self, String> {
        let b: Bank = serde_json::from_slice(&read(path)?).map_err(|e| e.to_string())?;
        let s: Source =
            serde_json::from_str(include_str!("../fixtures/two-loop-gg-d0409-source.json"))
                .map_err(|e| e.to_string())?;
        let mut edges = s
            .native_graph
            .edges
            .into_iter()
            .filter(|e| !e.external)
            .collect::<Vec<_>>();
        edges.sort_by_key(|e| e.edge);
        Ok(Self {
            point: b.event,
            edges,
            weights: b.terms,
        })
    }
    fn oracle(&self, p: u64, e: u64) -> Result<reference::Reference, String> {
        let mut pt = [0; 7];
        pt[0] = (4 + p - 2 * e % p) % p;
        for (i, s) in self.point.iter().enumerate() {
            pt[i + 1] = image(s, p)?;
        }
        reference::Reference::new(reference::Mod(p), pt, &self.edges)
    }
}
fn discover(
    input: &Input,
    f: &Sector,
    dots: i16,
    rank: i16,
    total: i16,
    p: u64,
    eps: &str,
    cap: usize,
    selected: Option<&BTreeSet<usize>>,
) -> Result<Value, String> {
    let started = Instant::now();
    let e = image(eps, p)?;
    let oracle = input.oracle(p, e)?;
    if input.weights.iter().any(|t| t.powers[7] > 0) {
        return Err("positive e12 index outside the routed e12 daughter".into());
    }
    let targets = input
        .weights
        .iter()
        .filter(|t| mask(t.powers) == f.paper)
        .collect::<Vec<_>>();
    let seeds = f.seeds(dots, rank, total);
    let nm = f.definitions.len();
    let mut cols = targets.iter().map(|t| t.powers).collect::<BTreeSet<_>>();
    cols.extend(f.definitions.iter().map(|v| v.1));
    let mut raw = vec![];
    for (j, &n) in seeds.iter().enumerate() {
        for op in 0..12 {
            let sid = nm + 12 * j + op;
            if selected.is_some_and(|r| !r.contains(&sid)) {
                continue;
            }
            let mut row = oracle.row(n, op);
            row.retain(|n, _| f.cut(n));
            if !row.is_empty() {
                cols.extend(row.keys().copied());
                raw.push((sid, row.into_iter().collect::<Vec<_>>()));
            }
        }
    }
    let mut cols = cols.into_iter().collect::<Vec<_>>();
    cols.sort_by_key(|n| {
        let (d, r) = f.degree(n);
        Reverse((d, r, *n))
    });
    let ids = cols
        .iter()
        .enumerate()
        .map(|(j, &n)| (n, j))
        .collect::<BTreeMap<_, _>>();
    let first = cols.len();
    let mut solver = sparse::Echelon::new(first + nm, p);
    for (j, (_, n)) in f.definitions.iter().enumerate() {
        solver.insert(j, &vec![(ids[n], 1), (first + j, p - 1)]);
    }
    let setup = started.elapsed().as_secs_f64();
    let time = Instant::now();
    let mut processed = 0;
    for (sid, row) in &raw {
        let mut r = row
            .iter()
            .map(|(n, c)| (ids[n], *c))
            .collect::<sparse::Row>();
        r.sort_unstable_by_key(|v| v.0);
        solver.insert(*sid, &r);
        processed += 1;
        if solver.nnz > cap {
            break;
        }
    }
    let elimination = time.elapsed().as_secs_f64();
    let mut wanted = BTreeSet::new();
    let mut solved = vec![];
    let mut unsolved = vec![];
    let mut weights = [vec![], vec![]];
    for t in &targets {
        let (normal, proof) = solver.normal_trace(&vec![(ids[&t.powers], 1)]);
        wanted.extend(proof.iter().map(|x| x.0));
        if normal.iter().all(|(j, _)| *j >= first) {
            solved.push(json!({"powers":t.powers,"master_weights":normal.iter().map(|(j,c)|(f.definitions[*j-first].0,*c)).collect::<Vec<_>>()}));
        } else {
            unsolved.push(t.powers);
        }
        for (i, r) in t.coefficient.iter().enumerate() {
            let den = eval(&r.denominator, e, p)?;
            if den == 0 {
                return Err("physical regulator pole".into());
            }
            weights[i].push((
                ids[&t.powers],
                eval(&r.numerator, e, p)? * sparse::inverse(den, p) % p,
            ));
        }
    }
    let mut physical = vec![];
    for w in &weights {
        let (nf, trace) = solver.normal_trace(w);
        let cert = solver.certificate(&trace);
        let mut residual = BTreeMap::<Powers, u64>::new();
        let mut labels = vec![0; nm];
        let mut add = |n, c| {
            let x = residual.entry(n).or_default();
            *x = (*x + c) % p;
        };
        for &(sid, c) in &cert {
            if sid < nm {
                add(f.definitions[sid].1, c);
                labels[sid] = (labels[sid] + p - c) % p;
            } else {
                let z = sid - nm;
                for (n, x) in oracle.row(seeds[z / 12], z % 12) {
                    add(n, c * x % p);
                }
            }
        }
        for &(j, c) in w {
            add(cols[j], p - c);
        }
        for &(j, c) in &nf {
            if j < first {
                add(cols[j], c);
            } else {
                labels[j - first] = (labels[j - first] + c) % p;
            }
        }
        residual.retain(|_, c| *c != 0);
        if labels.iter().any(|&c| c != 0) || residual.keys().any(|n| f.cut(n)) {
            return Err("nonzero full equation certificate".into());
        }
        let tail = residual
            .into_iter()
            .map(|(n, c)| (n, p - c))
            .collect::<Vec<_>>();
        physical.push(json!({"extra_free_in_sector":nf.iter().filter(|t|t.0<first).count(),"raw_master_coefficients":nf.iter().filter(|t|t.0>=first).map(|(j,c)|(f.definitions[*j-first].0,*c)).collect::<Vec<_>>(),"proper_integrals":tail,"identity_multipliers":cert}));
    }
    let selected = solver.source_closure(&wanted);
    let selected_equations = selected
        .iter()
        .filter(|s| **s >= nm)
        .map(|s| {
            let z = *s - nm;
            (seeds[z / 12], z % 12)
        })
        .collect::<Vec<_>>();

    let defs=f.definitions.iter().map(|(row,n)|json!({"published_T1_row":row,"raw_native_indices":n,"normalization":"raw unit or singly dotted rho5=e11; published prefactors excluded"})).collect::<Vec<_>>();
    Ok(
        json!({"schema":"pp-tth.d0409.below215.ordinary.v1","source":"physical proper Q(epsilon) weights from complete native T1 sector215 reduction","event":input.point,"paper_sector":f.paper,"prime":p,"epsilon":eps,"paper_sector_mask_for_native_edges_5_through_11":[2,3,1,4,7,8,5],"edge12":"absent in this daughter, negative powers are native numerator insertions","published_definitions":defs,"seed_dots":dots,"seed_isps":rank,"seed_total":total,"seeds":seeds.len(),"nonempty_ordinary_rows":raw.len(),"processed_rows":processed,"columns":first+nm,"rank_with_master_definitions":solver.rank,"forward_nonzeros":solver.nnz,"cap":cap,"cap_reached":processed<raw.len(),"setup_seconds":setup,"elimination_seconds":elimination,"seconds":started.elapsed().as_secs_f64(),"physical_targets":targets.len(),"target_count_resolved":solved.len(),"target_count_unresolved":unsolved.len(),"resolved":solved,"unresolved":unsolved,"selected_sources":selected,"selected_ordinary_seed_and_operator":selected_equations,"physical_components":physical}),
    )
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if !(9..=10).contains(&args.len()) {
        return Err("usage: d0409_lower proper-weights.json paper-sector dots rank total prime epsilon nnz-budget output.json [subset.json]".into());
    }
    let num = |j: usize| args[j].parse::<u64>().map_err(|e| e.to_string());
    let input = Input::new(&args[0])?;
    let sector = Sector::new(num(1)? as u16)?;
    let plan = if let Some(path) = args.get(9) {
        let v: Value = serde_json::from_slice(&read(path)?).map_err(|e| e.to_string())?;
        Some(
            serde_json::from_value::<BTreeSet<usize>>(v["selected_sources"].clone())
                .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };
    let res = discover(
        &input,
        &sector,
        num(2)? as i16,
        num(3)? as i16,
        num(4)? as i16,
        num(5)?,
        &args[6],
        num(7)? as usize,
        plan.as_ref(),
    )?;
    write(&args[8], &res)?;
    println!(
        "paper {}: {}/{} targets; {} ordinary rows; rank {}, {} forward entries, {} s",
        sector.paper,
        res["target_count_resolved"],
        res["physical_targets"],
        res["processed_rows"],
        res["rank_with_master_definitions"],
        res["forward_nonzeros"],
        res["elimination_seconds"]
    );
    Ok(())
}
