//! Full light-triangle class of D0409/D0410: ordinary reduction of the native targets produced by the
//! exact Euler and (l+p1) light-triangle identities (reduction/cluster/d0409_full_triangle.py).
//! `t1-plan` reduces sub-95 bubble words (e10 cancelled) and sub-215 triangle words (no e8, no e12)
//! jointly in one T1 system over the union of both sector lattices; `t2-plan` reduces e9-cancelled
//! words without e8 natively in T2. The archived plan and fit modules are used unchanged.
use rug::Rational as Q;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    cmp::Reverse,
    collections::{BTreeMap, BTreeSet},
    path::Path,
    time::Instant,
};
#[path = "d0409_lower/deep_fit.rs"]
mod deep_fit;
#[path = "d0409_lower/deep_plan.rs"]
mod plan;
#[path = "../src/d0409/reference.rs"]
#[allow(dead_code)]
mod reference;
#[path = "d0409_e12/regulator.rs"]
#[allow(dead_code)]
mod regulator;
#[path = "d0409_e12/sparse.rs"]
#[allow(dead_code)]
mod sparse;
const N: usize = 11;
type Powers = [i16; N];
#[derive(Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
enum Family {
    #[default]
    T1,
    T2,
}
impl Family {
    fn t1(&self) -> bool {
        *self == Self::T1
    }
    fn rhos(self) -> [usize; 8] {
        match self {
            Self::T1 => [2, 3, 1, 4, 7, 8, 5, 0],
            Self::T2 => [3, 4, 2, 0, 0, 5, 6, 1],
        }
    }
}
const T2_SECTORS: [u16; 14] = [63, 55, 59, 61, 62, 51, 53, 54, 57, 58, 60, 50, 52, 56];
const ALL_PROPER_SECTORS: [u16; 19] = [
    87, 151, 211, 213, 214, 83, 85, 86, 147, 149, 150, 209, 210, 212, 82, 84, 145, 146, 148,
];
const SECTORS: [u16; 13] = [83, 85, 86, 147, 149, 150, 210, 212, 82, 84, 145, 146, 148];
// Union of the proper sub-95 and sub-215 T1 lattices, parents before daughters.
const S95_SECTORS: [u16; 25] = [
    214, 213, 211, 94, 93, 91, 87, 151, 210, 212, 209, 92, 90, 89, 83, 85, 86, 147, 149, 150, 82,
    84, 145, 146, 148,
];
#[derive(Deserialize)]
struct Source {
    native_graph: Graph,
}
#[derive(Deserialize)]
struct Graph {
    edges: Vec<Edge>,
}
#[derive(Deserialize)]
struct Edge {
    edge: usize,
    loops: [i64; 2],
    shift: [i64; 4],
    massless: bool,
    external: bool,
}
#[derive(Deserialize)]
struct Term {
    powers: Powers,
    coefficient: [Weight; 2],
}
#[derive(Deserialize)]
struct Weight {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Deserialize)]
struct Input {
    event: [String; 6],
    terms: Vec<Term>,
}
#[derive(Serialize, Deserialize, Clone)]
struct Def {
    key: String,
    terms: Vec<(Powers, i32)>,
}
#[derive(Serialize, Deserialize)]
struct SectorPlan {
    paper_sector: u16,
    definitions: Vec<Def>,
    incoming_targets: Vec<Powers>,
    selected_ordinary_seed_and_operator: Vec<(Powers, usize)>,
    all_selected_raw_proper_columns: Vec<Powers>,
    attempts: Vec<Value>,
}
#[derive(Serialize, Deserialize)]
struct Campaign {
    #[serde(default, skip_serializing_if = "Family::t1")]
    family: Family,
    #[serde(default)]
    all_proper: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    s95: bool,
    event: [String; 6],
    prime: u64,
    epsilon: String,
    input_targets: usize,
    scaleless: usize,
    other_completed_209: usize,
    sectors: Vec<SectorPlan>,
    seconds: f64,
}
fn load<T: serde::de::DeserializeOwned>(p: &str) -> Result<T, String> {
    serde_json::from_reader(std::io::BufReader::new(
        std::fs::File::open(p).map_err(|e| format!("{p}: {e}"))?,
    ))
    .map_err(|e| format!("{p}: {e}"))
}
fn write<T: Serialize>(p: &str, v: &T) -> Result<(), String> {
    use std::io::Write;
    let mut w =
        std::io::BufWriter::new(std::fs::File::create(Path::new(p)).map_err(|e| e.to_string())?);
    serde_json::to_writer(&mut w, v).map_err(|e| e.to_string())?;
    w.write_all(b"\n").map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())
}
fn mask(n: &Powers, family: Family) -> Result<u16, String> {
    let rhos = family.rhos();
    if n[8..].iter().any(|&c| c > 0) || rhos.iter().zip(n).any(|(&r, &k)| r == 0 && k > 0) {
        return Err(format!("outside signed descendant scalar family {n:?}"));
    }
    Ok(rhos
        .iter()
        .zip(n)
        .filter(|(_, x)| **x > 0)
        .fold(0, |m, (&r, _)| m | 1 << (r - 1)))
}
fn is_zero(m: u16, family: Family) -> bool {
    let active = |r: u16| (m >> (r - 1)) & 1 != 0;
    if m.count_ones() <= 2 || !active(5) || !(1..=4).any(active) {
        return true;
    }
    match family {
        Family::T1 => (!active(7) && !active(8)) || matches!(m, 81 | 88),
        Family::T2 => !active(6) || m == 49,
    }
}
fn image(q: &Q, p: u64) -> Result<u64, String> {
    let a = u64::from(q.numer().mod_u(p as u32));
    let b = u64::from(q.denom().mod_u(p as u32));
    if b == 0 {
        return Err("bad physical prime".into());
    }
    Ok(a * sparse::inverse(b, p) % p)
}
fn q(s: &str) -> Result<Q, String> {
    Q::parse(s).map(Q::from).map_err(|e| e.to_string())
}
fn verify_prime(p: u64) -> Result<(), String> {
    if p < 5
        || p >= 1u64 << 31
        || p % 2 == 0
        || (3u64..)
            .step_by(2)
            .take_while(|v| v * v <= p)
            .any(|v| p % v == 0)
    {
        return Err(format!("expected an odd prime between 5 and 2^31, got {p}"));
    }
    Ok(())
}
fn oracle(point: &[String; 6], p: u64, e: u64) -> Result<reference::Reference, String> {
    verify_prime(p)?;
    let src: Source =
        serde_json::from_str(include_str!("../fixtures/two-loop-gg-d0409-source.json"))
            .map_err(|e| e.to_string())?;
    let mut edges = src
        .native_graph
        .edges
        .into_iter()
        .filter(|e| !e.external)
        .collect::<Vec<_>>();
    edges.sort_by_key(|e| e.edge);
    let mut chart = [0; 7];
    chart[0] = (4 + p - 2 * e % p) % p;
    for (i, z) in point.iter().enumerate() {
        chart[i + 1] = image(&q(z)?, p)?;
    }
    reference::Reference::new(reference::Mod(p), chart, &edges)
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    match args.first().map(|s| s.as_str()) {
        Some("t1-plan" | "t2-plan") if args.len() == 6 => {
            plan::discover(
                &args[1],
                args[2].parse::<u64>().map_err(|e| e.to_string())?,
                &args[3],
                args[4].parse::<usize>().map_err(|e| e.to_string())?,
                &args[5],
                args[0] == "t1-plan",
                args[0] == "t1-plan",
                if args[0] == "t2-plan" {
                    Family::T2
                } else {
                    Family::T1
                },
                &[],
            )
        }
        Some("fit") if args.len() == 5 => deep_fit::run(
            &args[1],
            &args[2],
            args[3].parse::<usize>().map_err(|e| e.to_string())?,
            &args[4],
        ),
        Some("at") if args.len() == 6 => deep_fit::at(
            &args[1],
            &args[2],
            args[3].parse::<u64>().map_err(|e| e.to_string())?,
            &args[4],
            &args[5],
        ),
        _ => Err("usage: d0409_full_triangle t1-plan|t2-plan targets.json prime epsilon nnz-cap plan.json | fit targets.json plan.json budget out.json | at targets.json plan.json prime epsilon out.json".into()),
    }
}
