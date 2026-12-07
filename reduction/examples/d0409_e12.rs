//! Exact sector-223 to 95/215 reduction for the native D0409 edge-12 face.
#[path = "d0409_e12/check.rs"]
mod check;
#[path = "d0409_e12/number.rs"]
mod number;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
use rug::{Rational as Q, ops::Pow};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    time::Instant,
};
const N: usize = 11;
type Powers = [i16; N];
type Direction = [u8; 3];
type Scalar = BTreeMap<Powers, poly::Poly>;
#[derive(Deserialize)]
struct Edge {
    edge: usize,
    loops: [i64; 2],
    shift: [i64; 4],
    massless: bool,
    external: bool,
}
#[allow(dead_code)]
#[path = "../src/d0409/reference.rs"]
mod reference;
#[derive(Deserialize)]
struct Graph {
    edges: Vec<Edge>,
}
#[derive(Deserialize)]
struct Event {
    coordinates: [String; 6],
}
#[derive(Deserialize)]
struct Source {
    native_graph: Graph,
    physical_point: Event,
}
#[derive(Deserialize)]
struct Incoming {
    native_id: String,
    helicity_index: usize,
    ordered_colour_index: usize,
    exact_kinematic_chart: [String; 6],
    rows: Vec<Entry>,
}
#[derive(Deserialize)]
struct Entry {
    powers: Powers,
    isp_monomial: Direction,
    epsilon_coefficients: [[number::Number; 2]; 3],
}
struct Lowered {
    source: Powers,
    seed: Powers,
    top: bool,
    num: Scalar,
    den: poly::Poly,
    weight: [poly::Poly; 2],
}
fn ft(n: u8) -> i64 {
    (1..=i64::from(n)).product()
}
fn bin(n: u8, k: u8) -> i64 {
    ft(n) / ft(k) / ft(n - k)
}
fn rank(d: Direction) -> u8 {
    d.iter().sum()
}
fn dim_factor(a: i16, j: u8) -> poly::Poly {
    vec![Q::from(1 - a + i16::from(j)), Q::from(-2)]
}
fn read(p: &Path) -> Result<Vec<u8>, String> {
    std::fs::read(p).map_err(|e| format!("{}: {e}", p.display()))
}
fn write(p: &Path, v: &Value) -> Result<(), String> {
    let mut b = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(p, b).map_err(|e| e.to_string())
}
fn get_q(s: &str) -> Result<Q, String> {
    Q::parse(s).map(Q::from).map_err(|e| e.to_string())
}
fn sector(p: Powers) -> u16 {
    // D1,D2,D3,D4,D5,D6,D7 have published rho numbers 2,3,1,4,7,8,5.
    [2, 3, 1, 4, 7, 8, 5]
        .iter()
        .enumerate()
        .filter(|(i, _)| p[*i] > 0)
        .map(|(_, rho)| 1u16 << (rho - 1))
        .sum()
}
fn project(row: &Entry, top: bool, constants: &[Q; 3]) -> Result<Lowered, String> {
    let u = row.isp_monomial;
    let r = rank(u);
    if row.powers[..7] != [1; 7]
        || row.powers[8..] != u.map(|a| -i16::from(a))
        || (top && row.powers[7] != 1)
        || (!top && row.powers[7] > 0)
    {
        return Err("unexpected e12 source powers".into());
    }
    let mut seed = row.powers;
    let a = if top {
        seed[6] = 2;
        seed[7] = 0;
        2i16
    } else {
        1
    };
    let mut den = poly::one();
    for j in 0..=r {
        den = poly::mul(&den, &dim_factor(a, j));
    }
    if top {
        den = poly::mul(&den, &vec![Q::from(r), Q::from(-2)]);
    }
    let mut out = Scalar::new();
    for i in 0..=u[0] {
        for j in 0..=u[1] {
            for k in 0..=u[2] {
                let v = [i, j, k];
                let h = r - rank(v);
                let mut coefficient = Q::from(if (h % 2 == 1) ^ top { -ft(h) } else { ft(h) });
                for t in 0..3 {
                    coefficient *= bin(u[t], v[t]);
                    coefficient *= constants[t].clone().pow(u32::from(u[t] - v[t]));
                }
                let mut num = vec![coefficient];
                for q in 0..rank(v) {
                    num = poly::mul(&num, &dim_factor(a, q));
                }
                let mut base = seed;
                base[8..].copy_from_slice(&v.map(|x| -i16::from(x)));
                for (raised, removed, s) in [(4, 5, 1), (6, 5, a), (6, 3, -a)] {
                    let mut n = base;
                    n[raised] += 1;
                    n[removed] -= 1;
                    poly::add(
                        out.entry(n).or_default(),
                        &poly::mul(&num, &vec![Q::from(s)]),
                    );
                }
            }
        }
    }
    out.retain(|_, c| !c.is_empty());
    if out.keys().any(|&n| ![95, 215].contains(&sector(n))) {
        return Err("unexpected daughter sector".into());
    }
    let mut weight = [vec![], vec![]];
    for pair in &row.epsilon_coefficients {
        for j in 0..2 {
            weight[j].push(pair[j].exact()?);
        }
    }
    Ok(Lowered {
        source: row.powers,
        seed,
        top,
        num: out,
        den,
        weight,
    })
}
fn main() -> Result<(), String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let out = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("fixtures"));
    let input = std::env::args_os()
        .nth(2)
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("../benchmarks"));
    let start = Instant::now();
    let physical: Source =
        serde_json::from_str(include_str!("../fixtures/two-loop-gg-d0409-source.json"))
            .map_err(|e| e.to_string())?;
    let mut edges = physical
        .native_graph
        .edges
        .into_iter()
        .filter(|e| !e.external)
        .collect::<Vec<_>>();
    edges.sort_by_key(|e| e.edge);
    let chart = physical.physical_point.coordinates;
    let c = [
        get_q(&chart[1])?,
        Q::from(1) - get_q(&chart[2])?,
        Q::from(1) - get_q(&chart[3])?,
    ];
    let mut maps = vec![];
    let mut sources = vec![];
    let mut common = poly::one();
    for (top, file) in [
        (true, "two-loop-D0409-scalar-requests.json"),
        (false, "two-loop-D0409-D8-contacts.json"),
    ] {
        let raw = read(&input.join(file))?;
        let doc: Incoming = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
        if doc.exact_kinematic_chart != chart
            || doc.native_id != "03d24d5e579365973675dfdb14728450"
            || doc.helicity_index != 5
            || doc.ordered_colour_index != 0
        {
            return Err("source event or component mismatch".into());
        }
        let mut keys = BTreeSet::new();
        let mut nz = 0;
        for row in doc.rows {
            if !keys.insert(row.powers) {
                return Err("duplicate source index".into());
            }
            let map = project(&row, top, &c)?;
            if map.weight.iter().any(|p| p.iter().any(|x| *x != 0)) {
                nz += 1;
            }
            common = poly::lcm(&common, &map.den)?;
            maps.push(map);
        }
        sources.push(json!({"file":file,"blake3":blake3::hash(&raw).to_hex().to_string(),"candidate_rows":keys.len(),"nonzero_native_weights":nz}));
    }
    let mut checks = vec![];
    for (p, e) in [(1_000_000_007, "3/20"), (1_000_000_009, "-1/14")] {
        checks.push(check::verify(&maps, &chart, &edges, p, e)?);
    }
    let mut sum = BTreeMap::<Powers, [poly::Poly; 2]>::new();
    let mut full = vec![];
    for map in &maps {
        let unit = poly::exact(&common, &map.den)?;
        let weights = map.weight.each_ref().map(|w| poly::mul(w, &unit));
        for (n, p) in &map.num {
            let pair = sum.entry(*n).or_insert_with(|| [vec![], vec![]]);
            for j in 0..2 {
                poly::add(&mut pair[j], &poly::mul(p, &weights[j]));
            }
        }
        full.push(json!({"source_powers":map.source,"e12_seed":map.seed,"source":if map.top{"top-induced"}else{"native-contact"},
            "denominator":poly::text(&map.den),"terms":map.num.iter().map(|(n,p)|(n,poly::text(p))).collect::<Vec<_>>()}));
    }
    sum.retain(|_, pair| !pair[0].is_empty() || !pair[1].is_empty());
    let mut signed = vec![];
    let mut counts = BTreeMap::<u16, usize>::new();
    let mut poles = BTreeMap::new();
    for (n, pair) in &sum {
        let common_factor = poly::gcd(&poly::gcd(&common, &pair[0]), &pair[1]);
        let den = poly::exact(&common, &common_factor)?;
        let numer = [
            poly::exact(&pair[0], &common_factor)?,
            poly::exact(&pair[1], &common_factor)?,
        ];
        let ord = den.iter().position(|x| *x != 0).unwrap();
        *counts.entry(sector(*n)).or_default() += 1;
        *poles.entry(ord).or_insert(0) += 1;
        signed.push(json!({"powers":n,"paper_sector":sector(*n),"denominator":poly::text(&den),"real_numerator":poly::text(&numer[0]),"imaginary_numerator":poly::text(&numer[1])}));
    }
    let meta = json!({"schema":"pp-tth.d0409.e12-daughter.v1","source_graph":"D0409","native_id":"03d24d5e579365973675dfdb14728450","event":chart,"component":"helicity 5, ordered colour 0, native unit coupling integrand numerator; both real and imaginary epsilon^0...epsilon^2 components retained.",
        "source_files":sources,"coordinate_order":["D1","D2","D3","D4","D5","D6","D7","D8","Z1","Z2","Z3"],"variable":"epsilon","dimension":"4-2*epsilon",
        "derivation":"For v=l+p1, v.d_l D5=D5+D6, v.d_l D6=2D6, v.d_l D7=D6+D7-D4, v.d_l Zi=Zi+2p1.Pi. D8 is independent of l. The diagonal is d-3-a_D7+rank. The only numerator-lowering terms have one less ISP power. Top-induced sources carry -1/(d-4+rank) from the eight-line Euler identity.",
        "paper_crossing":"Edges e5,e6,e7,e8,e9,e10,e11 map to rho2,rho3,rho1,rho4,rho7,rho8,rho5 after exchanging t and tbar. D8 is absent. Pinching e10 gives sector 95. Pinching e8 gives sector 215.",
        "checks":checks,"candidate_maps":maps.len(),"weighted_daughter_count":sum.len(),"weighted_by_sector":counts,"unpruned_coefficient_poles_at_epsilon_zero":poles});
    let mut all = meta.clone();
    all["maps"] = json!(full);
    write(&out.join("two-loop-gg-d0409-e12-daughters-all.json"), &all)?;
    let mut physical = meta;
    physical["terms"] = json!(signed);
    write(
        &out.join("two-loop-gg-d0409-e12-daughters-weighted.json"),
        &physical,
    )?;
    println!(
        "{}",
        json!({"candidate_maps":maps.len(),"weighted_sector_counts":counts,"weighted_poles":poles,"seconds":start.elapsed().as_secs_f64()})
    );
    Ok(())
}
