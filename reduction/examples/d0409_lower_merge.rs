//! Merge the restored ordinary D0409 daughter weights. Preserve every rational coefficient and validate at an unused field and regulator.
use rug::{Integer, Rational as Q};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
    time::Instant,
};
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_e12/weight.rs"]
mod weight;
use weight::Frac;
#[path = "d0409_lower/gcd.rs"]
mod rational_gcd;
type Powers = [i16; 11];
type Pair = [Frac; 2];
#[derive(Deserialize)]
struct Fraction {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Deserialize)]
struct Term {
    powers: Powers,
    coefficient: [Fraction; 2],
}
#[derive(Deserialize)]
struct Source {
    event: [String; 6],
    terms: Vec<Term>,
    lifting_primes: Vec<u64>,
    crt_bits: u64,
    two_unused_primes: [u64; 2],
    probes_beyond_discovery: u64,
    seconds: f64,
    regulator_denominators: Option<Value>,
}
#[derive(Deserialize)]
struct Component {
    proper_integrals: Vec<(Powers, u64)>,
}
#[derive(Deserialize)]
struct Heldout {
    event: [String; 6],
    paper_sector: u16,
    prime: u64,
    epsilon: String,
    physical_components: [Component; 2],
}
fn zero() -> Pair {
    [Frac::zero(), Frac::zero()]
}
fn load<T: serde::de::DeserializeOwned>(p: &str) -> Result<T, String> {
    serde_json::from_reader(std::io::BufReader::new(
        std::fs::File::open(p).map_err(|e| format!("{p}: {e}"))?,
    ))
    .map_err(|e| format!("{p}: {e}"))
}
fn save(p: &str, v: &Value) -> Result<(), String> {
    use std::io::Write;
    let mut f =
        std::io::BufWriter::new(std::fs::File::create(Path::new(p)).map_err(|e| e.to_string())?);
    serde_json::to_writer(&mut f, v).map_err(|e| e.to_string())?;
    writeln!(&mut f).map_err(|e| e.to_string())?;
    f.flush().map_err(|e| e.to_string())
}
fn inv(mut n: u64, p: u64) -> u64 {
    let mut e = p - 2;
    let mut z = 1;
    while e > 0 {
        if e % 2 == 1 {
            z = z * n % p;
        }
        n = n * n % p;
        e /= 2;
    }
    z
}
fn modq(q: &Q, p: u64) -> Result<u64, String> {
    let a = u64::from(q.numer().mod_u(p as u32));
    let b = u64::from(q.denom().mod_u(p as u32));
    if b == 0 {
        return Err("singular physical rational at comparison prime".into());
    }
    Ok(a * inv(b, p) % p)
}
fn evaluate(f: &Frac, x: u64, p: u64) -> Result<u64, String> {
    let v = |t: &Vec<Q>| {
        t.iter()
            .rev()
            .try_fold(0u64, |n, q| Ok::<u64, String>((n * x + modq(q, p)?) % p))
    };
    let d = v(&f.d)?;
    if d == 0 {
        return Err("singular lower coefficient at heldout regulator".into());
    }
    Ok(v(&f.n)? * inv(d, p) % p)
}
fn merge(a: &Frac, b: Frac) -> Frac {
    if a.is_zero() {
        return b;
    }
    if b.is_zero() {
        return a.clone();
    }
    let shared = rational_gcd::gcd(&a.d, &b.d);
    let a_only = poly::exact(&a.d, &shared).unwrap();
    let b_only = poly::exact(&b.d, &shared).unwrap();
    let mut n = poly::mul(&a.n, &b_only);
    poly::add(&mut n, &poly::mul(&b.n, &a_only));
    if n.is_empty() {
        return Frac::zero();
    }
    let cancel = rational_gcd::gcd(&n, &shared);
    let d = poly::mul(&a_only, &b.d);
    Frac {
        n: poly::exact(&n, &cancel).unwrap(),
        d: poly::exact(&d, &cancel).unwrap(),
    }
}
// A primitive polynomial over Z times a positive rational scale encodes the entire numerator.
fn pack_poly(p: &[Q]) -> (String, Vec<String>) {
    if p.is_empty() {
        return ("0".into(), vec![]);
    }
    let den = p.iter().fold(Integer::from(1), |v, q| v.lcm(q.denom()));
    let mut integers = p
        .iter()
        .map(|q| Integer::from(&den / q.denom()) * q.numer())
        .collect::<Vec<Integer>>();
    let g = integers.iter().fold(Integer::new(), |v, n| v.gcd(n));
    for n in &mut integers {
        *n /= &g;
    }
    (
        Q::from((g, den)).to_string(),
        integers.iter().map(ToString::to_string).collect(),
    )
}
fn mask(n: &Powers) -> Result<u16, String> {
    if n[7] > 0 {
        return Err("positive native edge 12 index in the routed proper family".into());
    }
    Ok([2, 3, 1, 4, 7, 8, 5]
        .into_iter()
        .zip(n)
        .filter(|(_, v)| **v > 0)
        .fold(0, |a, (j, _)| a | 1 << (j - 1)))
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() < 5 || a.len() % 2 != 1 {
        return Err("usage: d0409_lower_merge packed.json full.json metrics.json <independent-plan.json exact-tail.json>...".into());
    }
    let start = Instant::now();
    let mut sums = BTreeMap::<Powers, Pair>::new();
    let mut expected = BTreeMap::<Powers, [u64; 2]>::new();
    let mut inputs = BTreeMap::new();
    let mut event = None;
    let mut config = None;
    let mut ninputs = 0;
    let mut sectors = BTreeSet::new();
    for paths in a[3..].chunks_exact(2) {
        let control: Heldout = load(&paths[0])?;
        let src: Source = load(&paths[1])?;
        if control.event != src.event
            || event.as_ref().is_some_and(|e| e != &control.event)
            || config
                .as_ref()
                .is_some_and(|x| x != &(control.prime, control.epsilon.clone()))
        {
            return Err("mismatched physical event, holdout field or regulator".into());
        }
        if src.lifting_primes.contains(&control.prime)
            || src.two_unused_primes.contains(&control.prime)
        {
            return Err("requested independent field was previously used in lifting".into());
        }
        event = Some(src.event);
        config = Some((control.prime, control.epsilon));
        let p = control.prime;
        if !sectors.insert(control.paper_sector) {
            return Err("duplicate source sector".into());
        }
        for (lane, c) in control.physical_components.into_iter().enumerate() {
            for (n, v) in c.proper_integrals {
                let z = expected.entry(n).or_default();
                z[lane] = (z[lane] + v) % p;
            }
        }
        inputs.insert(control.paper_sector,json!({"proper_terms":src.terms.len(),"CRT_primes":src.lifting_primes.len(),"CRT_bits":src.crt_bits,"regulator_attempts_beyond_three_field_discovery":src.probes_beyond_discovery,"lift_seconds":src.seconds,"extra_denominator_lifting":src.regulator_denominators}));
        ninputs += src.terms.len();
        for t in src.terms {
            let parent = control.paper_sector;
            let child = mask(&t.powers)?;
            if child == parent || child & !parent != 0 {
                return Err("tail is outside the genuine proper sector lattice".into());
            }
            let z = sums.entry(t.powers).or_insert_with(zero);
            for (i, c) in t.coefficient.into_iter().enumerate() {
                let r = Frac {
                    n: poly::from_strings(&c.numerator)?,
                    d: poly::from_strings(&c.denominator)?,
                };
                z[i] = merge(&z[i], r);
            }
        }
    }
    let (p, eps) = config.unwrap();
    let x = modq(&Q::from(Q::parse(&eps).map_err(|e| e.to_string())?), p)?;
    let before = sums.len();
    sums.retain(|_, c| c.iter().any(|z| !z.is_zero()));
    let mut terms = vec![];
    let mut packed = vec![];
    let mut denids = BTreeMap::<Vec<Q>, usize>::new();
    let mut denominators = vec![];
    let mut histogram = BTreeMap::<u16, usize>::new();
    let mut depth = BTreeMap::<usize, usize>::new();
    let mut checked = BTreeSet::new();
    for (n, c) in &sums {
        let actual = [evaluate(&c[0], x, p)?, evaluate(&c[1], x, p)?];
        if expected.get(n).copied().unwrap_or_default() != actual {
            return Err(format!(
                "independent fully uncut original-row control disagrees at {n:?}"
            ));
        }
        checked.insert(*n);
        *histogram.entry(mask(n)?).or_default() += 1;
        *depth
            .entry(
                c.iter()
                    .filter(|z| !z.is_zero())
                    .map(Frac::pole)
                    .max()
                    .unwrap(),
            )
            .or_default() += 1;
        let mut enc = vec![];
        let mut raw = vec![];
        for z in c {
            let id = *denids.entry(z.d.clone()).or_insert_with(|| {
                let k = denominators.len();
                denominators.push(poly::text(&z.d));
                k
            });
            let (scale, integer) = pack_poly(&z.n);
            enc.push(json!([id, scale, integer]));
            raw.push(json!({"numerator":poly::text(&z.n),"denominator":poly::text(&z.d),"pole_order_at_zero":z.pole()}));
        }
        terms.push(json!({"powers":n,"coefficient":raw}));
        packed.push(json!([n, enc]));
    }
    if expected
        .iter()
        .any(|(n, v)| !checked.contains(n) && *v != [0, 0])
    {
        return Err("independent uncut replay has an extra column".into());
    }
    let common = json!({"schema":"pp-tth.d0409.below215.merged.v1","event":event,"integral_order":"native D1 through D8 followed by Z1, Z2, Z3; D8 is nonpositive on the crossed seven-line daughter","regulator":"epsilon with D=4-2 epsilon","input_parent_sectors":sectors,"merged_from_individual_proper_terms":ninputs,"exactly_cancelled_by_merging":before-sums.len(),"proper_integrals":sums.len(),"per_mask_counts":histogram,"required_input_epsilon_depth_counts_for_finite_part":depth,"independent_numeric_verification":{"prime":p,"epsilon":eps,"full_complex_coefficients":sums.len(),"source":"sum of fresh ordinary uncut differentiation certificates with separately checked seeds, target maps and all proper integrals"}});
    let mut full = common.clone();
    full["terms"] = json!(terms);
    save(&a[1], &full)?;
    let mut compact = common.clone();
    compact["schema"] = json!("pp-tth.d0409.below215.exact-packed.v1");
    compact["encoding"] = json!(
        "Each entry is [eleven signed indices,[real,imaginary]]. A component [denominator_id,rational_scale,integer_numerator] represents rational_scale * integer_numerator(epsilon) / denominators[denominator_id](epsilon). All polynomial arrays are in ascending regulator powers. Empty numerators represent exact zero."
    );
    compact["denominators"] = json!(denominators);
    compact["terms"] = json!(packed);
    save(&a[0], &compact)?;
    let mut metrics = common;
    metrics["source_lift_counts"] = json!(inputs);
    metrics["distinct_regulator_denominators"] = json!(denids.len());
    metrics["merge_validate_encode_seconds"] = json!(start.elapsed().as_secs_f64());
    save(&a[2], &metrics)?;
    println!("{}", serde_json::to_string(&metrics).unwrap());
    Ok(())
}
