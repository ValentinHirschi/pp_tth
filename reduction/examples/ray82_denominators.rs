//! Factor the exact z denominators of an exported epsilon-affine directional matrix.
use serde::Deserialize;
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    sync::Arc,
    time::Instant,
};
use symbolica::{
    poly::{PolyVariable, factor::Factorize, polynomial::MultivariatePolynomial},
    prelude::{Integer, IntegerRing, Rational, Z},
};
#[derive(Deserialize)]
struct Map {
    schema: String,
    rows: Vec<Vec<Entry>>,
    z_functions: Vec<Function>,
}
#[derive(Deserialize)]
struct Entry {
    epsilon_numerator: Vec<usize>,
    epsilon_denominator: Vec<usize>,
}
#[derive(Deserialize)]
struct Function {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
type Factors = BTreeMap<Vec<String>, usize>;
fn factor(coeffs: &[String], vars: &Arc<Vec<PolyVariable>>) -> Result<Factors, String> {
    let mut inv = Integer::one();
    let qs = coeffs
        .iter()
        .map(|s| {
            s.parse::<rug::Rational>()
                .map(Rational::from)
                .map_err(|e| e.to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    for q in &qs {
        let b = q.denominator();
        inv = &inv * (&b / inv.gcd(&b));
    }
    let mut p = MultivariatePolynomial::<IntegerRing, u16>::new(&Z, None, vars.clone());
    for (i, q) in qs.iter().enumerate() {
        if !q.is_zero() {
            p.append_monomial(
                q.numerator() * (&inv / q.denominator()),
                &[u16::try_from(i).map_err(|e| e.to_string())?],
            );
        }
    }
    if p.is_zero() {
        return Err("zero polynomial denominator".into());
    }
    let mut pieces = Factors::new();
    let mut check = p.one();
    for (mut part, m) in p.factor() {
        check = check * &part.pow(m);
        if part.is_constant() {
            continue;
        }
        if part.lcoeff() < 0 {
            part = -part;
        }
        let content = (&part)
            .into_iter()
            .fold(Integer::zero(), |value, term| value.gcd(term.coefficient));
        let mut key = vec!["0".to_owned(); usize::from(part.degree(0)) + 1];
        for t in &part {
            key[usize::from(t.exponents[0])] = (t.coefficient / &content).to_string();
        }
        *pieces.entry(key).or_default() += m;
    }
    if check != p {
        return Err("factorization did not multiply back".into());
    }
    Ok(pieces)
}
fn main() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: ray82_denominators MATRIX.json POLES.json".into());
    }
    let bytes = fs::read(&args[0]).map_err(|e| e.to_string())?;
    let m: Map = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    if m.schema != "pp-tth-directional-rational-matrix-v1" || m.rows.len() != 82 {
        return Err("expected 82-master directional map".into());
    }
    let timer = Instant::now();
    let vars = Arc::new(vec![PolyVariable::Temporary(0)]);
    let mut cache = BTreeMap::new();
    for f in &m.z_functions {
        if !cache.contains_key(&f.denominator) {
            cache.insert(f.denominator.clone(), factor(&f.denominator, &vars)?);
        }
    }
    let mut max = Factors::new();
    let mut occurrences = BTreeMap::<Vec<String>, usize>::new();
    let mut unique = BTreeSet::new();
    let mut max_single_degree = 0;
    for e in m.rows.iter().flatten() {
        if e.epsilon_denominator.len() != 1 {
            return Err("regulator denominator depends on epsilon".into());
        }
        let d = &m.z_functions[e.epsilon_denominator[0]];
        if d.numerator != ["1"] || d.denominator != ["1"] {
            return Err("nonunit regulator denominator".into());
        }
        let mut combined = Factors::new();
        for &id in &e.epsilon_numerator {
            let den = &m
                .z_functions
                .get(id)
                .ok_or("bad z function index")?
                .denominator;
            for (a, &p) in &cache[den] {
                let pow = combined.entry(a.clone()).or_default();
                *pow = (*pow).max(p);
            }
        }
        let mut degree = 0;
        for (a, &p) in &combined {
            let pow = max.entry(a.clone()).or_default();
            *pow = (*pow).max(p);
            *occurrences.entry(a.clone()).or_default() += 1;
            degree += (a.len() - 1) * p;
        }
        max_single_degree = max_single_degree.max(degree);
        unique.insert(combined);
    }
    let mut histogram = BTreeMap::<usize, usize>::new();
    let mut common_degree = 0;
    let mut factors:Vec<_>=max.iter().map(|(poly,&power)|{let degree=poly.len()-1;common_degree+=degree*power;*histogram.entry(degree).or_default()+=1;json!({"coefficients_low_to_high":poly,"degree":degree,"largest_power":power,"matrix_entries_containing_factor":occurrences[poly]})}).collect();
    factors.sort_by_key(|q| {
        (
            q["degree"].as_u64(),
            q["coefficients_low_to_high"].to_string(),
        )
    });
    let out = json!({"schema":"pp-tth-directional-pole-factors-v1","map_blake3":blake3::hash(&bytes).to_hex().as_str(),"method":"exact univariate factorization of each distinct z denominator over Q with polynomial product verification; least common multiples across the independent powers of epsilon for each matrix entry","distinct_coefficient_denominators":cache.len(),"distinct_matrix_entry_denominators":unique.len(),"maximum_matrix_entry_denominator_degree":max_single_degree,"matrix_wide_least_common_denominator_degree":common_degree,"distinct_irreducible_factors":factors.len(),"irreducible_degree_histogram":histogram,"factors":factors,"postprocessing_seconds":timer.elapsed().as_secs_f64()});
    let mut data = serde_json::to_vec_pretty(&out).map_err(|e| e.to_string())?;
    data.push(b'\n');
    fs::write(&args[1], data).map_err(|e| e.to_string())?;
    println!(
        "{} irreducible factors, matrix-wide pole denominator degree {common_degree}",
        max.len()
    );
    Ok(())
}
