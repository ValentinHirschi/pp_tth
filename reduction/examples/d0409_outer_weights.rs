//! Compose the D0409 e9 massless-bubble moments, physical coefficients, and exact fractional outer recurrences.
#[path = "d0409_e12/number.rs"]
mod number;
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
use poly::{Poly, add, affine_d, eval, exact, factors, from_strings, gcd, lcm, mul, one, text};
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
    time::Instant,
};
type Outer = [i8; 5];
type Powers = [i16; 11];
type ScalarMap = BTreeMap<Outer, Poly>;
#[derive(Deserialize)]
struct ScalarRow {
    isp_monomial: [u8; 3],
    powers: Option<Powers>,
    denominator_factors_d_plus: Vec<i32>,
    terms: Vec<(Outer, Vec<String>)>,
}
#[derive(Deserialize)]
struct ScalarFile {
    event: [String; 6],
    source_numerator_blake3: String,
    rows: Vec<ScalarRow>,
}
#[derive(Deserialize)]
struct WRow {
    powers: Powers,
    epsilon_coefficients: [[number::Number; 2]; 3],
}
#[derive(Deserialize)]
struct Weights {
    native_id: String,
    helicity_index: usize,
    ordered_colour_index: usize,
    rows: Vec<WRow>,
}
#[derive(Deserialize)]
struct Rule {
    target: Outer,
    terms: Vec<RTerm>,
}
#[derive(Deserialize)]
struct RTerm {
    powers: Outer,
    numerator: Vec<String>,
    denominator: Vec<String>,
    value_at_regulator: String,
}
#[derive(Deserialize)]
struct Event {
    coordinates: [String; 6],
}
#[derive(Deserialize)]
struct Recurrence {
    event: Event,
    regulator: String,
    rows: Vec<Rule>,
}
struct Lane {
    source: String,
    name: &'static str,
    raw: ScalarFile,
    weights: BTreeMap<Powers, [Poly; 2]>,
    paths: [String; 2],
}
fn read(p: &Path) -> Result<Vec<u8>, String> {
    std::fs::read(p).map_err(|e| format!("{}: {e}", p.display()))
}
fn digest(buf: &[u8]) -> String {
    blake3::hash(buf).to_hex().to_string()
}
fn read_lane(map: &Path, w: &Path, name: &'static str) -> Result<Lane, String> {
    let raw = read(map)?;
    let input = read(w)?;
    let source = digest(&raw);
    let data: ScalarFile = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let weights: Weights = serde_json::from_slice(&input).map_err(|e| e.to_string())?;
    if weights.native_id != "03d24d5e579365973675dfdb14728450"
        || weights.helicity_index != 5
        || weights.ordered_colour_index != 0
        || data.source_numerator_blake3 != digest(&input)
    {
        return Err(format!("{name} source identity mismatch"));
    }
    let mut by_key = BTreeMap::new();
    for r in weights.rows {
        let mut pair = [vec![], vec![]];
        for v in r.epsilon_coefficients {
            for k in 0..2 {
                pair[k].push(v[k].exact()?);
            }
        }
        if by_key.insert(r.powers, pair).is_some() {
            return Err("duplicate native numerator weight".into());
        }
    }
    if by_key.len() != data.rows.len() {
        return Err("incomplete projected monomial bank".into());
    }
    Ok(Lane {
        source,
        name,
        raw: data,
        weights: by_key,
        paths: [
            map.file_name().unwrap().to_string_lossy().into_owned(),
            w.file_name().unwrap().to_string_lossy().into_owned(),
        ],
    })
}
fn archive(path: &Path, v: &Value) -> Result<(), String> {
    let mut buf = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    buf.push(b'\n');
    std::fs::write(path, buf).map_err(|e| e.to_string())
}
fn key(row: &ScalarRow) -> Powers {
    row.powers.unwrap_or_else(|| {
        let mut p = [1; 11];
        for (j, a) in row.isp_monomial.iter().enumerate() {
            p[8 + j] = -i16::from(*a);
        }
        p
    })
}
fn unit(k: Outer) -> bool {
    k[1..] == [1, 1, 1, 1]
}
fn test_value(k: Outer, seed: i32) -> Q {
    let n = k.iter().enumerate().fold(seed as i64, |a, (i, &v)| {
        a + (i as i64 + 3) * i64::from(v) * i64::from(v + 2)
    });
    Q::from((n * n - 3 * n + seed as i64, 97 + seed))
}
struct OuterRules {
    den: Poly,
    u2_residues: BTreeMap<Outer, Q>,
    image: BTreeMap<Outer, ScalarMap>,
    values: BTreeMap<Outer, Vec<(Outer, [Q; 2])>>,
}
fn prepare(
    mut src: Recurrence,
    regulators: &[Q; 2],
    chart: &[String; 6],
) -> Result<OuterRules, String> {
    let crossed = [0, 1, 3, 2, 5, 4].map(|i| chart[i].clone());
    if src.event.coordinates != crossed {
        return Err("crossed D108 event does not match the signed D0409 chart".into());
    }
    let mut e = one();
    let mut parsed = BTreeMap::new();
    let mut u2_residues = BTreeMap::new();
    let mut values = BTreeMap::new();
    src.rows.sort_by_key(|r| r.target);
    for row in src
        .rows
        .into_iter()
        .filter(|r| (-4..=2).contains(&r.target[0]))
    {
        if !unit(row.target) || values.contains_key(&row.target) {
            return Err("bad or duplicate full-spectator recurrence target".into());
        }
        let mut terms = vec![];
        let mut scalar = vec![];
        for term in row.terms {
            let a = from_strings(&term.numerator)?;
            let b = from_strings(&term.denominator)?;
            let v = Q::parse(&term.value_at_regulator)
                .map(Q::from)
                .map_err(|e| e.to_string())?;
            if b.is_empty()
                || eval(&a, &regulators[0]) != v.clone() * eval(&b, &regulators[0])
                || eval(&b, &regulators[0]) == 0
                || eval(&b, &regulators[1]) == 0
            {
                return Err("stored recurrence coefficient failed its regulator check".into());
            }
            if row.target[0] == 2 {
                let order = b.iter().position(|x| *x != 0).unwrap();
                if order > 1 {
                    return Err(
                        "outer U2 has more than a simple denominator pole at the origin".into(),
                    );
                }
                let residue = if order == 1 {
                    a.first().cloned().unwrap_or_default() / &b[1]
                } else {
                    Q::new()
                };
                u2_residues.insert(term.powers, residue);
            }
            if unit(term.powers) && ![-1, 0].contains(&term.powers[0]) {
                return Err("recurrence retained an uneliminated central corner".into());
            }
            e = lcm(&e, &b)?;
            scalar.push((
                term.powers,
                [v, eval(&a, &regulators[1]) / eval(&b, &regulators[1])],
            ));
            terms.push((term.powers, a, b));
        }
        parsed.insert(row.target, terms);
        values.insert(row.target, scalar);
    }
    if parsed.len() != 7 {
        return Err("all seven central substitutions c=-4 through 2 are required".into());
    }
    let mut image = BTreeMap::new();
    for (k, terms) in parsed {
        let mut row = BTreeMap::new();
        for (s, a, b) in terms {
            if row.insert(s, mul(&a, &exact(&e, &b)?)).is_some() {
                return Err("duplicate substituted powers".into());
            }
        }
        image.insert(k, row);
    }
    Ok(OuterRules {
        den: e,
        u2_residues,
        image,
        values,
    })
}
fn compose(
    row: &ScalarRow,
    rules: &OuterRules,
    regulators: &[Q; 2],
) -> Result<(ScalarMap, [[Q; 2]; 2]), String> {
    let mut out = ScalarMap::new();
    let mut held: [[Q; 2]; 2] = std::array::from_fn(|_| [Q::new(), Q::new()]);
    for (k, s) in &row.terms {
        let dpoly = from_strings(s)?;
        let a = affine_d(&dpoly);
        if unit(*k) {
            let rule = rules
                .image
                .get(k)
                .ok_or_else(|| format!("missing full-spectator rule {k:?}"))?;
            for (m, b) in rule {
                add(out.entry(*m).or_default(), &mul(&a, b));
            }
        } else {
            add(out.entry(*k).or_default(), &mul(&a, &rules.den));
        }
        for (j, e) in regulators.iter().enumerate() {
            let av = eval(&dpoly, &(Q::from(4) - e.clone() * 2));
            for (i, v) in held[j].iter_mut().enumerate() {
                let seed = 11 + 2 * i as i32;
                let sub = if unit(*k) {
                    rules.values[k]
                        .iter()
                        .map(|(n, c)| c[j].clone() * test_value(*n, seed))
                        .sum()
                } else {
                    test_value(*k, seed)
                };
                *v += av.clone() * sub;
            }
        }
    }
    out.retain(|_, p| !p.is_empty());
    for (j, e) in regulators.iter().enumerate() {
        let src = eval(&factors(&row.denominator_factors_d_plus), e);
        for (i, v) in held[j].iter_mut().enumerate() {
            let check: Q = out
                .iter()
                .map(|(k, p)| eval(p, e) * test_value(*k, 11 + 2 * i as i32))
                .sum();
            if check != v.clone() * eval(&rules.den, e) {
                return Err("composed scalar image fails direct substitution".into());
            }
            *v /= &src;
        }
    }
    Ok((out, held))
}
fn main() -> Result<(), String> {
    let args = std::env::args_os()
        .skip(1)
        .map(PathBuf::from)
        .collect::<Vec<_>>();
    if !(5..=6).contains(&args.len()) {
        return Err("usage: d0409_outer_weights top-all.json contacts-all.json seven-corners.json all-basis-output.json weighted-output.json [signed-input-dir]".into());
    }
    let root = args
        .get(5)
        .cloned()
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../benchmarks"));
    let top = read_lane(
        &args[0],
        &root.join("two-loop-D0409-scalar-requests.json"),
        "top-induced",
    )?;
    let contact = read_lane(
        &args[1],
        &root.join("two-loop-D0409-D5-contacts.json"),
        "native-contact",
    )?;
    if top.raw.event != contact.raw.event {
        return Err("mismatched tensor chart".into());
    }
    let raw = read(&args[2])?;
    let rec: Recurrence = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let epsilon = Q::parse(&rec.regulator)
        .map(Q::from)
        .map_err(|e| e.to_string())?;
    let regulators = [epsilon.clone(), Q::from((-2, 7))];
    let rules = prepare(rec, &regulators, &top.raw.event)?;
    let all = [top, contact];
    let mut tensor_lcm = one();
    for lane in &all {
        for row in &lane.raw.rows {
            tensor_lcm = lcm(&tensor_lcm, &factors(&row.denominator_factors_d_plus))?;
        }
    }
    let denom = mul(&tensor_lcm, &rules.den);
    let mut weighted = BTreeMap::<Outer, [Poly; 2]>::new();
    let mut basis = vec![];
    let mut expected: [[[Q; 2]; 2]; 2] =
        std::array::from_fn(|_| std::array::from_fn(|_| [Q::new(), Q::new()]));
    let mut lane_stats = vec![];
    let started = Instant::now();
    for lane in &all {
        let mut count = 0;
        let mut nonzero_weights = 0;
        for row in &lane.raw.rows {
            let k = key(row);
            let w = lane.weights.get(&k).ok_or("missing physical coefficient")?;
            if w.iter().any(|p| p.iter().any(|c| *c != 0)) {
                nonzero_weights += 1;
            }
            let row_den = factors(&row.denominator_factors_d_plus);
            let scalar = exact(&tensor_lcm, &row_den)?;
            let (image, checks) = compose(row, &rules, &regulators)?;
            let weight = [mul(&w[0], &scalar), mul(&w[1], &scalar)];
            for (r, reg) in regulators.iter().enumerate() {
                for (j, component) in w.iter().enumerate() {
                    for (i, check) in checks[r].iter().enumerate() {
                        expected[r][i][j] += eval(component, reg) * check;
                    }
                }
            }
            for (n, p) in &image {
                let sum = weighted.entry(*n).or_insert_with(|| [vec![], vec![]]);
                for j in 0..2 {
                    add(&mut sum[j], &mul(p, &weight[j]));
                }
            }
            count += image.len();
            basis.push(json!({"lane":lane.name,"source_powers":k,"denominator":text(&mul(&row_den,&rules.den)),
                "terms":image.iter().map(|(n,p)|(n,text(p))).collect::<Vec<_>>()}));
        }
        lane_stats.push(json!({"lane":lane.name,"potential_rows":lane.raw.rows.len(),"numerically_nonzero_native_weights":nonzero_weights,"composed_terms":count,"source_blake3":lane.source,"source_filenames":lane.paths}));
    }
    weighted.retain(|_, pair| !pair[0].is_empty() || !pair[1].is_empty());
    for (r, e) in regulators.iter().enumerate() {
        for (i, vector) in expected[r].iter().enumerate() {
            for (j, v) in vector.iter().enumerate() {
                let actual: Q = weighted
                    .iter()
                    .map(|(n, p)| eval(&p[j], e) * test_value(*n, 11 + 2 * i as i32))
                    .sum();
                if actual != v.clone() * eval(&denom, e) {
                    return Err("complex weighted sum failed direct substitution".into());
                }
            }
        }
    }
    // The only potential second pole comes from the rank-zero Euler divisor: (1/epsilon-2) * U2.
    let corner = [1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0];
    let corner_weight = &all[0].weights[&corner];
    if rules
        .u2_residues
        .iter()
        .any(|(k, v)| *v != 0 && !weighted.contains_key(k))
    {
        return Err("lost U2 residue in the physical assignment".into());
    }
    let mut vals = vec![];
    let mut reduced = vec![];
    for (k, p) in &weighted {
        let common = gcd(&gcd(&denom, &p[0]), &p[1]);
        let b = exact(&denom, &common)?;
        let a = [exact(&p[0], &common)?, exact(&p[1], &common)?];
        if eval(&b, &epsilon) == 0 || eval(&b, &regulators[1]) == 0 {
            return Err("singular reported regulator".into());
        }
        let order = b.iter().position(|x| *x != 0).unwrap();
        for j in 0..2 {
            let observed = if order == 2 {
                a[j].first().cloned().unwrap_or_default() / &b[2]
            } else {
                Q::new()
            };
            let predicted =
                rules.u2_residues.get(k).cloned().unwrap_or_default() * &corner_weight[j][0];
            if order > 2 || observed != predicted {
                return Err(
                    "rank-zero source does not fully account for a double coefficient pole".into(),
                );
            }
        }
        vals.push(json!([
            k,
            [
                (eval(&a[0], &epsilon) / eval(&b, &epsilon)).to_string(),
                (eval(&a[1], &epsilon) / eval(&b, &epsilon)).to_string()
            ]
        ]));
        reduced.push(json!({"powers":k,"denominator":text(&b),"real_numerator":text(&a[0]),"imaginary_numerator":text(&a[1])}));
    }
    let provenance = json!({"schema":"pp-tth.d0409.e9-composed-scalar.v1","graph":"03d24d5e579365973675dfdb14728450","event":all[0].raw.event,"outer_order":["e8","e5","e6","e7","e12"],"variable":"epsilon","d":"4-2*epsilon","ordered_colour":0,"helicity_index":5,"lanes":lane_stats,"recurrence_blake3":digest(&raw),
        "normalization":"Native signed D0409 ordered-colour component with unit strong/Yukawa couplings. Includes original e9 contact terms and both e9 pinches induced by the eight-line IBP. The common B(1,1;X) is factored out. Coefficients multiply unresolved outer master candidates. The e12 pinch from the same IBP and contact sectors away from the retained face require their own reductions.",
        "physical_input_precision":"The real and imaginary coefficients are the exact binary64 values parsed from the archived native numerator. Their source finite precision limits the physical accuracy. No numerical pruning of small or zero components.",
        "validation":"Every monomial is checked at each combination of two synthetic assignments to unresolved integrals and regulators -1/3 and -2/7. The first regulator uses the independent tabulated recurrence values. The second evaluates the uncombined recurrence directly. Each real and imaginary physical sum is checked in all four cases. The inner tensor map has separate exact Feynman-parameter verification.",
        "regulator":epsilon.to_string(),"check_regulators":regulators.each_ref().map(ToString::to_string),"individual_checks":basis.len()*4,"physically_weighted_checks":8,"basis_rows":basis.len(),"weighted_scalar_integrals":weighted.len(),"surviving_full_spectator_powers":weighted.keys().filter(|n|unit(**n)).collect::<Vec<_>>()});
    let mut detail = provenance.clone();
    detail["rows"] = json!(basis);
    archive(&args[3], &detail)?;
    let mut physical = provenance;
    physical["terms"] = json!(reduced);
    physical["values_at_regulator"] = json!(vals);
    archive(&args[4], &physical)?;
    println!(
        "{}",
        json!({"scalar_powers":weighted.len(),"input_rows":basis.len(),"seconds":started.elapsed().as_secs_f64(),"regulator":epsilon.to_string()})
    );
    Ok(())
}
