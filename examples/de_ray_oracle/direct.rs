use super::*;
use serde::Deserialize;
type Function = RationalPolynomial<IntegerRing, u16>;
#[derive(Deserialize)]
struct ZFunction {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Deserialize)]
struct Entry {
    column: usize,
    epsilon_numerator: Vec<usize>,
    epsilon_denominator: Vec<usize>,
}
#[derive(Deserialize)]
struct Map {
    schema: String,
    origin: [i64; 5],
    direction: [String; 5],
    higgs_mass_squared: String,
    master_basis: Vec<ScalarSector>,
    rows: Vec<Vec<Entry>>,
    z_functions: Vec<ZFunction>,
}
fn evaluate_poly(
    field: &RationalPolynomialField<IntegerRing, u16>,
    cs: impl DoubleEndedIterator<Item = Function>,
    x: &Function,
) -> Function {
    cs.rev()
        .fold(field.zero(), |s, c| field.add(&field.mul(&s, x), &c))
}
pub(super) fn verify(
    c: &SectorCatalog,
    basis: &[ScalarSector],
    path: &Path,
    report: &Path,
) -> Result<(), String> {
    let boxed = fs::read(path).map_err(|e| e.to_string())?;
    let m: Map = serde_json::from_slice(&boxed).map_err(|e| e.to_string())?;
    if m.schema != "pp-tth-directional-rational-matrix-v1"
        || m.origin != ANCHOR
        || m.direction != ["1", "1/3", "-1/4", "1/5", "-1/6"]
        || m.higgs_mass_squared != "12/23"
        || m.master_basis != basis
        || m.rows.len() != 82
    {
        return Err("incompatible directional map".into());
    }
    let f = RationalPolynomialField::new(Z);
    let poly = |a: Atom| a.to_rational_polynomial(&Q, &Z, None);
    let z_name = symbol!("pp_tth::ray82_z");
    let eps_name = symbol!("pp_tth::ray82_epsilon");
    let z = poly(Atom::var(z_name));
    let eps = poly(Atom::var(eps_name));
    let start = Instant::now();
    let (x, v) = chart(&f, &z);
    let d = f.sub(&f.nth(4.into()), &f.mul(&f.nth(2.into()), &eps));
    let (_, mut direct) = matrix(c, f.clone(), x.clone(), d, &v, Some(basis))?;
    let direct_seconds = start.elapsed().as_secs_f64();
    let nonzero = direct.len();
    let mut denominator_degrees = BTreeMap::<String, usize>::new();
    for coefficient in direct.values() {
        let den = &coefficient.denominator;
        let deg = |name| {
            den.get_vars_ref()
                .iter()
                .position(|v| *v == PolyVariable::Symbol(name))
                .map(|id| den.degree(id))
                .unwrap_or(0)
        };
        *denominator_degrees
            .entry(format!("{},{}", deg(z_name), deg(eps_name)))
            .or_default() += 1;
    }
    let independent_start = Instant::now();
    let two_point_rows = super::bubbles::verify(&f, &x, &v, &eps, basis, &direct)?;
    let two_point_seconds = independent_start.elapsed().as_secs_f64();
    let subsector_start = Instant::now();
    let momentum = super::subsectors::verify(&f, &x, &v, &eps, basis, &direct)?;
    let subsector_seconds = subsector_start.elapsed().as_secs_f64();
    eprintln!("complete direct rational field coefficients in {direct_seconds:.3} s");
    let test = Instant::now();
    let zfuncs = m
        .z_functions
        .iter()
        .map(|a| {
            let eval = |s: &[String]| -> Result<Function, String> {
                let terms = s
                    .iter()
                    .map(|s| Ok(poly(Atom::num(rational(s)?))))
                    .collect::<Result<Vec<_>, String>>()?;
                Ok(evaluate_poly(&f, terms.into_iter(), &z))
            };
            let n = eval(&a.numerator)?;
            let den = eval(&a.denominator)?;
            if f.is_zero(&den) {
                return Err("zero z denominator".into());
            }
            Ok(f.div(&n, &den))
        })
        .collect::<Result<Vec<_>, String>>()?;
    for (i, row) in m.rows.iter().enumerate() {
        for e in row {
            let lift = |v: &[usize]| -> Result<Function, String> {
                let cs = v
                    .iter()
                    .map(|&k| {
                        zfuncs
                            .get(k)
                            .cloned()
                            .ok_or_else(|| "coefficient index out of range".to_owned())
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(evaluate_poly(&f, cs.into_iter(), &eps))
            };
            let num = lift(&e.epsilon_numerator)?;
            let den = lift(&e.epsilon_denominator)?;
            if e.column >= 82 || f.is_zero(&den) {
                return Err("invalid reconstructed matrix entry".into());
            }
            let wanted = direct
                .remove(&(82 * i + e.column))
                .ok_or_else(|| format!("spurious or repeated coefficient at {i},{}", e.column))?;
            if !f.is_zero(&f.sub(&f.mul(&wanted, &den), &num)) {
                return Err(format!(
                    "nonzero rational difference at row {i} col {}",
                    e.column
                ));
            }
        }
    }
    if !direct.is_empty() {
        return Err("omitted nonzero exact entries".into());
    }
    let r = json!({
        "schema": "pp-tth-direct-directional-comparison-v1",
        "method": "ordinary first-party exact projective IBP evaluated over Q(z,epsilon), directly differentiated in all five axes and contracted with the physical direction; exact equality by rational-function subtraction for the exported interpolation coefficients",
        "chart": ANCHOR,
        "h": "12/23",
        "matrix_dimension": 82,
        "entries_identically_equal": 82*82,
        "nonzero_entries": nonzero,
        "reduced_denominator_degrees_z_epsilon": denominator_degrees,
        "independent_two_point_rows": two_point_rows,
        "independent_two_point_column_identities": 82*two_point_rows,
        "independent_two_point_seconds": two_point_seconds,
        "momentum_ibp_sector_checks": momentum,
        "momentum_ibp_seconds": subsector_seconds,
        "direct_derivation_seconds": direct_seconds,
        "symbolic_equality_seconds": test.elapsed().as_secs_f64(),
        "map_blake3": blake3::hash(&boxed).to_hex().as_str(),
    });
    let mut data = serde_json::to_vec_pretty(&r).map_err(|e| e.to_string())?;
    data.push(b'\n');
    fs::write(report, data).map_err(|e| e.to_string())?;
    println!("proved 6724 exact directional coefficient identities");
    Ok(())
}
