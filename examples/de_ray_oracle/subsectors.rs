//! Compare the directional operator to the independently fitted momentum-IBP connections.
use super::*;
use pp_tth::families::{Family, Mass, Propagator};
use serde::Deserialize;
type RF = RationalPolynomial<IntegerRing, u16>;
type F = RationalPolynomialField<IntegerRing, u16>;
#[derive(Deserialize)]
struct Source {
    variables: Vec<String>,
    coefficients: Vec<Entry>,
}
#[derive(Deserialize)]
struct Entry {
    label: String,
    numerator: Vec<Term>,
    denominator: Vec<Term>,
}
#[derive(Deserialize)]
struct Term {
    coefficient: String,
    powers: Vec<usize>,
}
fn polynomial(f: &F, vars: &[RF], terms: &[Term]) -> Result<RF, String> {
    let mut out = f.zero();
    for t in terms {
        if t.powers.len() != vars.len() {
            return Err("wrong exponent vector in momentum IBP map".into());
        }
        let mut term = Atom::num(rational(&t.coefficient)?).to_rational_polynomial(&Q, &Z, None);
        for (x, &d) in vars.iter().zip(&t.powers) {
            if d > 0 {
                term = f.mul(&term, &f.pow(x, d as u64));
            }
        }
        out = f.add(&out, &term);
    }
    Ok(out)
}
struct Sector<'a> {
    path: &'a str,
    chords: &'a [[i16; 4]],
    masks: &'a [&'a str],
    axes: &'a [&'a str],
    values: Vec<RF>,
    velocity: Vec<RF>,
}
fn check(
    f: &F,
    sector: Sector<'_>,
    basis: &[ScalarSector],
    matrix: &BTreeMap<usize, RF>,
) -> Result<Value, String> {
    let bytes = fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join(sector.path))
        .map_err(|e| e.to_string())?;
    let src: Source = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    let varnames = std::iter::once("d")
        .chain(sector.axes.iter().copied())
        .map(str::to_owned)
        .collect::<Vec<_>>();
    let n = sector.masks.len();
    if src.variables != varnames || src.coefficients.len() != sector.axes.len() * n * n {
        return Err("wrong independent matrix shape".into());
    }
    let mut columns = Vec::new();
    for &mask in sector.masks {
        let family = Family {
            propagators: sector
                .chords
                .iter()
                .zip(mask.bytes())
                .filter_map(|(shift, b)| {
                    (b == b'1').then_some(Propagator {
                        shift: *shift,
                        mass: Mass::Top,
                    })
                })
                .collect(),
        };
        let corner = ScalarSector::from_family(&family);
        columns.push(
            basis
                .iter()
                .position(|m| *m == corner)
                .ok_or("independent sector is absent from common basis")?,
        )
    }
    let mut local = BTreeMap::new();
    for (k, entry) in src.coefficients.iter().enumerate() {
        let row = (k / n) % n;
        let col = k % n;
        let axis = k / (n * n);
        let label = format!(
            "d{}_d{}_from_{}",
            sector.masks[row], sector.axes[axis], sector.masks[col]
        );
        if label != entry.label {
            return Err("unexpected row label in independent DE".into());
        }
        let num = polynomial(f, &sector.values, &entry.numerator)?;
        if f.is_zero(&num) {
            continue;
        }
        let den = polynomial(f, &sector.values, &entry.denominator)?;
        if f.is_zero(&den) {
            return Err("pole on the entire test ray".into());
        }
        f.add_mul_assign(
            local
                .entry((columns[row], columns[col]))
                .or_insert_with(|| f.zero()),
            &sector.velocity[axis],
            &f.div(&num, &den),
        );
    }
    for &row in &columns {
        for col in 0..82 {
            let g = matrix
                .get(&(82 * row + col))
                .cloned()
                .unwrap_or_else(|| f.zero());
            let l = local.get(&(row, col)).cloned().unwrap_or_else(|| f.zero());
            if !f.is_zero(&f.sub(&g, &l)) {
                return Err(format!(
                    "independent ordinary-IBP mismatch in {} at {row},{col}",
                    sector.path
                ));
            }
        }
    }
    Ok(json!({
        "map": sector.path,
        "map_blake3": blake3::hash(&bytes).to_hex().as_str(),
        "source": "momentum differentiation, RustRed Laporta and independent multivariate reconstruction",
        "common_rows": columns,
        "matching_rational_entries": 82*n,
    }))
}
pub(super) fn verify(
    f: &F,
    x: &[RF; 7],
    v: &[RF; 5],
    eps: &RF,
    basis: &[ScalarSector],
    matrix: &BTreeMap<usize, RF>,
) -> Result<Value, String> {
    let s = x[2].clone();
    let d = f.sub(&f.nth(4.into()), &f.mul(&f.nth(2.into()), eps));
    let base = f.sub(&s, &f.nth(2.into()));
    let a = f.add(&base, &f.add(&x[3], &x[4]));
    let b = f.add(&base, &f.add(&x[5], &x[6]));
    let ap = f.add(&v[0], &f.add(&v[1], &v[2]));
    let bp = f.add(&v[0], &f.add(&v[3], &v[4]));
    let bx = check(
        f,
        Sector {
            path: "reduction/fixtures/box-de-reconstruction.json",
            chords: &[[0; 4], [-1, 0, 0, 0], [0, 1, -1, -1], [0, 0, -1, -1]],
            masks: &[
                "1000", "0110", "1010", "0101", "1001", "0111", "1011", "1101", "1111",
            ],
            axes: &["s", "a", "b"],
            values: vec![d.clone(), s.clone(), a, b],
            velocity: vec![v[0].clone(), ap, bp],
        },
        basis,
        matrix,
    )?;
    let u = f.sub(
        &f.add(&x[1], &f.nth(4.into())),
        &f.sum(x[2..].iter().cloned()),
    );
    let up = f.neg(&f.sum(v.iter().cloned()));
    let tri = check(
        f,
        Sector {
            path: "data/reductions/closed-top-paper-triangle-de-reconstruction.json",
            chords: &[[0; 4], [1, 1, 0, 0], [0, 0, 1, 1]],
            masks: &["111", "110", "101", "011", "010"],
            axes: &["a", "b"],
            values: vec![d, s, u],
            velocity: vec![v[0].clone(), up],
        },
        basis,
        matrix,
    )?;
    Ok(json!([bx, tri]))
}
