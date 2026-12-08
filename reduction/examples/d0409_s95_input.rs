//! Embed the projected massless bubble of each sector-95 proper word into either native bubble line.
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_e12/weight.rs"]
mod weight;
use weight::Frac;
#[derive(Deserialize)]
struct Entry {
    powers: [i16; 5],
    coefficient: [RationalForm; 2],
}
#[derive(Deserialize)]
struct RationalForm {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Deserialize)]
struct Chart {
    schema: String,
    event: [String; 6],
    proper_terms: Vec<Entry>,
}
type Powers = [i16; 11];
// B(c+1,1;Y)/B(1,1;Y) = R_c Y^{-c}. Wick signs cancel the integer phase (-Y)^{-c}.
fn ratio(c: i16) -> Frac {
    let mut r = Frac::one();
    for j in 0..c {
        r = r.product(&Frac::new(
            vec![Q::from(j - 1), Q::from(2)],
            vec![Q::from(j + 1)],
        ));
    }
    r
}
fn gamma_check(c: i16, e: &Q) -> Q {
    // Uncancelled ratios of the four gamma functions of the massless two-point integral.
    let mut r = Q::from(1);
    for j in 0..c {
        r *= e.clone() + j;
        r *= Q::from(1 - j) - e.clone() * 2;
        r /= Q::from(-j) - e;
        r /= j + 1;
    }
    r
}
fn embed(n: [i16; 5], bubble_line: usize) -> Powers {
    let [c, a, b, f, g] = n;
    let mut v = [a, b, f, g, 1, 0, 1, c.min(0), 0, 0, 0];
    v[bubble_line] += c.max(0);
    v
}
fn write(path: &str, value: &Value) -> Result<(), String> {
    use std::io::Write;
    let mut out =
        std::io::BufWriter::new(std::fs::File::create(Path::new(path)).map_err(|e| e.to_string())?);
    serde_json::to_writer(&mut out, value).map_err(|e| e.to_string())?;
    out.write_all(b"\n")
        .and_then(|_| out.flush())
        .map_err(|e| e.to_string())
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 3 {
        return Err(
            "usage: d0409_s95_input sector95-projected.json dot-e9.json dot-e11.json".into(),
        );
    }
    let bytes = std::fs::read(&a[0]).map_err(|e| e.to_string())?;
    let input: Chart = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    if input.schema != "pp-tth.d0409.e12-paper95.v1" || input.proper_terms.is_empty() {
        return Err("expected the physical D0409 sector-95 fractional source".into());
    }
    let mut maps = [BTreeMap::new(), BTreeMap::new()];
    let mut totals = BTreeMap::new();
    let mut controls = 0;
    for term in &input.proper_terms {
        let c = term.powers[0];
        if term.powers[1..].iter().all(|&v| v > 0) {
            return Err("unexpected six-line corner in the proper input".into());
        }
        *totals.entry(c).or_insert(0usize) += 1;
        let r = ratio(c.max(0));
        for e in [Q::from((2, 13)), Q::from((-3, 17)), Q::from((5, 31))] {
            if r.at(&e) != gamma_check(c.max(0), &e) {
                return Err("uncancelled gamma recurrence disagrees".into());
            }
            controls += 1;
        }
        let read = |t: &RationalForm| -> Result<Frac, String> {
            Ok(Frac::new(
                poly::from_strings(&t.numerator)?,
                poly::from_strings(&t.denominator)?,
            )
            .quotient(&r))
        };
        let weights = [read(&term.coefficient[0])?, read(&term.coefficient[1])?];
        for (map, line) in maps.iter_mut().zip([4, 6]) {
            if map
                .insert(embed(term.powers, line), weights.clone())
                .is_some()
            {
                return Err("native embedding is not injective".into());
            }
        }
    }
    let union = maps
        .iter()
        .flat_map(|m| m.keys().copied())
        .collect::<BTreeSet<_>>();
    for (i, map) in maps.into_iter().enumerate() {
        let zero = [Frac::zero(), Frac::zero()];
        let rows=union.iter().map(|n|{
            let w=map.get(n).unwrap_or(&zero);
            json!({"powers":n,"coefficient":w.each_ref().map(|v|json!({"numerator":poly::text(&v.n),"denominator":poly::text(&v.d)}))})
        }).collect::<Vec<_>>();
        let value = json!({"schema":"pp-tth.d0409.sector95.ordinary-source.v1","event":input.event,"fractional_source_blake3":blake3::hash(&bytes).to_hex().to_string(),"dotted_native_edge":([9,11][i]),"physical_proper_words":map.len(),"native_targets_with_exchange_controls":rows.len(),"fractional_c_counts":totals,"checked_uncancelled_gamma_ratios":controls,"terms":rows,"normalization":"The inner denominators are D5=l^2 and D7=(l+k+p1)^2, with Q^2=Y=D8=(k+p1)^2. Raising either denominator to 1+c multiplies B(1,1)Y^{-c} by (-1)^c (1-2 epsilon) falling c / c!. Negative c is a native Y numerator. Only the physical words of the indicated dot placement carry weight. Zero rows request the other placement for an independent exchange test."});
        write(&a[i + 1], &value)?;
    }
    println!(
        "{} fractional sources, {} distinct native tensors across both routings",
        input.proper_terms.len(),
        union.len()
    );
    Ok(())
}
