//! Rebuild and independently verify rational maps from genuine finite-field IBP evaluations.
use pp_tth_reduction::ibp::{
    BOX_OUTPUTS, BOX_VARS, BUBBLE_OUTPUTS, BUBBLE_VARS, BoxProbe, BubbleProbe, MASS_RATIO,
    PENTAGON_OUTPUTS, PENTAGON_VARS, PentagonProbe, TRIANGLE_OUTPUTS, TRIANGLE_VARS, TriangleProbe,
};
use pp_tth_reduction::reconstruct::{Factor, compare};
use pp_tth_reduction::triangle_de::{PHYSICAL_MASS_RATIO, TRIANGLE_BASIS, TriangleConnection};
use serde_json::{Value, json};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// Each vector is [constant, coefficient of d, coefficient of coordinate 2, ...].
// The finite-field reduction never sees these hypotheses.
fn linear(name: &str, v: &[i64]) -> Factor {
    let dim = v.len() - 1;
    Factor::new(
        name,
        v.iter()
            .enumerate()
            .filter(|(_, c)| **c != 0)
            .map(|(i, &c)| {
                let mut exponents = vec![0; dim];
                if i > 0 {
                    exponents[i - 1] = 1;
                }
                (c, exponents)
            }),
    )
}

fn hypotheses(variables: &[&str], max_dimension_shift: i64) -> Vec<Factor> {
    let dims = variables.len();
    let mut factors = Vec::new();
    for (i, &name) in variables.iter().enumerate().skip(1) {
        let mut coeff = vec![0; dims + 1];
        coeff[i + 1] = 1;
        factors.push(linear(name, &coeff));
    }
    for k in 1..=max_dimension_shift {
        let mut coeff = vec![0; dims + 1];
        coeff[0] = -k;
        coeff[1] = 1;
        factors.push(linear(&format!("d-{k}"), &coeff));
    }
    factors
}

fn cayley(name: &str, dims: usize, upper: &[&[i64]]) -> Result<Factor, String> {
    // The symmetric upper triangle is entered row by row. Its entries are
    // mass-ratio-denominator times (m_i^2 + m_j^2 - (r_i-r_j)^2).
    let n = (1..=upper.len())
        .find(|n| n * (n + 1) / 2 == upper.len())
        .ok_or("malformed upper triangle")?;
    if upper.iter().any(|v| v.len() != dims + 1) {
        return Err("malformed entry".into());
    }
    let mut table = vec![vec![0; n]; n];
    let mut k = 0;
    for i in 0..n {
        for j in i..n {
            table[i][j] = k;
            table[j][i] = k;
            k += 1;
        }
    }
    let matrix: Vec<_> = table
        .iter()
        .map(|row| row.iter().map(|&i| linear("", upper[i])).collect())
        .collect();
    Factor::determinant(name, dims, &matrix)
}

fn run(family: &str, ratio: (i64, i64)) -> Result<(Value, Value), String> {
    let start = Instant::now();
    let (hn, hd) = ratio;
    let h = 2 * hd - hn;
    let (artifact, mut report, selection) = match family {
        "bubble" => {
            let probe = BubbleProbe::new()?;
            let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
            let (a, r) = compare(
                &BUBBLE_VARS,
                &BUBBLE_OUTPUTS,
                &hypotheses(&BUBBLE_VARS, 5),
                |p, x| probe.sample(p, x),
            )?;
            (a, r, selection)
        }
        "triangle" | "triangle-de" => {
            let mut factors = hypotheses(&TRIANGLE_VARS, 5);
            factors.extend(
                cayley(
                    "triangle_modified_Cayley",
                    3,
                    &[
                        &[0, 0, 0, 0],
                        &[hd, 0, -hd, 0],
                        &[hd, 0, 0, -hd],
                        &[2 * hd, 0, 0, 0],
                        &[h, 0, 0, 0],
                        &[2 * hd, 0, 0, 0],
                    ],
                )?
                .irreducibles()?,
            );
            if family == "triangle-de" {
                let connection = TriangleConnection::new(ratio)?;
                let selection =
                    serde_json::to_value(&connection.laporta.stats).map_err(|e| e.to_string())?;
                // The two active vectors have u.v=(a+b-h)/2. Include their
                // Gram determinant and the massive/massless bubble thresholds.
                factors.extend(
                    cayley(
                        "triangle_external_Gram",
                        3,
                        &[&[0, 0, 2 * hd, 0], &[-hn, 0, hd, hd], &[0, 0, 0, 2 * hd]],
                    )?
                    .irreducibles()?,
                );
                factors.push(linear("a-1", &[-1, 0, 1, 0]));
                factors.push(linear("b-1", &[-1, 0, 0, 1]));
                let names = TriangleConnection::labels();
                let labels: Vec<_> = names.iter().map(String::as_str).collect();
                let (a, r) = compare(&TRIANGLE_VARS, &labels, &factors, |p, x| {
                    connection.sample(p, x)
                })?;
                (a, r, selection)
            } else {
                let probe = TriangleProbe::with_ratio(ratio)?;
                let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
                let (a, r) = compare(&TRIANGLE_VARS, &TRIANGLE_OUTPUTS, &factors, |p, x| {
                    probe.sample(p, x)
                })?;
                (a, r, selection)
            }
        }
        "box" => {
            let probe = BoxProbe::with_ratio(ratio)?;
            let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
            let mut factors = hypotheses(&BOX_VARS, 6);
            let m = [2 * hd, 0, 0, 0, 0];
            factors.extend(
                cayley(
                    "box_modified_Cayley",
                    4,
                    &[
                        &m,
                        &m,
                        &[h, 0, 0, hd, 0],
                        &[h, 0, -hd, hd, hd],
                        &m,
                        &[h, 0, 0, 0, 0],
                        &[h, 0, 0, 0, hd],
                        &m,
                        &m,
                        &m,
                    ],
                )?
                .irreducibles()?,
            );
            let (a, r) = compare(&BOX_VARS, &BOX_OUTPUTS, &factors, |p, x| probe.sample(p, x))?;
            (a, r, selection)
        }
        "pentagon" => {
            let probe = PentagonProbe::with_ratio(ratio)?;
            let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
            let mut factors = hypotheses(&PENTAGON_VARS, 7);
            let m = [2 * hd, 0, 0, 0, 0, 0, 0];
            let z = [0; 7];
            factors.extend(
                cayley(
                    "pentagon_modified_Cayley",
                    6,
                    &[
                        &z,
                        &z,
                        &[0, 0, 0, hd, 0, 0, 0],
                        &[0, 0, 0, 0, 0, 0, hd],
                        &z,
                        &m,
                        &m,
                        &[h, 0, hd, -hd, -hd, 0, 0],
                        &[h, 0, hd, -hd, -hd, -hd, -hd],
                        &m,
                        &[h, 0, 0, 0, 0, 0, 0],
                        &[h, 0, hd, 0, 0, -hd, -hd],
                        &m,
                        &m,
                        &m,
                    ],
                )?
                .irreducibles()?,
            );
            let (a, r) = compare(&PENTAGON_VARS, &PENTAGON_OUTPUTS, &factors, |p, x| {
                probe.sample(p, x)
            })?;
            (a, r, selection)
        }
        _ => return Err(format!("unknown family {family}")),
    };
    report["family"] = json!(family);
    if family == "triangle-de" {
        report["physical_master_basis"] = json!(TRIANGLE_BASIS);
        report["flattening"] = json!(["axis (a, b)", "master row", "master column"]);
    }
    report["selection"] = selection;
    report["selection_and_reconstruction_wall_seconds"] = json!(start.elapsed().as_secs_f64());
    if family != "bubble" {
        report["mH2_over_mt2"] = json!(format!("{hn}/{hd}"));
    }
    Ok((artifact, report))
}

fn write_json(path: &Path, value: &Value) -> Result<(), String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()))
}

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    if !(3..=4).contains(&args.len()) {
        return Err("usage: reconstruct bubble|triangle|triangle-de|box|pentagon MAP.json BENCHMARK.json [mH2-num/mH2-den]".into());
    }
    let ratio = if let Some(value) = args.get(3) {
        let (n, d) = value
            .split_once('/')
            .ok_or("mass ratio must be written as integers n/d")?;
        let parse = |x: &str| x.parse::<i64>().map_err(|e| e.to_string());
        let pair = (parse(n)?, parse(d)?);
        if pair.0 <= 0 || pair.1 <= 0 || pair.1 > i64::MAX / 2 {
            return Err("positive mass ratio out of range".into());
        }
        pair
    } else if args[0] == "triangle-de" {
        PHYSICAL_MASS_RATIO
    } else {
        MASS_RATIO
    };
    let (map, report) = run(&args[0], ratio)?;
    write_json(Path::new(&args[1]), &map)?;
    write_json(Path::new(&args[2]), &report)?;
    println!(
        "{} exact map and probe report written after independent verification in {:.3}s",
        args[0],
        report["selection_and_reconstruction_wall_seconds"]
            .as_f64()
            .unwrap()
    );
    Ok(())
}
