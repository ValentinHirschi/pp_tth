//! Rebuild and independently verify rational maps from genuine finite-field IBP evaluations.
use pp_tth_reduction::ibp::{
    BOX_OUTPUTS, BOX_VARS, BUBBLE_OUTPUTS, BUBBLE_VARS, BoxProbe, BubbleProbe,
    GLUON_TRIANGLE_OUTPUTS, GluonTriangleProbe, Laporta, MASS_RATIO, PENTAGON_OUTPUTS,
    PENTAGON_VARS, PentagonProbe, TRIANGLE_OUTPUTS, TRIANGLE_VARS, TriangleProbe,
};
use pp_tth_reduction::parametric::{ParametricProbe, Projection};
use pp_tth_reduction::reconstruct::box_connection::{self, BoxConnection, BoxVerifier};
use pp_tth_reduction::reconstruct::{
    Factor, check_connection_curvature, check_connection_curvature_modular, compare_verified,
    degree_survey,
};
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

fn symmetric_matrix(dims: usize, upper: &[&[i64]]) -> Result<Vec<Vec<Factor>>, String> {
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
    Ok(table
        .iter()
        .map(|row| row.iter().map(|&i| linear("", upper[i])).collect())
        .collect())
}

fn cayley(name: &str, dims: usize, upper: &[&[i64]]) -> Result<Factor, String> {
    Factor::determinant(name, dims, &symmetric_matrix(dims, upper)?)
}

// Principal modified Cayley minors and their bordered Gram determinants
// depend only on the propagator masses and chord distances. The alphabet is
// built before the first IBP call. The line tests then choose factors/powers.
fn sector_factors(
    name: &str,
    dims: usize,
    upper: &[&[i64]],
    all: bool,
) -> Result<Vec<Factor>, String> {
    let matrix = symmetric_matrix(dims, upper)?;
    let full = (1usize << matrix.len()) - 1;
    if !all {
        return Factor::determinant(name, dims, &matrix)?.irreducibles();
    }
    let mut candidates = Vec::new();
    for mask in 1..=full {
        if mask.count_ones() < 2 {
            continue;
        }
        let cols: Vec<_> = (0..matrix.len()).filter(|c| mask >> c & 1 == 1).collect();
        let minor: Vec<Vec<_>> = cols
            .iter()
            .map(|&i| cols.iter().map(|&j| matrix[i][j].clone()).collect())
            .collect();
        candidates.extend(
            Factor::determinant(&format!("{name}_cut_{mask}"), dims, &minor)?.irreducibles()?,
        );
        let unit = Factor::new("", [(1, vec![0; dims])]);
        let mut first = vec![unit.clone(); minor.len() + 1];
        first[0] = Factor::new("", []);
        let mut bordered = vec![first];
        for mut row in minor {
            row.insert(0, unit.clone());
            bordered.push(row);
        }
        candidates.extend(
            Factor::determinant(&format!("external_Gram_cut_{mask}"), dims, &bordered)?
                .irreducibles()?,
        );
    }
    Ok(Factor::deduplicate(candidates))
}

fn table_fit<const N: usize>(
    solver: &Laporta<N>,
    rules: &ParametricProbe<N>,
    vars: &[&str],
    factors: &[Factor],
    top: Option<&[&str]>,
) -> Result<(Value, Value), String> {
    let indices = |v: &[i16]| v.iter().map(i16::to_string).collect::<Vec<_>>().join("_");
    let names: Vec<_> = solver
        .targets
        .iter()
        .flat_map(|t| {
            solver
                .masters
                .iter()
                .map(|m| format!("I{}_from_I{}", indices(t), indices(m)))
        })
        .collect();
    let full: Vec<_> = names.iter().map(String::as_str).collect();
    let labels = top.unwrap_or(&full);
    let (map, mut report) = compare_verified(
        vars,
        labels,
        factors,
        |p, x| {
            if top.is_some() {
                solver.top(p, x)
            } else {
                Ok(solver.table(p, x)?.values.into_iter().flatten().collect())
            }
        },
        |p, x| {
            let basis: &[[i16; N]] = if top.is_some() {
                &[[1; N]]
            } else {
                &solver.masters
            };
            let projection = if top.is_some() {
                Projection::Top
            } else {
                Projection::Full
            };
            Ok(rules
                .table(p, x, &solver.targets, basis, projection)?
                .0
                .into_iter()
                .flatten()
                .collect())
        },
        "independent RustRed parametric index-shift IBP recursion, with a fresh finite-field solve at each coordinate tuple",
    )?;
    report["target_order"] = json!(
        solver
            .targets
            .iter()
            .map(|v| v.as_slice())
            .collect::<Vec<_>>()
    );
    report["master_order"] = if top.is_some() {
        json!([vec![1; N]])
    } else {
        json!(
            solver
                .masters
                .iter()
                .map(|v| v.as_slice())
                .collect::<Vec<_>>()
        )
    };
    Ok((map, report))
}

// Select complete master columns in explicit Laporta order, after the full
// unprojected system has already produced every target coefficient.
fn pentagon_boxes(probe: &PentagonProbe, factors: &[Factor]) -> Result<(Value, Value), String> {
    let rules = probe.index_rules()?;
    let cols: Vec<_> = probe
        .0
        .masters
        .iter()
        .enumerate()
        .filter_map(|(i, m)| (m.iter().filter(|v| **v != 0).count() == 4).then_some(i))
        .collect();
    let mask = |a: &[i16]| a.iter().map(i16::to_string).collect::<Vec<_>>().join("_");
    let names: Vec<_> = probe
        .0
        .targets
        .iter()
        .flat_map(|t| {
            cols.iter()
                .map(|&i| format!("I{}_from_I{}", mask(t), mask(&probe.0.masters[i])))
        })
        .collect();
    let labels: Vec<_> = names.iter().map(String::as_str).collect();
    let select = |rows: Vec<Vec<u64>>| {
        rows.into_iter()
            .flat_map(|r| cols.iter().map(|&i| r[i]).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    let (map, mut report) = compare_verified(
        &PENTAGON_VARS,
        &labels,
        factors,
        |p, x| Ok(select(probe.0.table(p, x)?.values)),
        |p, x| {
            Ok(select(
                rules
                    .table(p, x, &probe.0.targets, &probe.0.masters, Projection::Full)?
                    .0,
            ))
        },
        "independent full parametric index-shift IBP recursion then explicit selection of the four-line master columns",
    )?;
    report["target_order"] = json!(probe.0.targets);
    report["master_order"] = json!(cols.iter().map(|&i| probe.0.masters[i]).collect::<Vec<_>>());
    Ok((map, report))
}

#[path = "reconstruct/rank.rs"]
mod rank;

fn run(family: &str, ratio: (i64, i64)) -> Result<(Value, Value), String> {
    let start = Instant::now();
    let (hn, hd) = ratio;
    let h = 2 * hd - hn;
    let (artifact, mut report, selection) = match family {
        "rank-three" | "rank-three-first" | "rank-three-survey" => rank::rank_three(family, ratio)?,
        "gluon-triangle" => {
            let probe = GluonTriangleProbe::new()?;
            let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
            let (a, r) = compare_verified(
                &BUBBLE_VARS,
                &GLUON_TRIANGLE_OUTPUTS,
                &hypotheses(&BUBBLE_VARS, 5),
                |p, x| probe.sample(p, x),
                |p, x| probe.sample_reference(p, x),
                "fresh-pivot RustRed Laporta selection at each held-out dimension and point",
            )?;
            (a, r, selection)
        }
        "bubble" => {
            let probe = BubbleProbe::new()?;
            let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
            let rules = probe.index_rules()?;
            let (a, r) = compare_verified(
                &BUBBLE_VARS,
                &BUBBLE_OUTPUTS,
                &hypotheses(&BUBBLE_VARS, 5),
                |p, x| probe.sample(p, x),
                |p, x| Ok(probe.sample_parametric(&rules, p, x)?.0),
                "independent RustRed parametric index-shift IBP recursion",
            )?;
            (a, r, selection)
        }
        "triangle" | "triangle-de" | "closed-top-triangle-de" => {
            let closed = family == "closed-top-triangle-de";
            let m0 = if closed { hd } else { 0 };
            let threshold = if closed { 4 } else { 1 };
            let mut factors = hypotheses(&TRIANGLE_VARS, 5);
            factors.extend(
                cayley(
                    "triangle_modified_Cayley",
                    3,
                    &[
                        &[2 * m0, 0, 0, 0],
                        &[hd + m0, 0, -hd, 0],
                        &[hd + m0, 0, 0, -hd],
                        &[2 * hd, 0, 0, 0],
                        &[h, 0, 0, 0],
                        &[2 * hd, 0, 0, 0],
                    ],
                )?
                .irreducibles()?,
            );
            if family.ends_with("triangle-de") {
                let connection = if closed {
                    TriangleConnection::closed_top(ratio)?
                } else {
                    TriangleConnection::new(ratio)?
                };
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
                factors.push(linear(&format!("a-{threshold}"), &[-threshold, 0, 1, 0]));
                factors.push(linear(&format!("b-{threshold}"), &[-threshold, 0, 0, 1]));
                let names = TriangleConnection::labels();
                let labels: Vec<_> = names.iter().map(String::as_str).collect();
                let rules = connection.index_rules()?;
                let (a, r) = compare_verified(
                    &TRIANGLE_VARS,
                    &labels,
                    &factors,
                    |p, x| connection.sample(p, x),
                    |p, x| connection.sample_parametric(&rules, p, x),
                    "independent parametric index shift reductions and derivative of each off-shell two-line master",
                )?;
                (a, r, selection)
            } else {
                let probe = TriangleProbe::with_ratio(ratio)?;
                let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
                let (a, r) = table_fit(
                    &probe.0,
                    &probe.index_rules()?,
                    &TRIANGLE_VARS,
                    &factors,
                    Some(&TRIANGLE_OUTPUTS),
                )?;
                (a, r, selection)
            }
        }
        "box" | "box-full" | "box-de" => {
            let external = if family == "box-de" {
                let path = std::env::var_os("PP_TTH_BOX_ORACLE")
                    .map(std::path::PathBuf::from)
                    .unwrap_or_else(|| {
                        let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
                        let release = root.join("target/release/examples/master_bank");
                        if release.exists() {
                            release
                        } else {
                            root.join("target/debug/examples/master_bank")
                        }
                    });
                Some(BoxVerifier::capture(&path, ratio)?)
            } else {
                None
            };
            let probe = BoxProbe::with_ratio(ratio)?;
            let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
            let mut factors = hypotheses(&BOX_VARS, 6);
            let m = [2 * hd, 0, 0, 0, 0];
            factors.extend(sector_factors(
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
                family != "box",
            )?);
            let factors = Factor::deduplicate(factors);
            if let Some(external) = external {
                let connection = BoxConnection::new(ratio)?;
                let names = box_connection::labels();
                let labels: Vec<_> = names.iter().map(String::as_str).collect();
                let (map, mut report) = compare_verified(
                    &BOX_VARS,
                    &labels,
                    &factors,
                    |p, x| connection.sample(p, x),
                    |p, x| external.sample(p, x),
                    "independent native projective Feynman-parameter master bank, precomputed at the exact validation tuples",
                )?;
                report["external_verification"] =
                    serde_json::to_value(&external.stats).map_err(|e| e.to_string())?;
                report["physical_master_basis"] = json!(box_connection::BASIS);
                report["derivative_axis_order"] = json!(box_connection::AXES);
                let selection =
                    serde_json::to_value(&connection.laporta.stats).map_err(|e| e.to_string())?;
                (map, report, selection)
            } else {
                let top = if family.ends_with("-full") {
                    None
                } else {
                    Some(BOX_OUTPUTS.as_slice())
                };
                let (a, r) = table_fit(&probe.0, &probe.index_rules()?, &BOX_VARS, &factors, top)?;
                (a, r, selection)
            }
        }
        "pentagon" | "pentagon-full" | "pentagon-survey" | "pentagon-boxes" => {
            let probe = PentagonProbe::with_ratio(ratio)?;
            let selection = serde_json::to_value(&probe.0.stats).map_err(|e| e.to_string())?;
            let mut factors = hypotheses(&PENTAGON_VARS, 7);
            let m = [2 * hd, 0, 0, 0, 0, 0, 0];
            let z = [0; 7];
            factors.extend(sector_factors(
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
                family != "pentagon",
            )?);
            let factors = Factor::deduplicate(factors);
            let (a, r) = if family == "pentagon-survey" {
                let idx = |v: &[i16]| v.iter().map(i16::to_string).collect::<Vec<_>>().join("_");
                let labels: Vec<_> = probe
                    .0
                    .targets
                    .iter()
                    .flat_map(|t| {
                        probe
                            .0
                            .masters
                            .iter()
                            .map(|m| format!("I{}_from_I{}", idx(t), idx(m)))
                    })
                    .collect();
                degree_survey(
                    &PENTAGON_VARS,
                    &labels.iter().map(String::as_str).collect::<Vec<_>>(),
                    &factors,
                    |p, x| Ok(probe.0.table(p, x)?.values.into_iter().flatten().collect()),
                )?
            } else if family == "pentagon-boxes" {
                pentagon_boxes(&probe, &factors)?
            } else {
                let top = if family.ends_with("-full") {
                    None
                } else {
                    Some(PENTAGON_OUTPUTS.as_slice())
                };
                table_fit(
                    &probe.0,
                    &probe.index_rules()?,
                    &PENTAGON_VARS,
                    &factors,
                    top,
                )?
            };
            (a, r, selection)
        }
        _ => return Err(format!("unknown family {family}")),
    };
    report["family"] = json!(family);
    report["build_profile"] = json!(if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    });
    if family.ends_with("triangle-de") {
        let names: Vec<_> = TRIANGLE_BASIS
            .iter()
            .map(|m| m.iter().map(i16::to_string).collect::<Vec<_>>().join(""))
            .collect();
        let basis: Vec<_> = names.iter().map(String::as_str).collect();
        report["curvature"] = check_connection_curvature(&artifact, &basis, ["a", "b"])?;
        report["physical_master_basis"] = json!(TRIANGLE_BASIS);
        report["flattening"] = json!(["axis (a, b)", "master row", "master column"]);
    }
    if family == "box-de" {
        let master_names = box_connection::names();
        let basis: Vec<_> = master_names.iter().map(String::as_str).collect();
        report["curvature"] =
            check_connection_curvature_modular(&artifact, &basis, &box_connection::AXES)?;
    }
    report["selection"] = selection;
    report["selection_and_reconstruction_wall_seconds"] = json!(start.elapsed().as_secs_f64());
    if family != "bubble" && family != "gluon-triangle" {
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
        return Err("usage: reconstruct bubble|gluon-triangle|triangle|triangle-de|closed-top-triangle-de|box|box-full|box-de|pentagon|pentagon-full|pentagon-survey|pentagon-boxes|rank-three|rank-three-first|rank-three-survey MAP_OR_SURVEY.json BENCHMARK.json [mH2-num/mH2-den]".into());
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
    } else if args[0].ends_with("triangle-de") {
        PHYSICAL_MASS_RATIO
    } else {
        MASS_RATIO
    };
    let (map, report) = run(&args[0], ratio)?;
    write_json(Path::new(&args[1]), &map)?;
    write_json(Path::new(&args[2]), &report)?;
    println!(
        "{} artifact and probe report written in {:.3}s",
        args[0],
        report["selection_and_reconstruction_wall_seconds"]
            .as_f64()
            .unwrap()
    );
    Ok(())
}
