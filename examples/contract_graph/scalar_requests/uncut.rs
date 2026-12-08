//! Substitute the eleven independent scalar variables in a complete graph numerator.
use super::*;
use pp_tth::contraction::CubicSpinDegree;

type Coefficients = [F; 6];
type Terms = BTreeMap<u64, Coefficients>;

fn pack(p: [u8; 11]) -> u64 {
    p.into_iter()
        .enumerate()
        .fold(0, |v, (i, n)| v | (u64::from(n) << (4 * i)))
}
fn unpack(p: u64) -> [u8; 11] {
    std::array::from_fn(|i| ((p >> (4 * i)) & 15) as u8)
}

struct Term {
    powers: [u8; 11],
    value: Coefficients,
}

fn multiply_by(terms: Terms, variable: &[(u64, F)], components: usize) -> Terms {
    let mut out = Terms::new();
    for (key, row) in terms {
        for &(power, factor) in variable {
            let cell = out.entry(key + power).or_default();
            for j in 0..components {
                cell[j] += row[j] * factor;
            }
        }
    }
    out
}

// Multivariate Horner substitution. Each branch is consumed as soon as its
// parent is assembled; thousands of complete transformed monomials need not coexist.
fn substitute(
    rows: &[Term],
    depth: usize,
    variables: &[Vec<(u64, F)>; 11],
    components: usize,
) -> Terms {
    if depth == 11 {
        return Terms::from([(0, rows[0].value)]);
    }
    let mut result = Terms::new();
    let mut previous = rows.last().unwrap().powers[depth];
    for group in rows
        .chunk_by(|a, b| a.powers[depth] == b.powers[depth])
        .rev()
    {
        let degree = group[0].powers[depth];
        for _ in degree..previous {
            result = multiply_by(result, &variables[depth], components);
        }
        for (key, value) in substitute(group, depth + 1, variables, components) {
            let cell = result.entry(key).or_default();
            for i in 0..components {
                cell[i] += value[i];
            }
        }
        previous = degree;
    }
    for _ in 0..previous {
        result = multiply_by(result, &variables[depth], components);
    }
    result
}

fn dot(v: [F; 4], w: [F; 4]) -> F {
    v[0] * w[0] - v[1] * w[1] - v[2] * w[2] - v[3] * w[3]
}

fn scalar_coordinates(x: [f64; 11], external: [[F; 4]; 4], equations: &[Vec<F>]) -> [F; 11] {
    let x = x.map(F::from);
    let k = std::array::from_fn(|i| x[i]);
    let l = std::array::from_fn(|i| x[i + 4]);
    let mut y = [F::default(); 11];
    y[0] = dot(k, k) - x[8];
    y[1] = dot(l, l) - x[10];
    y[2] = dot(k, l) - x[9];
    for i in 0..4 {
        y[3 + i] = F::from(2.) * dot(k, external[i]);
        y[7 + i] = F::from(2.) * dot(l, external[i]);
    }
    std::array::from_fn(|i| (0..11).fold(-equations[i][11], |sum, j| sum + equations[i][j] * y[j]))
}
fn powers_at(x: [F; 11], p: [u8; 11]) -> F {
    x.into_iter()
        .zip(p)
        .fold(F::from(1.), |v, (x, n)| v * x.pow(u64::from(n)))
}
fn complex_rows(a: Coefficients) -> [[f64; 2]; 3] {
    std::array::from_fn(|i| [a[2 * i].to_f64(), a[2 * i + 1].to_f64()])
}

#[allow(clippy::too_many_arguments)]
pub(super) fn project(
    spec: &Completion,
    origin: &serde_json::Value,
    bound: Option<&CubicSpinDegree>,
    weights: &str,
    graph: &TwoLoopGraphInfo,
    point: serde_json::Value,
    external: [[F; 4]; 4],
    equations: &[Vec<F>],
    y: &[Polynomial<11>],
    variables: &[Polynomial<11>; 11],
) -> Result<(), String> {
    let start = Instant::now();
    let mut source = Vec::new();
    let mut max_cartesian = [0_f64; 3];
    let mut rank = 0;
    for line in BufReader::new(File::open(weights).map_err(|e| e.to_string())?).lines() {
        let row: serde_json::Value =
            serde_json::from_str(&line.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        let powers: [u8; 11] =
            serde_json::from_value(row["powers"].clone()).map_err(|e| e.to_string())?;
        let degree: u16 = powers
            .iter()
            .enumerate()
            .map(|(i, &r)| u16::from(r) * if i < 8 { 1 } else { 2 })
            .sum();
        if degree >= 16 {
            return Err("native scalar degree exceeds the packed exponent range".into());
        }
        rank = rank.max(degree);
        let mut raw = [C64::default(); 3];
        for (i, r) in raw.iter_mut().enumerate() {
            *r = serde_json::from_value(
                row["epsilon_coefficients"][i][spec.helicity][spec.colour].clone(),
            )
            .map_err(|e| e.to_string())?;
            max_cartesian[i] = max_cartesian[i].max(norm(*r));
        }
        let values = bound.map_or(raw, |b| b.constrained_epsilon(raw));
        let value = std::array::from_fn(|i| {
            F::from(if i % 2 == 0 {
                values[i / 2].re
            } else {
                values[i / 2].im
            })
        });
        source.push(Term { powers, value });
    }
    if source.is_empty() || Some(source.len() as u64) != origin["coefficient_monomials"].as_u64() {
        return Err("uncut input is missing native Cartesian weights".into());
    }
    source.sort_by_key(|v| v.powers);
    if source.windows(2).any(|a| a[0].powers == a[1].powers) {
        return Err("duplicate Cartesian input powers in the uncut numerator".into());
    }
    if let Some(bound) = bound {
        let above = max_cartesian
            .iter()
            .copied()
            .skip(bound.maximum_degree + 1)
            .fold(0_f64, f64::max);
        if above > 1e-9 * max_cartesian.into_iter().fold(1_f64, f64::max) {
            return Err("uncut HEPKit input exceeds its certified spin-dimension degree".into());
        }
    }
    let n_components = 2 * (1 + bound.map_or(2, |v| v.maximum_degree.min(2)));
    let var = variables.each_ref().map(|map| {
        map.iter()
            .filter(|(_, x)| **x != F::default())
            .map(|(&key, &x)| (pack(key), x))
            .collect()
    });
    let terms = substitute(&source, 0, &var, n_components);
    let seconds = start.elapsed().as_secs_f64();
    let u = [
        scalar_coordinates(
            [
                0.34, -0.73, 0.31, 0.52, 0.81, -0.17, 0.21, -0.61, 0.63, 0.22, 0.74,
            ],
            external,
            equations,
        ),
        scalar_coordinates(
            [
                -0.85, 0.26, -0.62, 0.43, 0.77, 0.51, -0.39, -0.45, 0.83, -0.16, 1.07,
            ],
            external,
            equations,
        ),
        [
            0.23, -0.66, 0.43, -0.51, 0.71, 0.33, -0.22, 0.81, 0.31, -0.47, 0.91,
        ]
        .map(F::from),
        [
            -0.38, 0.54, 0.62, 0.21, -0.73, 0.14, 0.84, -0.57, -1.05, 0.72, -0.14,
        ]
        .map(F::from),
    ];
    let mut cases = u.into_iter().map(|at| (at, None)).collect::<Vec<_>>();
    for at in &spec.cartesian_probes {
        if at.iter().any(|v| !v.is_finite()) {
            return Err("nonfinite off-shell Cartesian control".into());
        }
        cases.push((
            scalar_coordinates(*at, external, equations),
            Some(at.map(F::from)),
        ));
    }
    for at in &spec.scalar_probes {
        if at.iter().any(|v| !v.is_finite()) {
            return Err("nonfinite inverse propagator or ISP in a direct control".into());
        }
        cases.push((at.map(F::from), None));
    }
    let mut witnesses = Vec::new();
    let mut worst = 0_f64;
    for (at, requested) in cases {
        let from_chart = variables.each_ref().map(|p| evaluate(p, at));
        let x = requested.unwrap_or(from_chart);
        let cartesian_chart_error = (0..11).fold(0_f64, |err, i| {
            err.max((from_chart[i] - x[i]).to_f64().abs())
        });
        let sp: Vec<_> = y.iter().map(|p| evaluate(p, at)).collect();
        let eq = (0..11).fold(0_f64, |worst, i| {
            let calculated = (0..11).fold(-equations[i][11], |a, j| a + equations[i][j] * sp[j]);
            worst.max((calculated - at[i]).to_f64().abs())
        });
        let mut direct = Coefficients::default();
        for term in &source {
            let m = powers_at(x, term.powers);
            for j in 0..n_components {
                direct[j] += term.value[j] * m;
            }
        }
        let mut result = Coefficients::default();
        let mut high = Coefficients::default();
        for (&key, row) in &terms {
            let m = powers_at(at, unpack(key));
            for j in 0..n_components {
                result[j] += row[j] * m;
                high[j] += F::from(row[j].to_f64()) * m;
            }
        }
        let residual = |v: &Coefficients| -> f64 {
            (0..n_components).fold(0_f64, |r, j| {
                r.max((v[j] - direct[j]).to_f64().abs() / (1. + direct[j].to_f64().abs()))
            })
        };
        let exact = residual(&result);
        worst = worst.max(eq).max(exact);
        witnesses.push(json!({"scalar_coordinates":at.map(|v|v.to_f64()),"cartesian_and_mu":x.map(|v|v.to_f64()),"epsilon_coefficients":complex_rows(result),
              "input_cartesian_reconstruction_absolute_residual":cartesian_chart_error,"scalar_equation_absolute_residual":eq,"cartesian_roundtrip_scaled":exact,
              "rounded_binary64_coefficient_roundtrip_scaled":residual(&high)}));
    }
    if worst > 2e-13 {
        return Err(format!(
            "complete scalar substitution lost its Cartesian control: {worst}"
        ));
    }
    let mut counts = BTreeMap::<usize, usize>::new();
    let mut nonzero_counts = BTreeMap::<usize, usize>::new();
    let rows=terms.iter().map(|(&key,&value)|{
        let powers=unpack(key);
        let lines=powers[..8].iter().filter(|&&n|n==0).count();
        *counts.entry(lines).or_default()+=1;
        if value.iter().any(|x|*x!=F::default()) {*nonzero_counts.entry(lines).or_default()+=1;}
        let signed=std::array::from_fn::<_,11,_>(|j|i16::from(j<8)-i16::from(powers[j]));
        let low=value.map(|v|v-F::from(v.to_f64()));
        json!({"powers":signed,"epsilon_coefficients":complex_rows(value),"epsilon_coefficients_low":complex_rows(low)})
    }).collect::<Vec<_>>();
    println!(
        "{}",
        json!({"scope":"Complete off-shell scalar numerator at one physical helicity/colour; all eight propagators and three scalar products are free.",
      "native_id":graph.id,"channel":"gg","point":point,"model_fingerprint":origin["model_fingerprint"],"helicity_index":spec.helicity,"ordered_colour_index":spec.colour,
      "exact_kinematic_chart":spec.chart_coordinates,"physical_edge_order":spec.edge_order,"isp_forms":spec.isp_forms,"isp_constants":spec.isp_constants,
      "order":"powers = (D1,...,D8,X,Y,Z), numerator coefficient over each signed scalar target. epsilon_coefficients plus epsilon_coefficients_low retains the double-double substitution.",
      "cubic_spin_degree_certificate":bound,"maximum_unconstrained_cartesian_weight_by_epsilon_power":max_cartesian,"cartesian_monomials":source.len(),"maximum_weighted_degree":rank,
      "rows_by_surviving_physical_lines":counts,"numerically_nonzero_by_surviving_physical_lines":nonzero_counts,"substitution_seconds":seconds,
      "witnesses":witnesses,"rows":rows})
    );
    Ok(())
}
