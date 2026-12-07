//! A native numerator on its eight-line cut or with one propagator kept off its cut.
use super::*;
use pp_tth::contraction::TwoLoopGraphInfo;
use serde::Deserialize;
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufRead, BufReader},
};
use symbolica::domains::float::{DoubleFloat as F, FloatLike, RealLike};
// The optional fourth variable is the physical inverse propagator itself.
type P = BTreeMap<[u8; 4], F>;
const ONE: [u8; 4] = [0; 4];

#[derive(Deserialize)]
struct Completion {
    edge_order: [usize; 8],
    /// Linear forms on [k²,l²,k·l,2k·p1,…,2k·ptbar,2l·p1,…,2l·ptbar].
    isp_forms: [[f64; 11]; 3],
    #[serde(default)]
    isp_constants: [f64; 3],
    #[serde(default)]
    chart_coordinates: Option<[String; 6]>,
    #[serde(default)]
    retained_physical_slot: Option<usize>,
    #[serde(default)]
    full_cut_reference: Option<String>,
    helicity: usize,
    colour: usize,
}
fn add(p: &mut P, q: &P, f: F) {
    for (&n, &v) in q {
        *p.entry(n).or_default() += v * f;
    }
}
fn mul(a: &P, b: &P) -> P {
    let mut r = P::new();
    for (&i, &x) in a {
        for (&j, &y) in b {
            let n = std::array::from_fn(|k| i[k] + j[k]);
            *r.entry(n).or_default() += x * y;
        }
    }
    r
}
fn evaluate(p: &P, u: [F; 4]) -> F {
    p.iter().fold(F::default(), |r, (key, v)| {
        r + *v * (0..4).fold(F::from(1.), |c, i| c * u[i].pow(u64::from(key[i])))
    })
}
fn solve(mut a: Vec<Vec<F>>, n: usize) -> Result<Vec<Vec<F>>, String> {
    let m = a.first().ok_or("empty chart")?.len();
    for i in 0..n {
        let k = (i..n)
            .max_by(|&j, &k| a[j][i].to_f64().abs().total_cmp(&a[k][i].to_f64().abs()))
            .unwrap();
        a.swap(i, k);
        let v = a[i][i];
        if v.to_f64().abs() < 1e-24 {
            return Err("singular native scalar completion".into());
        }
        for x in &mut a[i][i..m] {
            *x /= v;
        }
        let pivot = a[i].clone();
        for j in 0..n {
            if j != i {
                let c = a[j][i];
                for k in i..m {
                    a[j][k] -= c * pivot[k];
                }
            }
        }
    }
    Ok(a)
}
fn monomial<'a>(key: [u8; 11], variables: &[P; 11], cache: &'a mut BTreeMap<[u8; 11], P>) -> &'a P {
    if !cache.contains_key(&key) {
        let i = key.iter().position(|&x| x > 0).unwrap();
        let mut low = key;
        low[i] -= 1;
        let p = mul(monomial(low, variables, cache), &variables[i]);
        cache.insert(key, p);
    }
    &cache[&key]
}

fn compare_face(
    path: &str,
    graph: &TwoLoopGraphInfo,
    spec: &Completion,
    projected: &[P; 6],
) -> Result<(usize, f64), String> {
    let reference: serde_json::Value =
        serde_json::from_reader(File::open(path).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    if reference["native_id"] != graph.id
        || reference["helicity_index"] != spec.helicity
        || reference["ordered_colour_index"] != spec.colour
        || reference["exact_kinematic_chart"] != json!(spec.chart_coordinates)
        || reference["physical_edge_order"] != json!(spec.edge_order)
        || reference["isp_forms"] != json!(spec.isp_forms)
        || reference["isp_constants"] != json!(spec.isp_constants)
    {
        return Err(
            "full-cut reference differs in its graph, event, helicity, colour or chart".into(),
        );
    }
    let mut remaining = projected[0]
        .keys()
        .filter(|v| v[3] == 0)
        .copied()
        .collect::<std::collections::BTreeSet<_>>();
    let rows = reference["rows"]
        .as_array()
        .ok_or("missing full-cut reference rows")?;
    let mut scaled = 0_f64;
    for row in rows {
        let [a, b, c]: [u8; 3] =
            serde_json::from_value(row["isp_monomial"].clone()).map_err(|e| e.to_string())?;
        let key = [a, b, c, 0];
        if !remaining.remove(&key) {
            return Err("full-cut reference has a duplicate or unknown ISP term".into());
        }
        let epsilon: [[f64; 2]; 3] = serde_json::from_value(row["epsilon_coefficients"].clone())
            .map_err(|e| e.to_string())?;
        for (i, v) in epsilon.into_iter().flatten().enumerate() {
            scaled = scaled.max((projected[i][&key].to_f64() - v).abs() / (1. + v.abs()));
        }
    }
    if !remaining.is_empty() {
        return Err("full-cut reference is missing ISP terms".into());
    }
    Ok((rows.len(), scaled))
}
pub(super) fn run(
    point: &PhaseSpacePoint,
    source: &str,
    weights: &str,
    completion: &str,
) -> Result<(), String> {
    let spec: Completion =
        serde_json::from_reader(File::open(completion).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    if spec.helicity >= 16 || spec.colour >= 3 {
        return Err("helicity/colour outside the gluon basis".into());
    }
    if spec
        .retained_physical_slot
        .is_some_and(|slot| slot >= spec.edge_order.len())
    {
        return Err("retained propagator is outside the supplied physical edge order".into());
    }
    let line = BufReader::new(File::open(source).map_err(|e| e.to_string())?)
        .lines()
        .find_map(|l| {
            l.ok()
                .and_then(|s| serde_json::from_str::<serde_json::Value>(&s).ok())
                .filter(|v| {
                    v["channel"] == "gg" && v["stage"] == "cartesian_and_transverse_polynomial"
                })
        })
        .ok_or("missing native graph source row")?;
    let g: TwoLoopGraphInfo =
        serde_json::from_value(line["native_graph"].clone()).map_err(|e| e.to_string())?;
    let p: [[F; 4]; 4] =
        std::array::from_fn(|i| point.momenta()[i].map(|v| F::from(v / point.top_mass())));
    let dot = |v: [F; 4], w: [F; 4]| v[0] * w[0] - v[1] * w[1] - v[2] * w[2] - v[3] * w[3];
    let physical_gram: [[F; 4]; 4] =
        std::array::from_fn(|i| std::array::from_fn(|j| dot(p[i], p[j])));
    let gram = if let Some(coords) = &spec.chart_coordinates {
        fn integer(s: &str) -> Result<F, String> {
            let digits = s.strip_prefix('-').unwrap_or(s);
            if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
                return Err("invalid rational chart integer".into());
            }
            let x = digits.bytes().fold(F::default(), |v, b| {
                v * F::from(10.) + F::from(f64::from(b - b'0'))
            });
            Ok(if s.starts_with('-') { -x } else { x })
        }
        let q = coords
            .iter()
            .map(|s| {
                let (n, d) = s.split_once('/').unwrap_or((s, "1"));
                let den = integer(d)?;
                if den == F::default() {
                    return Err("zero chart denominator".into());
                }
                Ok(integer(n)? / den)
            })
            .collect::<Result<Vec<_>, String>>()?;
        let one = F::from(1.);
        let half = F::from(0.5);
        let mut g = [[F::default(); 4]; 4];
        g[2][2] = one;
        g[3][3] = one;
        g[0][1] = q[1] * half;
        g[0][2] = (one - q[2]) * half;
        g[0][3] = (one - q[3]) * half;
        g[1][2] = (one - q[4]) * half;
        g[1][3] = (one - q[5]) * half;
        g[2][3] = (q[0] - q[1]) * half - one + g[0][2] + g[0][3] + g[1][2] + g[1][3];
        for i in 0..4 {
            for j in i + 1..4 {
                g[j][i] = g[i][j];
            }
        }
        if (0..4).any(|i| {
            (0..4).any(|j| {
                (g[i][j] - physical_gram[i][j]).to_f64().abs()
                    > 1e-10 * (1. + g[i][j].to_f64().abs())
            })
        }) {
            return Err("invariant chart differs from physical wavefunction momenta".into());
        }
        g
    } else {
        physical_gram
    };
    let mut aug = vec![vec![F::default(); 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            aug[i][j] = gram[i][j];
        }
        aug[i][4 + i] = F::from(1.);
    }
    let gram_inverse = solve(aug, 4)?;
    let mut a = vec![vec![F::default(); 16]; 11];
    for (i, id) in spec.edge_order.iter().enumerate() {
        let e = g
            .edges
            .iter()
            .find(|e| e.edge == *id && e.loops != [0; 2])
            .ok_or("invalid physical edge order")?;
        let [x, y] = e.loops.map(|v| F::from(f64::from(v)));
        a[i][0] = x * x;
        a[i][1] = y * y;
        a[i][2] = F::from(2.) * x * y;
        for j in 0..4 {
            let r = F::from(f64::from(e.shift[j]));
            a[i][3 + j] = x * r;
            a[i][7 + j] = y * r;
        }
        let mut shift_square = F::default();
        for j in 0..4 {
            for k in 0..4 {
                shift_square += gram[j][k] * F::from(f64::from(e.shift[j]) * f64::from(e.shift[k]));
            }
        }
        let mass = if e.massless {
            F::default()
        } else if e.pdg.abs() == 6 {
            F::from(1.)
        } else {
            return Err("unsupported mass in gg eight-line chart".into());
        };
        a[i][11] = mass * mass - shift_square;
        if spec.retained_physical_slot == Some(i) {
            a[i][15] = F::from(1.);
        }
    }
    for i in 0..3 {
        for j in 0..11 {
            a[8 + i][j] = F::from(spec.isp_forms[i][j]);
        }
        a[8 + i][11] = F::from(-spec.isp_constants[i]);
        a[8 + i][12 + i] = F::from(1.);
    }
    let sol = solve(a.clone(), 11)?;
    let y: Vec<P> = sol
        .iter()
        .map(|row| {
            let mut p = P::from([(ONE, row[11])]);
            for i in 0..(3 + usize::from(spec.retained_physical_slot.is_some())) {
                let mut n = ONE;
                n[i] = 1;
                p.insert(n, row[12 + i]);
            }
            p
        })
        .collect();
    let mut cart = vec![vec![F::default(); 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            cart[i][j] = p[i][j] * F::from(if j == 0 { 2. } else { -2. });
        }
        cart[i][4 + i] = F::from(1.);
    }
    let inv = solve(cart, 4)?;
    let mut variables: [P; 11] = std::array::from_fn(|_| P::new());
    for ell in 0..2 {
        for mu in 0..4 {
            for j in 0..4 {
                add(
                    &mut variables[4 * ell + mu],
                    &y[3 + 4 * ell + j],
                    inv[mu][4 + j],
                );
            }
        }
    }
    for (m, (l, r)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
        let mut pol = P::new();
        for i in 0..4 {
            for j in 0..4 {
                add(
                    &mut pol,
                    &mul(&y[3 + 4 * l + i], &y[3 + 4 * r + j]),
                    gram_inverse[i][4 + j] * F::from(0.25),
                );
            }
        }
        add(&mut pol, &y[[0, 2, 1][m]], F::from(-1.));
        variables[8 + m] = pol;
    }
    let off_cut = spec.retained_physical_slot.is_some();
    let check_coordinates = [
        [0.31, -0.47, 0.91, 0.],
        [-1.05, 0.72, -0.14, 0.],
        [0.18, -1.31, 0.43, if off_cut { 0.58 } else { 0. }],
        [-0.87, 0.61, 1.16, if off_cut { -0.27 } else { 0. }],
    ];
    let check_u = check_coordinates.map(|u| u.map(F::from));
    let native_x = check_u.map(|u| variables.each_ref().map(|v| evaluate(v, u)));
    let mut cache = BTreeMap::from([([0u8; 11], P::from([(ONE, F::from(1.))]))]);
    let mut projected: [P; 6] = std::array::from_fn(|_| P::new());
    let mut direct = [[F::default(); 6]; 4];
    let mut monomials = 0;
    for line in BufReader::new(File::open(weights).map_err(|e| e.to_string())?).lines() {
        let row: serde_json::Value =
            serde_json::from_str(&line.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        let key: [u8; 11] =
            serde_json::from_value(row["powers"].clone()).map_err(|e| e.to_string())?;
        let mapped = monomial(key, &variables, &mut cache);
        let direct_m =
            native_x.map(|v| (0..11).fold(F::from(1.), |c, i| c * v[i].pow(u64::from(key[i]))));
        for eps in 0..3 {
            let cell = &row["epsilon_coefficients"][eps][spec.helicity][spec.colour];
            for (i, part) in ["re", "im"].into_iter().enumerate() {
                let v = F::from(cell[part].as_f64().ok_or("missing complex coefficient")?);
                add(&mut projected[eps * 2 + i], mapped, v);
                for j in 0..check_u.len() {
                    direct[j][eps * 2 + i] += v * direct_m[j];
                }
            }
        }
        monomials += 1;
    }
    let mut keys = projected[0].keys().copied().collect::<Vec<_>>();
    keys.sort_by(|a, b| {
        let norm = |k: &[u8; 4]| projected[0][k].to_f64().hypot(projected[1][k].to_f64());
        norm(b).total_cmp(&norm(a))
    });
    let mut count_by_power = BTreeMap::<u8, usize>::new();
    let requests = keys
        .into_iter()
        .map(|key| {
            let mut powers = vec![1_i16; 8];
            let [a, b, c, power] = key;
            let isp = [a, b, c];
            if let Some(slot) = spec.retained_physical_slot {
                powers[slot] -= i16::from(power);
            }
            *count_by_power.entry(power).or_default() += 1;
            powers.extend(isp.map(|v| -i16::from(v)));
            let w = std::array::from_fn::<_, 3, _>(|eps| {
                [
                    projected[eps * 2][&key].to_f64(),
                    projected[eps * 2 + 1][&key].to_f64(),
                ]
            });
            let mut row = json!({"powers":powers,"isp_monomial":isp,"epsilon_coefficients":w});
            if off_cut {
                row["retained_physical_exponent"] = json!(power);
            }
            row
        })
        .collect::<Vec<_>>();
    if line["coefficient_monomials"].as_u64() != Some(monomials as u64) {
        return Err("Cartesian weight count differs from the native graph declaration".into());
    }
    let mut equation_residual = 0_f64;
    for u in check_u {
        let coordinates = y.iter().map(|pol| evaluate(pol, u)).collect::<Vec<_>>();
        for row in &a {
            let lhs = (0..11).fold(F::default(), |v, i| v + row[i] * coordinates[i]);
            let rhs = (0..4).fold(row[11], |v, i| v + row[12 + i] * u[i]);
            equation_residual = equation_residual.max((lhs - rhs).to_f64().abs());
        }
    }
    let mut roundtrip = [0_f64; 4];
    for j in 0..check_u.len() {
        for c in 0..6 {
            let x = evaluate(&projected[c], check_u[j]);
            roundtrip[j] = roundtrip[j]
                .max((x - direct[j][c]).to_f64().abs() / (1. + direct[j][c].to_f64().abs()));
        }
    }
    let mut output = json!({"native_id":g.id,"channel":"gg","basis":"k^2,l^2,k.l,2k.p1,2k.p2,2k.pt,2k.ptbar,2l.p1,2l.p2,2l.pt,2l.ptbar","physical_edge_order":spec.edge_order,"exact_kinematic_chart":spec.chart_coordinates,"isp_forms":spec.isp_forms,"isp_constants":spec.isp_constants,"helicity_index":spec.helicity,"ordered_colour_index":spec.colour,"cartesian_monomials":monomials,"full_cut_heldout_scaled_error":roundtrip[0].max(roundtrip[1]),"maximum_absolute_scalar_chart_equation_residual":equation_residual,"check_coordinates":check_coordinates,"cartesian_roundtrip_scaled_error_per_point":roundtrip,"rows":requests});
    let witnesses = check_u.iter().enumerate().map(|(i,u)| {
        let weights=std::array::from_fn::<_,3,_>(|eps| {
            [evaluate(&projected[2*eps],*u).to_f64(),evaluate(&projected[2*eps+1],*u).to_f64()]
        });
        json!({"scalar_coordinates":check_coordinates[i],"cartesian_and_mu":native_x[i].map(|v|v.to_f64()),"epsilon_coefficients":weights})
    }).collect::<Vec<_>>();
    output["witnesses"] = json!(witnesses);
    if let Some(slot) = spec.retained_physical_slot {
        output["retained_physical_slot"] = json!(slot);
        output["retained_native_edge"] = json!(spec.edge_order[slot]);
        output["count_by_retained_power"] = json!(count_by_power);
    }
    if let Some(path) = &spec.full_cut_reference {
        let (rows, scaled) = compare_face(path, &g, &spec, &projected)?;
        output["full_cut_reference"] =
            json!({"path":path,"rows":rows,"maximum_scaled_difference":scaled});
        if scaled > 1e-14 {
            return Err("retained-propagator face disagrees with the full-cut reference".into());
        }
    }
    if roundtrip.into_iter().any(|residual| residual > 1e-16) || equation_residual > 1e-22 {
        return Err(
            "scalar conversion disagrees with Cartesian evaluation or its defining equations"
                .into(),
        );
    }
    println!("{output}");
    Ok(())
}

/// Re-read the generated HEPKit graph, build the physical wavefunctions, and
/// directly contract at four scalar-chart controls using the held-out D=9.
pub(super) fn check_native(
    point: &PhaseSpacePoint,
    model: std::sync::Arc<feynkit_model::Model>,
    graph_path: &str,
    scalar_path: &str,
) -> Result<(), String> {
    #[derive(Deserialize)]
    struct Witness {
        scalar_coordinates: [f64; 4],
        cartesian_and_mu: [f64; 11],
        epsilon_coefficients: [[f64; 2]; 3],
    }
    #[derive(Deserialize)]
    struct Report {
        native_id: String,
        helicity_index: usize,
        ordered_colour_index: usize,
        witnesses: Vec<Witness>,
    }
    let report: Report =
        serde_json::from_reader(File::open(scalar_path).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let diagram = feynkit_graph::FeynmanDiagram::from_dot(
        model,
        &std::fs::read_to_string(graph_path).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    let graph = TwoLoopGraphInfo::from_diagram(&diagram)?;
    if graph.id != report.native_id
        || report.helicity_index >= 16
        || report.ordered_colour_index >= 3
        || report.witnesses.is_empty()
    {
        return Err(
            "the scalar-cut witness must match a native graph and a physical helicity/colour"
                .into(),
        );
    }
    let coordinates = report
        .witnesses
        .iter()
        .map(|r| r.cartesian_and_mu)
        .collect::<Vec<_>>();
    let dimension = 9;
    let eps = (4. - dimension as f64) * 0.5;
    let start = Instant::now();
    let direct = pp_tth::contraction::TwoLoopNumerator::direct_at_transverse_grams(
        &diagram,
        Channel::Gg,
        point,
        dimension,
        &coordinates,
    )?;
    let seconds = start.elapsed().as_secs_f64();
    let mut worst = 0_f64;
    let rows=report.witnesses.iter().zip(&direct).map(|(w,full)| {
        let measured=full[report.helicity_index][report.ordered_colour_index];
        let expected=w.epsilon_coefficients.iter().rev().fold(C64::default(),|acc,[r,i]|acc*eps+C64::new(*r,*i));
        let residual=norm(measured-expected)/(1.+norm(measured));
        worst=worst.max(residual);
        json!({"scalar_coordinates":w.scalar_coordinates,"cartesian_and_mu":w.cartesian_and_mu,"direct_HEPKit":measured,"from_scalar_coefficients":expected,"scaled_error":residual})
    }).collect::<Vec<_>>();
    println!(
        "{}",
        json!({"native_id":graph.id,"helicity_index":report.helicity_index,"ordered_colour_index":report.ordered_colour_index,"spin_dimension":dimension,"epsilon":eps,"seconds":seconds,"largest_scaled_error":worst,"points":rows})
    );
    if worst > 1e-7 {
        return Err(
            "direct nine-dimensional HEPKit scalar-cut witness exceeded its tolerance".into(),
        );
    }
    Ok(())
}
