//! Convert native Cartesian and transverse numerators to signed propagator and ISP powers.
#[path = "scalar_requests/closed_box.rs"]
mod closed_box;
#[path = "scalar_requests/uncut.rs"]
mod uncut;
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
type Polynomial<const N: usize> = BTreeMap<[u8; N], F>;
type P = Polynomial<4>;
const ONE: [u8; 4] = [0; 4];

#[derive(Deserialize)]
struct Completion {
    #[serde(default)]
    native_id: Option<String>,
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
    retain_all_propagators: bool,
    #[serde(default)]
    cartesian_probes: Vec<[f64; 11]>,
    #[serde(default)]
    scalar_probes: Vec<[f64; 11]>,
    #[serde(default)]
    d4_box_functional: Option<String>,
    #[serde(default)]
    d4_box_native_cartesian_frame: bool,
    #[serde(default)]
    full_cut_reference: Option<String>,
    helicity: usize,
    colour: usize,
}
fn add<const N: usize>(p: &mut Polynomial<N>, q: &Polynomial<N>, f: F) {
    for (&n, &v) in q {
        *p.entry(n).or_default() += v * f;
    }
}
fn mul<const N: usize>(a: &Polynomial<N>, b: &Polynomial<N>) -> Polynomial<N> {
    let mut r = Polynomial::new();
    for (&i, &x) in a {
        for (&j, &y) in b {
            let n = std::array::from_fn(|k| i[k] + j[k]);
            *r.entry(n).or_default() += x * y;
        }
    }
    r
}
fn evaluate<const N: usize>(p: &Polynomial<N>, u: [F; N]) -> F {
    p.iter().fold(F::default(), |r, (key, v)| {
        r + *v * (0..N).fold(F::from(1.), |c, i| c * u[i].pow(u64::from(key[i])))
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

fn coordinate_polynomials<const N: usize>(
    sol: &[Vec<F>],
    gram_inverse: &[Vec<F>],
    inv: &[Vec<F>],
    columns: [Option<usize>; N],
) -> (Vec<Polynomial<N>>, [Polynomial<N>; 11]) {
    let y: Vec<Polynomial<N>> = sol
        .iter()
        .map(|row| {
            let mut p = Polynomial::from([([0; N], row[11])]);
            for (i, column) in columns.iter().enumerate() {
                if let Some(col) = column {
                    let mut n = [0; N];
                    n[i] = 1;
                    p.insert(n, row[*col]);
                }
            }
            p
        })
        .collect();
    let mut variables: [Polynomial<N>; 11] = std::array::from_fn(|_| Polynomial::new());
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
        let mut pol = Polynomial::new();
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
    (y, variables)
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
    let weight_stem = std::path::Path::new(weights)
        .file_stem()
        .and_then(|s| s.to_str())
        .filter(|s| s.len() == 32 && s.bytes().all(|b| b.is_ascii_hexdigit()));
    if let (Some(spec_id), Some(weight_id)) = (spec.native_id.as_deref(), weight_stem)
        && spec_id != weight_id
    {
        return Err("scalar chart and native weight filename identify different graphs".into());
    }
    let expected = spec.native_id.as_deref().or(weight_stem);
    let mut candidates = Vec::new();
    for line in BufReader::new(File::open(source).map_err(|e| e.to_string())?).lines() {
        let v: serde_json::Value =
            serde_json::from_str(&line.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        if v["channel"] == "gg"
            && v["stage"] == "cartesian_and_transverse_polynomial"
            && expected.is_none_or(|id| v["native_graph"]["id"] == id)
        {
            candidates.push(v);
        }
    }
    let [line] = candidates.as_slice() else {
        return Err(format!(
            "expected one matching native gluon tensor, found {}; supply its native_id for a multi-graph source",
            candidates.len()
        ));
    };
    let physical_point = point_identity(point);
    if let Some(origin) = line.get("point") {
        if origin != &physical_point {
            return Err("the two-loop Cartesian source was generated at a different event".into());
        }
    } else if physical_point != point_identity(&super::physical_point(0)?) {
        return Err("legacy Cartesian source without a recorded event is restricted to the first archived event".into());
    }
    let g: TwoLoopGraphInfo =
        serde_json::from_value(line["native_graph"].clone()).map_err(|e| e.to_string())?;
    let spin_bound = line["model_fingerprint"]
        .as_str()
        .and_then(|fingerprint| g.cubic_spin_degree(fingerprint));
    let mut maximum_unconstrained = [0_f64; 3];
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
    let mut a = vec![vec![F::default(); 23]; 11];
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
        a[i][15 + i] = F::from(1.);
    }
    for i in 0..3 {
        for j in 0..11 {
            a[8 + i][j] = F::from(spec.isp_forms[i][j]);
        }
        a[8 + i][11] = F::from(-spec.isp_constants[i]);
        a[8 + i][12 + i] = F::from(1.);
    }
    let sol = solve(a.clone(), 11)?;
    let mut cart = vec![vec![F::default(); 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            cart[i][j] = p[i][j] * F::from(if j == 0 { 2. } else { -2. });
        }
        cart[i][4 + i] = F::from(1.);
    }
    let inv = solve(cart, 4)?;
    if spec.retain_all_propagators {
        if spec.retained_physical_slot.is_some() || spec.full_cut_reference.is_some() {
            return Err("the uncut chart already retains all eight propagators".into());
        }
        let columns = std::array::from_fn(|i| Some(if i < 8 { 15 + i } else { 12 + i - 8 }));
        let (y, variables) = coordinate_polynomials(&sol, &gram_inverse, &inv, columns);
        return uncut::project(
            &spec,
            line,
            spin_bound.as_ref(),
            weights,
            &g,
            physical_point,
            p,
            &a,
            &y,
            &variables,
        );
    }
    let columns = [
        Some(12),
        Some(13),
        Some(14),
        spec.retained_physical_slot.map(|i| 15 + i),
    ];
    let (y, variables) = coordinate_polynomials(&sol, &gram_inverse, &inv, columns);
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
        let mut raw = [C64::default(); 3];
        for (eps, value) in raw.iter_mut().enumerate() {
            let cell = &row["epsilon_coefficients"][eps][spec.helicity][spec.colour];
            *value = C64::new(
                cell["re"].as_f64().ok_or("missing real coefficient")?,
                cell["im"].as_f64().ok_or("missing imaginary coefficient")?,
            );
            maximum_unconstrained[eps] = maximum_unconstrained[eps].max(norm(*value));
        }
        let weights = spin_bound
            .as_ref()
            .map_or(raw, |b| b.constrained_epsilon(raw));
        for (eps, z) in weights.into_iter().enumerate() {
            for (i, part) in [z.re, z.im].into_iter().enumerate() {
                let v = F::from(part);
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
            let rhs = columns.iter().zip(u).fold(row[11], |v, (col, x)| {
                v + col.map_or(F::default(), |j| row[j] * x)
            });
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
    output["point"] = physical_point;
    output["helicities_beam1_beam2_top_antitop"] = json!(std::array::from_fn::<_, 4, _>(|j| {
        if spec.helicity & (1 << (3 - j)) == 0 {
            -1
        } else {
            1
        }
    }));
    output["ordered_colour_tensor"] =
        json!(["(T^a T^b)_ij", "(T^b T^a)_ij", "delta(a,b) delta(i,j)"][spec.colour]);
    if let Some(bound) = spin_bound {
        let residual = maximum_unconstrained
            .iter()
            .skip(1 + bound.maximum_degree)
            .copied()
            .fold(0., f64::max);
        if residual > 1e-9 * maximum_unconstrained.into_iter().fold(1., f64::max) {
            return Err(
                "unconstrained spin-dimension terms disagree with exact cubic metric count".into(),
            );
        }
        output["cubic_spin_degree_certificate"] = json!({"bound":bound,"maximum_unconstrained_cartesian_weight_by_epsilon_power":maximum_unconstrained,"construction":"At most one D_s per closed metric path, plus one when the two open-line gamma indices are contracted with each other. Fit the allowed epsilon degree to the native D_s=6 and 8 values."});
    }
    if let Some(path) = spec.d4_box_functional.as_deref() {
        output["independent_D4_box_trace"] =
            closed_box::verify(point, &spec, &variables, path, &output)?;
    }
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

/// Contract a fresh HEPKit graph at real scalar-chart or complex four-dimensional controls.
pub(super) fn check_native(
    point: &PhaseSpacePoint,
    model: std::sync::Arc<feynkit_model::Model>,
    graph_path: &str,
    scalar_path: &str,
) -> Result<(), String> {
    #[derive(Deserialize)]
    struct Witness {
        scalar_coordinates: Vec<f64>,
        cartesian_and_mu: [f64; 11],
        epsilon_coefficients: [[f64; 2]; 3],
    }
    #[derive(Deserialize)]
    struct FourDimensionalCut {
        loop_momenta: ([C64; 4], [C64; 4]),
        analytic_numerator: C64,
        absolute_scalar_terms: f64,
    }
    #[derive(Deserialize)]
    struct Report {
        native_id: String,
        helicity_index: usize,
        ordered_colour_index: usize,
        #[serde(default)]
        spin_dimension: Option<usize>,
        #[serde(default)]
        witnesses: Vec<Witness>,
        #[serde(default)]
        four_dimensional_maximal_cut: Vec<FourDimensionalCut>,
        #[serde(default)]
        point: Option<serde_json::Value>,
    }
    let report: Report =
        serde_json::from_reader(File::open(scalar_path).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let physical = point_identity(point);
    if report
        .point
        .as_ref()
        .is_some_and(|observed| observed != &physical)
        || (report.point.is_none() && physical != point_identity(&super::physical_point(0)?))
    {
        return Err("the signed two-loop cut controls were prepared at a different event".into());
    }
    let diagram = feynkit_graph::FeynmanDiagram::from_dot(
        model,
        &std::fs::read_to_string(graph_path).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    let graph = TwoLoopGraphInfo::from_diagram(&diagram)?;
    if graph.id != report.native_id
        || report.helicity_index >= 16
        || report.ordered_colour_index >= 3
        || (report.witnesses.is_empty() && report.four_dimensional_maximal_cut.is_empty())
    {
        return Err(
            "the scalar-cut witness must match a native graph and a physical helicity/colour"
                .into(),
        );
    }
    if !report.four_dimensional_maximal_cut.is_empty() {
        let coordinates = report
            .four_dimensional_maximal_cut
            .iter()
            .map(|r| r.loop_momenta)
            .collect::<Vec<_>>();
        let start = Instant::now();
        let results = pp_tth::contraction::TwoLoopNumerator::direct_at_complex_four_momenta(
            &diagram,
            Channel::Gg,
            point,
            &coordinates,
        )?;
        let mut largest = 0_f64;
        let rows = results.iter().zip(&report.four_dimensional_maximal_cut)
            .map(|(amplitudes, cut)| {
                let actual = amplitudes[report.helicity_index][report.ordered_colour_index];
                let scaled = norm(actual - cut.analytic_numerator) / (1. + cut.absolute_scalar_terms);
                largest = largest.max(scaled);
                json!({
                    "loop_momenta": cut.loop_momenta, "direct_HEPKit_D4": actual,
                    "direct_HEPKit_D4_by_helicity": amplitudes.map(|colours| colours[report.ordered_colour_index]),
                    "analytic_D4": cut.analytic_numerator, "absolute_scalar_terms": cut.absolute_scalar_terms,
                    "scaled_error": scaled,
                })
            }).collect::<Vec<_>>();
        if largest > 1e-8 {
            return Err(format!(
                "native four-dimensional cut disagrees with the analytic trace by {largest}"
            ));
        }
        println!(
            "{}",
            json!({"native_id":graph.id,"helicity_index":report.helicity_index,"ordered_colour_index":report.ordered_colour_index,"spin_dimension":4,"checks":rows,"largest_scaled_error":largest,"seconds":start.elapsed().as_secs_f64()})
        );
        return Ok(());
    }
    let coordinates = report
        .witnesses
        .iter()
        .map(|r| r.cartesian_and_mu)
        .collect::<Vec<_>>();
    let dimension = report.spin_dimension.unwrap_or(9);
    if !(6..=9).contains(&dimension) {
        return Err("native scalar Gram checks support D_s=6,7,8,9".into());
    }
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
    let rows = report.witnesses.iter().zip(&direct).map(|(witness, amplitudes)| {
        let measured = amplitudes[report.helicity_index][report.ordered_colour_index];
        let expected = witness.epsilon_coefficients.iter().rev()
            .fold(C64::default(), |acc, [re, im]| acc * eps + C64::new(*re, *im));
        let residual = norm(measured - expected) / (1. + norm(measured));
        worst = worst.max(residual);
        json!({
            "scalar_coordinates": witness.scalar_coordinates, "cartesian_and_mu": witness.cartesian_and_mu,
            "direct_HEPKit": measured, "from_scalar_coefficients": expected, "scaled_error": residual,
        })
    }).collect::<Vec<_>>();
    println!(
        "{}",
        json!({"native_id":graph.id,"helicity_index":report.helicity_index,"ordered_colour_index":report.ordered_colour_index,"spin_dimension":dimension,"epsilon":eps,"seconds":seconds,"largest_scaled_error":worst,"points":rows})
    );
    if worst > 1e-7 {
        return Err("direct HEPKit scalar-cut witness exceeded its tolerance".into());
    }
    Ok(())
}
