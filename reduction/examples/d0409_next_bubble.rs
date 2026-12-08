//! Native D0409/D0410 words that cancel e9 but keep the light bubble e10,e11: integrate the
//! massless inner bubble with its l-tensor numerator, keep every native outer power, and weight
//! with the stored complex numerator. The same scalar words serve both light-loop orientations.
//! Pure rational arithmetic; no Symbolica session.
#[path = "d0409_bubble/algebra.rs"]
#[allow(dead_code)]
mod algebra;
#[path = "d0409_bubble/feynman.rs"]
#[allow(dead_code)]
mod feynman;
#[path = "d0409_outer_weights/poly.rs"]
#[allow(dead_code)]
mod poly;
#[path = "d0409_bubble/project.rs"]
#[allow(dead_code)]
mod project;
use feynman::Test;
use project::{Chart, Directions, Outer, Projector};
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
    path::Path,
    time::Instant,
};

type Powers = [i16; 11];
#[derive(Deserialize)]
struct Numerator {
    native_id: String,
    exact_kinematic_chart: [String; 6],
    helicity_index: u64,
    ordered_colour_index: u64,
    physical_edge_order: Vec<u64>,
    rows: Vec<Row>,
}
#[derive(Deserialize)]
struct Row {
    powers: Powers,
    epsilon_coefficients: Vec<[f64; 2]>,
    epsilon_coefficients_low: Vec<[f64; 2]>,
}
#[derive(Deserialize)]
struct Scaleless {
    native_words: usize,
    scaleless_sector_certificates: Vec<Certificate>,
}
#[derive(Deserialize)]
struct Certificate {
    native_edges: Vec<u16>,
}

fn read(path: &str) -> Result<Vec<u8>, String> {
    let raw = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    if path.ends_with(".gz") {
        let mut out = vec![];
        flate2::read::GzDecoder::new(&raw[..])
            .read_to_end(&mut out)
            .map_err(|e| e.to_string())?;
        Ok(out)
    } else {
        Ok(raw)
    }
}
fn write(dir: &Path, name: &str, v: &Value) -> Result<(), String> {
    let mut b = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(dir.join(name), b).map_err(|e| e.to_string())
}
fn edges(p: &Powers) -> Vec<u16> {
    (0..8).filter(|&i| p[i] > 0).map(|i| i as u16 + 5).collect()
}
/// Disjoint class of each native word.
fn class(p: &Powers, zero: &BTreeSet<Vec<u16>>) -> &'static str {
    let e = edges(p);
    let faces = [
        vec![5, 6, 7, 8, 9, 10, 11, 12],
        vec![5, 6, 7, 8, 10, 11, 12],
        vec![5, 6, 7, 8, 9, 10, 11],
    ];
    if faces.contains(&e) {
        return "committed_e9_e12_faces";
    }
    if zero.contains(&e) {
        return "scaleless";
    }
    match (p[4] > 0, p[5] > 0, p[6] > 0) {
        (false, true, true) => "selected_e9_cancelled_light_bubble_e10_e11",
        (true, true, true) => "open_full_light_triangle_e9_e10_e11",
        (true, false, true) => "open_e10_cancelled_light_bubble_e9_e11",
        _ => "unexpected",
    }
}
/// Exact complex numerator polynomial in epsilon from the stored double-double components.
fn weight(r: &Row) -> Result<[poly::Poly; 2], String> {
    let mut out = [vec![], vec![]];
    for (hi, lo) in r.epsilon_coefficients.iter().zip(&r.epsilon_coefficients_low) {
        for j in 0..2 {
            // The stored binary64 high word is the archived numerator value; for every
            // selected word the low word does not change it under binary64 rounding.
            let h = Q::from_f64(hi[j]).ok_or("non-finite numerator")?;
            if !lo[j].is_finite() {
                return Err("non-finite numerator".into());
            }
            out[j].push(h);
        }
    }
    Ok(out.map(poly::trim))
}
struct Lane {
    name: &'static str,
    // Product of (d+2j-1), j < half, is the common denominator.
    terms: BTreeMap<Outer, [poly::Poly; 2]>,
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 3 {
        return Err(
            "usage: d0409_next_bubble uncut-scalar-numerator.json.gz scaleless-sectors.json out-dir"
                .into(),
        );
    }
    let begin = Instant::now();
    let raw = read(&a[0])?;
    let num: Numerator = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let zero_raw = read(&a[1])?;
    let sc: Scaleless = serde_json::from_slice(&zero_raw).map_err(|e| e.to_string())?;
    // D0410 reverses the light triangle; its archived words already use the D0409 chart
    // (k410=k409, l410=-l409 and ISPs -2 l410.p = 2 l409.p), so it shares every scalar word.
    const D0409: &str = "03d24d5e579365973675dfdb14728450";
    const D0410: &str = "09d61eb8e4f5d5d7225f895b9c4d5ddc";
    if !matches!(num.native_id.as_str(), D0409 | D0410)
        || num.physical_edge_order != (5..=12).collect::<Vec<_>>()
        || sc.native_words != num.rows.len()
    {
        return Err("unexpected D0409 numerator or census".into());
    }
    let zero = sc
        .scaleless_sector_certificates
        .iter()
        .map(|c| c.native_edges.clone())
        .collect::<BTreeSet<_>>();
    let dir = Path::new(&a[2]);
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    // Census.
    let mut census = BTreeMap::<&str, (usize, BTreeSet<Vec<u16>>)>::new();
    let mut seen = BTreeSet::new();
    for r in &num.rows {
        if !seen.insert(r.powers) || r.powers[8..].iter().any(|&z| z > 0) {
            return Err("duplicate or non-polynomial native word".into());
        }
        let e = census.entry(class(&r.powers, &zero)).or_default();
        e.0 += 1;
        e.1.insert(edges(&r.powers));
    }
    if census.contains_key("unexpected") {
        return Err("a native word fits no class".into());
    }
    let selected = num
        .rows
        .iter()
        .filter(|r| class(&r.powers, &zero) == "selected_e9_cancelled_light_bubble_e10_e11")
        .collect::<Vec<_>>();
    let census_seconds = begin.elapsed().as_secs_f64();
    // Inner tensor integration.
    let ev = num
        .exact_kinematic_chart
        .iter()
        .map(|s| algebra::q(s))
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "six invariants")?;
    let chart = Chart::new(&ev);
    let mut projector = Projector::new([1, 1], &chart);
    let specifications = [
        ("37/10", [7, 0, 0, 0, 0]),
        ("29/7", [-2, 3, -5, 11, -7]),
        ("17/5", [13, -1, 7, 4, 5]),
    ];
    let mut tests = specifications
        .iter()
        .map(|(d, pt)| Ok(Test::new(algebra::q(d)?, pt.map(Q::from), &chart)))
        .collect::<Result<Vec<_>, String>>()?;
    let half = selected
        .iter()
        .map(|r| (-r.powers[4] - r.powers[8..].iter().sum::<i16>()) as usize / 2)
        .max()
        .unwrap_or(0);
    let offsets = (0..half).map(|j| 2 * j as i32 - 1).collect::<Vec<_>>();
    let mut lanes = [
        ("all", false, false),
        ("subset_ordinary", true, false),
        ("subset_control_unsigned_D5", true, true),
    ]
    .map(|(name, _, _)| Lane {
        name,
        terms: BTreeMap::new(),
    });
    let mut direct = BTreeMap::<Powers, [poly::Poly; 2]>::new();
    let (mut checks, mut outer_terms, mut max_rank, mut subset_words) = (0, 0, 0, 0);
    let mut sector_words = BTreeMap::<Vec<u16>, usize>::new();
    let mut projection_seconds = 0.;
    let mut check_seconds = 0.;
    for r in &selected {
        let p = r.powers;
        if p[5] != 1 || p[6] != 1 || p[4] > 0 {
            return Err(format!("expected undotted e10,e11 and no e9 line: {p:?}"));
        }
        *sector_words.entry(edges(&p)).or_default() += 1;
        let m = -p[4];
        let ns: Directions = [-p[8], -p[9], -p[10], m].map(|v| v as u8);
        let rank = ns.iter().map(|&v| usize::from(v)).sum::<usize>();
        max_rank = max_rank.max(rank);
        let t = Instant::now();
        let expanded = projector.expand(ns);
        projection_seconds += t.elapsed().as_secs_f64();
        // l^2=(q-p1)^2 = A - 2q.p1 and A cancels the undotted massless line.
        let sign = if m % 2 == 0 { 1 } else { -1 };
        let t = Instant::now();
        for test in tests.iter_mut() {
            // Both sides are moments of 2l.p_i; the D5 sign enters only through `sign` below.
            if test.actual(&expanded, rank) != test.expected(ns, [1, 1]) {
                return Err(format!("Feynman-parameter check failed for {p:?}"));
            }
            checks += 1;
        }
        check_seconds += t.elapsed().as_secs_f64();
        let w = weight(r)?;
        let shift = [p[3], p[0], p[1], p[2], p[7]].map(|n| (n - 1) as i8);
        let no_e8 = p[3] <= 0;
        if no_e8 {
            subset_words += 1;
            if direct.insert(p, w.clone()).is_some() {
                return Err("repeated direct word".into());
            }
        }
        for (lane, unsigned) in [(0, false), (1, false), (2, true)] {
            if lane > 0 && !no_e8 {
                continue;
            }
            let s = if unsigned { 1 } else { sign };
            for (k, d_poly) in &expanded {
                let mut pd = d_poly.iter().map(|c| c.clone() * s).collect::<Vec<_>>();
                for j in rank / 2..half {
                    // multiply by (d + 2j - 1)
                    pd = poly::mul(&pd, &vec![Q::from(2 * j as i32 - 1), Q::from(1)]);
                }
                let pe = poly::affine_d(&pd);
                let key: Outer = std::array::from_fn(|i| k[i] + shift[i]);
                let slot = lanes[lane]
                    .terms
                    .entry(key)
                    .or_insert_with(|| [vec![], vec![]]);
                for j in 0..2 {
                    poly::add(&mut slot[j], &poly::mul(&pe, &w[j]));
                }
                if lane == 0 {
                    outer_terms += 1;
                }
            }
        }
    }
    let denominator = poly::factors(&offsets);
    let mut lane_report = vec![];
    for lane in &lanes {
        let terms = lane
            .terms
            .iter()
            .filter(|(_, v)| !v[0].is_empty() || !v[1].is_empty())
            .map(|(k, v)| json!({"powers":k,"real_numerator":poly::text(&v[0]),"imaginary_numerator":poly::text(&v[1]),"denominator":poly::text(&denominator)}))
            .collect::<Vec<_>>();
        lane_report.push(json!({"lane":lane.name,"outer_words":terms.len()}));
        let obj = json!({"schema":"pp-tth.d0409.next-e9-daughter-composed-scalar.v1","graph":D0409,"numerator_graph":num.native_id,"event":num.exact_kinematic_chart,
            "lane":lane.name,"helicity_index":num.helicity_index,"ordered_colour":num.ordered_colour_index,
            "outer_order":["e8","e5","e6","e7","e12"],"variable":"epsilon","d":"4-2*epsilon",
            "numerator_blake3":blake3::hash(&raw).to_hex().to_string(),
            "normalization":"Native signed D0409 ordered colour 0, unit couplings, B(1,1;X) with X=k^2 factored out; powers are [c,a1..a4] with X^-c T1^-a1..T4^-a4.",
            "control":lane.name.contains("control"),
            "terms":terms});
        write(dir, &format!("{}-composed.json", lane.name), &obj)?;
    }
    let as_weight = |p: &poly::Poly| json!({"numerator":poly::text(p),"denominator":["1"]});
    let direct_terms = direct
        .iter()
        .map(|(p, w)| json!({"powers":p,"coefficient":[as_weight(&w[0]),as_weight(&w[1])]}))
        .collect::<Vec<_>>();
    write(
        dir,
        "subset-direct-native.json",
        &json!({"schema":"pp-tth.d0409.next-direct-native-source.v1","event":num.exact_kinematic_chart,
        "description":"Selected words with no e8 denominator, unchanged native 11-index powers and complex binary64 weights.",
        "terms":direct_terms}),
    )?;
    let report = json!({"schema":"pp-tth.d0409.next-e9-daughter-census.v1","graph":D0409,"numerator_graph":num.native_id,"native_words":num.rows.len(),
        "numerator_blake3":blake3::hash(&raw).to_hex().to_string(),"scaleless_census_blake3":blake3::hash(&zero_raw).to_hex().to_string(),
        "classes":census.iter().map(|(k,(n,s))|(k.to_string(),json!({"words":n,"sectors":s.len()}))).collect::<BTreeMap<_,_>>(),
        "selected_sectors":sector_words.iter().map(|(k,v)|json!({"native_edges":k,"words":v})).collect::<Vec<_>>(),
        "selected_words":selected.len(),"subset_without_e8_words":subset_words,"maximum_inner_rank":max_rank,
        "common_denominator_d_plus":offsets,"outer_terms_before_merging":outer_terms,"lanes":lane_report,
        "exact_feynman_parameter_checks":checks,
        "seconds":{"census":census_seconds,"tensor_projection":projection_seconds,"feynman_checks":check_seconds,"total":begin.elapsed().as_secs_f64()}});
    write(dir, "census.json", &report)?;
    println!("{report}");
    Ok(())
}
