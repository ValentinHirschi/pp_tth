//! Exact rank-six D0409 e9-pinch tensor conversion; pure rational arithmetic with no Symbolica session.
#[path = "d0409_bubble/algebra.rs"]
mod algebra;
#[path = "d0409_bubble/contacts.rs"]
mod contacts;
#[path = "d0409_bubble/feynman.rs"]
mod feynman;
#[path = "d0409_bubble/project.rs"]
mod project;
use algebra::q;
use feynman::Test;
use project::{Chart, Directions, Expansion, Projector, combine};
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Deserialize)]
struct Input {
    exact_kinematic_chart: [String; 6],
    native_id: String,
    rows: Vec<Request>,
}
#[derive(Deserialize)]
struct Request {
    isp_monomial: [u8; 3],
}
fn serialize(map: &Expansion, top_only: bool) -> Value {
    json!(
        map.iter()
            .filter(|(k, _)| !top_only || k[1..] == [1, 1, 1, 1])
            .map(|(k, ds)| (k, ds.iter().map(ToString::to_string).collect::<Vec<_>>()))
            .collect::<Vec<_>>()
    )
}
fn write(path: &Path, v: &Value) -> Result<(), String> {
    let mut raw = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    raw.push(b'\n');
    std::fs::write(path, raw).map_err(|e| e.to_string())
}
fn main() -> Result<(), String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let args = std::env::args_os()
        .skip(1)
        .map(PathBuf::from)
        .collect::<Vec<_>>();
    let full_output = args.first().cloned();
    let out = args
        .get(1)
        .cloned()
        .unwrap_or_else(|| root.join("fixtures"));
    let file = args
        .get(4)
        .cloned()
        .unwrap_or_else(|| root.join("../benchmarks/two-loop-D0409-scalar-requests.json"));
    let raw = std::fs::read(&file).map_err(|e| e.to_string())?;
    let input: Input = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let vals = input
        .exact_kinematic_chart
        .iter()
        .map(|v| q(v))
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected six invariants")?;
    let chart = Chart::new(&vals);
    let mut projects = [[2, 1], [1, 2]].map(|pair| Projector::new(pair, &chart));
    let specifications = [
        ("37/10", [7, 0, 0, 0, 0]),
        ("29/7", [-2, 3, -5, 11, -7]),
        ("17/5", [13, -1, 7, 4, 5]),
    ];
    let mut tests = Vec::new();
    for (d, pt) in specifications {
        tests.push(Test::new(q(d)?, pt.map(Q::from), &chart));
    }
    let (mut full, mut small, mut cs, mut all_keys) =
        (vec![], vec![], BTreeSet::new(), BTreeSet::new());
    let (mut count, mut checked) = (0, 0);
    let mut projection_s = 0.;
    let mut verification_s = 0.;
    for request in input.rows {
        let [a, b, c] = request.isp_monomial;
        let ns: Directions = [a, b, c, 0];
        let rank = usize::from(a + b + c);
        let t = Instant::now();
        let left = projects[0].expand(ns);
        let right = projects[1].expand(ns);
        let mut combined = left.clone();
        combine(&mut combined, &right);
        projection_s += t.elapsed().as_secs_f64();
        let t = Instant::now();
        for test in &mut tests {
            let u = test.expected(ns, [2, 1]);
            let v = test.expected(ns, [1, 2]);
            if test.actual(&left, rank) != u
                || test.actual(&right, rank) != v
                || test.actual(&combined, rank) != u + v
            {
                return Err(format!(
                    "exact Feynman-parameter check failed for {ns:?} at d={}",
                    test.d
                ));
            }
            checked += 3;
        }
        verification_s += t.elapsed().as_secs_f64();
        for key in combined.keys() {
            if key[1..] == [1; 4] {
                cs.insert(key[0]);
            }
            all_keys.insert(*key);
        }
        let denom = (0..rank / 2)
            .map(|j| 2 * j as i32 - 1)
            .chain(std::iter::once(rank as i32 - 4))
            .collect::<Vec<_>>();
        let encode = |top_only| json!({"isp_monomial":[a,b,c],"denominator_factors_d_plus":denom,"terms":serialize(&combined,top_only)});
        small.push(encode(true));
        if full_output.is_some() {
            full.push(encode(false));
        }
        count += combined.len();
    }
    let provenance = json!({"schema":"pp-tth.d0409.e9-bubble-to-outer.v1","native_id":input.native_id,"event":input.exact_kinematic_chart,
        "source_numerator_blake3":blake3::hash(&raw).to_hex().to_string(),"source_numerator":if args.get(4).is_some(){"supplied signed top weights (input BLAKE3 recorded)"}else{"benchmarks/two-loop-D0409-scalar-requests.json"},
        "source":"Two positive D5-pinched terms of the exact l.d_l top identity. The source numerator's pre-existing seven-line contact is separate.",
        "route":"q=l+p1; A=q^2 (e10), B=(q+k)^2 (e11), X=k^2 (e8), [T1,T2,T3,T4]=[e5,e6,e7,e12]. Factor the undotted bubble B(1,1;X), proportional to (-X-i0)^(d/2-2).",
        "coefficient_format":"[outer powers (c,a1,a2,a3,a4), numerator coefficients in ascending d powers]. Divide by the product of (d+j) over denominator_factors_d_plus; numerator polynomials use exact rational strings.",
        "pairing":"Split q along k; 2q.k=B-A-X and q_perp^2=A-(B-A-X)^2/(4X). Pair transverse vectors using d-1 dimensions. Terms canceling a massless bubble denominator are scaleless. I(2,1)/I(1,1)=I(1,2)/I(1,1)=(3-d)/X.",
        "crosscheck":"Independent Feynman combination with q shifted to ell-x*k, full d-dimensional Gaussian pairings, and exact beta moments. Each of the two dotted tensors and their sum is verified separately for all three heldout d and outer coordinate points.",
        "checks":specifications,"exact_equalities":checked,"all_outer_terms":count,"distinct_outer_integrals":all_keys.len(),"full_spectator_c":cs});
    let mut compact = provenance.clone();
    compact["selection"] = json!("Only full outer-spectator columns, a1=a2=a3=a4=1.");
    compact["rows"] = json!(small);
    write(&out.join("two-loop-gg-d0409-e9-outer.json"), &compact)?;
    if let Some(path) = full_output {
        let mut detailed = provenance;
        detailed["selection"] = json!("Every outer column, including proper pinches.");
        detailed["rows"] = json!(full);
        write(&path, &detailed)?;
    }
    println!(
        "{}",
        json!({"terms":count,"full_spectator_c":cs,"distinct_outer_integrals":all_keys.len(),"exact_equalities":checked,"projection_seconds":projection_s,"crosscheck_seconds":verification_s})
    );
    if let Some(contacts) = args.get(2) {
        let full = args
            .get(3)
            .ok_or("provide a path for the all-column contact expansion")?;
        contacts::run(
            contacts,
            full,
            &out,
            &chart,
            &input.exact_kinematic_chart,
            &mut tests,
        )?;
    }
    Ok(())
}
