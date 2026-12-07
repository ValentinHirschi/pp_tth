use super::{Chart, Directions, Projector, Test, serialize, write};
use serde::Deserialize;
use serde_json::json;
use std::{collections::BTreeSet, path::Path, time::Instant};

#[derive(Deserialize)]
struct File {
    native_id: String,
    exact_kinematic_chart: [String; 6],
    rows: Vec<Row>,
}
#[derive(Deserialize)]
struct Row {
    powers: [i16; 11],
    isp_monomial: [u8; 3],
    retained_physical_exponent: u8,
}

pub fn run(
    path: &Path,
    full_output: &Path,
    out: &Path,
    chart: &Chart,
    expected: &[String; 6],
    tests: &mut [Test],
) -> Result<(), String> {
    let raw = std::fs::read(path).map_err(|e| e.to_string())?;
    let src: File = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    if src.native_id != "03d24d5e579365973675dfdb14728450" || &src.exact_kinematic_chart != expected
    {
        return Err("native e9 contact event mismatch".into());
    }
    let mut projector = Projector::new([1, 1], chart);
    let mut rows = vec![];
    let mut small = vec![];
    let mut cs = BTreeSet::new();
    let mut all = BTreeSet::new();
    let mut indexes = BTreeSet::new();
    let (mut count, mut checks, mut maximum_inner_rank) = (0, 0, 0);
    let start = Instant::now();
    for input in src.rows {
        let p = input.powers;
        let h = input.retained_physical_exponent;
        if h == 0
            || i16::from(h) != 1 - p[4]
            || p[..8].iter().enumerate().any(|(i, &n)| i != 4 && n != 1)
            || p[8..] != input.isp_monomial.map(|v| -i16::from(v))
            || !indexes.insert(p)
        {
            return Err("duplicate or invalid one-pinched source powers".into());
        }
        let m = h - 1;
        let [a, b, c] = input.isp_monomial;
        let ns: Directions = [a, b, c, m];
        let rank = usize::from(a + b + c + m);
        maximum_inner_rank = maximum_inner_rank.max(rank);
        let mut expanded = projector.expand(ns);
        let sign = if m % 2 == 0 { 1 } else { -1 };
        if sign < 0 {
            for poly in expanded.values_mut() {
                for c in poly {
                    *c = -c.clone();
                }
            }
        }
        for test in tests.iter_mut() {
            let expected = test.expected(ns, [1, 1]) * sign;
            if test.actual(&expanded, rank) != expected {
                return Err(format!("native e9 contact Feynman check failed for {p:?}"));
            }
            checks += 1;
        }
        for k in expanded.keys() {
            all.insert(*k);
            if k[1..] == [1, 1, 1, 1] {
                cs.insert(k[0]);
            }
        }
        let factors = (0..rank / 2).map(|j| 2 * j as i32 - 1).collect::<Vec<_>>();
        let entry = |upper| json!({"powers":p,"isp_monomial":[a,b,c],"retained_physical_exponent":h,"denominator_factors_d_plus":factors,"terms":serialize(&expanded,upper)});
        small.push(entry(true));
        rows.push(entry(false));
        count += expanded.len();
    }
    let common = json!({"schema":"pp-tth.d0409.native-e9-contact-outer.v1","native_id":src.native_id,"source_numerator_blake3":blake3::hash(&raw).to_hex().to_string(),"event":expected,
        "outer_power_order":["e8","e5","e6","e7","e12"],"source":"Native D5-contact coefficients; these contributions are distinct from the two D5 pinches induced by the eight-line IBP.",
        "identity":"For m=-n_D5, l^2=(q-p1)^2=A-2q.p1; A terms cancel the single massless A line and integrate to scaleless one-line tensors. Thus (l^2)^m survives as (-2q.p1)^m in the bubble with undotted A,B.",
        "coefficient_format":"Each term is [outer powers, ascending d numerator]. Divide by all (d+j) in denominator_factors_d_plus. B(1,1;X) is factored out.",
        "source_monomials":rows.len(),"maximum_tensor_rank":maximum_inner_rank,"all_outer_terms":count,"distinct_outer_powers":all.len(),"full_spectator_c":cs,"exact_feynman_parameter_checks":checks});
    let mut compact = common.clone();
    compact["selection"] = json!("Full outer spectators.");
    compact["rows"] = json!(small);
    write(
        &out.join("two-loop-gg-d0409-e9-contact-outer.json"),
        &compact,
    )?;
    let mut full = common;
    full["selection"] = json!("All outer powers.");
    full["rows"] = json!(rows);
    write(full_output, &full)?;
    println!(
        "{}",
        json!({"contact_rows":indexes.len(),"contact_terms":count,"contact_c":cs,"exact_checks":checks,"seconds":start.elapsed().as_secs_f64()})
    );
    Ok(())
}
