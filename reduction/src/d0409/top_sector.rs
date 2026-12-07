//! The Euler derivative of the massless l subloop removes one of its adjacent propagators.
use super::reference::{Mod, Reference};
use super::{Edge, Event, GeneratedRows, N, Numerator, Powers, top};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};

fn pinches(n: Powers) -> [(Powers, i8); 3] {
    // D5=l², D6=(l+p1)², D7=(k+l+p1)² and D8=(k+p1)².
    let pinch = |raise: usize, lower: usize| {
        let mut x = n;
        x[raise] += 1;
        x[lower] -= 1;
        x
    };
    [(pinch(5, 4), 1), (pinch(6, 4), 1), (pinch(6, 7), -1)]
}

pub(super) fn certify(
    generator: &GeneratedRows<N>,
    edges: &[Edge],
    event: &Event,
    numer: &Numerator,
) -> Result<Value, String> {
    let archived = event.coordinates.each_ref().map(String::as_str);
    let alternate = ["12/23", "13", "-6", "-3", "-2", "-4"];
    let points = [
        (super::PRIME, super::D, archived, "archive"),
        (
            super::CHECK_PRIME,
            "29/7",
            alternate,
            "small rational physical chart",
        ),
        (
            super::CHECK_PRIME,
            "4",
            archived,
            "archive at exact integer dimension",
        ),
    ];
    let mut distinct = BTreeSet::new();
    let mut targets = vec![];
    for request in &numer.rows {
        let rank = request.isp_monomial.iter().sum::<i16>();
        if request.powers != top(request.isp_monomial)
            || request.isp_monomial.iter().any(|&i| i < 0)
            || !distinct.insert(request.powers)
        {
            return Err("invalid or duplicate projected request".into());
        }
        targets.push(json!({"powers":request.powers,"isp_monomial":request.isp_monomial,"numerator_rank":rank,
            "divisor_d_plus_integer":rank-4,"signed_pinches":pinches(request.powers)}));
    }
    let mut checks = vec![];
    for (prime, dimension, chart, chart_name) in points {
        let start = Instant::now();
        let arithmetic = Mod(prime);
        let point = std::iter::once(dimension)
            .chain(chart)
            .map(|s| arithmetic.rational(s))
            .collect::<Result<Vec<_>, _>>()?;
        let values: [u64; 7] = point.try_into().map_err(|_| "invalid coordinate count")?;
        let f = Zp64::new(prime);
        let coords = values.map(|v| f.to_element(v));
        let direct = Reference::new(arithmetic, values, edges)?;
        let mut singular = 0;
        for req in &numer.rows {
            let rank = req.isp_monomial.iter().sum::<i16>();
            let leading = (values[0] + prime + rank as u64 - 4) % prime;
            let mut expected = BTreeMap::new();
            if leading != 0 {
                expected.insert(req.powers, leading);
            } else {
                singular += 1;
            }
            for (n, sign) in pinches(req.powers) {
                expected.insert(n, if sign > 0 { prime - 1 } else { 1 });
            }
            let actual = generator
                .row(&f, &coords, req.powers, &[(3, 1)])?
                .into_iter()
                .map(|(n, c)| (n, f.from_element(&c)))
                .collect::<BTreeMap<_, _>>();
            if actual != expected || direct.row(req.powers, 3) != expected {
                return Err(format!(
                    "top-sector Euler rule mismatch at {prime}, {dimension}, {:?}",
                    req.powers
                ));
            }
        }
        checks.push(json!({"prime":prime,"dimension":dimension,"chart":chart,"chart_name":chart_name,
            "raw_rustred_rows_checked":numer.rows.len(),"raw_independent_derivatives_checked":numer.rows.len(),"zero_divisors":singular,
            "seconds":start.elapsed().as_secs_f64()}));
    }
    Ok(
        json!({"schema":"pp-tth.d0409.top-rank-pinch.v1","native_graph_id":numer.native_id,"point":event,"source":"Ordinary RustRed operator 3, contraction l and derivative l.",
        "identity":"(d-4+r) I(n) = I(n+e6-e5) + I(n+e7-e5) - I(n+e7-e8) for n=(1,1,1,1,1,1,1,1,-i,-j,-k), r=i+j+k; e_j numbered from 1.",
        "derivation":"l.d_l D5=2D5, l.d_l D6=D5+D6, l.d_l D7=D5+D7-D8 and l.d_l Z_i=Z_i. All remaining physical denominators are independent of l. The divergence of l is d. The route uses p1^2=0.",
        "regularity":"At d=4-2 epsilon the divisor is r-2 epsilon. At d=4, r=0 yields an identity among the three pinches and does not solve the top corner. At generic dimension all 84 can be solved.",
        "scope":"All ordered-colour, helicity-5 top-sector monomials of this native graph, including numerically small interpolation coefficients. Graph contact terms, seven-line master reductions and master values require separate work.",
        "numerator":"benchmarks/two-loop-D0409-scalar-requests.json","total_reductions":targets.len(),"targets":targets,"checks":checks}),
    )
}
