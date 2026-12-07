//! Reproduce the exact closed-light-triangle IBP certificate from labelled
//! HEPKit routes. This replay only requires integer arithmetic.
use pp_tth::{
    families::Mass,
    two_loop::{
        routing::{Coeff, RoutedGraph},
        triangle_rule::{SignedLine, TriangleRule},
    },
};
use serde::Deserialize;
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::BufReader,
};

#[derive(Deserialize)]
struct Input {
    channel: String,
    selection: Option<String>,
    active_light_flavours: usize,
    routes: Vec<RoutedGraph>,
}

// Positive integer Gram forms keep the independently evaluated rational
// total derivative off all singular surfaces. The signed six-component
// identities themselves are exact polynomials for arbitrary Gram matrices.
fn dot(a: Coeff, b: Coeff, seed: i128) -> i128 {
    let a = a.map(i128::from);
    let b = b.map(i128::from);
    (0..6)
        .map(|i| (2 + i as i128 + seed) * a[i] * b[i])
        .sum::<i128>()
        + a.iter().sum::<i128>() * b.iter().sum::<i128>() * seed
}

// Evaluate N(r) and the direct product-rule derivative along r -> lambda*r.
// The two components are contractions with fixed test vectors.
fn numerator(r: Coeff, degree: usize) -> (i128, i128) {
    if degree == 0 {
        return (1, 0);
    }
    let mut components = r.map(i128::from);
    components.sort_by_key(|x| std::cmp::Reverse(x.abs()));
    let [x, y, ..] = components;
    let product = |factors: &[i128]| {
        factors
            .iter()
            .fold((1, 0), |(v, d), &f| (v * f, d * f + v * f))
    };
    let (first, first_derivative) = product(&vec![x; degree]);
    let mut mixed = vec![x; degree];
    mixed[0] = y;
    if degree > 1 {
        mixed[1] = y;
    }
    let (second, second_derivative) = product(&mixed);
    (first + 2 * second, first_derivative + 2 * second_derivative)
}

fn check_derivative(
    rule: &TriangleRule,
    powers: &[i32],
    d: i32,
    h: i32,
    seed: i128,
) -> Result<(), String> {
    let id = rule.step(powers, h)?;
    let [r, b, c] = rule.inner.each_ref().map(|x| x.coeff());
    let denominator = |line: &SignedLine| {
        dot(line.coeff(), line.coeff(), seed)
            + match line.mass {
                Mass::Zero => 0,
                Mass::Top => 11,
                Mass::Higgs => 17,
            }
    };
    let [dr, db, dc] = rule.inner.each_ref().map(denominator);
    let [ir, ib, ic] = rule.inner.each_ref().map(|x| x.slot);
    let [iq, is] = rule.transfers.each_ref().map(|x| x.slot);
    let gluon_scale = rule.transfers.each_ref().map(denominator);
    let denom = BTreeMap::from([
        (ir, dr),
        (ib, db),
        (ic, dc),
        (iq, gluon_scale[0]),
        (is, gluon_scale[1]),
    ]);
    let measure = powers[ir] + powers[iq] + powers[is];
    let mut rhs = 0i128;
    for t in &id.terms {
        let raised = (0..powers.len())
            .filter(|&i| t.powers[i] == powers[i] + 1)
            .collect::<Vec<_>>();
        let lowered = (0..powers.len())
            .filter(|&i| t.powers[i] == powers[i] - 1)
            .collect::<Vec<_>>();
        let ([up], [down]) = (raised.as_slice(), lowered.as_slice()) else {
            return Err("invalid index shift".into());
        };
        if t.powers[ir] + t.powers[iq] + t.powers[is] != measure - 1 {
            return Err("triangle recursion did not descend".into());
        }
        if *up != ib && *up != ic {
            return Err("triangle recurrence raised a spectator".into());
        }
        rhs += i128::from(t.weight) * denom[down] * if *up == ib { dc } else { db };
    }
    // Compute the logarithmic derivative directly, including the Euler
    // derivative of a degree-h numerator, then multiply by db*dc.
    let (n, dn) = numerator(r, h as usize);
    let direct = (i128::from(d - 2 * powers[ir]) * n + dn) * db * dc
        - 2 * i128::from(powers[ib]) * dot(r, b, seed) * dc * n
        - 2 * i128::from(powers[ic]) * dot(r, c, seed) * db * n;
    if n == 0 || direct != n * ((i128::from(d) + i128::from(id.dimensional_offset)) * db * dc - rhs)
    {
        return Err("indexed recurrence and direct total derivative disagree".into());
    }
    Ok(())
}

fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let (input, output, full) = match args.as_slice() {
        [input, output] => (input, output, false),
        [input, output, mode] if mode == "full" => (input, output, true),
        _ => {
            return Err(
                "usage: two_loop_triangle_rule GG_INVENTORY.json OUTPUT.json [full]".into(),
            );
        }
    };
    let src: Input = serde_json::from_reader(BufReader::new(
        File::open(input).map_err(|e| e.to_string())?,
    ))
    .map_err(|e| e.to_string())?;
    if src.channel != "gg" {
        return Err("choose the gg native inventory".into());
    }
    if full && src.selection.as_deref() != Some("full-labelled") {
        return Err("full mode requires a full-labelled native inventory".into());
    }
    let mut graphs = Vec::new();
    let mut count = BTreeMap::new();
    let mut examined = 0usize;
    let mut seen = BTreeSet::new();
    let mut reduced = BTreeSet::new();
    let mut fields = BTreeMap::new();
    let mut massive_transfers = BTreeMap::new();
    let mut example = BTreeMap::new();
    for g in src.routes {
        if g.family.propagators.len() != 8 {
            continue;
        }
        let closed = g
            .fermions
            .iter()
            .filter(|c| c.external.is_empty())
            .collect::<Vec<_>>();
        examined += 1;
        seen.insert(g.family.clone());
        let rule = if full {
            let Some(rule) = TriangleRule::from_denominators(&g)? else {
                continue;
            };
            rule
        } else {
            if closed.len() != 1 || closed[0].pdg != 1 || closed[0].edges.len() != 3 {
                continue;
            }
            TriangleRule::from_graph(&g)?.ok_or_else(|| format!("unmatched triangle {}", g.id))?
        };
        reduced.insert(g.family.clone());
        let tag = format!(
            "light{}_top{}_ghost{}",
            closed.iter().filter(|c| c.pdg < 6).count(),
            closed.iter().filter(|c| c.pdg == 6).count(),
            g.ghosts.len()
        );
        *fields.entry(tag.clone()).or_insert(0usize) += 1;
        let n_massive_transfers = rule
            .transfers
            .iter()
            .filter(|x| x.mass != Mass::Zero)
            .count();
        *massive_transfers
            .entry(n_massive_transfers)
            .or_insert(0usize) += 1;
        let n_top = g
            .family
            .propagators
            .iter()
            .filter(|p| p.mass == Mass::Top)
            .count();
        *count.entry(n_top).or_insert(0usize) += 1;
        for assignment in 0..3i32.pow(5) {
            let mut powers = [2, 3, 1, 4, 2, 1, 3, 2];
            let mut digits = assignment;
            for line in rule.inner.iter().chain(rule.transfers.iter()) {
                powers[line.slot] = 1 + digits % 3;
                digits /= 3;
            }
            for (dimension, degree, seed) in [(6, 0, 1), (7, 2, 3), (9, 5, 7)] {
                check_derivative(&rule, &powers, dimension, degree, seed)?;
            }
        }
        let unit = rule.step(&[1; 8], 0)?;
        let detailed = json!({"graph":g.name,"id":g.id,"top_lines":n_top,
            "native_signed_triangle":rule,"scalar_unit_identity":unit});
        if full {
            let short = |l: &SignedLine| [l.edge as i64, l.slot as i64, i64::from(l.sign)];
            graphs.push(json!({
                "graph":g.name,"id":g.id,"inner_edge_slot_sign":rule.inner.each_ref().map(short),
                "transfer_edge_slot_sign":rule.transfers.each_ref().map(short),
                "inner_and_outer_loops_in_native":rule.inner_and_outer_loops_in_native.new_from_native
            }));
            example.entry(tag).or_insert(detailed);
        } else {
            graphs.push(detailed);
        }
    }
    if !full && count != BTreeMap::from([(2, 8), (3, 8)]) {
        return Err(format!("unexpected eight-line triangle classes {count:?}"));
    }
    let doc = json!({
        "hepkit_revision":"cd79757a5285b44dbe29feed37040a731ace795e",
        "process":if full {"full gg to ttbar H, scalar criterion on all eight-line graphs"} else {"gg to ttbar H, one closed down-quark trace, all eight-line native light triangles"},
        "variables":"The three inner lines are A=r², B=(r+Q)²−m_Q², C=(r+R)²−m_R². The transfers X=Q²−m_Q² and Y=R²−m_R² are separate scalar denominators of matching mass. Every remaining line is independent of r at fixed outer loop.",
        "identity":"(D+h−2a−b−c) I = b I[(A−X)/B] + c I[(A−Y)/C], from the dimensionally regulated integral of ∂r·(r times integrand). Here a,b,c are exponents of A,B,C. The numerator is homogeneous of degree h in r; a polynomial can be decomposed by degree.",
        "termination":"Each term reduces a+x+y by one, so positive powers of all five slots reach a proper pinch. Division uses symbolic D=4−2 epsilon. This proves no eight-line master is required in these triangle sectors; the new seven-line daughters still require reduction.",
        "checks":"All signed transfers and spectator independence verified exactly. The indexed and directly differentiated integrands agree for all 243 assignments of powers 1,2,3 to the five affected lines, at three nonsingular Euclidean integer Gram forms and homogeneous polynomial degrees h=0,2,5.",
        "total_derivative_checks":graphs.len()*243*3,
        "active_light_flavours":src.active_light_flavours,
        "eight_line_graphs_in_input":examined,"eight_line_families_in_input":seen.len(),
        "reduced_graphs":graphs.len(),"reduced_families":reduced.len(),"matched_closed_trace_classes":fields,
        "graphs_by_number_of_massive_lines":count,"graphs_by_number_of_massive_transfers":massive_transfers,
        "examples":example,"graphs":graphs
    });
    std::fs::write(
        output,
        serde_json::to_vec_pretty(&doc).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())
}
