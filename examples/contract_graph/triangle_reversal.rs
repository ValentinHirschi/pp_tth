//! Compare the charge-conjugate light-triangle pair in a common loop routing.
use super::*;
use pp_tth::contraction::{ColourHelicities, TwoLoopGraphInfo};
use serde::Deserialize;
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufRead, BufReader},
};

#[derive(Deserialize)]
struct NativeTerm {
    powers: [u8; 11],
    epsilon_coefficients: [ColourHelicities; 3],
}
fn source(
    path: &str,
    point: &PhaseSpacePoint,
) -> Result<(TwoLoopGraphInfo, String, usize), String> {
    for l in BufReader::new(File::open(path).map_err(|e| e.to_string())?).lines() {
        let doc: serde_json::Value =
            serde_json::from_str(&l.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        if doc["stage"] != "cartesian_and_transverse_polynomial" {
            continue;
        }
        if let Some(recorded) = doc.get("point") {
            if recorded != &point_identity(point) {
                return Err("native orientation was sampled at another event".into());
            }
        } else if point_identity(point) != point_identity(&physical_point(0)?) {
            return Err("the legacy numerator belongs to the first archived event".into());
        }
        return Ok((
            serde_json::from_value(doc["native_graph"].clone()).map_err(|e| e.to_string())?,
            doc["model_fingerprint"]
                .as_str()
                .ok_or("missing HEPKit model structure fingerprint")?
                .into(),
            usize::try_from(
                doc["coefficient_monomials"]
                    .as_u64()
                    .ok_or("missing native coefficient count")?,
            )
            .map_err(|e| e.to_string())?,
        ));
    }
    Err("missing native two-loop graph".into())
}
fn weights(path: &str) -> Result<BTreeMap<[u8; 11], [ColourHelicities; 3]>, String> {
    let mut terms = BTreeMap::new();
    for l in BufReader::new(File::open(path).map_err(|e| e.to_string())?).lines() {
        let r: NativeTerm =
            serde_json::from_str(&l.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        if terms.insert(r.powers, r.epsilon_coefficients).is_some() {
            return Err("duplicate graph Cartesian power".into());
        }
    }
    Ok(terms)
}
pub(super) fn check(point: &PhaseSpacePoint, args: &[String]) -> Result<(), String> {
    let [left_graph, left_weights, right_graph, right_weights] = args else {
        return Err(
            "expected D0409 graph JSONL and weights, followed by D0410 graph JSONL and weights"
                .into(),
        );
    };
    let (left, ls, left_terms) = source(left_graph, point)?;
    let (right, rs, right_terms) = source(right_graph, point)?;
    if left.id != "03d24d5e579365973675dfdb14728450"
        || right.id != "09d61eb8e4f5d5d7225f895b9c4d5ddc"
        || ls != rs
    {
        return Err("expected the matched light-triangle charge-conjugation pair".into());
    }
    let [left_cycle] = left.closed_quark_edges.as_slice() else {
        return Err("the first orientation must have one closed fermion triangle".into());
    };
    let [right_cycle] = right.closed_quark_edges.as_slice() else {
        return Err("the second orientation must have one closed fermion triangle".into());
    };
    if left.edges.len() != right.edges.len()
        || left_cycle.len() != 3
        || right_cycle.len() != 3
        || !left_cycle.iter().all(|edge| right_cycle.contains(edge))
    {
        return Err("the two orientations have different internal graph edges".into());
    }
    for (a, b) in left.edges.iter().zip(&right.edges) {
        let reversed = left_cycle.contains(&a.edge);
        let s = if reversed { -1 } else { 1 };
        if a.edge != b.edge
            || a.pdg != b.pdg
            || a.loops[0] != s * b.loops[0]
            || a.loops[1] != -s * b.loops[1]
            || a.shift != b.shift.map(|v| s * v)
            || (a.source, a.target)
                != if reversed {
                    (b.target, b.source)
                } else {
                    (b.source, b.target)
                }
        {
            return Err(format!(
                "charge-reversed edge {} does not preserve its signed momentum",
                a.edge
            ));
        }
    }
    let bound = left
        .cubic_spin_degree(&ls)
        .ok_or("missing D0409 affine spin certificate")?;
    if right
        .cubic_spin_degree(&rs)
        .is_none_or(|r| r.maximum_degree != 1)
        || bound.maximum_degree != 1
    {
        return Err("wrong spin-dimension degree for triangle pair".into());
    }
    let a = weights(left_weights)?;
    let b = weights(right_weights)?;
    if a.is_empty() || a.len() != left_terms || b.len() != right_terms || !a.keys().eq(b.keys()) {
        return Err("the pair has different Cartesian supports".into());
    }
    // For N=3, sum f^{bed} T^cT^e Tr(T^aT^dT^c) = -i[8 TaTb+TbTa]/12.
    // Reversed trace gives i[(TaTb-TbTa)/12 + delta_ab I/8].
    // The three reversed massless propagator slashes change sign.
    let factors = [[1., 1. / 8., 0.], [1. / 8., -1. / 8., 3. / 16.]];
    let mut max_by_eps = [0_f64; 3];
    let mut scale_by_eps = [0_f64; 3];
    let mut max_component = 0_f64;
    let mut count = 0_u64;
    for (key, u) in &a {
        let v = &b[key];
        let l_power: u8 = key[4..8].iter().sum::<u8>() + key[9];
        let sign = if l_power % 2 == 0 { 1. } else { -1. };
        for h in 0..16 {
            let base = bound.constrained_epsilon(std::array::from_fn(|e| u[e][h][0]));
            for (side, (native, s)) in [(u, 1.), (v, sign)].into_iter().enumerate() {
                for c in 0..3 {
                    let got =
                        bound.constrained_epsilon(std::array::from_fn(|e| native[e][h][c] * s));
                    for j in 0..3 {
                        let target = base[j] * factors[side][c];
                        let error = norm(got[j] - target);
                        scale_by_eps[j] = scale_by_eps[j].max(norm(target));
                        max_by_eps[j] = max_by_eps[j].max(error);
                        max_component = max_component.max(error / (1. + norm(target)));
                        count += 1;
                    }
                }
            }
        }
    }
    let scaled = std::array::from_fn::<_, 3, _>(|i| max_by_eps[i] / (1. + scale_by_eps[i]));
    if scaled.iter().any(|x| *x > 1e-9) || max_component > 1e-7 {
        return Err(format!(
            "native charge-conjugation source disagrees with the Fierz decomposition: {scaled:?}, per component {max_component}"
        ));
    }
    let physical = pp_tth::amplitude::GgBorn::from_point(point)?;
    let laurent_factor =
        C64::new(0., -1.) / ((16. * std::f64::consts::PI.powi(2)).powi(2) * point.top_mass());
    let born_rows = physical.helicities.iter().enumerate().map(|(index, born)| {
        let amplitudes = [born.amplitudes[0], born.amplitudes[1], C64::default()];
        let contract = |multipliers: [f64; 3]| {
            let right = multipliers.map(|v| C64::new(v, 0.));
            pp_tth::amplitude::colour_inner_product(&amplitudes, &pp_tth::amplitude::GG_COLOUR_GRAM, &right) * laurent_factor
        };
        json!({
            "index": index, "helicities": born.helicities,
            "D0409": contract(factors[0]), "D0410": contract(factors[1]), "pair": contract([9./8.,0.,3./16.]),
        })
    }).collect::<Vec<_>>();
    println!(
        "{}",
        json!({"graphs":[left.id,right.id],"common_loop_routing":"k_D0410=k_D0409, l_D0410=-l_D0409. Cartesian l and mu12 change sign; mu11,mu22 and all external momenta are identical.","ordered_colour_multipliers_on_D0409_first_component":factors,
       "ordered_colour_multipliers_of_sum":[9./8.,0.,3./16.],"native_cartesian_rows_per_graph":a.len(),"physical_helicities":16,"complex_comparisons":count,"max_absolute_by_epsilon":max_by_eps,"scale_by_epsilon":scale_by_eps,"max_scaled_to_epsilon_cohort":scaled,"max_scaled_per_component":max_component,"spin_dimension_certificate":bound,"colour_summed_Born_dagger_times_loop_factor_GeV_minus2":born_rows,"Born_factor_convention":"Multiply this coefficient by the integrated native D0409 first ordered colour weight for the same helicity and Laurent order. Taking two times the real part yields the colour-summed, unaveraged interference. The coefficient includes -i/[(16 pi^2)^2 mt] and the native stripped Born conjugate."})
    );
    Ok(())
}
