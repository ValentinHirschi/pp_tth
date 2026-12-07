//! Recover the transverse proper Hggg* current from the four signed open
//! top-pair spin projections. The on-shell pair probes exactly this subspace.
use super::coefficients::norm;
use pp_tth::{
    amplitude::{C64, GgBorn},
    contraction::ColourHelicities,
};
use serde_json::{Value, json};

pub(super) fn compare(
    point: &str,
    born: &GgBorn,
    orders: &[ColourHelicities],
) -> Result<Value, String> {
    if orders.len() != 3 {
        return Err("expected box epsilon^-2, epsilon^-1 and epsilon^0".into());
    }
    let spins: Vec<_> = orders
        .iter()
        .map(|r| super::coefficients::interference(born, r))
        .collect();
    let mut seen = [false; 17];
    let mut absolute = [0_f64; 3];
    let mut born_scaled = [0_f64; 3];
    let mut finite_relative = 0_f64;
    for l in include_str!("../../benchmarks/oracle/two_loop_gg/closed_higgs_boxes.csv")
        .lines()
        .skip(1)
    {
        let f: Vec<_> = l.split(',').collect();
        if f[0] != point {
            continue;
        }
        let h = if f[1] == "sum" {
            16
        } else {
            born.helicities
                .iter()
                .position(|h| {
                    h.helicities
                        .map(|x| if x < 0 { '-' } else { '+' })
                        .into_iter()
                        .collect::<String>()
                        == f[1]
                })
                .ok_or("unknown box control helicity")?
        };
        if seen[h] {
            return Err("duplicate box MadLoop check".into());
        }
        seen[h] = true;
        let parse = |i: usize| f[i].parse::<f64>().map_err(|e| e.to_string());
        let scale = parse(2)?.max(1e-12 * born.spin_colour_sum);
        for n in 0..3 {
            let reference = C64::new(parse(3 + n)?, parse(6 + n)?);
            let delta = norm(spins[n][h] - reference);
            absolute[n] = absolute[n].max(delta);
            born_scaled[n] = born_scaled[n].max(delta / scale);
            if n == 2 && norm(reference) > 1e-12 * scale {
                finite_relative = finite_relative.max(delta / norm(reference));
            }
        }
    }
    if !seen.into_iter().all(|v| v) || born_scaled.into_iter().any(|v| v > 1e-7) {
        return Err(format!(
            "incomplete or discrepant six-box MadLoop check at {point}: {born_scaled:?}"
        ));
    }
    Ok(
        json!({"matched_signed_rows":17,"maximum_absolute_by_order":absolute,"maximum_over_row_born":born_scaled,"maximum_finite_relative_above_1e-12_Born":finite_relative}),
    )
}

pub(super) fn transverse(born: &GgBorn, rows: &ColourHelicities) -> Result<Value, String> {
    let measured =
        pp_tth::two_loop::closed_higgs_three_gluon::TransverseBoxCurrent::from_colour_helicities(
            born, rows,
        )?;
    let currents:Vec<_>=measured.currents.iter().enumerate().map(|(b,v)|
        json!({"beam_helicities":&born.helicities[4*b].helicities[..2],"contravariant_current":v})).collect();
    Ok(
        json!({"definition":"j_tt dot H_perp / K_squared equals A_commutator, j_tt = ubar gamma^mu v in GeV",
        "K_GeV":measured.momentum_gev,"K_squared_GeV2":measured.virtuality_gev2,"currents":currents,
        "max_top_spin_residual_GeV^-1":measured.maximum_spin_residual,"max_absolute_K_dot_H_GeV":measured.maximum_longitudinal_residual}),
    )
}
