//! Ordered T0 chords and its independent two-parameter causal quadrature.
use pp_tth::{
    families::{Family, Mass, Propagator},
    master_bank::two_loop_transport as de,
    two_loop::bubble_insertion::physical_pentagon::{IntegrationOrder, finite_hv_moment},
};
use serde_json::{Value, json};
use std::time::Instant;

/// The finite HV bubble insertion is exactly minus the scalar D=6 pentagon.
/// Its two projective integrations choose different massless parameters.
pub(crate) fn direct_pentagon(x: &de::Coordinates) -> Result<([f64; 2], Value), String> {
    let chart = x.clone().map(|v| v.to_f64());
    let start = Instant::now();
    let mut grids = Vec::new();
    let mut finest = Vec::new();
    for order in [64, 128, 256] {
        for placement in [
            IntegrationOrder::FirstMassless,
            IntegrationOrder::FourthMassless,
        ] {
            let value = finite_hv_moment(chart, order, placement)?;
            let z = [-value.value.re, -value.value.im];
            if order == 256 {
                finest.push(z);
            }
            grids.push(json!({"order":order,"parameter":placement,"re":z[0],"im":z[1],"evaluations":value.evaluations}));
        }
    }
    let central = std::array::from_fn(|i| (finest[0][i] + finest[1][i]) * 0.5);
    let grid_difference = (finest[0][0] - finest[1][0]).hypot(finest[0][1] - finest[1][1]);
    let details = json!({
        "re":central[0],
        "im":central[1],
        "absolute_difference_of_two_order256_grids":grid_difference,
        "six_quadratures_seconds":start.elapsed().as_secs_f64(),
        "grids":grids,
    });
    Ok((central, details))
}

pub(crate) fn t0_family(beams: bool, tops: bool) -> Family {
    let shifts = [
        [0, 0, 0, 0],
        [0, 0, -1, 0],
        [-1, -1, 0, 1],
        [-1, -1, 0, 0],
        [0, -1, 0, 0],
    ];
    let masses = [Mass::Zero, Mass::Top, Mass::Top, Mass::Zero, Mass::Zero];
    Family {
        propagators: shifts
            .into_iter()
            .zip(masses)
            .map(|(mut shift, mass)| {
                if beams {
                    shift.swap(0, 1);
                }
                if tops {
                    shift.swap(2, 3);
                }
                Propagator { mass, shift }
            })
            .collect(),
    }
}
