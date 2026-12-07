//! Causal finite μq² scalar for the two unpinched qqbar light-bubble pentagons.
use pp_tth::{
    amplitude::C64,
    contraction::TwoLoopGraphInfo,
    kinematics::{Orientation, PhaseSpacePoint},
    two_loop::bubble_insertion::{
        BubbleInsertion,
        physical_pentagon::{
            IntegrationOrder, finite_hv_moment, ordinary_poles, scalar_at_minus_third,
        },
        transverse_trace,
    },
};
use serde_json::{Value, json};
use std::time::Instant;

fn t0_witness(g: TwoLoopGraphInfo) -> Result<Value, String> {
    let b =
        BubbleInsertion::identify(&g).ok_or("expected a genuine nonfactorizing fermion bubble")?;
    if !b.tree_edges.is_empty() || b.external_attachments != 5 || b.other_outer_lines.len() != 4 {
        return Err("expected a five-point bridge-free pentagon with a doubled gluon".into());
    }
    // ℓ, ℓ−pt, ℓ−pt−pH, ℓ−p1−p2, ℓ−p2, with fixed external labels.
    let shifts = [
        [0, 0, 0, 0],
        [0, 0, -1, 0],
        [-1, -1, 0, 1],
        [-1, -1, 0, 0],
        [0, -1, 0, 0],
    ];
    let zero = [true, false, false, true, true];
    let mut matches = vec![];
    for j in [0, 3] {
        for sign in [-1, 1] {
            let mut slots = vec![];
            let translation = shifts[j].map(|x| -x);
            for (i, r) in shifts.iter().enumerate() {
                let t = std::array::from_fn(|k| sign * (r[k] + translation[k]));
                if i == j {
                    slots.push(b.gluon_edges.to_vec());
                } else if let Some(e) = b
                    .other_outer_lines
                    .iter()
                    .find(|e| e.shift == t && e.massless == zero[i])
                {
                    slots.push(vec![e.edge]);
                } else {
                    break;
                }
            }
            if slots.len() == 5 {
                matches.push(json!({"graph":g.name,"graph_id":g.id,"light_edges":b.light_edges,
                    "published_T0_slots_to_native_edges":slots,"dressed_T0_slot":j+1,"ell_sign":sign,
                    "ell_translation":translation,"distinct_unpinched_denominators":g.loop_denominators}));
            }
        }
    }
    if matches.len() != 1 {
        return Err(format!(
            "expected one fixed-label T0 witness for {}, found {}",
            g.name,
            matches.len()
        ));
    }
    Ok(matches.pop().unwrap())
}

fn abs(z: C64) -> f64 {
    z.re.hypot(z.im)
}

fn main() -> Result<(), String> {
    let file =
        std::fs::File::open("benchmarks/two-loop-bubble-graphs.json").map_err(|e| e.to_string())?;
    let mut parents: Vec<Value> = serde_json::from_reader(file).map_err(|e| e.to_string())?;
    let qq = parents
        .iter_mut()
        .find(|v| v["channel"] == "qqbar")
        .ok_or("missing qqbar graph input")?;
    let mut graphs = vec![];
    for field in ["graph", "opposite_insertion"] {
        let g: TwoLoopGraphInfo =
            serde_json::from_value(qq[field].take()).map_err(|e| e.to_string())?;
        graphs.push(t0_witness(g)?);
    }
    // These are independent complex source values, not inputs to integration.
    // arXiv:2312.08131v2 anc/T0/boundaries.m and benchmarks/s{1,2,3,4}.m,
    // row 18, ε³. Lower weights of that row vanish throughout.
    let points = [
        (
            [
                562. / 11.,
                89. / 11.,
                -36. / 13.,
                305. / 3.,
                -52. / 21.,
                9. / 56.,
                360. / 197.,
            ],
            [-4.119580757468919, 2.3756612489762357],
        ),
        (
            [
                19. / 3.,
                46. / 3.,
                -24. / 7.,
                383. / 5.,
                -61. / 28.,
                25. / 118.,
                97. / 896.,
            ],
            [-3.7033801326749214, 5.885655074037305],
        ),
        (
            [
                124. / 3.,
                34. / 3.,
                -100. / 13.,
                518. / 5.,
                -36. / 5.,
                176. / 255.,
                37. / 9.,
            ],
            [-2.723923703773359, 2.7429014931378393],
        ),
        (
            [47., 5., -25. / 12., 96., -23. / 49., 149. / 593., 62. / 61.],
            [-1.934711370491444, 1.2716250165563525],
        ),
        (
            [73781., 74098., -82315., 307009., -76978., 29929., 15625.],
            [0.0033004661082456665, 0.6149442650528065],
        ),
    ];
    let mut results = vec![];
    for (i, (chart, w3)) in points.into_iter().enumerate() {
        let [a, b, c, s, e, mt2, mh2]: [f64; 7] = chart;
        let coords = [
            s,
            mt2 + b - s - e + mh2,
            mt2 + c,
            mt2 + e,
            mt2 + a - c - s + mh2,
        ]
        .map(|x| x / mt2);
        let p =
            PhaseSpacePoint::from_invariants(coords, mt2.sqrt(), mh2.sqrt(), Orientation::Positive)
                .map_err(|e| e.to_string())?;
        let root = 4. * p.invariants().signed_volume.abs() * mt2.powi(2);
        let reference = C64::new(-w3[1] / root, w3[0] / root);
        let mut runs = vec![];
        let mut fine_value = C64::new(0., 0.);
        for (order, placement) in [
            (24, IntegrationOrder::FourthMassless),
            (64, IntegrationOrder::FourthMassless),
            (128, IntegrationOrder::FourthMassless),
            (128, IntegrationOrder::FirstMassless),
        ] {
            let start = Instant::now();
            let out = finite_hv_moment(chart, order, placement)?;
            if order == 128 && matches!(placement, IntegrationOrder::FourthMassless) {
                fine_value = out.value;
            }
            let sec = start.elapsed().as_secs_f64();
            let error = abs(out.value - reference) / abs(reference);
            if !error.is_finite() || (order == 128 && error > 3e-9) {
                return Err(format!("physical s{i} discrepancy {error:e}"));
            }
            runs.push(
                json!({"order":order,"integration_order":placement,"finite_moment":out.value,
                "evaluations":out.evaluations,"wall_seconds":sec,"relative_to_published":error}),
            );
        }
        let mut ordinary = vec![];
        for (graph, slot) in [
            ("D108", IntegrationOrder::FourthMassless),
            ("D109", IntegrationOrder::FirstMassless),
        ] {
            let start = Instant::now();
            let coarse = scalar_at_minus_third(chart, 48, slot, false)?;
            let central = scalar_at_minus_third(chart, 112, slot, false)?;
            let beta = scalar_at_minus_third(chart, 112, slot, true)?;
            let sec = start.elapsed().as_secs_f64();
            let diff = abs(central.value - beta.value) / abs(central.value);
            if !diff.is_finite() || diff > 5e-9 {
                return Err(format!(
                    "physical ordinary scalar at s{i} disagrees between parameter integrations {diff}"
                ));
            }
            ordinary.push(json!({"graph":graph,"epsilon":"-1/3","dimension":"14/3","ordinary_laurent_poles":ordinary_poles(chart,slot)?,
                "order48":coarse,"order112":central,"independent_beta_order112":beta,
                "independent_relative_difference":diff,"three_integrations_seconds":sec}));
        }
        let finite_trace_factor = 0.5 * 5. * 3. * transverse_trace(4.);
        results.push(
            json!({"point":format!("s{i}"),"chart":chart,"sqrt_delta5":[0.,root],
            "published_T0_I18_weight3":w3,"published_finite_moment":reference,"integrations":runs,
            "five_flavour_finite_g_mu_nu_mu_sq_projection":fine_value*finite_trace_factor,
            "unpinched_ordinary_scalar_at_minus_third":ordinary}),
        );
    }
    println!("{}",serde_json::to_string_pretty(&json!({"graphs":graphs,"target":"mu_q^2 / [l^2(l-q)^2 q^2 product(P_i)]",
        "normalization":"raw d^Dk/(i*pi^(D/2)) per loop, mu_q^2 = -q_perp^2; unit scalar, no coupling, colour or fermion trace",
        "physical_finite_part":"-I_5^(6) = -I18_T0[epsilon^3]/sqrt(Delta5)",
        "source":"https://arxiv.org/abs/2312.08131","results":results})).unwrap());
    Ok(())
}
