use super::*;
use pp_tth::two_loop_ir::full_gluon::gluon_flavour_components;

/// The coefficient linear in n_l at n_h=1 needs only the zero-light finite
/// one-loop interference, measured separately with MadLoop. The n_l² simple
/// pole uses only the native Born and analytic one-light-loop hard current.
pub fn evaluate() -> Check<Value> {
    const KIN: &str = include_str!("../../benchmarks/oracle/two_loop_gg/boosted_born.json");
    const MG: &str = include_str!("../../benchmarks/oracle/two_loop_gg/boosted_gg_one_loop.csv");
    const TARGET: &str =
        include_str!("../../benchmarks/oracle/two_loop_gg/boosted_interferences.csv");
    const INCLUSIVE_2_TEV: &str =
        include_str!("../../benchmarks/renormalization/full-gluon-cdr-boost1.json");
    let phase: Value = serde_json::from_str(KIN)?;
    let mut rows = TARGET.lines();
    let columns: Vec<_> = rows
        .next()
        .ok_or("missing Wang header")?
        .split(',')
        .collect();
    let targets: Vec<BTreeMap<_, _>> = rows
        .map(|r| columns.iter().copied().zip(r.split(',')).collect())
        .collect();
    let mut events = Vec::new();
    for e in phase["events"].as_array().ok_or("missing Wang events")? {
        let label = e["point"].as_str().ok_or("missing event label")?;
        let mt = e["mt_GeV"].as_f64().ok_or("missing top mass")?;
        let mh = e["mH_GeV"].as_f64().ok_or("missing Higgs mass")?;
        let raw: [[f64; 4]; 5] = serde_json::from_value(e["momenta_E_px_py_pz_GeV"].clone())?;
        let p = PhaseSpacePoint::new(raw.map(|v| v.map(|k| k / mt)), 1., mh / mt)?;
        let hard = gluon_hard(label, &p, 1., MG)?;
        let linear_row = light_poles(Channel::Gg, &p, 1., Some(&hard))?.cdr_spin_sum;
        let polynomial = gluon_flavour_components(&p, 1., None, None)?;
        let quadratic = polynomial.cdr_spin_sum[3][3].ok_or("missing light² simple pole")?;
        let linear = linear_row
            .single
            .ok_or("missing linear light simple pole")?;
        let t = targets
            .iter()
            .find(|r| {
                r["point"] == label && r["evaluation"] == "exact" && r["epsilon_power"] == "-1"
            })
            .ok_or("missing Wang exact simple pole")?;
        let convert = 2. * (mt / 1000.).powi(2);
        let value = |key: &str| -> Check<f64> { Ok(t[key].parse::<f64>()? * convert) };
        let ref_linear = value("nl")? + value("nl_nh")?;
        let ref_quadratic = value("nl2")?;
        let compare = |z: C64, expected: f64, half_width: f64| -> Check<Value> {
            let delta = z.re - expected;
            if delta.abs() > half_width {
                return Err(
                    format!("{label} exceeds the published rounding allowance: {delta}").into(),
                );
            }
            Ok(
                json!({"native":z,"published_real":expected,"real_difference":delta,"print_half_width":half_width}),
            )
        };
        let matching = -4. * PI * PI * linear_row.born / 3.;
        let constant_ref = value("nf0")? + value("nh")? + value("nh2")? + matching;
        let constant = if label == "boost1" {
            let inclusive: Value = serde_json::from_str(INCLUSIVE_2_TEV)?;
            let signed: C64 = serde_json::from_value(inclusive["cdr"]["single"].clone())?;
            let inferred = signed - linear * 5. - quadratic * 25.;
            Some(
                json!({"inferred_from_inclusive":inferred,"real_difference":inferred.re-constant_ref,
                "inclusive_source":"benchmarks/renormalization/full-gluon-cdr-boost1.json"}),
            )
        } else {
            None
        };
        events.push(json!({"point":label,"born":linear_row.born,
            "n_light_squared":compare(quadratic,ref_quadratic,value("rounding_nl2")?)?,
            "n_light_linear_at_one_top":compare(linear,ref_linear,value("rounding_nl")?+value("rounding_nl_nh")?)?,
            "n_light_constant_at_one_top":{"published_real":constant_ref,"one_heavy_five_minus_six_flavour_shift":matching,"native_diagnostic":constant},
            "published_five_flavour_homogeneous_closed_quark_degrees":{
                "two":{"n_light_squared":ref_quadratic,"n_light_n_heavy":value("nl_nh")?,"n_heavy_squared":value("nh2")?},
                "one":{"n_light":value("nl")?,"n_heavy":value("nh")?+matching},"zero":value("nf0")?}}));
    }
    Ok(
        json!({"scheme":"CDR unaveraged 2<B|M2> at epsilon^-1, top-mass units, a² stripped, mu=mt, five light flavours and one decoupled top. Coefficients are per flavour before substituting n_l=5, n_h=1.",
            "grouping":"At n_h=1 the polynomial in n_l has quadratic, linear (n_l plus n_l n_h) and constant (degree zero plus one-heavy and heavy-squared) coefficients. The three homogeneous total closed-quark degrees are listed separately from the fixed-top polynomial.",
            "source":"The native linear prediction uses the signed zero-light, one-top MadLoop finite helicities. The quadratic prediction uses an analytic light loop and Born. The constant at 2 TeV is inferred by subtraction from the measured inclusive simple pole.",
            "reference":"Wang et al., arXiv:2402.00431, exact gluon tables at 2, 5 and 10 TeV. Coefficients include the factor 2 (0.173)^2. The pure one-heavy simple pole receives -4 pi² B/3 going from six to five active flavours.",
            "reproduce":"cargo run --locked --offline --release --example two_loop_poles -- --wang-flavours","events":events}),
    )
}
