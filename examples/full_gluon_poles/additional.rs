use super::*;
use pp_tth::{
    amplitude::GgBorn, calculator::published_anchor, two_loop_ir::full_gluon::GluonColourVector,
};
use serde::Deserialize;

/// Re-evaluate all native one-loop diagrams at the physical source, including
/// the per-colour master errors and the state-dependent Γ0 contraction.
pub fn native_projection(directory: &std::path::Path) -> Check<Value> {
    use pp_tth::{
        families::Channel, master_bank::PublishedBoundary,
        two_loop_ir::full_gluon::full_gluon_poles_from_amplitude,
        virtual_amplitude::VirtualProcess,
    };
    let p = published_anchor()?;
    let process = VirtualProcess::new(Channel::Gg)?;
    let weights = process.project_at(&p, 1)?;
    let needed = weights.highest_master_power_needed();
    let bank = PublishedBoundary::load(directory, weights.master_order(), needed)?;
    let full = weights.assemble_supplied(
        &bank.point,
        &bank.masters,
        &bank.ordered,
        "Buccioni et al. directly measured 82 scalar masters at the physical ancillary anchor",
        175_f64.powi(2),
    )?;
    let poles = full_gluon_poles_from_amplitude(&p, &full, None)?;
    Ok(
        json!({"hv":poles.hv_spin_sum,"cdr":poles.cdr_spin_sum,"native_one_loop_source":poles.native_one_loop_source,"one_loop_graphs":full.diagnostics.graphs,"scalar_masters":full.diagnostics.masters,"needed_scalar_order":needed}),
    )
}

const BOOSTED: &str = include_str!("../../benchmarks/oracle/two_loop_gg/boosted_born.json");
const BOOSTED_HARD: &str =
    include_str!("../../benchmarks/oracle/two_loop_gg/boosted_gg_one_loop.csv");
const BOOSTED_POLES: &str =
    include_str!("../../benchmarks/oracle/two_loop_gg/boosted_interferences.csv");

pub fn flavours(
    name: &str,
    p: &PhaseSpacePoint,
    hard: &ProjectedGluonHard,
    total: [C64; 3],
) -> Check<Value> {
    use pp_tth::two_loop_ir::full_gluon::gluon_flavour_components;
    let mut heavy = [None; 16];
    let table = include_str!("../../benchmarks/oracle/two_loop_gg/chen_closed_top_one_loop.csv");
    for r in rows(table).filter(|r| r["point"] == name && r["helicity"] != "sum") {
        let i = r["helicity"]
            .bytes()
            .fold(0, |i, s| 2 * i + usize::from(s == b'+'));
        heavy[i] = Some(C64::new(r["ren_re_0"].parse()?, r["ren_im_0"].parse()?) * (16. * PI * PI));
    }
    if heavy.contains(&None) {
        return Err("missing closed-top one-loop reference helicity".into());
    }
    let result = gluon_flavour_components(p, 1., Some(hard), Some(&heavy.map(Option::unwrap)))?;
    let tab = include_str!("../../benchmarks/oracle/two_loop_gg/chen_poles.csv");
    let mut worst = 0_f64;
    let mut monomials = BTreeMap::new();
    let mut combined = [C64::default(); 3];
    for ((key, powers), weight) in result
        .monomials
        .into_iter()
        .zip(result.cdr_spin_sum)
        .zip([1., 5., 1., 25., 5., 1.])
    {
        let targets = rows(tab)
            .filter(|r| r["point"] == name && r["evaluation"] == "exact")
            .collect::<Vec<_>>();
        let mut errors = [None; 4];
        for (i, z) in powers.into_iter().enumerate() {
            let Some(z) = z else {
                continue;
            };
            let power = result.epsilon_powers[i];
            let r = targets
                .iter()
                .find(|r| r["epsilon_power"] == power.to_string())
                .ok_or("missing colour target")?;
            let expected = r[key].parse::<f64>()?;
            let rounding = r[format!("rounding_{key}").as_str()].parse::<f64>()?;
            let err = (z.re - expected).abs();
            errors[i] = Some(err);
            worst = worst.max(err / (rounding + 2e-10 * total[0].re.abs() / 36.));
            if i < 3 {
                combined[i] += z * weight;
            }
        }
        monomials.insert(
            key,
            json!({"signed":powers,"absolute_real_difference":errors}),
        );
    }
    for (a, b) in combined.into_iter().zip(total) {
        let z = a - b;
        if z.re.hypot(z.im) > 2e-11 * total[0].re.abs() {
            return Err("flavour polynomial fails to recover full physical gg pole".into());
        }
    }
    if worst > 1.05 {
        return Err(
            format!("{name} separated gg poles differ by {worst} times printed rounding").into(),
        );
    }
    Ok(
        json!({"maximum_fraction_of_print_rounding":worst,"per_monomial":monomials,
        "source":"one-loop isolated closed-top finite MadLoop, native analytic single-light hard and full independent finite MadLoop; Chen coefficients compared after prediction"}),
    )
}

pub fn boosted() -> Check<Value> {
    let mut events = Vec::new();
    let mut max = 0_f64;
    let raw: Value = serde_json::from_str(BOOSTED)?;
    for q in raw["events"]
        .as_array()
        .ok_or("boosted phase space required")?
    {
        let name = q["point"].as_str().ok_or("missing boosted label")?;
        let geo: [[f64; 4]; 5] = serde_json::from_value(q["momenta_E_px_py_pz_GeV"].clone())?;
        let mt = q["mt_GeV"].as_f64().ok_or("missing mt")?;
        let mh = q["mH_GeV"].as_f64().ok_or("missing mH")?;
        let p = PhaseSpacePoint::new(geo.map(|k| k.map(|u| u / mt)), 1., mh / mt)?;
        let factor = q["table_sum_to_chen_common"]
            .as_f64()
            .ok_or("missing source normalization")?;
        let h = hard(name, &p, BOOSTED_HARD)?;
        let c = full_gluon_poles(&p, 1., Some(&h))?.cdr_spin_sum;
        let values = [c.fourth, c.third, c.double.ok_or("missing double")?];
        let mut target = [None; 3];
        for r in rows(BOOSTED_POLES).filter(|r| r["evaluation"] == "exact" && r["point"] == name) {
            let j = r["epsilon_power"].parse::<i32>()? + 4;
            if (0..3).contains(&j) {
                target[j as usize] = Some(r["sum_5l_1h"].parse::<f64>()? * factor);
            }
        }
        if target.contains(&None) {
            return Err("missing boosted gg targets".into());
        }
        let target = target.map(Option::unwrap);
        let delta = std::array::from_fn::<_, 3, _>(|i| {
            (values[i].re - target[i]).abs() / values[i].re.abs().max(target[i].abs()).max(c.born)
        });
        max = delta.into_iter().fold(max, f64::max);
        events.push(json!({"point":name,"born":c.born,"native":values,"published":target,"scaled_absolute_difference":delta}));
    }
    if max > 2e-6 {
        return Err(format!("Wang published rounded-kinematics discrepancy {max}").into());
    }
    Ok(
        json!({"reference":"Wang et al. arXiv:2402.00431, exact poles at 2, 5, 10 TeV; reconstructed rounded angles",
        "table_to_common_interference":2.*0.173*0.173,"maximum_scaled_difference":max,"points":events}),
    )
}

#[derive(Deserialize)]
struct Saved {
    result: Amplitude,
}
#[derive(Deserialize)]
struct Amplitude {
    n_light: u32,
    channel: String,
    colour_basis: Vec<String>,
    mu_squared: f64,
    epsilon_powers: Vec<i32>,
    helicities: Vec<Row>,
}
#[derive(Deserialize)]
struct Row {
    helicities: [i8; 4],
    born: f64,
    hard_amplitudes: Vec<GluonColourVector>,
    hard_interference: Vec<C64>,
}
pub fn native() -> Check<Value> {
    let p = published_anchor()?;
    let b = GgBorn::from_point(&p)?;
    let m =
        serde_json::from_str::<Saved>(include_str!("../../benchmarks/full-virtual-buccioni.json"))?
            .result;
    if m.channel != "gg"
        || m.n_light != 5
        || m.colour_basis != ["TaTb", "TbTa", "delta_ab"]
        || m.helicities.len() != 16
    {
        return Err("saved five-flavour colour amplitude required".into());
    }
    let col = |power: i32| -> Check<[GluonColourVector; 16]> {
        let j = m
            .epsilon_powers
            .iter()
            .position(|&k| k == power)
            .ok_or("missing hard power")?;
        let mut data = [[C64::default(); 3]; 16];
        for ((r, h), v) in m.helicities.iter().zip(&b.helicities).zip(&mut data) {
            if r.helicities != h.helicities || (r.born - h.colour_sum).abs() > 5e-13 * h.colour_sum
            {
                return Err("different native spin frame".into());
            }
            let [a, k] = h.amplitudes;
            let row = r.hard_amplitudes[j];
            let z = 2_f64;
            let v1 = pp_tth::amplitude::colour_inner_product(
                &[a, k, C64::default()],
                &pp_tth::amplitude::GG_COLOUR_GRAM,
                &row,
            ) * z;
            let d = v1 - r.hard_interference[j];
            if d.re.hypot(d.im) > 3e-13 * h.colour_sum {
                return Err("hard colour phases or normalization differ".into());
            }
            *v = row.map(|k| k * (16. * PI * PI));
        }
        Ok(data)
    };
    let h = ProjectedGluonHard::from_colours(&p, m.mu_squared, col(0)?, Some(col(1)?))?;
    let out = full_gluon_poles(&p, m.mu_squared, Some(&h))?;
    if out.hv_spin_sum.single.is_none() || out.cdr_spin_sum.single.is_some() {
        return Err("incorrect external-spin completeness".into());
    }
    Ok(
        json!({"point":"Buccioni exact scalar ancillary anchor","source":"native full 164-diagram gg hard in three ordered colours through epsilon^1, 82 published scalar boundary measurements",
        "mu_squared_GeV2":m.mu_squared,"hv":out.hv_spin_sum,"cdr":out.cdr_spin_sum,
        "hv_helicities":out.helicities.iter().map(|h|json!({"helicities":h.helicities,"single":h.interference.single})).collect::<Vec<_>>(),
        "independent_hv_real_simple_check":"benchmarks/full-gluon-hv-single-check.json"}),
    )
}
