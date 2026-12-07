//! Reproject the authors' independently measured one-loop masters at 1 TeV.
use super::{
    C64, ClosedTopPoint, GgBorn, MixedFermionProjection, PI, QqBorn, Rational, Result, Value,
    integrals, json, light_bubble, massive_gg,
};
use pp_tth::{
    families::ScalarSector,
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::BankPoint,
    two_loop::double_polarization::OrderedFermionMasters,
};
use serde::Deserialize;
use symbolica_amflow::Precision;

#[derive(Deserialize)]
struct Entry {
    power: i32,
    re: String,
    im: String,
    absolute_error: String,
}
#[derive(Deserialize)]
struct Master {
    key: ScalarSector,
    coefficients: Vec<Entry>,
}
#[derive(Deserialize)]
struct IndependentBank {
    source: String,
    original_sha256: Value,
    coordinates: Vec<String>,
    h: String,
    #[serde(rename = "mt_squared_GeV2")]
    mt2: String,
    master_rows: Vec<Master>,
}
fn rational(s: &str) -> Result<Rational> {
    Ok(Rational::from(s.parse::<rug::Rational>()?))
}

pub(super) fn compare(proj: &MixedFermionProjection, file: &str) -> Result<Value> {
    let data: IndependentBank =
        serde_json::from_reader(std::io::BufReader::new(std::fs::File::open(file)?))?;
    let coordinates = data
        .coordinates
        .iter()
        .map(|s| rational(s))
        .collect::<Result<Vec<_>>>()?
        .try_into()
        .map_err(|_| "five physical coordinates required")?;
    let point = BankPoint {
        coordinates,
        higgs_mass_squared: rational(&data.h)?,
    };
    let mt2 = rational(&data.mt2)?.to_f64();
    let event = PhaseSpacePoint::from_invariants(
        point.coordinates.each_ref().map(|v| v.to_f64()),
        mt2.sqrt(),
        (mt2 * point.higgs_mass_squared.to_f64()).sqrt(),
        Orientation::Negative,
    )?;
    let bq = QqBorn::from_point(&event)?;
    let bg = GgBorn::from_point(&event)?;
    let [s, u, h] = bq.closed_top_invariants;
    let p = Precision::decimal(70)?;
    let order = data
        .master_rows
        .iter()
        .map(|r| r.key.clone())
        .collect::<Vec<_>>();
    let mut coefficients = Vec::new();
    let mut errors = Vec::new();
    for power in -2..=2 {
        let mut values = Vec::new();
        let mut err = Vec::new();
        for r in &data.master_rows {
            let row = r
                .coefficients
                .iter()
                .find(|c| c.power == power)
                .ok_or("missing published scalar coefficient")?;
            values.push(p.parse(&row.re, &row.im)?);
            err.push(p.parse(&row.absolute_error, "0")?.re);
        }
        coefficients.push(values);
        errors.push(err);
    }
    let bank = OrderedFermionMasters {
        point: &point,
        order: &order,
        coefficients: &coefficients,
        absolute_errors: &errors,
    };
    let (ps, pu, heavy) = bank.qqbar_masters()?;
    let (psg, triangle) = bank.gg_open_line_masters()?;
    let qq = proj.qqbar(&bq, &ps, &pu, &heavy, mt2, 1)?;
    let gg = proj.gg_open_line(&bg, &psg, &triangle, mt2, 1)?;
    let bs = light_bubble(s);
    let bu = light_bubble(u);
    let target = ClosedTopPoint {
        s: Rational::try_from(s)?,
        u: Rational::try_from(u)?,
        h: Rational::try_from(h)?,
    };
    let direct = integrals::adaptive_closed_top_spectra(&target, [s, u, h])?;
    let rq = proj.qqbar(&bq, &bs, &bu, &direct, mt2, 1)?;
    let rg = proj.gg_open_line(&bg, &bs, &massive_gg(s)?, mt2, 1)?;
    let mut maximum = 0.0_f64;
    let mut largest_scaled = 0.0_f64;
    let mut count = 0;
    let mut compare = |a: C64, b: C64, n: f64| -> Result<()> {
        let residual = (a - b).norm_squared().sqrt();
        let scale = n / (16. * PI * PI).powi(2);
        if residual > 2e-10 * scale + 1e-26 {
            return Err(format!(
                "inconsistent published scalar product, |δ|={residual:e}, scale={scale:e}"
            )
            .into());
        }
        maximum = maximum.max(residual);
        largest_scaled = largest_scaled.max(residual / scale.max(1e-290));
        count += 1;
        Ok(())
    };
    for i in 0..16 {
        for n in 0..6 {
            compare(
                qq.helicities[i].bare_interference[n],
                rq.helicities[i].bare_interference[n],
                bq.spin_colour_sum,
            )?;
            compare(
                qq.helicities[i].renormalized_interference[n],
                rq.helicities[i].renormalized_interference[n],
                bq.spin_colour_sum,
            )?;
            compare(
                gg.helicities[i].bare_interference[n],
                rg.helicities[i].bare_interference[n],
                bg.spin_colour_sum,
            )?;
        }
    }
    Ok(
        json!({"source":data.source,"source_sha256":data.original_sha256,"s_u_h":[s,u,h],
        "energy_GeV":(mt2*s).sqrt(),"mu_squared_GeV2":mt2,"number_of_ordered_input_masters":order.len(),
        "distinct_scalar_masters_used":7,"fixed_helicity_complex_comparisons":count,"maximum_absolute_difference":maximum,
        "maximum_difference_over_Born_divided_by_16pi2_squared":largest_scaled,"qq_bare":qq.bare_interference,
        "qq_ren":qq.renormalized_interference,"gg_open_H_bare":gg.bare_interference}),
    )
}
