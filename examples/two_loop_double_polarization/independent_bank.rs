//! Reproject the authors' independently measured one-loop masters at 1 TeV.
use super::ordered_fermion_masters::PublishedBankSample;
use super::{
    C64, ClosedTopPoint, GgBorn, MixedFermionProjection, PI, QqBorn, Rational, Result, Value,
    integrals, json, light_bubble, massive_gg,
};

pub(super) fn compare(proj: &MixedFermionProjection, file: &str) -> Result<Value> {
    let data = PublishedBankSample::load(file)?;
    let mt2 = data.mt2;
    let event = &data.event;
    let bq = QqBorn::from_point(event)?;
    let bg = GgBorn::from_point(event)?;
    let [s, u, h] = bq.closed_top_invariants;
    let bank = data.bank();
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
        json!({"source":data.source,"source_sha256":data.hashes,"s_u_h":[s,u,h],
        "energy_GeV":(mt2*s).sqrt(),"mu_squared_GeV2":mt2,"number_of_ordered_input_masters":data.order.len(),
        "distinct_scalar_masters_used":7,"fixed_helicity_complex_comparisons":count,"maximum_absolute_difference":maximum,
        "maximum_difference_over_Born_divided_by_16pi2_squared":largest_scaled,"qq_bare":qq.bare_interference,
        "qq_ren":qq.renormalized_interference,"gg_open_H_bare":gg.bare_interference,
        "qq_bare_cdr":qq.cdr_bare_interference,"qq_ren_cdr":qq.cdr_renormalized_interference,"gg_cdr_bare":gg.cdr_bare_interference,
        "source_scalar_abs_error":{"qq_hv_bare":qq.bare_scalar_abs_errors.hv_interference,"qq_hv_ren":qq.renormalized_scalar_abs_errors.hv_interference,
        "qq_cdr_bare":qq.bare_scalar_abs_errors.cdr_interference,"qq_cdr_ren":qq.renormalized_scalar_abs_errors.cdr_interference,
        "gg_hv_bare":gg.bare_scalar_abs_errors.hv_interference,"gg_cdr_bare":gg.bare_scalar_abs_errors.cdr_interference}}),
    )
}
