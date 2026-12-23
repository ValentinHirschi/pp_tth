//! The JSON object of one event. The names are those of the `full_virtual` contribution of pp_tth.
use crate::api::*;
use crate::json::Json;
use crate::kinematics::{mdot, Channel};
use crate::num::C;

fn n(x: f64) -> Json { Json::Number(x) }
fn t(s: &str) -> Json { Json::Text(s.into()) }
fn c(z: &C<f64>) -> Json { Json::Object(vec![("re".into(), n(z.re)), ("im".into(), n(z.im))]) }
fn list<X>(v: &[X], f: impl Fn(&X) -> Json) -> Json { Json::List(v.iter().map(f).collect()) }

fn block(prefix: &str, a: &Block, out: &mut Vec<(String, Json)>) {
    out.push((format!("{prefix}_amplitudes"), list(&a.value, |o| list(o, c))));
    out.push((format!("{prefix}_abs_error"), list(&a.error, |o| list(o, |x| n(*x)))));
    out.push((format!("{prefix}_input_error"), list(&a.input, |o| list(o, |x| n(*x)))));
}
fn interference(prefix: &str, a: &Interference, out: &mut Vec<(String, Json)>) {
    out.push((format!("{prefix}_interference"), list(&a.value, c)));
    out.push((format!("{prefix}_interference_abs_error"), list(&a.error, |x| n(*x))));
    out.push((format!("{prefix}_interference_input_error"), list(&a.input, |x| n(*x))));
}

/// `summed`: without the single helicities. `seconds`: time to be reported.
pub fn event(r: &Request, x: &OneLoop, summed: bool, seconds: f64) -> Json {
    let mut o: Vec<(String, Json)> = vec![
        ("status".into(), t("ok")),
        ("channel".into(), t(if x.channel == Channel::Gg { "gg" } else { "qqbar" })),
        ("n_light".into(), n(x.n_light as f64)),
        ("coupling_scheme".into(), t(&format!("MS-bar alpha_s with {} active massless quark flavours and a decoupled top", x.n_light))),
        ("mu_squared".into(), n(x.mu_squared)),
        ("epsilon_powers".into(), Json::List((-2..=x.last_order).map(|k| n(k as f64)).collect())),
        ("colour_basis".into(), Json::List(if x.channel == Channel::Gg { vec![t("TaTb"), t("TbTa"), t("delta_ab")] } else { vec![t("octet"), t("singlet")] })),
        ("invariants".into(), {
            let (p, m2) = (&r.momenta, r.top_mass * r.top_mass);
            let tr = |i: usize, j: usize| n(1.0 - 2.0 * mdot(&p[i], &p[j]) / m2);
            Json::Object(vec![("s12".into(), n(2.0 * mdot(&p[0], &p[1]) / m2)), ("t13".into(), tr(0, 2)), ("t14".into(), tr(0, 3)), ("t23".into(), tr(1, 2)), ("t24".into(), tr(1, 3)), ("higgs_mass_squared".into(), n((r.higgs_mass / r.top_mass).powi(2)))])
        }),
        ("born".into(), n(x.born)),
        ("born_abs_error".into(), n(x.born_error)),
        ("born_input_error".into(), n(x.born_input)),
    ];
    for (q, i) in QUANTITIES.iter().zip(&x.interference) { interference(q, i, &mut o); }
    // Name of the release; here the complete numerical error of the renormalised part.
    o.push(("master_abs_error".into(), list(&x.interference[1].error, |e| n(*e))));
    if !summed {
        o.push(("helicities".into(), list(&x.helicities, |h| {
            let mut v = vec![("helicities".into(), list(&h.helicities, |k| n(*k as f64))), ("born".into(), n(h.born_squared)), ("born_amplitudes".into(), list(&h.born, c)), ("born_abs_error".into(), list(&h.born_error, |e| n(*e)))];
            for (q, (a, i)) in QUANTITIES.iter().zip(h.amplitudes.iter().zip(&h.interference)) { block(q, a, &mut v); interference(q, i, &mut v); }
            v.push(("colour_master_abs_error".into(), list(&h.amplitudes[1].error, |o| list(o, |x| n(*x)))));
            v.push(("master_abs_error".into(), list(&h.interference[1].error, |x| n(*x))));
            Json::Object(v)
        })));
    }
    let d = &x.diagnostics;
    o.push(("diagnostics".into(), Json::Object(vec![
        ("bits".into(), n(d.bits as f64)), ("repeated_with_more_bits".into(), Json::Bool(d.repeated.is_some())), ("reason_for_more_bits".into(), t(d.repeated.as_deref().unwrap_or(""))),
        ("relations_checked".into(), Json::Bool(!d.relations.is_empty())), ("relation_misses".into(), Json::Object(d.relations.iter().map(|r| (r.name.into(), n(r.miss))).collect())), ("pole_rest".into(), n(d.pole_rest)), ("two_way_difference".into(), n(d.two_way_difference)),
        ("input_shift".into(), n(d.input_shift)), ("smallest_gram".into(), n(d.smallest_gram)), ("diagrams".into(), n(d.diagrams as f64)), ("scalar_integrals".into(), n(d.scalar_integrals as f64)), ("seconds".into(), n(seconds)),
    ])));
    Json::Object(o)
}

/// The object of an event without an answer.
pub fn refusal(e: &Refusal) -> Json { Json::Object(vec![("status".into(), t("refused")), ("kind".into(), t(e.kind())), ("reason".into(), t(&e.to_string()))]) }
