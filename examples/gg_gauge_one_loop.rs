//! Bare gg gauge one-loop interference 2⟨B|M¹_gauge⟩ (n_l⁰ n_h⁰, HV) from the
//! tracked MadLoop packets, and its use in the two-loop UV operator.
//!
//! M¹_gauge = M¹_full − n_l M¹_light − M¹_heavy (n_l = 5, n_h = 1), per
//! helicity and for the spin sum. The subtraction is made only after these
//! independent checks pass (each aborts the run on failure):
//!
//! 1. Born: MadLoop `born` = native ⟨B_h|B_h⟩ for every helicity (fixes the
//!    helicity labels, the Yukawa and g_s normalization, and the colour sum).
//! 2. Light phase and normalization: MadLoop one-flavour bare light loop
//!    (`gg_light.csv`, real and signed imaginary) = native analytic
//!    W · 2⟨B|J[Tᵃ,Tᵇ]⟩ / (16π²), per helicity (archived event only; it fixes
//!    the conjugation convention 2⟨B|M⟩ and the i0 sign).
//! 3. Heavy: MadLoop all-closed-top finite (`closed_higgs_colours.csv`) =
//!    native M¹_h (`two-loop-complete-mixed-gg.json`) for the spin sum, at both
//!    events; its poles vanish (Z¹_h = 0 in gg).
//! 4. Measure and UV map: MadLoop full_ren − full_bare = the release one-loop
//!    counterterm Σ_f Z¹_f 2⟨B|B⟩ + δ¹ 2⟨B|DB⟩ (n_l = 5, n_h = 1), complex,
//!    per helicity, at every tracked scale. MadLoop strips (4π)^ε/Γ(1−ε); the
//!    release strips S_ε = (4π)^ε e^{−γ_E ε}, so V₀^{S_ε} = V₀^{MG} − π²/12 V₋₂.
//! 5. Colour-resolved packets (1 TeV `authors` event): the ordered
//!    2B_i^* M_1j rows contracted with the colour metric reproduce the tracked
//!    renormalized colour sums; the bare sum is then packet − release
//!    counterterm, which must reproduce the tracked full_bare row.
//! 6. Scale: (μ²)^ε of the bare loop, checked on the two tracked 1 TeV scales.
//!
//! The gauge M¹ is then fed to `TwoLoopUvScheme::addition` with the native
//! light M¹ and the native closed-top M¹_h (through ε¹). It is known through
//! ε⁰ only, so every product with a 1/ε constant stops at ε⁻¹; the operator
//! tracks that depth. D M¹ per flavour and D² B stay missing.
//!
//! Usage: no argument prints the JSON report; `--golden` the timing-free
//! golden; `--check FILE` compares with FILE.
#[allow(dead_code)]
#[path = "support/amplitude_points.rs"]
mod controls;

use controls::Result;
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product},
    families::Channel,
    kinematics::PhaseSpacePoint,
    renormalization::two_loop::{
        BornProjections, FLAVOURS, Flavour, Kind, Laurent, MONOMIALS, NATIVE_LOOP, TwoLoopUvScheme, UvProjection,
        massless_one_loop_factors,
    },
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, f64::consts::PI, time::Instant};

const FULL: &str = include_str!("../benchmarks/oracle/full_laurent.csv");
const LIGHT: &str = include_str!("../benchmarks/oracle/gg_light.csv");
const CLOSED: &str = include_str!("../benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv");
const AUTHORS: &str = include_str!("../benchmarks/oracle/authors_madloop.csv");
const PACKETS: &str = include_str!("../benchmarks/oracle/two_loop_gg/gg_one_loop_colour_bilinears.csv");
const MIXED: &str = include_str!("../benchmarks/two-loop-complete-mixed-gg.json");
const N_LIGHT: f64 = 5.;
/// Colour metric of the ordered packets: rows (TᵃTᵇ, TᵇTᵃ), columns (TᵃTᵇ, TᵇTᵃ, δᵃᵇ1).
const METRIC: [[f64; 3]; 2] = [[16. / 3., -2. / 3., 4.], [-2. / 3., 16. / 3., 4.]];
const POWERS: [&str; 3] = ["m2", "m1", "0"];

type Row = BTreeMap<String, String>;

fn csv(text: &str) -> Vec<Row> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or("").split(',').collect();
    lines
        .filter(|l| !l.is_empty())
        .map(|l| head.iter().map(|h| h.to_string()).zip(l.split(',').map(str::to_string)).collect())
        .collect()
}
fn f(r: &Row, k: &str) -> Result<f64> {
    Ok(r.get(k).ok_or_else(|| format!("column {k}"))?.parse()?)
}
/// ε⁻²..ε⁰ complex series from `{prefix}_re_eps_{p}` / `{prefix}_im_eps_{p}`.
fn series(r: &Row, prefix: &str) -> Result<Laurent> {
    let mut v = Vec::new();
    for p in POWERS {
        v.push(C64::new(f(r, &format!("{prefix}_re_eps_{p}"))?, f(r, &format!("{prefix}_im_eps_{p}"))?));
    }
    Ok(Laurent::new(-2, v))
}
/// MadLoop measure (4π)^ε/Γ(1−ε) → S_ε = (4π)^ε e^{−γ_E ε}.
fn to_s_eps(l: &Laurent) -> Laurent {
    let mut v = l.coefficients.clone();
    v[2] -= l.at(-2).unwrap() * (PI * PI / 12.);
    Laurent::new(-2, v)
}
/// Bare loop at μ² from μ₀²: (μ²/μ₀²)^ε.
fn rescale(l: &Laurent, ratio: f64) -> Laurent {
    let x = ratio.ln();
    let c = |p| l.at(p).unwrap();
    Laurent::new(-2, vec![c(-2), c(-1) + c(-2) * x, c(0) + c(-1) * x + c(-2) * (x * x / 2.)])
}
fn dev(a: &Laurent, b: &Laurent, from: i32, to: i32) -> f64 {
    (from..=to).map(|p| (a.at(p).unwrap() - b.at(p).unwrap()).norm_squared().sqrt()).fold(0., f64::max)
}
fn js(l: &Laurent, from: i32, to: i32) -> Value {
    Value::Array(
        (from..=to)
            .map(|p| match l.at(p) {
                Some(z) => json!({"power": p, "re": z.re, "im": z.im}),
                None => json!({"power": p, "unknown": true}),
            })
            .collect(),
    )
}
fn jo(l: &Option<Laurent>, from: i32, to: i32) -> Value {
    l.as_ref().map(|l| js(l, from, to)).unwrap_or(Value::Null)
}
fn c(v: &Value) -> C64 {
    C64::new(v["re"].as_f64().unwrap_or(f64::NAN), v["im"].as_f64().unwrap_or(f64::NAN))
}
/// MadLoop label (g1 g2 t t̄) → native helicity index (− → 0, + → 1, binary).
fn index(label: &str) -> Result<usize> {
    let mut i = 0;
    for ch in label.chars() {
        i = 2 * i + match ch {
            '-' => 0,
            '+' => 1,
            _ => return Err(format!("helicity label {label}").into()),
        };
    }
    Ok(i)
}

/// Native per-helicity projections 2⟨B|B⟩, 2⟨B|DB⟩, 2⟨B|J[Tᵃ,Tᵇ]⟩.
struct Native {
    born: GgBorn,
    proj: BornProjections,
    per: Vec<[C64; 3]>,
}
impl Native {
    fn new(point: &PhaseSpacePoint) -> Result<Self> {
        let born = GgBorn::from_point(point)?;
        let proj = BornProjections::gg(&born)?;
        let pair = |a: [C64; 2], b: [C64; 2]| {
            colour_inner_product(&[a[0], a[1], C64::new(0., 0.)], &GG_COLOUR_GRAM, &[b[0], b[1], C64::new(0., 0.)]) * 2.
        };
        let per = born
            .helicities
            .iter()
            .map(|h| {
                [
                    pair(h.amplitudes, h.amplitudes),
                    pair(h.amplitudes, h.internal_mass_insertion),
                    pair(h.amplitudes, [h.light_quark_current, -h.light_quark_current]),
                ]
            })
            .collect();
        Ok(Self { born, proj, per })
    }
    /// [2BB, 2BDB, 2BJ] for a MadLoop helicity label or "sum".
    fn at(&self, label: &str) -> Result<[C64; 3]> {
        if label == "sum" {
            let z = C64::new(0., 0.);
            return Ok(self.per.iter().fold([z; 3], |s, v| [s[0] + v[0], s[1] + v[1], s[2] + v[2]]));
        }
        Ok(self.per[index(label)?])
    }
    /// Native bare one-flavour light loop, with the loop factor.
    fn light(&self, label: &str, mu2: f64) -> Result<Laurent> {
        let (_, w) = massless_one_loop_factors(self.born.s_hat, mu2)?;
        let bj = self.at(label)?[2];
        Ok(w.scale(bj).scale_real(NATIVE_LOOP).truncate(0))
    }
}

/// Release one-loop counterterm (with the loop factor): Σ_f n_f Z¹_f 2⟨B|B⟩ + δ¹ 2⟨B|DB⟩.
fn counterterm(s: &TwoLoopUvScheme, v: [C64; 3]) -> Laurent {
    let mut z1 = Laurent::zero();
    for f in FLAVOURS {
        let n = if f == Flavour::Light { N_LIGHT } else { 1. };
        for i in 0..4 {
            z1 = z1.add(&s.one_loop_constant(i, f).scale_real(n));
        }
    }
    z1.scale(v[0]).add(&s.one_loop_mass().scale(v[1])).scale_real(NATIVE_LOOP).truncate(0)
}

struct Event {
    name: &'static str,
    point: PhaseSpacePoint,
    mt: f64,
    /// Native closed-top M¹_h (μ = m_t, scale-free through ε⁰), finite and ε¹.
    heavy: Laurent,
    mu_mt2: f64,
}

fn events() -> Result<Vec<Event>> {
    let mixed: Value = serde_json::from_str(MIXED)?;
    let mut out = Vec::new();
    for (name, key) in [("archived", "archived"), ("authors", "authors")] {
        let p = mixed["points"].as_array().ok_or("points")?.iter().find(|p| p["point"] == key).ok_or("point")?;
        let mut m = [[0.; 4]; 5];
        for (i, v) in p["momenta_GeV"].as_array().ok_or("momenta")?.iter().enumerate() {
            for (j, x) in v.as_array().ok_or("momentum")?.iter().enumerate() {
                m[i][j] = x.as_f64().ok_or("component")?;
            }
        }
        let mt = p["mt_GeV"].as_f64().ok_or("mt")?;
        let point = PhaseSpacePoint::new(m, mt, p["mh_GeV"].as_f64().ok_or("mh")?)?;
        let h = &p["per_light"];
        let heavy = Laurent::new(0, vec![c(&h["heavy_one_loop_finite"]), c(&h["heavy_one_loop_epsilon_one"])]);
        out.push(Event { name, point, mt, heavy, mu_mt2: p["mu_squared_GeV2"].as_f64().ok_or("mu")? });
    }
    Ok(out)
}

#[derive(Default)]
struct Worst(BTreeMap<&'static str, f64>);
impl Worst {
    fn put(&mut self, k: &'static str, v: f64) {
        let e = self.0.entry(k).or_insert(0.);
        *e = e.max(v);
    }
}

/// Per-helicity MadLoop inputs at one event: full bare, full ren (S_ε measure), μ², label.
struct Packet {
    label: String,
    born: f64,
    bare: Laurent,
    ren: Laurent,
    mu2: f64,
}

fn archived_packets() -> Result<Vec<Packet>> {
    let mut out = Vec::new();
    for r in csv(FULL).iter().filter(|r| r["channel"] == "gg" && r["point"] == "archived") {
        out.push(Packet {
            label: r["helicity"].clone(),
            born: f(r, "born")?,
            bare: to_s_eps(&series(r, "full_bare")?),
            ren: to_s_eps(&series(r, "full_ren")?),
            mu2: 1.,
        });
    }
    Ok(out)
}

/// 1 TeV: renormalized loop from the colour-resolved packets (μ = m_t); the
/// tracked colour-summed bare and renormalized rows at both scales for checks.
fn authors_packets(mt: f64, worst: &mut Worst) -> Result<(Vec<Packet>, BTreeMap<(String, String), (Laurent, Laurent)>)> {
    let mut tracked = BTreeMap::new();
    for r in csv(AUTHORS).iter().filter(|r| r["channel"] == "gg") {
        tracked.insert(
            (r["scale"].clone(), r["helicity"].clone()),
            (to_s_eps(&series(r, "full_bare")?), to_s_eps(&series(r, "full_ren")?)),
        );
    }
    let colours = ["TaTb", "TbTa", "delta"];
    let rows = csv(PACKETS);
    let mut out = Vec::new();
    let labels: Vec<String> = {
        let mut v: Vec<String> = rows.iter().filter(|r| r["point"] == "authors").map(|r| r["helicity"].clone()).collect();
        v.dedup();
        v
    };
    for h in labels {
        let mut born = 0.;
        let mut loop_ = [C64::new(0., 0.); 3];
        let mut n = 0;
        for r in rows.iter().filter(|r| r["point"] == "authors" && r["helicity"] == h) {
            let i = colours.iter().position(|x| *x == r["born_colour"]).ok_or("born colour")?;
            let j = colours.iter().position(|x| *x == r["loop_colour"]).ok_or("loop colour")?;
            let w = METRIC[i][j];
            born += w * f(r, "raw_born_re")?;
            for (k, p) in POWERS.iter().enumerate() {
                loop_[k] += C64::new(f(r, &format!("raw_{p}_re"))?, f(r, &format!("raw_{p}_im"))?) * w;
            }
            n += 1;
        }
        if n != 6 {
            return Err(format!("authors {h}: {n} colour cells").into());
        }
        let ren = to_s_eps(&Laurent::new(-2, loop_.to_vec()));
        let (_, tr) = tracked.get(&("mu_mt".to_string(), h.clone())).ok_or("tracked row")?;
        worst.put("packet_contraction_vs_tracked_ren_over_B", dev(&ren, tr, -2, 0) / (born / 2.));
        out.push(Packet { label: h, born: born / 2., bare: Laurent::zero(), ren, mu2: mt * mt });
    }
    Ok((out, tracked))
}

fn run() -> Result<(Value, Value)> {
    let t_all = Instant::now();
    let mut worst = Worst::default();
    let mut controls = Worst::default();
    let mut points = Vec::new();
    let mut golden = Vec::new();
    let light_rows = csv(LIGHT);
    let closed_rows = csv(CLOSED);
    for ev in events()? {
        let t0 = Instant::now();
        let nat = Native::new(&ev.point)?;
        let mut packets = match ev.name {
            "archived" => archived_packets()?,
            _ => authors_packets(ev.mt, &mut worst)?.0,
        };
        let tracked = if ev.name == "authors" { Some(authors_packets(ev.mt, &mut Worst::default())?.1) } else { None };
        let mut hel = Vec::new();
        let mut gauge_sum = None;
        for pk in packets.iter_mut() {
            let v = nat.at(&pk.label)?;
            let scale = pk.born;
            // 1. Born.
            worst.put("born_relative", (v[0].re / 2. - pk.born).abs() / pk.born);
            let s = TwoLoopUvScheme::new(Channel::Gg, ev.mt, pk.mu2)?;
            let ct = counterterm(&s, v);
            // 5. 1 TeV: bare = packet − release counterterm, against the tracked bare row.
            if let Some(tr) = &tracked {
                pk.bare = pk.ren.add(&ct.scale_real(-1.));
                let (tb, _) = tr.get(&("mu_mt".to_string(), pk.label.clone())).ok_or("tracked")?;
                worst.put("packet_bare_vs_tracked_bare_over_B", dev(&pk.bare, tb, -2, 0) / scale);
                // 6. Scale: the bare loop at 1 GeV from μ = m_t.
                let (tb1, tr1) = tr.get(&("mu_1GeV".to_string(), pk.label.clone())).ok_or("tracked 1 GeV")?;
                worst.put("bare_scale_rescaling_over_B", dev(&rescale(&pk.bare, 1. / pk.mu2), tb1, -2, 0) / scale);
                let s1 = TwoLoopUvScheme::new(Channel::Gg, ev.mt, 1.)?;
                worst.put("uv_identity_over_B", dev(&tr1.add(&tb1.scale_real(-1.)), &counterterm(&s1, v), -2, 0) / scale);
            }
            // 4. UV map: ren − bare.
            let diff = pk.ren.add(&pk.bare.scale_real(-1.));
            worst.put("uv_identity_over_B", dev(&diff, &ct, -2, 0) / scale);
            if pk.label == "sum" {
                // Negative controls: each must miss by far more than the limits.
                let no_mass = s.one_loop_mass().scale(v[1]).scale_real(NATIVE_LOOP).truncate(0);
                controls.put("uv_without_delta1_DB", dev(&diff, &ct.add(&no_mass.scale_real(-1.)), -2, 0) / scale);
                let s_other = TwoLoopUvScheme::new(Channel::Gg, ev.mt, pk.mu2 * 4.)?;
                controls.put("uv_counterterm_at_wrong_scale", dev(&diff, &counterterm(&s_other, v), -2, 0) / scale);
            }
            // 2. Light.
            let light = nat.light(&pk.label, pk.mu2)?;
            if ev.name == "archived" {
                let r = light_rows.iter().find(|r| r["point"] == "archived" && r["helicity"] == pk.label).ok_or("light row")?;
                let ml = series(r, "light_bare")?;
                worst.put("light_native_vs_madloop_over_B", dev(&light, &ml, -2, 0) / scale);
                // The spin-summed imaginary part vanishes; the phase control is per helicity.
                let conj = Laurent::new(-2, (-2..=0).map(|p| light.at(p).unwrap().conj()).collect());
                controls.put("light_conjugated_phase_max_helicity", dev(&conj, &ml, -2, 0) / scale);
                if pk.label == "sum" {
                    controls.put("light_without_loop_factor", dev(&light.scale_real(1. / NATIVE_LOOP), &ml, -2, 0) / scale);
                }
            }
            // 3. Heavy (MadLoop, per helicity; poles zero).
            let r = closed_rows.iter().find(|r| r["point"] == ev.name && r["helicity"] == pk.label).ok_or("closed row")?;
            let z = C64::new(0., 0.);
            let heavy = Laurent::new(-2, vec![z, z, C64::new(f(r, "finite_all_closed_top_re")?, f(r, "finite_all_closed_top_im")?)]);
            if pk.label == "sum" {
                worst.put("heavy_madloop_vs_native_over_B", (heavy.at(0).unwrap() - ev.heavy.at(0).unwrap()).norm_squared().sqrt() / scale);
            }
            // Gauge = full − 5 light − heavy (S_ε measure, HV, μ of the packet).
            let gauge = pk.bare.add(&light.scale_real(-N_LIGHT)).add(&heavy.scale_real(-1.));
            // Leading pole: gauge ε⁻² = −2 C_A 2⟨B|B⟩/(16π²).
            worst.put("gauge_double_pole_over_B", (gauge.at(-2).unwrap() - v[0] * (-6. * NATIVE_LOOP)).norm_squared().sqrt() / scale);
            hel.push(json!({"helicity": pk.label, "born": pk.born, "mu_squared": pk.mu2,
                "full_bare": js(&pk.bare, -2, 0), "light_one_flavour_native": js(&light, -2, 0),
                "heavy_madloop": js(&heavy, -2, 0), "gauge": js(&gauge, -2, 0)}));
            if pk.label == "sum" {
                gauge_sum = Some((gauge, pk.mu2));
            }
        }
        let (gauge, mu2_packet) = gauge_sum.ok_or("no spin sum")?;
        // Gauge M¹ at the event's μ = m_t and at μ² = 1 GeV².
        let mut scales = Vec::new();
        for (tag, mu2) in [("mu=mt", ev.mu_mt2), ("mu2=1GeV2", 1.)] {
            let g = rescale(&gauge, mu2 / mu2_packet);
            let s = TwoLoopUvScheme::new(Channel::Gg, ev.mt, mu2)?;
            let (_, w) = massless_one_loop_factors(nat.born.s_hat, mu2)?;
            let bj = nat.proj.hv_b_j.clone().ok_or("bj")?;
            // M¹_h is scale-free through ε⁰; its ε¹ moves by ln(μ²/m_t²)·finite.
            let x = (mu2 / ev.mu_mt2).ln();
            let h = Laurent::new(0, vec![ev.heavy.at(0).unwrap(), ev.heavy.at(1).unwrap() + ev.heavy.at(0).unwrap() * x]);
            let proj = UvProjection {
                born: Some(nat.proj.hv_bb.clone()),
                born_mass: Some(nat.proj.hv_b_db.clone()),
                born_second_mass: None,
                one_loop: [Some(g.clone()), Some(w.mul(&bj).scale_real(NATIVE_LOOP)), Some(h)],
                one_loop_mass: [None, None, None],
            };
            let out = s.addition(&proj, NATIVE_LOOP);
            let norm = nat.proj.hv_bb.at(0).unwrap().re * NATIVE_LOOP * NATIVE_LOOP;
            let mut monomials = Vec::new();
            for m in MONOMIALS {
                let a = out.iter().find(|a| a.monomial == m).ok_or("monomial")?;
                let kinds: Vec<Value> = a
                    .terms
                    .iter()
                    .map(|t| {
                        json!({"kind": t.kind, "absent": t.absent, "missing": t.missing,
                               "value_scaled": t.value.as_ref().map(|v| js(&v.scale_real(1. / norm), -4, 0))})
                    })
                    .collect();
                monomials.push(json!({"monomial": a.label, "total_scaled": a.total.as_ref().map(|v| js(&v.scale_real(1. / norm), -4, 0)),
                    "missing": a.missing, "kinds": kinds}));
            }
            // Ledger for n_h: per ε power, the sum of the kinds known there and the unknown ones.
            let nh = out.iter().find(|a| a.monomial == pp_tth::renormalization::two_loop::Monomial::Heavy).ok_or("nh")?;
            let mut ledger = Vec::new();
            for q in -4..=0 {
                let mut sum = C64::new(0., 0.);
                let mut unknown = Vec::new();
                for t in &nh.terms {
                    match t.value.as_ref().and_then(|v| v.at(q)) {
                        Some(z) => sum += z * (1. / norm),
                        None => unknown.push(json!(t.kind)),
                    }
                }
                // M¹_h is UV and IR finite at every m (Z¹_h = 0), so D M¹_h has no
                // poles and δ¹ D M¹_h starts at ε⁻¹: this is a structural statement,
                // listed separately, not a computed zero.
                ledger.push(json!({"power": q, "known_kinds_sum_scaled": {"re": sum.re, "im": sum.im},
                    "unknown_kinds": unknown,
                    "structurally_zero_unknown": if q <= -2 { json!(["one_loop_mass_insertion (δ¹ D M¹_h starts at ε⁻¹)"]) } else { json!([]) },
                    "bare_two_loop_M2_nh": "missing (no native or archived gg n_h two-loop amplitude)"}));
            }
            let one_loop_nh = out
                .iter()
                .find(|a| a.monomial == pp_tth::renormalization::two_loop::Monomial::Heavy)
                .ok_or("nh")?
                .term(Kind::OneLoopCouplingAndField)
                .value
                .clone();
            golden.push(json!({"event": ev.name, "scale": tag,
                "gauge_scaled_by_2BB": js(&g.scale_real(1. / nat.proj.hv_bb.at(0).unwrap().re), -2, 0),
                "nh_one_loop_coupling_and_field_scaled": jo(&one_loop_nh.map(|v| v.scale_real(1. / norm)), -4, 0)}));
            scales.push(json!({"scale": tag, "mu_squared_GeV2": mu2,
                "gauge_spin_sum_GeV-2": js(&g, -2, 0),
                "gauge_spin_sum_over_2BB": js(&g.scale_real(1. / nat.proj.hv_bb.at(0).unwrap().re), -2, 0),
                "scale_note": "value_scaled = value / (2BB (16π²)⁻²)",
                "two_loop_operator": monomials, "nh_counterterm_ledger": ledger}));
        }
        points.push(json!({"event": ev.name, "top_mass": ev.mt, "s_hat": nat.born.s_hat,
            "two_BB": nat.proj.hv_bb.at(0).unwrap().re,
            "packet_scale_mu2": mu2_packet,
            "source": if ev.name == "archived" { "benchmarks/oracle/full_laurent.csv (gg, colour-summed signed complex bare)" }
                      else { "benchmarks/oracle/two_loop_gg/gg_one_loop_colour_bilinears.csv (colour-resolved, renormalized) minus the release counterterm" },
            "helicities": hel, "scales": scales, "seconds": t0.elapsed().as_secs_f64()}));
    }
    // Every identity must hold to numerical precision before the result is used.
    let limits: BTreeMap<&str, f64> = [
        ("born_relative", 1e-10),
        ("light_native_vs_madloop_over_B", 1e-10),
        ("heavy_madloop_vs_native_over_B", 1e-10),
        // MadLoop's own stability threshold (MLStabThres) is 1e-9.
        ("uv_identity_over_B", 1e-9),
        ("packet_contraction_vs_tracked_ren_over_B", 1e-8),
        ("packet_bare_vs_tracked_bare_over_B", 1e-8),
        ("bare_scale_rescaling_over_B", 1e-10),
        ("gauge_double_pole_over_B", 1e-10),
    ]
    .into_iter()
    .collect();
    for (k, lim) in &limits {
        let v = worst.0.get(k).copied().ok_or_else(|| format!("check {k} never ran"))?;
        if !(v <= *lim) {
            return Err(format!("{k} = {v:e} exceeds {lim:e}").into());
        }
    }
    for (k, v) in &controls.0 {
        if !(*v > 1e-4) {
            return Err(format!("negative control {k} = {v:e} does not fail").into());
        }
    }
    let checks = json!(worst.0);
    let report = json!({
        "object": "bare 2⟨B|M¹_gauge⟩, HV, n_l⁰ n_h⁰, unit g_s and Htt, (16π²)⁻¹ included, S_ε = (4π)^ε e^{−γ_E ε} measure, GeV⁻²",
        "subtraction": "full (n_l=5, n_h=1) − 5 × native one-flavour light − MadLoop all-closed-top",
        "checks_max_over_born": checks, "check_limits": limits, "negative_controls_over_B": controls.0, "events": points,
        "depth": "M¹_gauge through ε⁰ (MadLoop); products with 1/ε constants stop at ε⁻¹",
        "missing": ["M¹_gauge at ε¹ (needed for ε⁰ of z_h ⊗ M¹_gauge and of the gauge-monomial one-loop term)",
                    "D M¹ per flavour", "D² B", "bare two-loop M² in the gauge, n_l and n_h monomials"],
        "seconds": t_all.elapsed().as_secs_f64()});
    let gold = json!({"schema": "pp-tth.gg-gauge-one-loop.golden.v1", "checks_max_over_born": checks,
        "negative_controls_over_B": controls.0, "results": golden});
    Ok((report, gold))
}

fn compare(a: &Value, b: &Value, path: &str, out: &mut Vec<String>) {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            let loose = path.contains("checks_max") || path.contains("negative_controls");
            let relative_tolerance = if loose { 1e-3 } else { 1e-9 };
            let tol = relative_tolerance * x.abs().max(y.abs()) + 1e-12;
            if (x - y).abs() > tol {
                out.push(format!("{path}: {x} vs {y}"));
            }
        }
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => {
            for (i, (u, v)) in x.iter().zip(y).enumerate() {
                compare(u, v, &format!("{path}[{i}]"), out);
            }
        }
        (Value::Object(x), Value::Object(y)) if x.len() == y.len() => {
            for (k, u) in x {
                match y.get(k) {
                    Some(v) => compare(u, v, &format!("{path}.{k}"), out),
                    None => out.push(format!("{path}.{k}: missing")),
                }
            }
        }
        _ if a == b => {}
        _ => out.push(format!("{path}: {a} vs {b}")),
    }
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (report, gold) = run()?;
    match args.first().map(String::as_str) {
        Some("--golden") => println!("{}", serde_json::to_string_pretty(&gold)?),
        Some("--check") => {
            let path = args.get(1).ok_or("--check FILE")?;
            let stored: Value = serde_json::from_str(&std::fs::read_to_string(path)?)?;
            let mut bad = Vec::new();
            compare(&gold, &stored, "", &mut bad);
            println!("{}", serde_json::to_string_pretty(&json!({"golden_check": if bad.is_empty() { "pass" } else { "FAIL" },
                "mismatches": bad, "seconds": report["seconds"]}))?);
            if !bad.is_empty() {
                return Err("golden mismatch".into());
            }
        }
        _ => println!("{}", serde_json::to_string_pretty(&report)?),
    }
    Ok(())
}
