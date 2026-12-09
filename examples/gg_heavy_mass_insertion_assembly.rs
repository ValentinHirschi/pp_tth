//! Assembly of the gg closed-top internal-mass derivative D M¹_h (HV) into the
//! two-loop n_h UV counterterm ledger, with the positive-order gauge input.
//!
//! The tracked fixture supplies both fixed events, the native mass-insertion
//! projections, the open-H/Compton controls, and the full and light one-loop
//! packet fields. Archived source digests accompany the fixture.
//!
//! M¹_gauge = M¹_full(n_l=5, n_h=1) − 5 M¹_light − M¹_h order by order through ε²,
//! after the packet scheme is checked: ε⁻²…ε⁰ vs `gg-gauge-one-loop-golden.json`
//! (MadLoop route), ren − bare vs the release one-loop counterterm through ε¹,
//! exact gauge double pole.
//!
//! With no arguments, write the release report to stdout. --controls FILE
//! --out OUT.json reruns assembly with fresh open-H/Compton controls.
use pp_tth::{
    amplitude::C64,
    amplitude::GgBorn,
    families::Channel,
    kinematics::PhaseSpacePoint,
    renormalization::two_loop::{
        BornProjections, FLAVOURS, Flavour, Kind, Laurent, Monomial, MonomialAddition, NATIVE_LOOP,
        TwoLoopUvScheme, UvProjection, massless_one_loop_factors,
    },
};
use serde_json::{Value, json};
use std::{fs, path::Path};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type C = C64;
const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const N_LIGHT: f64 = 5.;
const INPUTS: &str = "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json";
const MIXED: &str = "benchmarks/two-loop-complete-mixed-gg.json";
const GAUGE_GOLDEN: &str = "benchmarks/renormalization/gg-gauge-one-loop-golden.json";

fn abs(z: C) -> f64 {
    z.re.hypot(z.im)
}
fn zc(v: &Value) -> Result<C> {
    if let Some(a) = v.as_array() {
        let [re, im] = a.as_slice() else {
            return Err("expected a complex pair".into());
        };
        return Ok(C::new(re.as_f64().ok_or("re")?, im.as_f64().ok_or("im")?));
    }
    Ok(C::new(
        v["re"].as_f64().ok_or("re")?,
        v["im"].as_f64().ok_or("im")?,
    ))
}
fn read(p: &str) -> Result<Value> {
    Ok(serde_json::from_str(&fs::read_to_string(
        Path::new(ROOT).join(p),
    )?)?)
}
fn lj(l: &Laurent, from: i32, to: i32) -> Value {
    json!(
        (from..=to)
            .map(|p| l.at(p).map(|z| json!([z.re, z.im])))
            .collect::<Vec<_>>()
    )
}
fn series(v: &Value, first: i32) -> Result<Laurent> {
    Ok(Laurent::new(
        first,
        v.as_array()
            .ok_or("series")?
            .iter()
            .map(zc)
            .collect::<Result<Vec<_>>>()?,
    ))
}
/// (r)^ε through ε⁸, r = μ'²/μ².
fn power(r: f64) -> Laurent {
    let x = r.ln();
    let mut c = vec![1.];
    for k in 1..9 {
        c.push(c[k - 1] * x / k as f64);
    }
    Laurent::real(0, &c)
}
fn rel(a: &Laurent, b: &Laurent, from: i32, to: i32) -> f64 {
    (from..=to)
        .filter_map(|p| Some((a.at(p)?, b.at(p)?)))
        .map(|(x, y)| abs(x - y) / abs(y).max(1e-300))
        .fold(0., f64::max)
}
/// max |a−b| over orders divided by max |b| over the same orders.
fn rel_to_max(a: &Laurent, b: &Laurent, from: i32, to: i32) -> f64 {
    let d = absdev(a, b, from, to).into_iter().fold(0., f64::max);
    let m = (from..=to).filter_map(|p| b.at(p)).map(abs).fold(0., f64::max);
    d / m.max(1e-300)
}
fn absdev(a: &Laurent, b: &Laurent, from: i32, to: i32) -> Vec<f64> {
    (from..=to)
        .map(|p| match (a.at(p), b.at(p)) {
            (Some(x), Some(y)) => abs(x - y),
            _ => f64::NAN,
        })
        .collect()
}

struct Ev {
    native: &'static str,
    short: &'static str,
    point: PhaseSpacePoint,
}
fn events() -> Result<Vec<Ev>> {
    let mut out = vec![];
    for (native, short, file) in [
        ("authors_1tev", "authors", "squared_amplitudes_1tev.json"),
        ("archived_500gev", "archived", "squared_amplitudes_500gev.json"),
    ] {
        let doc = read(&format!("one_loop_squared/fixtures/{file}"))?;
        let k = &doc["kinematics"];
        let momenta: [[f64; 4]; 5] = serde_json::from_value(k["momenta"].clone())?;
        let point = PhaseSpacePoint::new(
            momenta,
            k["top_mass"].as_f64().ok_or("mt")?,
            k["higgs_mass"].as_f64().ok_or("mh")?,
        )
        .map_err(|e| e.to_string())?;
        out.push(Ev { native, short, point });
    }
    Ok(out)
}

/// Release one-loop counterterm Σ_f n_f Z¹_f 2BB + δ¹ 2BDB, with the loop factor.
fn counterterm(s: &TwoLoopUvScheme, bb: &Laurent, bdb: &Laurent) -> Laurent {
    let mut z1 = Laurent::zero();
    for f in FLAVOURS {
        let n = if f == Flavour::Light { N_LIGHT } else { 1. };
        for i in 0..4 {
            z1 = z1.add(&s.one_loop_constant(i, f).scale_real(n));
        }
    }
    z1.mul(bb)
        .add(&s.one_loop_mass().mul(bdb))
        .scale_real(NATIVE_LOOP)
}

fn heavy_addition(s: &TwoLoopUvScheme, u: &UvProjection) -> MonomialAddition {
    s.addition(u, NATIVE_LOOP)
        .into_iter()
        .find(|a| a.monomial == Monomial::Heavy)
        .expect("n_h")
}

fn errors(packet: &Value, key: &str, length: usize) -> Result<Vec<f64>> {
    let values: Vec<f64> = serde_json::from_value(packet[key].clone())?;
    if values.len() != length || values.iter().any(|v| !v.is_finite() || *v < 0.) {
        return Err(format!("invalid uncertainty vector {key}").into());
    }
    Ok(values)
}

/// Each quoted error belongs to a coefficient at its source scale. Combine
/// all signed uses of that coefficient before taking the absolute response.
fn response(factor: &Laurent, errors: &[f64], first: i32, last_output: i32) -> Result<Vec<Option<f64>>> {
    (-4..=0)
        .map(|p| {
            if p > last_output {
                return Ok(None);
            }
            let mut bound = 0.;
            for (i, error) in errors.iter().enumerate() {
                let weight = factor
                    .at(p - first - i as i32)
                    .ok_or("insufficient UV factor depth")?;
                bound += abs(weight) * error;
            }
            Ok(Some(bound))
        })
        .collect()
}

fn run(native: &Value, controls: &Value, packets: &Value) -> Result<(Value, Value)> {
    let mixed = read(MIXED)?;
    let golden_gauge = read(GAUGE_GOLDEN)?;
    let mut report = serde_json::Map::new();
    let mut golden = serde_json::Map::new();
    let mut worst = serde_json::Map::new();
    let mut put = |k: &str, v: f64| {
        let e = worst.entry(k.to_string()).or_insert(json!(0.));
        if v > e.as_f64().unwrap_or(0.) || v.is_nan() {
            *e = json!(v);
        }
    };
    for ev in events()? {
        let nat = &native[ev.native];
        let con = &controls[ev.native];
        let mt = ev.point.top_mass();
        let mu2 = mt * mt;
        let born = GgBorn::from_point(&ev.point)?;
        let proj = BornProjections::gg(&born)?;
        let bb = proj.hv_bb.at(0).ok_or("bb")?.re;
        let last = nat["output_last_power"].as_i64().ok_or("missing native depth")?;
        if !(0..=2).contains(&last) {
            return Err("unsupported native depth".into());
        }
        let last = last as i32;
        let labels: Vec<_> = born.helicities.iter().map(|b| b.helicities).collect();
        let on_point =
            |doc: &Value| doc["momenta"] == json!(ev.point.momenta()) && doc["top_mass"] == json!(mt);
        // The producer's original `born_2BB_hv` field stored B†B. The release
        // packet names that same value explicitly. The assembly has always used 2B†B.
        let native_born = nat
            .get("born_spin_colour_sum")
            .or(nat.get("born_2BB_hv"))
            .and_then(Value::as_f64)
            .ok_or("missing native Born")?;
        if !on_point(nat)
            || nat["helicity_labels"] != json!(labels)
            || (nat["mu_squared"].as_f64().ok_or("native scale")? / mu2 - 1.).abs() > 1e-13
            || (2. * native_born / bb - 1.).abs() > 1e-13
            || (con["born_2BB_hv"].as_f64().ok_or("control Born")? / bb - 1.).abs() > 1e-13
            || con["top_mass"] != json!(mt)
            || con["mu_squared"] != json!(mu2)
        {
            return Err(format!("{}: native/control event or Born mismatch", ev.native).into());
        }
        let pr = |k: &str| -> Result<(Laurent, Vec<f64>)> {
            let p = nat["projections"]
                .get(k)
                .ok_or_else(|| format!("{}: missing native projection {k}", ev.native))?;
            let x = series(&p["2<B|.>_hv"], -2)?;
            if p["first_power"] != -2 || x.last < last {
                return Err(format!("short native projection {k}").into());
            }
            let mut e = errors(p, "abs_error", x.coefficients.len())?;
            e.truncate((last + 3) as usize);
            Ok((x.truncate(last), e))
        };
        let (dm, dm_err) = pr("all:total")?;
        let (h_nat, h_err) = pr("all:central")?;
        // ---------------- native consistency
        let ck = &nat["checks"];
        put(
            "native_D_pole_over_error_eps-2",
            ck["D_M1h_pole_magnitudes_eps-2_eps-1"][0]
                .as_f64()
                .ok_or("missing native double-pole check")?
                / dm_err[0].max(1e-300),
        );
        put(
            "native_D_pole_eps-1_over_finite",
            ck["D_M1h_pole_magnitudes_eps-2_eps-1"][1]
                .as_f64()
                .ok_or("missing native simple-pole check")?
                / abs(dm.at(0).ok_or("missing finite derivative")?),
        );
        // Reference native M¹_h (μ = m_t) through ε¹.
        let pmix = mixed["points"]
            .as_array()
            .ok_or("mixed")?
            .iter()
            .find(|p| p["point"] == ev.short)
            .ok_or("mixed point")?;
        let href = Laurent::new(
            0,
            vec![
                zc(&pmix["per_light"]["heavy_one_loop_finite"])?,
                zc(&pmix["per_light"]["heavy_one_loop_epsilon_one"])?,
            ],
        );
        let h_vs_ref = rel(&h_nat, &href, 0, last.min(1));
        if last >= 1 {
            put("native_central_M1h_vs_reference_rel_eps0_eps1", h_vs_ref);
        }
        // ---------------- native classes vs independent blocks
        let mut blocks = serde_json::Map::new();
        for (class, key) in [
            ("open_H", "open_H"),
            ("compton_R1", "compton_R1"),
            ("compton_R2", "compton_R2"),
        ] {
            let (nc, nce) = pr(&format!("{class}:central"))?;
            let (nd, nde) = pr(&format!("{class}:total"))?;
            let b = &con["blocks"][key];
            let cc = series(&b["central"], -1)?;
            let ca = series(&b["D_route_A"], -1)?;
            let cb = series(&b["D_route_B"], -1)?;
            if [cc.last, ca.last, cb.last] != [2; 3] {
                return Err(format!("short independent control {class}").into());
            }
            let top = last;
            let rc = rel_to_max(&nc, &cc, -1, top);
            let rd = rel_to_max(&nd, &ca, -1, top);
            put(&format!("native_vs_independent_{class}_central_rel"), rc);
            put(&format!("native_vs_independent_{class}_D_rel"), rd);
            blocks.insert(class.into(), json!({
                "native_central": lj(&nc, -2, top), "independent_central": lj(&cc, -1, 2),
                "native_D": lj(&nd, -2, top), "independent_D_route_A": lj(&ca, -1, 2), "independent_D_route_B": lj(&cb, -1, 2),
                "central_abs_dev": absdev(&nc, &cc, -1, top), "central_native_abs_error": nce,
                "D_abs_dev": absdev(&nd, &ca, -1, top), "D_native_abs_error": nde,
                "max_rel_central": rc, "max_rel_D": rd}));
        }
        // Closed-loop-only part (negative control): D minus open-line insertions of the open-H and Compton blocks.
        let mut open_line = Laurent::zero();
        for key in ["open_H", "compton_R1", "compton_R2"] {
            let insertion = series(&con["blocks"][key]["D_open_line_insertion_part"], -1)?;
            if insertion.last != 2 {
                return Err(format!("short open-line control {key}").into());
            }
            open_line = open_line.add(&insertion);
        }
        // ---------------- gauge positive orders
        let packet = &packets[ev.native];
        let full_doc = &packet["full"];
        let fr = &full_doc["result"];
        let mu_packet = full_doc["mu_squared"].as_f64().ok_or("mu")?;
        if (mu_packet / mu2 - 1.).abs() > 1e-12
            || !on_point(full_doc)
            || full_doc["channel"] != "gg"
            || full_doc["higgs_mass"] != json!(ev.point.higgs_mass())
            || fr["n_light"] != 5
            || full_doc["complete_through_epsilon_power"] != 2
            || fr["epsilon_powers"] != json!([-2, -1, 0, 1, 2])
            || (2. * fr["born"].as_f64().ok_or("packet Born")? / bb - 1.).abs() > 1e-13
        {
            return Err(format!(
                "{}: full packet event, scale, depth, flavour or Born mismatch",
                ev.native
            )
            .into());
        }
        let full = series(&fr["bare_interference"], -2)?;
        let full_ren = series(&fr["renormalized_interference"], -2)?;
        if full.last != 2 || full_ren.last != 2 {
            return Err("short full packet".into());
        }
        let me = errors(fr, "master_abs_error", 5)?;
        let ne = errors(fr, "numerator_roundoff_sensitivity", 5)?;
        let pe = errors(fr, "projection_roundoff_estimate", 5)?;
        let full_err: Vec<f64> = (0..5).map(|i| me[i] + ne[i] + pe[i]).collect();
        let (_, w) = massless_one_loop_factors(born.s_hat, mu2)?;
        let bj = proj.hv_b_j.clone().ok_or("bj")?;
        let light = w.mul(&bj).scale_real(NATIVE_LOOP).truncate(2);
        // Light packet check (its own μ).
        let ldoc = &packet["light"];
        let lq = &ldoc["gg"]["light_quark_loop"];
        if !on_point(ldoc)
            || ldoc["higgs_mass"] != json!(ev.point.higgs_mass())
            || lq["n_light"] != 1
            || lq["epsilon_powers"] != json!([-2, -1, 0, 1, 2])
        {
            return Err("light packet event, depth or flavour mismatch".into());
        }
        let lmu = ldoc["mu_squared"].as_f64().ok_or("light mu")?;
        let lpk = series(&lq["bare_interference"], -2)?;
        if lpk.last != 2 || lmu <= 0. {
            return Err("invalid light packet".into());
        }
        let at_light_scale = light.mul(&power(lmu / mu2));
        let light_vs_packet = rel(&at_light_scale, &lpk, 0, 2);
        let weight_err = errors(lq, "master_weight_abs_error", 5)?;
        // The analytic gg light loop starts at ε⁰. Use the packet discrepancy,
        // its scalar-weight error and a binary64 allowance at the packet's scale.
        let light_err: Vec<_> = (0..=2)
            .map(|p| {
                let a = at_light_scale.at(p).expect("analytic light depth");
                let b = lpk.at(p).expect("packet light depth");
                abs(a - b)
                    + abs(bj.at(0).expect("Born-current projection")) * weight_err[(p + 2) as usize]
                    + 16. * f64::EPSILON * abs(a).max(abs(b))
            })
            .collect();
        put("light_native_vs_packet_rel", light_vs_packet);
        // Heavy through ε²: native central (ε⁻²..last); ε⁰, ε¹ also from the reference.
        let gauge = full
            .add(&light.scale_real(-N_LIGHT))
            .add(&h_nat.scale_real(-1.))
            .truncate(last);
        let light_to_mt = power(mu2 / lmu);
        let gauge_err: Vec<f64> = (-2..=last)
            .map(|p| {
                let i = (p + 2) as usize;
                let le = (0..=p)
                    .map(|j| abs(light_to_mt.at(p - j).unwrap()) * light_err[j as usize])
                    .sum::<f64>();
                full_err[i] + h_err[i] + N_LIGHT * le
            })
            .collect();
        let gauge_alt = full
            .add(&light.scale_real(-N_LIGHT))
            .add(&href.scale_real(-1.))
            .truncate(1);
        if last >= 1 {
            put(
                "gauge_eps1_native_vs_reference_heavy_rel",
                rel(&gauge, &gauge_alt, 1, 1),
            );
        }
        // Scheme checks.
        let dp = gauge.at(-2).ok_or("missing gauge double pole")? - C::new(-6. * bb * NATIVE_LOOP, 0.);
        put("gauge_double_pole_over_2BB", abs(dp) / bb);
        let gold = golden_gauge["results"]
            .as_array()
            .ok_or("golden")?
            .iter()
            .find(|r| r["event"] == ev.short && r["scale"] == "mu=mt")
            .ok_or("golden event")?;
        let gold_gauge = Laurent::new(
            -2,
            gold["gauge_scaled_by_2BB"]
                .as_array()
                .ok_or("g")?
                .iter()
                .map(zc)
                .collect::<Result<Vec<_>>>()?,
        )
        .scale_real(bb);
        let vs_madloop: Vec<f64> = absdev(&gauge, &gold_gauge, -2, 0)
            .iter()
            .map(|d| d / bb)
            .collect();
        put(
            "gauge_vs_madloop_route_over_2BB_eps-2..0",
            vs_madloop.iter().cloned().fold(0., f64::max),
        );
        let s_mt = TwoLoopUvScheme::new(Channel::Gg, mt, mu2)?;
        let ct = counterterm(&s_mt, &proj.hv_bb, &proj.hv_b_db);
        let ren_minus_bare = full_ren.add(&full.scale_real(-1.));
        let uv_id: Vec<f64> = absdev(&ren_minus_bare, &ct, -1, 1)
            .iter()
            .map(|d| d / bb)
            .collect();
        put(
            "packet_ren_minus_bare_vs_release_counterterm_over_2BB_eps-1..1",
            uv_id.iter().cloned().fold(0., f64::max),
        );
        // Per-helicity gauge at ε¹ (packets per helicity minus light and native heavy per helicity).
        let mut per_hel = vec![];
        let nh = &nat["projections"]["all:central"]["per_helicity_2<B|.>"];
        let lw = w.scale_real(NATIVE_LOOP);
        let dm_rows = nat["projections"]["all:total"]["per_helicity_2<B|.>"]
            .as_array()
            .ok_or("missing derivative helicities")?;
        if dm_rows.len() != labels.len() {
            return Err("incomplete derivative helicity coverage".into());
        }
        let derivative_hel = dm_rows
            .iter()
            .map(|row| {
                let d = series(row, -2)?;
                if d.last < last {
                    return Err("short derivative helicity projection".into());
                }
                Ok(lj(&d.truncate(last), -2, 2))
            })
            .collect::<Result<Vec<_>>>()?;
        let rows = fr["helicities"].as_array().ok_or("missing full helicities")?;
        let heavy_rows = nh.as_array().ok_or("missing heavy helicities")?;
        if rows.len() != labels.len() || heavy_rows.len() != labels.len() {
            return Err("incomplete helicity coverage".into());
        }
        for (i, hrow) in rows.iter().enumerate() {
            let f = series(&hrow["bare_interference"], -2)?;
            let b = &born.helicities[i];
            if hrow["helicities"] != json!(b.helicities) || f.last != 2 {
                return Err("full packet helicity or depth mismatch".into());
            }
            let bjh = pp_tth::amplitude::colour_inner_product(
                &[b.amplitudes[0], b.amplitudes[1], C::default()],
                &pp_tth::amplitude::GG_COLOUR_GRAM,
                &[b.light_quark_current, -b.light_quark_current, C::default()],
            ) * 2.;
            let l = lw.scale(bjh);
            let h = series(&heavy_rows[i], -2)?;
            if h.last < last {
                return Err("short native helicity projection".into());
            }
            let g = f
                .add(&l.scale_real(-N_LIGHT))
                .add(&h.scale_real(-1.))
                .truncate(last);
            per_hel.push(json!({"helicities": b.helicities, "gauge_eps-2..2": lj(&g, -2, 2)}));
        }
        // ---------------- UV ledger
        let mut scales = vec![];
        for (tag, m2) in [("mu=mt", mu2), ("mu2=1GeV2", 1.)] {
            let r = power(m2 / mu2);
            let s = TwoLoopUvScheme::new(Channel::Gg, mt, m2)?;
            let (g, l, h, d) = (gauge.mul(&r), light.mul(&r), h_nat.mul(&r), dm.mul(&r));
            let mk = |dmv: Option<Laurent>, gv: Laurent| UvProjection {
                born: Some(proj.hv_bb.clone()),
                born_mass: Some(proj.hv_b_db.clone()),
                born_second_mass: None,
                one_loop: [Some(gv), Some(l.clone()), Some(h.clone())],
                one_loop_mass: [None, None, dmv],
            };
            let norm = bb * NATIVE_LOOP * NATIVE_LOOP;
            let inputs = mk(Some(d.clone()), g.clone());
            let nh = heavy_addition(&s, &inputs);
            let total = nh.total.as_ref().ok_or("missing required heavy UV input")?;
            let mass_term = nh.term(Kind::OneLoopMassInsertion).value.as_ref();
            let kinds: Vec<_> = nh
                .terms
                .iter()
                .map(|t| {
                    json!({
                        "kind": t.kind, "absent": t.absent, "missing": t.missing,
                        "value": t.value.as_ref().map(|v| lj(v, -4, 0))
                    })
                })
                .collect();
            let scaled = |x: &Laurent| x.scale_real(1. / norm);
            let last_uv = total.last.min(0);

            // z_h F + (z_g − z_h) H − 5 z_h L + δ D, with each input at its
            // recorded scale. H is one estimate used twice with opposite signs.
            let zh = s.one_loop_factor(Flavour::Heavy);
            let zg = s.one_loop_factor(Flavour::Gauge);
            let conv = |z: &Laurent, scale: &Laurent| z.mul(scale).scale_real(NATIVE_LOOP / norm);
            let full_factor = conv(&zh, &r);
            let heavy_factor = conv(&zg.add(&zh.scale_real(-1.)), &r);
            let mass_factor = conv(&s.one_loop_mass(), &r);
            let light_factor = conv(&zh.scale_real(-N_LIGHT), &power(m2 / lmu));
            let components = [
                ("full_scalar", response(&full_factor, &me, -2, last_uv)?),
                (
                    "full_numerator_roundoff",
                    response(&full_factor, &ne, -2, last_uv)?,
                ),
                (
                    "full_projection_roundoff",
                    response(&full_factor, &pe, -2, last_uv)?,
                ),
                ("heavy_central", response(&heavy_factor, &h_err, -2, last_uv)?),
                ("heavy_derivative", response(&mass_factor, &dm_err, -2, last_uv)?),
                ("analytic_light", response(&light_factor, &light_err, 0, last_uv)?),
            ];
            let uncertainty: Vec<Option<f64>> = (0..5)
                .map(|i| components.iter().map(|(_, v)| v[i]).sum())
                .collect();
            let breakdown: serde_json::Map<_, _> = components
                .into_iter()
                .map(|(name, v)| (name.to_string(), json!(v)))
                .collect();

            // Truncating the three one-loop inputs at +1 must leave the finite
            // row intact. With depth 0, the UV map must withhold that row.
            let depth_control = |cut: i32| {
                let mut u = inputs.clone();
                for value in u.one_loop.iter_mut().chain(u.one_loop_mass.iter_mut()).flatten() {
                    *value = value.clone().truncate(cut);
                }
                let ledger = heavy_addition(&s, &u);
                ledger.total.as_ref().map(|v| lj(&scaled(v), -4, 0))
            };
            // Negative controls: replace D M¹_h, report the shift of the n_h sum at ε⁻¹, ε⁰ (scaled).
            let mut controls_out = serde_json::Map::new();
            for (name, alt) in [
                ("D_M1h_zero", Laurent::zero()),
                ("D_M1h_sign_flipped", d.scale_real(-1.)),
                ("Yukawa_also_varied_D+M1h", d.add(&h)),
                (
                    "mu_over_m_held_fixed_D+2epsM1h",
                    d.add(&h.mul(&Laurent::exact(1, &[2.]))),
                ),
                (
                    "closed_loop_only_open_line_dropped",
                    d.add(&open_line.mul(&r).scale_real(-1.)),
                ),
            ] {
                let t = heavy_addition(&s, &mk(Some(alt), g.clone()))
                    .total
                    .ok_or("missing control input")?;
                let shift: Vec<_> = (-1..=0)
                    .map(|p| Some(abs(t.at(p)? - total.at(p)?) / norm))
                    .collect();
                let over: Vec<_> = shift
                    .iter()
                    .zip([3, 4])
                    .map(|(x, i)| {
                        let e = uncertainty[i]?;
                        x.filter(|_| e > 0.).map(|value| value / e)
                    })
                    .collect();
                controls_out.insert(
                    name.into(),
                    json!({"shift_scaled_eps-1_eps0": shift, "shift_over_uncertainty": over}),
                );
            }
            let without = heavy_addition(&s, &mk(None, g.clone()));
            let partial = without
                .terms
                .iter()
                .filter_map(|t| t.value.as_ref())
                .fold(Laurent::zero(), |subtotal, known| subtotal.add(known));
            scales.push(json!({"scale": tag, "mu_squared": m2,
                "units": "value / (2BB (16π²)⁻²), unit n_h",
                "nh_counterterm_sum_eps-4..0": lj(&scaled(&total), -4, 0),
                "complete_through_epsilon_power": last_uv,
                "real_interference_scaled_eps-4..0": (-4..=0).map(|p| total.at(p).map(|z| z.re / norm)).collect::<Vec<_>>(),
                "without_D_M1h": {"missing": without.missing, "total": without.total.as_ref().map(|w| lj(&scaled(w), -4, 0)), "known_terms_subtotal": lj(&scaled(&partial), -4, 0)},
                "delta1_D_M1h_term": mass_term.map(|m| lj(&scaled(m), -4, 0)),
                "kinds": kinds, "kinds_units": "native GeV^-2",
                "modelled_abs_error": uncertainty, "error_components": breakdown,
                "depth_controls": {"one_loop_through_eps1": depth_control(1), "one_loop_through_eps0": depth_control(0)},
                "bare_two_loop_nh": {"status":"missing", "value":null},
                "renormalized_two_loop_nh": {"status":"missing_bare_two_loop_nh", "value":null},
                "negative_controls": controls_out}));
            golden.insert(
                format!("{}:{tag}", ev.native),
                json!({
                "D_M1h_over_2BB": lj(&dm.mul(&r).scale_real(1. / bb), -2, last),
                "gauge_over_2BB": lj(&g.scale_real(1. / bb), -2, last),
                "nh_sum_scaled": lj(&scaled(&total), -4, 0),
                "delta1_D_M1h_scaled": mass_term.as_ref().map(|m| lj(&scaled(m), -4, 0))}),
            );
        }
        report.insert(ev.native.into(), json!({
            "top_mass": mt, "mu_squared": mu2, "2BB": bb, "2BDB": proj.hv_b_db.at(0).map(|z| [z.re, z.im]),
            "D_M1h_hv": {"eps-2..last": lj(&dm, -2, last), "complete_through_epsilon_power": last, "abs_error": dm_err, "over_2BB": lj(&dm.scale_real(1. / bb), -2, last),
                "per_helicity": derivative_hel, "helicity_labels": labels},
            "M1h_native_central": {"eps-2..last": lj(&h_nat, -2, last), "abs_error": h_err, "reference_eps0_eps1": lj(&href, 0, 1), "comparison_through_epsilon_power": last.min(1), "max_rel_vs_reference": h_vs_ref},
            "blocks_native_vs_independent": blocks,
            "open_line_insertion_part_open_H_plus_compton": lj(&open_line, -1, 2),
            "M1_gauge": {"eps-2..2": lj(&gauge, -2, 2), "complete_through_epsilon_power": last, "abs_error": gauge_err, "over_2BB": lj(&gauge.scale_real(1. / bb), -2, last),
                "vs_madloop_route_over_2BB_eps-2..0": vs_madloop, "ren_minus_bare_vs_release_ct_over_2BB_eps-1..1": uv_id,
                "light_native_vs_packet_rel": light_vs_packet, "full_packet_sha256": packet["full_source_sha256"],
                "eps_powers": (-2..=last).collect::<Vec<_>>(), "full_packet_abs_error": full_err,
                "per_helicity": per_hel},
            "uv": scales,
        }));
    }
    report.insert(
        "scheme".into(),
        json!("HV, unit n_h, five light flavours with top decoupled, on-shell top mass, Yukawa and residues"),
    );
    report.insert("projection".into(), json!("Complex 2<B|...>, spin and colour summed without an initial-state average. The real part gives the physical 2Re interference."));
    report.insert("worst".into(), Value::Object(worst.clone()));
    golden.insert("worst".into(), Value::Object(worst));
    Ok((Value::Object(report), Value::Object(golden)))
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let frozen = read(INPUTS)?;
    let (native, controls, out, gold) = match args.as_slice() {
        [] => (None, None, None, None),
        [flag, out] if flag == "--out" => (None, None, Some(out), None),
        [flag, controls, dest, out] if flag == "--controls" && dest == "--out" =>
            (None, Some(controls), Some(out), None),
        [native, controls, out] => (Some(native), Some(controls), Some(out), None),
        [native, controls, out, flag, gold] if flag == "--golden" =>
            (Some(native), Some(controls), Some(out), Some(gold)),
        _ => return Err("usage: gg_heavy_mass_insertion_assembly [[--controls FILE] --out OUT.json | NATIVE.json CONTROLS.json OUT.json [--golden GOLDEN.json]]".into()),
    };
    let load = |f: &String| -> Result<Value> { Ok(serde_json::from_slice(&fs::read(f)?)?) };
    let native = native.map(load).transpose()?;
    let controls = controls.map(load).transpose()?;
    if let Some(input) = &native {
        for key in ["by_class", "closed_top", "generated_gg_one_loop"] {
            if input["graphs"][key] != frozen["native"]["graphs"][key] {
                return Err(format!("native graph inventory differs at {key}").into());
            }
        }
    }
    let (report, golden) = run(
        native.as_ref().unwrap_or(&frozen["native"]),
        controls.as_ref().unwrap_or(&frozen["controls"]),
        &frozen["packets"],
    )?;
    let json = serde_json::to_string_pretty(&report)?;
    if let Some(file) = out {
        fs::write(file, json)?;
    } else {
        println!("{json}");
    }
    if let Some(file) = gold {
        fs::write(file, serde_json::to_string_pretty(&golden)?)?;
    }
    Ok(())
}
