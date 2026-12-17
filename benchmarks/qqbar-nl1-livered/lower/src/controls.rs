//! Validation controls, kept separate from the strict output: library cross-checks,
//! F1/F2/F6, absolute Born-normalized one-loop pole tests, mutations reported on T_l and T_l_n_h separately,
//! parity with identical masters, common phase, structural zeros, and a committed historical one-loop
//! calibration (bank -> nearby2 transport vs the committed native observables, compared only after the fact).
use crate::{
    event::{self, Event},
    lower::{self, Computed, Inputs, Outcome, with_setup},
    masters,
    support::*,
};
use pp_tth::{
    amplitude::C64,
    families::Channel,
    kinematics::PhaseSpacePoint,
    master_bank::BankPoint,
    renormalization::two_loop::{Flavour, TwoLoopUvScheme},
    two_loop_ir::{LightUvCounterterms, LightUvInsertions, MixedUvCounterterms, light_poles, qqbar_finite_subtraction},
};
use serde_json::{Value, json};
use symbolica::domains::float::Real;

fn c64(z: &C) -> C64 {
    C64::new(z.re.0, z.im.0)
}
fn cc(z: C64) -> C {
    cx(z.re, z.im)
}
fn rel(a: &C, b: &C) -> f64 {
    absc(&(*a - *b)).0 / absc(b).0.max(1e-300)
}

fn shifts(o: &Outcome, base: &Outcome, el: &[f64], elh: &[f64]) -> Value {
    let one = |x: &Ser, y: &Ser, e: &[f64]| -> Value {
        json!((-4..=0).map(|p| {
            let d = absc(&(x.at(p) - y.at(p))).0;
            let m = e[(p + 4) as usize];
            json!({"eps": p, "abs_shift": d, "over_modelled": if m > 0. { d / m } else if d > 0. { f64::INFINITY } else { 0. }})
        }).collect::<Vec<_>>())
    };
    let et: Vec<f64> = el.iter().zip(elh).map(|(a, b)| a + b).collect();
    json!({"T_l": one(&o.t_l, &base.t_l, el), "T_l_n_h": one(&o.t_lh, &base.t_lh, elh), "T_total": one(&o.t, &base.t, &et)})
}

pub fn controls(ev: &Event, c: &Computed) -> Result<Value, String> {
    let b = &c.base;
    let i = &c.a0.inputs;
    let base = &c.a0.o;
    let (el, elh) = (&c.err.0, &c.err.1);
    let lp = loop_factor();
    let l2 = lp.0 * lp.0;
    let mom = b.point.momenta();
    with_setup(|s| {
        let colour = &s.colour;
        let scheme = TwoLoopUvScheme::new(Channel::Qqbar, b.mt, b.mu2)?;
        let mut out = serde_json::Map::new();
        // library BN light poles and finite subtraction
        let lib_bn = light_poles(Channel::Qqbar, &b.point, b.mu2, None)?;
        let hvs = &lib_bn.hv_spin_sum;
        let lib = [cc(hvs.higher_poles[0]), cc(hvs.higher_poles[1]), cc(hvs.higher_poles[2]), hvs.single.map(cc).unwrap_or(nan())].map(|z| z * cx(l2, 0.));
        let bn_rel: Vec<f64> = (0..4).map(|k| rel(&base.bn.at(k as i32 - 4), &lib[k])).collect();
        let lib_fin = cc(qqbar_finite_subtraction(&b.point, b.mu2, 1)?.hv_spin_sum) * cx(l2, 0.);
        out.insert("C1_BN_own_vs_library".into(), json!({"poles_rel_eps-4..-1": bn_rel, "finite_subtraction_rel": rel(&base.bn.at(0), &lib_fin),
            "bn_abs_eps-4..0": (-4..=0).map(|p| absc(&base.bn.at(p)).0).collect::<Vec<_>>()}));
        // independent UV algebra (different library code paths), available orders only
        let (l, dl) = {
            let p = Ser { lo: -2, c: (-2..=2).map(|k| i.p.at(k)).collect() };
            (p.scale(rs(&i.bb, lp)), p.scale(rs(&i.bdb, lp)))
        };
        let a_units = |z: C| z / C::new(lp, f(0.));
        let arr4 = |x: &Ser| -> [C64; 4] { std::array::from_fn(|k| c64(&a_units(x.at(k as i32 - 2)))) };
        let ins = LightUvInsertions { born: [c64(&i.bb), C64::new(0., 0.), C64::new(0., 0.)], born_internal_mass: [c64(&i.bdb), C64::new(0., 0.), C64::new(0., 0.)],
            nonfermion_bare: arr4(&i.g), light_bare: arr4(&l), light_bare_internal_mass: arr4(&dl) };
        let ind_l = LightUvCounterterms::new(b.mt, b.mu2)?.addition(&ins);
        let ind_lh = MixedUvCounterterms::new(Channel::Qqbar, b.mt, b.mu2)?.addition(&[c64(&i.bb), C64::new(0., 0.), C64::new(0., 0.)], &arr4(&l), &arr4(&i.h));
        let avail_last = b.last_avail;
        let uv_cmp = |ind: [C64; 5], mine: &Ser, e: &[f64]| -> Value {
            json!((-4..=0).map(|p| {
                let x = cc(ind[(p + 4) as usize]) * cx(l2, 0.);
                let y = mine.at(p);
                let d = absc(&(x - y)).0;
                json!({"eps": p, "rel": d / absc(&y).0.max(1e-300), "over_modelled": d / e[(p + 4) as usize].max(1e-300),
                    "note": if p == 0 && avail_last < 1 { "eps^0 depends on unsupported G^+1 (fill 0 in both paths)" } else { "" }})
            }).collect::<Vec<_>>())
        };
        out.insert("C2_UV_independent_code_paths".into(), json!({"n_l": uv_cmp(ind_l, &base.uv_l, &c.err.2), "n_l_n_h": uv_cmp(ind_lh, &base.uv_lh, &c.err.3)}));
        // F1 heavy, F2 gauge
        let lbb = i.bb * C::new(lp, f(0.));
        out.insert("F1_heavy".into(), json!({"H_m2_over_lBB": [ (i.h.at(-2) / lbb).re.0, (i.h.at(-2) / lbb).im.0 ], "H_m1_over_lBB": [ (i.h.at(-1) / lbb).re.0, (i.h.at(-1) / lbb).im.0 ], "H_m1_pred": -2. / 3.}));
        out.insert("F2_gauge".into(), json!({"G_m2_over_lBB": [ (i.g.at(-2) / lbb).re.0, (i.g.at(-2) / lbb).im.0 ], "pred": -2. * CF}));
        // F6 (corrected: Z1 on the Born = factor - z_a1), available orders
        let rows = &i.rows;
        let nk = (b.last_avail + 3) as usize;
        let native_uv1: Vec<C> = (0..nk.min(4)).map(|k| rows.iter().fold(cx(0., 0.), |acc, r| {
            let d = [r.a[1][k][0] + r.l[1][k][0] * cx(NL, 0.) - r.a[0][k][0] - r.l[0][k][0] * cx(NL, 0.), r.a[1][k][1] + r.l[1][k][1] * cx(NL, 0.) - r.a[0][k][1] - r.l[0][k][1] * cx(NL, 0.)];
            acc + herm(&r.m0, &d) * cx(2., 0.)
        })).collect();
        let d1 = scheme.one_loop_mass();
        let z1 = |fl| scheme.one_loop_factor(fl).add(&scheme.one_loop_constant(2, fl).scale_real(-1.));
        let at = |l: &pp_tth::renormalization::two_loop::Laurent, p: i32| l.at(p).map(cc).unwrap_or(cx(0., 0.));
        let f6: Vec<Value> = (0..native_uv1.len()).map(|k| {
            let p = k as i32 - 2;
            let zz = at(&z1(Flavour::Gauge), p) + at(&z1(Flavour::Light), p) * cx(NL, 0.) + at(&z1(Flavour::Heavy), p);
            let pred = zz * i.bb * C::new(lp, f(0.)) + at(&d1, p) * i.bdb * C::new(lp, f(0.));
            let flip = pred - at(&d1, p) * i.bdb * C::new(f(2.) * lp, f(0.));
            json!({"eps": p, "abs_diff_over_lBB": absc(&(native_uv1[k] - pred)).0 / absc(&lbb).0, "derivative_sign_flipped_over_lBB": absc(&(native_uv1[k] - flip)).0 / absc(&lbb).0})
        }).collect();
        out.insert("F6_one_loop_uv_derivative".into(), json!(f6));
        // absolute Born-normalized one-loop pole test
        let (g0, g0p) = gamma0(colour, mom, b.mt, b.mu2);
        let mut w2 = 0f64;
        let mut w1 = 0f64;
        for r in rows {
            let nb = (absc(&r.m0[0]) * absc(&r.m0[0]) + absc(&r.m0[1]) * absc(&r.m0[1])).sqrt();
            if nb.0 == 0. {
                continue;
            }
            let gm = [g0[0][0] * r.m0[0] + g0[0][1] * r.m0[1], g0[1][0] * r.m0[0] + g0[1][1] * r.m0[1]];
            let a = &r.a[1];
            let res2 = [a[0][0] - r.m0[0] * C::new(lp * g0p / f(4.), f(0.)), a[0][1] - r.m0[1] * C::new(lp * g0p / f(4.), f(0.))];
            let res1 = [a[1][0] - gm[0] * C::new(lp / f(2.), f(0.)), a[1][1] - gm[1] * C::new(lp / f(2.), f(0.))];
            let n2 = |v: &V2| (absc(&v[0]) * absc(&v[0]) + absc(&v[1]) * absc(&v[1])).sqrt();
            w2 = w2.max((n2(&res2) / (lp * nb)).0);
            w1 = w1.max((n2(&res1) / (lp * nb)).0);
        }
        out.insert("F3abs_renormalized_A_poles_vs_Gamma0_over_loop_normM0".into(), json!({"eps-2": w2, "eps-1": w1}));
        // mutations (reported on T_l and T_l_n_h separately)
        let mut ctl = serde_json::Map::new();
        let run = |j: &Inputs, swap: bool| lower::outcome(j, &scheme, colour, mom, swap);
        let mut wbr = i.clone();
        wbr.p = i.p.map(|z| z.conj());
        let pw = wbr.p.clone();
        lower::light_rows_into(&mut wbr.rows, &pw, true);
        ctl.insert("wrong_branch_conj_light".into(), shifts(&run(&wbr, false)?, base, el, elh));
        ctl.insert("flavour_swap_light_heavy_slots".into(), shifts(&run(i, true)?, base, el, elh));
        let mut dflip = i.clone();
        dflip.bdb = -dflip.bdb;
        ctl.insert("derivative_sign_flip".into(), shifts(&run(&dflip, false)?, base, el, elh));
        let mut d0 = i.clone();
        d0.bdb = cx(0., 0.);
        ctl.insert("born_derivative_zero".into(), shifts(&run(&d0, false)?, base, el, elh));
        let mut cj = i.clone();
        cj.g = i.g.map(|z| z.conj());
        cj.h = i.h.map(|z| z.conj());
        ctl.insert("conjugated_one_loop_projections".into(), shifts(&run(&cj, false)?, base, el, elh));
        let mut gh = i.clone();
        std::mem::swap(&mut gh.g, &mut gh.h);
        ctl.insert("gauge_heavy_slot_swap".into(), shifts(&run(&gh, false)?, base, el, elh));
        let mut dp = i.clone();
        dp.p.c[(1 - dp.p.lo) as usize] = cx(0., 0.);
        let pdp = dp.p.clone();
        lower::light_rows_into(&mut dp.rows, &pdp, true);
        ctl.insert("light_P_plus1_dropped".into(), shifts(&run(&dp, false)?, base, el, elh));
        let mut ws = i.clone();
        ws.mu2 = 1.0;
        let wscheme = TwoLoopUvScheme::new(Channel::Qqbar, b.mt, 1.0)?;
        ctl.insert("wrong_scale_constants_and_BN".into(), shifts(&lower::outcome(&ws, &wscheme, colour, mom, false)?, base, el, elh));
        out.insert("C3_mutations_shift_over_modelled".into(), Value::Object(ctl));
        // common phase invariance
        let ph = C::new((f(1.).pi() / f(3.)).cos(), (f(1.).pi() / f(3.)).sin());
        let mut pj = i.clone();
        for r in pj.rows.iter_mut() {
            r.m0 = [r.m0[0] * ph, r.m0[1] * ph];
            for s2 in 0..2 {
                for v in r.a[s2].iter_mut().chain(r.l[s2].iter_mut()) {
                    v[0] *= ph;
                    v[1] *= ph;
                }
            }
        }
        let sq0 = laurent_square(&i.rows, 1);
        let sq1 = laurent_square(&pj.rows, 1);
        let dev = (-4..=0).map(|k| (sq1[&k].0 - sq0[&k].0).0.abs() / sq0[&k].0 .0.abs().max(1e-300)).filter(|x| x.is_finite()).fold(0f64, f64::max);
        let bnp = lower::bn_light(&pj, colour, mom);
        let bdev = (-4..=0).map(|p| rel(&bnp.at(p), &base.bn.at(p))).fold(0f64, f64::max);
        let mut one_sided = i.clone();
        for r in one_sided.rows.iter_mut() {
            for v in r.a[1].iter_mut() {
                v[0] *= ph;
                v[1] *= ph;
            }
        }
        let osq = hard_cross(&one_sided.rows).0;
        out.insert("C4_common_phase".into(), json!({"ren_square_max_rel_dev": dev, "bn_max_rel_dev": bdev, "cross_rel_dev": ((hard_cross(&pj.rows).0 - hard_cross(&i.rows).0).0.abs() / hard_cross(&i.rows).0 .0.abs()),
            "one_sided_phase_on_A_cross_rel_shift": ((osq - hard_cross(&i.rows).0).0.abs() / hard_cross(&i.rows).0 .0.abs())}));
        // structural
        out.insert("C5_structural".into(), json!({"light_ren_eps-1_residual_|P_-1+2/3|": b.light_ren_m1_residual, "T_total_eps-4_abs": absc(&base.t.at(-4)).0,
            "chart_offsets_binary64_rel_h_s_t13_t14_t23_t24": b.real.chart_offsets, "chart_offsets_256bit_rel": b.real.hp_chart_offsets,
            "shell_rel_256bit": b.real.max_shell_rel_hp, "conservation_rel_256bit": b.real.max_conservation_rel_hp, "orientation": ev.orientation}));
        out.insert("C6_masters".into(), lower::masters_need(b));
        Ok(Value::Object(out))
    })
}

/// Parity: same masters (invariant), opposite orientation realization; one-loop projections, square, cross, T.
pub fn parity(ev: &Event, c: &Computed) -> Result<Value, String> {
    let b = &c.base;
    let mut ev2 = ev.clone();
    ev2.orientation = -ev.orientation;
    let real = event::realize(&ev2)?;
    let point = PhaseSpacePoint::new(real.mom64, real.mt64, real.mh64).map_err(|e| format!("{e:?}"))?;
    with_setup(|s| {
        let pj = lower::project(s, &point, &b.chart, &b.series, &b.hsc, b.mu2, lower::WANT_LAST, None)?;
        let lower::Projected { born, last, need_want: need, missing_want, order, full, heavy, series, graft_meta: _, supply_timing: _ } = pj;
        let pb = pp_tth::renormalization::two_loop::BornProjections::qqbar(&born);
        let mut b2 = lower::Base {
            real, point, chart: b.chart.clone(), bb: cc(pb.hv_bb.at(0).ok_or("bb")?), bdb: cc(pb.hv_b_db.at(0).ok_or("bdb")?), born, last_avail: last, need_want: need, missing_want, order, tr: masters_clone(&b.tr),
            series, graft_meta: b.graft_meta.clone(), heavy_route: b.heavy_route.clone(), heavy_digits: b.heavy_digits, heavy_meta: b.heavy_meta.clone(),
            full, hsc: pp_tth::amplitude::ClosedTopScalars { invariants: b.hsc.invariants, coefficients: b.hsc.coefficients.clone(), absolute_errors: b.hsc.absolute_errors.clone() }, heavy_amf_s: 0., mu2: b.mu2, mt: b.mt, p: b.p.clone(), light_ren_m1_residual: b.light_ren_m1_residual, heavy,
        };
        b2.heavy_amf_s = 0.;
        let a = lower::assemble(&b2, cx(0., 0.), &s.colour)?;
        let t: Vec<f64> = (-4..=0).map(|p| rel(&a.o.t.at(p), &c.a0.o.t.at(p))).collect();
        let sq: Vec<f64> = (-4..=0).map(|k| (a.sq[1][&k].0 - c.a0.sq[1][&k].0).0.abs() / c.a0.sq[1][&k].0 .0.abs().max(1e-300)).collect();
        let gdev: Vec<f64> = (0..a.g.c.len()).map(|k| rel(&a.g.c[k], &c.a0.g.c[k])).collect();
        Ok(json!({"orientation_compared": [ev.orientation, -ev.orientation], "T_total_rel_eps-4..0": t, "ren_square_rel_eps-4..0": sq,
            "gauge_projection_rel_eps-2..": gdev, "cross_rel": ((a.cross.0 - c.a0.cross.0).0.abs() / c.a0.cross.0 .0.abs()), "born_bb_rel": rel(&b2.bb, &b.bb)}))
    })
}

fn masters_clone(t: &masters::Transported) -> masters::Transported {
    masters::Transported { depth: t.depth, shear_max: t.shear_max, series: t.series.clone(), verified_digits: t.verified_digits, meta: t.meta.clone() }
}

pub const NEARBY2_OBS: &str = include_str!("../../../qqbar-native-amf-8192/results/observables_nearby2.csv");
pub const NEARBY2_BORN: &str = include_str!("../../../qqbar-native-amf-8192/results/born_nearby2.csv");
const BANK: &str = crate::masters::BANK_JSON;

/// Historical one-loop calibration at the committed nearby2 chart (mt = 173.3 GeV, mH = 125 GeV as recorded by
/// the bank's h). Values are read only here, after the evaluator path, and never feed any prediction.
pub fn nearby2_calibration() -> Result<Value, String> {
    let bank: Value = serde_json::from_str(BANK).map_err(|e| e.to_string())?;
    let pt = &bank["point"];
    let r = |v: &Value| -> Result<symbolica::domains::rational::Rational, String> {
        let s = v.as_str().ok_or("str")?;
        let (p, q) = s.split_once('/').ok_or("p/q")?;
        Ok(symbolica::domains::rational::Rational::from((p.parse::<symbolica::domains::integer::Integer>().map_err(|_| "p")?, q.parse::<symbolica::domains::integer::Integer>().map_err(|_| "q")?)))
    };
    let co = pt["coordinates"].as_array().ok_or("coords")?;
    let x: Vec<_> = co.iter().map(|c| r(&c["binary64_nearby2_exact"])).collect::<Result<_, _>>()?;
    let h = r(&pt["h_exact"])?;
    let ev = Event { line: String::new(), line_sha256: "nearby2-calibration".into(), native: [h.clone(), x[0].clone(), x[1].clone(), x[2].clone(), x[3].clone(), x[4].clone()],
        mt: event::rq(1733, 10), orientation: 1 };
    let chart = BankPoint { higgs_mass_squared: h, coordinates: [x[0].clone(), x[1].clone(), x[2].clone(), x[3].clone(), x[4].clone()] };
    let real = event::realize(&ev)?;
    // mH from h with mt = 173.3: use the realization's own mH = mt sqrt(h) in binary64
    let mh = real.mt64 * ev.native[0].to_f64().sqrt();
    let point = PhaseSpacePoint::new(real.mom64, real.mt64, mh).map_err(|e| format!("{e:?}"))?;
    with_setup(|s| {
        // transport through the bank's +1 (not capped at the amplitude order) and check per column
        let tr = masters::transport(&s.boundary, &chart, lower::WANT_LAST)?;
        let w = s.process.project_at(&point, 0)?;
        let need = w.required_master_orders();
        let missing = masters::missing_cells(&need, &tr.series);
        if !missing.is_empty() {
            return Ok(json!({"status": "skipped: demanded master cells absent", "missing_cells": missing, "need_for_last_0": need, "depth": tr.depth, "transport": tr.meta}));
        }
        // the committed nearby2 table is the signed 2<B|M1> at mu = 1 GeV (git f2128c54
        // benchmarks/qqbar-native-amf-8192/README.md:7,115,130); an earlier version compared <B|M1> at mu = mt.
        let mu2 = 1.0;
        let full = w.assemble_supplied(&chart, &w.master_order().to_vec(), &tr.series, "calibration transport", mu2)?;
        let mut mine = [[cx(0., 0.); 3]; 2];
        for hv in &full.helicities {
            for k in 0..3 {
                mine[0][k] += cx(2. * hv.bare_interference[k].re, 2. * hv.bare_interference[k].im);
                mine[1][k] += cx(2. * hv.renormalized_interference[k].re, 2. * hv.renormalized_interference[k].im);
            }
        }
        let mut refv = [[cx(0., 0.); 3]; 2];
        for line in NEARBY2_OBS.lines().skip(1) {
            let c: Vec<&str> = line.split(',').collect();
            let sch = if c[1] == "bare" { 0 } else { 1 };
            let k = (c[2].parse::<i32>().map_err(|_| "order")? + 2) as usize;
            refv[sch][k] += cx(c[4].parse::<f64>().map_err(|_| "re")?, c[5].parse::<f64>().map_err(|_| "im")?);
        }
        let born_ref: f64 = NEARBY2_BORN.lines().skip(1).map(|l| l.split(',').nth(1).and_then(|x| x.parse::<f64>().ok()).unwrap_or(f64::NAN)).sum();
        let born = pp_tth::amplitude::QqBorn::from_point(&point)?;
        let mut cmp = serde_json::Map::new();
        for (sch, name) in [(0, "bare"), (1, "renormalized")] {
            cmp.insert(name.into(), json!((0..3).map(|k| json!({"eps": k as i32 - 2, "mine": [mine[sch][k].re.0, mine[sch][k].im.0], "committed": [refv[sch][k].re.0, refv[sch][k].im.0],
                "abs_diff_over_born": absc(&(mine[sch][k] - refv[sch][k])).0 / born_ref})).collect::<Vec<_>>()));
        }
        Ok(json!({"chart": "committed nearby2 (binary64 exact), h of the bank anchor, mt = 1733/10, mH = mt sqrt(h)", "transport_depth": tr.depth, "need_for_last_0": need,
            "conventions": "mine = 2 sum_h <B|M1> (signed), mu^2 = 1 GeV^2, as the committed table; Born compared as 2 x spin_colour_sum",
            "born_spin_colour_sum_mine": born.spin_colour_sum, "born_committed_sum": born_ref, "born_rel_of_2x_mine": (2. * born.spin_colour_sum - born_ref).abs() / born_ref,
            "interference_sum_over_helicities": Value::Object(cmp), "transport": tr.meta}))
    })
}
