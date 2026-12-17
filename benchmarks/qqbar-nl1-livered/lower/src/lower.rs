//! Per-event lower-order assembly at mu = mt (exp chart). Assembly (per-scale block) with:
//! exact-line input and in-process realization; committed-bank boundary; availability of every output order
//! decided by a two-fill dependency test on unsupported inputs (never zero-filled); heavy relative error floor;
//! realization-offset component; strict decimal-string output.
use crate::{
    colour,
    event::{self, Event, Realized},
    masters::{self, Boundary, Transported},
    support::*,
};
use pp_tth::{
    amplitude::{C64, ClosedTopScalars, QqBorn, QqHeavyQuarkProjection},
    families::{Channel, ScalarSector},
    kinematics::PhaseSpacePoint,
    master_bank::BankPoint,
    renormalization::{
        TopCoupling,
        two_loop::{BornProjections, Laurent, Monomial, MonomialAddition, NATIVE_LOOP, SCHEME, TwoLoopUvScheme, UvProjection, massless_one_loop_factors},
    },
    transport::ClosedTopPoint,
    virtual_amplitude::{FullVirtual, VirtualProcess},
};
use serde_json::{Value, json};
use std::{cell::OnceCell, collections::BTreeMap};
use symbolica::domains::{float::Real, rational::Rational};
use symbolica::prelude::RealLike;
use symbolica_amflow::{FlowOptions, LaurentExpansion, RunContext};

pub const SCHEMA: &str = "qqlive-lower/1";
pub const HEAVY_DIGITS: u32 = 12;
pub const WANT_LAST: i32 = 1;

/// Per-run options: heavy closed-top route only. The A^+1 master demand of every event is always generated
/// in-process by the elementary supply (crate::elementary) for the exact evaluated line; there is no option to
/// read externally computed master cells.
#[derive(Clone, Default)]
pub struct Options {
    pub heavy_direct: bool,
}

pub struct Setup {
    pub process: VirtualProcess,
    pub boundary: Boundary,
    pub colour: colour::ColourOps,
}

thread_local! {
    static SETUP: OnceCell<Result<Setup, String>> = const { OnceCell::new() };
}

pub fn with_setup<T>(g: impl FnOnce(&Setup) -> Result<T, String>) -> Result<T, String> {
    SETUP.with(|cell| {
        let s = cell.get_or_init(|| {
            Ok(Setup { process: VirtualProcess::new(Channel::Qqbar)?, boundary: Boundary::load()?, colour: colour::qqbar() })
        });
        match s {
            Ok(s) => g(s),
            Err(e) => Err(format!("setup failed: {e}")),
        }
    })
}

fn c64(z: &C) -> C64 {
    C64::new(z.re.0, z.im.0)
}
fn cc(z: C64) -> C {
    cx(z.re, z.im)
}
fn ser_from_lib(l: &Laurent, to: i32) -> Ser {
    let lo = l.lowest.min(to);
    Ser { lo, c: (lo..=to).map(|p| l.at(p).map(cc).unwrap_or(nan())).collect() }
}
fn ser_to_lib(s: &Ser) -> Laurent {
    Laurent::new(s.lo, s.c.iter().map(c64).collect())
}

/// Everything expensive or event-geometric, computed once per event.
pub struct Base {
    pub real: Realized,
    pub point: PhaseSpacePoint,
    pub chart: BankPoint,
    pub born: QqBorn,
    pub bb: C,
    pub bdb: C,
    pub last_avail: i32,
    pub need_want: Vec<Option<i32>>,
    pub missing_want: Vec<(usize, i32)>,
    pub order: Vec<ScalarSector>,
    pub tr: Transported,
    pub series: Vec<LaurentExpansion>,
    pub graft_meta: Value,
    pub heavy_route: String,
    pub heavy_digits: u32,
    pub heavy_meta: Value,
    pub full: FullVirtual,
    pub hsc: ClosedTopScalars,
    pub heavy_amf_s: f64,
    pub mu2: f64,
    pub mt: f64,
    pub p: Ser,
    pub light_ren_m1_residual: f64,
    pub heavy: pp_tth::amplitude::QqHeavyQuarkLoop,
}

pub fn heavy_point(x: &BankPoint) -> ClosedTopPoint {
    let four = Rational::from(4);
    let sum_t = &(&(&x.coordinates[1] + &x.coordinates[2]) + &x.coordinates[3]) + &x.coordinates[4];
    let u = &(&(&x.higgs_mass_squared - &x.coordinates[0]) + &four) - &sum_t;
    ClosedTopPoint { s: x.coordinates[0].clone(), u, h: x.higgs_mass_squared.clone() }
}

pub fn heavy_masters(x: &BankPoint) -> Result<(ClosedTopScalars, f64), String> {
    let hopt = FlowOptions { digits: HEAVY_DIGITS, guard_digits: 4, workers: 1, ..Default::default() };
    let t = std::time::Instant::now();
    let hm = heavy_point(x).direct_amf(WANT_LAST, &hopt, &RunContext::default()).map_err(|e| format!("closed-top AMF: {e}"))?;
    let s = t.elapsed().as_secs_f64();
    Ok((ClosedTopScalars::from_direct(&hm, WANT_LAST)?, s))
}

/// Key-matched gather: the five unit-power all-top masters of the transported bank, matched at runtime by key
/// (masses and interval vectors), as [A0, Bs, Bu, Bh, C(s,h,u)] rows -2..=WANT_LAST with transported errors.
pub fn gather_heavy(columns: &[ScalarSector], series: &[LaurentExpansion], x: &BankPoint, digits: u32) -> Result<(ClosedTopScalars, Value), String> {
    let want: [Value; 5] = [
        json!({"intervals": [], "masses": ["top"]}),
        json!({"intervals": [[0, 0, 1, 0, 0, 0, 0]], "masses": ["top", "top"]}),
        json!({"intervals": [[4, 1, -1, -1, -1, -1, -1]], "masses": ["top", "top"]}),
        json!({"intervals": [[0, 1, 0, 0, 0, 0, 0]], "masses": ["top", "top"]}),
        json!({"intervals": [[0, 0, 1, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0, 0], [4, 1, -1, -1, -1, -1, -1]], "masses": ["top", "top", "top"]}),
    ];
    let keys: Vec<Value> = columns.iter().map(|c| serde_json::to_value(c).map_err(|e| e.to_string())).collect::<Result<_, _>>()?;
    let mut idx = [0usize; 5];
    for (i, w) in want.iter().enumerate() {
        let hits: Vec<usize> = (0..keys.len()).filter(|&j| &keys[j] == w).collect();
        if hits.len() != 1 {
            return Err(format!("heavy gather: key {w} matched {} columns (need exactly one)", hits.len()));
        }
        idx[i] = hits[0];
    }
    let mut coefficients = vec![];
    let mut absolute_errors = vec![];
    for k in -2..=WANT_LAST {
        let mut row = [C64::default(); 5];
        let mut er = [0f64; 5];
        for i in 0..5 {
            let e = &series[idx[i]];
            let c = e.coefficients.get(&k).ok_or(format!("heavy gather: column {} lacks eps^{k}", idx[i]))?;
            let ee = e.comparison_errors.get(&k).ok_or(format!("heavy gather: column {} lacks error eps^{k}", idx[i]))?;
            row[i] = C64::new(c.re.to_f64(), c.im.to_f64());
            er[i] = ee.to_f64();
            if !(row[i].re.is_finite() && row[i].im.is_finite() && er[i].is_finite()) {
                return Err("heavy gather: nonfinite transported cell".into());
            }
        }
        coefficients.push(row);
        absolute_errors.push(er);
    }
    let hp = heavy_point(x);
    let meta = json!({"route": "Key-matched gather from transported bank (shares bank/transport errors; not independent)", "columns_A0_Bs_Bu_Bh_C": idx,
        "orders": [-2, WANT_LAST], "relative_floor_digits": digits});
    Ok((ClosedTopScalars { invariants: [hp.s.to_f64(), hp.u.to_f64(), hp.h.to_f64()], coefficients, absolute_errors }, meta))
}

pub fn chart_strings(ev: &Event) -> Vec<String> {
    ev.native.iter().map(|r| format!("{}/{}", r.numerator(), r.denominator())).collect()
}

pub struct Projected {
    pub born: QqBorn,
    pub last: i32,
    pub need_want: Vec<Option<i32>>,
    pub missing_want: Vec<(usize, i32)>,
    pub order: Vec<ScalarSector>,
    pub full: FullVirtual,
    pub heavy: pp_tth::amplitude::QqHeavyQuarkLoop,
    pub series: Vec<LaurentExpansion>,
    pub graft_meta: Value,
    pub supply_timing: Value,
}

/// In-process elementary request: (exact line, event hash, orientation, exact chart strings).
pub type ElementaryRequest<'a> = (&'a str, &'a str, i32, &'a [String]);

/// Projections that depend on the realized momenta (used for the event and for the parity control).
/// With `elementary` (event evaluation) the demanded cells are supplied in-process and the full order `want` is
/// REQUIRED: any cell still missing refuses the evaluation. Without it (parity control on an already supplied
/// series) the same series is projected unchanged.
pub fn project(s: &Setup, point: &PhaseSpacePoint, chart: &BankPoint, series: &[LaurentExpansion], hsc: &ClosedTopScalars, mu2: f64, want: i32,
    elementary: Option<ElementaryRequest>) -> Result<Projected, String> {
    let strict = elementary.is_some();
    let born = QqBorn::from_point(point)?;
    let mut last = want;
    let mut need_want = vec![];
    let mut missing_want = vec![];
    let mut used: Vec<LaurentExpansion> = series.to_vec();
    let mut graft_meta = Value::Null;
    let mut supply_timing = Value::Null;
    loop {
        let w = s.process.project_at(point, last)?;
        let order = w.master_order().to_vec();
        if order != s.boundary.columns {
            return Err("native projection master order differs from the bound bank basis".into());
        }
        let need = w.required_master_orders();
        if last == want {
            need_want = need.clone();
            missing_want = masters::missing_cells(&need, series);
            if let Some((line, evh, orientation, cs)) = elementary {
                if !missing_want.is_empty() {
                    let (g, emeta, timing) = crate::elementary::supply(line, evh, orientation, cs, &missing_want, &s.boundary, series)?;
                    let keys = s.boundary.meta["ordered_keys_sha256"].as_str().ok_or("keys hash")?;
                    let (aug, mut meta) = crate::graft::apply(&g, evh, keys, cs, &need, series)?;
                    meta["elementary"] = emeta;
                    used = aug;
                    graft_meta = meta;
                    supply_timing = timing;
                }
            }
        }
        // per-column presence of every demanded coefficient AND error (replaces the global depth gate)
        if masters::missing_cells(&need, &used).is_empty() {
            let full = w.assemble_supplied(chart, &order, &used, "fresh native transport from the committed bank anchor (this event)", mu2)?;
            let hproj = QqHeavyQuarkProjection::prepare(born.closed_top_invariants)?;
            let heavy = hproj.evaluate(&born, hsc, mu2, TopCoupling::Decoupled)?;
            return Ok(Projected { born, last, need_want, missing_want, order, full, heavy, series: used, graft_meta, supply_timing });
        }
        if strict {
            return Err(format!("refused: master cells {:?} still missing at eps^{last} after the in-process supply; no lower order or null output is substituted", masters::missing_cells(&need, &used)));
        }
        last -= 1;
        if last < -2 {
            return Err("transported depth supports no projection order".into());
        }
    }
}

pub fn compute_base(ev: &Event, clk: &mut Clock, opt: &Options) -> Result<Base, String> {
    if ev.line.is_empty() || event::sha256_hex(ev.line.as_bytes()) != ev.line_sha256 {
        return Err("refused: the evaluated event carries no exact line matching its hash".into());
    }
    with_setup(|s| {
        clk.mark("setup_once_or_reuse");
        let real = event::realize(ev)?;
        let point = PhaseSpacePoint::new(real.mom64, real.mt64, real.mh64).map_err(|e| format!("kinematics refused: {e:?}"))?;
        let chart = event::chart(ev);
        clk.mark("realize_and_validate_event");
        let tr = masters::transport(&s.boundary, &chart, WANT_LAST)?;
        clk.mark("gauge_masters_mass_ray_transport");
        let (hsc, heavy_amf_s, heavy_route, heavy_digits, heavy_meta) = if opt.heavy_direct {
            let (h, t) = heavy_masters(&chart)?;
            clk.mark("heavy_closed_top_masters_direct_amf");
            (h, t, "direct RustFlow AMF at exact (s,u,h), 12 digits".to_string(), HEAVY_DIGITS, json!({"route": "direct AMF", "seconds": t}))
        } else {
            let (h, m) = gather_heavy(&s.boundary.columns, &tr.series, &chart, tr.verified_digits)?;
            clk.mark("heavy_closed_top_masters_gather");
            (h, 0., "Key-matched gather of the five all-top masters from the transported bank".to_string(), tr.verified_digits, m)
        };
        let mt = real.mt64;
        let mu2 = mt * mt;
        let cs = chart_strings(ev);
        let e = Some((ev.line.as_str(), ev.line_sha256.as_str(), ev.orientation, cs.as_slice()));
        let pj = project(s, &point, &chart, &tr.series, &hsc, mu2, WANT_LAST, e)?;
        clk.mark("born_grouped_projection_and_heavy_projection");
        let Projected { born, last: last_avail, need_want, missing_want, order, full, heavy, series, graft_meta, supply_timing } = pj;
        if !supply_timing.is_null() {
            clk.stages.push(supply_timing);
        }
        let bp = BornProjections::qqbar(&born);
        let bb = cc(bp.hv_bb.at(0).ok_or("bb")?);
        let bdb = cc(bp.hv_b_db.at(0).ok_or("bdb")?);
        let (pl, _) = massless_one_loop_factors(born.s_hat, mu2)?;
        let p = ser_from_lib(&pl, 3);
        let light_ren_m1_residual = (p.at(-1) + cx(2. / 3., 0.)).re.0.abs().max((p.at(-1)).im.0.abs());
        Ok(Base { real, point, chart, born, bb, bdb, last_avail, need_want, missing_want, order, tr, series, graft_meta, heavy_route, heavy_digits, heavy_meta,
            full, hsc, heavy_amf_s, mu2, mt, p, light_ren_m1_residual, heavy })
    })
}

/// Cheap assembly inputs for one fill value of unsupported (missing) A/G orders.
#[derive(Clone)]
pub struct Inputs {
    pub bb: C,
    pub bdb: C,
    pub g: Ser,
    pub h: Ser,
    pub p: Ser,
    pub rows: Vec<Row>,
    pub gerr: Vec<f64>,
    pub herr: Vec<f64>,
    pub mu2: f64,
    pub mt: f64,
}

/// Light rows: L = P B loop (bare), L_ren adds the 2/3 counterterm at eps^-1; the renormalized eps^-1 entry is
/// the exact structural zero when |P_-1 + 2/3| <= 4 ulp (checked residual is reported).
pub fn light_rows_into(rows: &mut [Row], p: &Ser, structural_zero: bool) {
    let lp = loop_factor();
    for r in rows.iter_mut() {
        let b = r.m0[0];
        r.l = [vec![], vec![]];
        r.el = [vec![], vec![]];
        for k in 0..5 {
            let pk = p.at(k as i32 - 2);
            let lb = b * pk * C::new(lp, f(0.));
            let ren = if k == 1 && structural_zero { cx(0., 0.) } else if k == 1 { b * (pk + cx(2. / 3., 0.)) * C::new(lp, f(0.)) } else { lb };
            r.l[0].push([lb, cx(0., 0.)]);
            r.l[1].push([ren, cx(0., 0.)]);
            r.el[0].push([f(ULP16) * absc(&lb), f(0.)]);
            r.el[1].push([f(ULP16) * absc(&ren), f(0.)]);
        }
    }
}

pub fn inputs(b: &Base, fill: C) -> Result<Inputs, String> {
    let full = &b.full;
    let born = &b.born;
    let heavy = &b.heavy;
    let n_all = (WANT_LAST + 3) as usize;
    let mut rows = vec![];
    let mut gproj = vec![cx(0., 0.); n_all];
    let mut hproj = vec![cx(0., 0.); n_all];
    let mut gerr = vec![0f64; n_all];
    let mut herr = vec![0f64; n_all];
    let structural = b.light_ren_m1_residual <= 4. * f64::EPSILON;
    for (hi, h) in full.helicities.iter().enumerate() {
        let bh = &born.helicities[hi];
        let hv = &heavy.helicities[hi];
        if bh.helicities != h.helicities || hv.helicities != h.helicities {
            return Err("helicity order mismatch between Born, native and heavy".into());
        }
        let bamp = cc(bh.amplitude);
        let m0 = [bamp, cx(0., 0.)];
        let mut row = Row { hel: h.helicities, m0, a: [vec![], vec![]], l: [vec![], vec![]], ea: [vec![], vec![]], el: [vec![], vec![]] };
        light_rows_into(std::slice::from_mut(&mut row), &b.p, structural);
        let nk = h.bare_amplitudes.len();
        for k in 0..n_all {
            for s2 in 0..2 {
                if k < nk {
                    let mv = if s2 == 0 { &h.bare_amplitudes } else { &h.renormalized_amplitudes };
                    let a = [cx(mv[k][0].re, mv[k][0].im) - row.l[s2][k][0] * cx(NL, 0.), cx(mv[k][1].re, mv[k][1].im) - row.l[s2][k][1] * cx(NL, 0.)];
                    let e = [0, 1].map(|c| {
                        f(h.colour_master_abs_error[k][c] + h.colour_projection_roundoff_estimate[k][c] + h.colour_numerator_roundoff_sensitivity[k][c])
                            + f(NL) * row.el[s2][k][c]
                    });
                    row.a[s2].push(a);
                    row.ea[s2].push(e);
                } else {
                    row.a[s2].push([fill, fill]);
                    row.ea[s2].push([f(0.), f(0.)]);
                }
            }
            let hb = cc(hv.bare_amplitude[k]);
            let gk = [row.a[0][k][0] - hb, row.a[0][k][1]];
            gproj[k] += herm(&m0, &gk) * cx(2., 0.);
            let hk = herm(&m0, &[hb, cx(0., 0.)]) * cx(2., 0.);
            hproj[k] += hk;
            let hfloor = 2. * absc(&hk).0 * 10f64.powi(-(b.heavy_digits as i32)) + ULP16 * absc(&hk).0;
            let hme = (f(4.) * absc(&bamp) * f(hv.master_amplitude_abs_error[k])).0 + hfloor;
            herr[k] += hme;
            if k < nk {
                gerr[k] += (f(2.) * eabs(&row.ea[0][k], &m0)).0 + hme;
            }
        }
        rows.push(row);
    }
    Ok(Inputs { bb: b.bb, bdb: b.bdb, g: Ser { lo: -2, c: gproj }, h: Ser { lo: -2, c: hproj }, p: b.p.clone(), rows, gerr, herr, mu2: b.mu2, mt: b.mt })
}

fn light_proj(i: &Inputs) -> (Ser, Ser) {
    let lp = loop_factor();
    let p = Ser { lo: -2, c: (-2..=2).map(|k| i.p.at(k)).collect() };
    (p.scale(rs(&i.bb, lp)), p.scale(rs(&i.bdb, lp)))
}

fn uv_projection(i: &Inputs, flavour_swap: bool) -> UvProjection {
    let (l, dl) = light_proj(i);
    let mut u = UvProjection::default();
    u.born = Some(Laurent { last: 1 << 20, ..Laurent::new(0, vec![c64(&i.bb)]) });
    u.born_mass = Some(Laurent { last: 1 << 20, ..Laurent::new(0, vec![c64(&i.bdb)]) });
    u.born_second_mass = None;
    let (l, h) = if flavour_swap { (ser_to_lib(&i.h), ser_to_lib(&l)) } else { (ser_to_lib(&l), ser_to_lib(&i.h)) };
    u.one_loop = [Some(ser_to_lib(&i.g)), Some(l), Some(h)];
    u.one_loop_mass = [None, Some(ser_to_lib(&dl)), None];
    u
}

fn addition(i: &Inputs, scheme: &TwoLoopUvScheme, flavour_swap: bool) -> Result<(MonomialAddition, MonomialAddition), String> {
    let all = scheme.addition(&uv_projection(i, flavour_swap), NATIVE_LOOP);
    let pick = |m: Monomial| all.iter().find(|a| a.monomial == m).cloned().ok_or("UV monomial missing".to_string());
    Ok((pick(Monomial::Light)?, pick(Monomial::LightHeavy)?))
}

/// Own BN light poles (eps^-4..-1) and finite IR subtraction (eps^0) of 2<B|M2_ren>|_{n_l}.
pub fn bn_light(i: &Inputs, colour: &colour::ColourOps, mom: &[[f64; 4]; 5]) -> Ser {
    let lp = loop_factor();
    let (g0, g0p) = gamma0(colour, mom, i.mt, i.mu2);
    let diag = f(-10.) * f(CF);
    let cusp1l = f(-80. * TF / 9.);
    let k = cusp1l / f(4.);
    let pi = f(1.).pi();
    let gq1 = f(CF * TF) * (f(130. / 27.) + f(2.) * pi * pi / f(3.));
    let gqq1 = f(40. / 9.) * f(CF * TF);
    let ndiag1 = f(2.) * gq1 + f(2.) * gqq1;
    let b0 = f(B0L);
    let g1p = -cusp1l * f(2.) * f(CF);
    let mut g1 = [[cx(0., 0.); 2]; 2];
    for a in 0..2 {
        for b in 0..2 {
            let cusp = if a == b { g0[a][b] - C::new(diag, f(0.)) } else { g0[a][b] };
            g1[a][b] = cusp * C::new(k, f(0.)) + if a == b { C::new(ndiag1, f(0.)) } else { cx(0., 0.) };
        }
    }
    let mv = |m: &[[C; 2]; 2], v: &V2| [m[0][0] * v[0] + m[0][1] * v[1], m[1][0] * v[0] + m[1][1] * v[1]];
    let mut out = vec![cx(0., 0.); 5];
    for r in &i.rows {
        let m0 = r.m0;
        let lr = &r.l[1];
        let lr_at = |p: i32| -> V2 { if (-2..=2).contains(&p) { lr[(p + 2) as usize] } else { [nan(); 2] } };
        let z1m2 = |v: &V2| -> V2 { [v[0] * C::new(lp * g0p / f(4.), f(0.)), v[1] * C::new(lp * g0p / f(4.), f(0.))] };
        let z1m1 = |v: &V2| -> V2 {
            let w = mv(&g0, v);
            [w[0] * C::new(lp / f(2.), f(0.)), w[1] * C::new(lp / f(2.), f(0.))]
        };
        let two = cx(2., 0.);
        for p in -4..=0 {
            let mut v = cx(0., 0.);
            if (-2..=2).contains(&(p + 2)) {
                v += herm(&m0, &z1m2(&lr_at(p + 2))) * two;
            }
            if (-2..=2).contains(&(p + 1)) {
                v += herm(&m0, &z1m1(&lr_at(p + 1))) * two;
            }
            let l2 = lp * lp;
            match p {
                -3 => v += herm(&m0, &m0) * two * C::new(l2 * f(-3.) * b0 * g0p / f(16.), f(0.)),
                -2 => {
                    let w = mv(&g0, &m0);
                    let t = [m0[0] * C::new(g1p, f(0.)) - w[0] * C::new(f(4.) * b0, f(0.)), m0[1] * C::new(g1p, f(0.)) - w[1] * C::new(f(4.) * b0, f(0.))];
                    v += herm(&m0, &t) * two * C::new(l2 / f(16.), f(0.));
                }
                -1 => {
                    let w = mv(&g1, &m0);
                    v += herm(&m0, &w) * two * C::new(l2 / f(4.), f(0.));
                }
                _ => {}
            }
            out[(p + 4) as usize] += v;
        }
    }
    Ser { lo: -4, c: out }
}

#[derive(Clone)]
pub struct Outcome {
    pub uv_l: Ser,
    pub uv_lh: Ser,
    pub bn: Ser,
    pub t_l: Ser,
    pub t_lh: Ser,
    pub t: Ser,
}

pub fn outcome(i: &Inputs, scheme: &TwoLoopUvScheme, colour: &colour::ColourOps, mom: &[[f64; 4]; 5], swap: bool) -> Result<Outcome, String> {
    let (uv_l, uv_lh) = addition(i, scheme, swap)?;
    let bn = bn_light(i, colour, mom);
    let tot = |a: &MonomialAddition| a.total.as_ref().map(|l| ser_from_lib(l, 0)).unwrap_or(Ser { lo: -4, c: vec![nan(); 5] });
    let ul = tot(&uv_l);
    let ulh = tot(&uv_lh);
    let t_l = Ser { lo: -4, c: (-4..=0).map(|p| bn.at(p) - ul.at(p)).collect() };
    let t_lh = Ser { lo: -4, c: (-4..=0).map(|p| -ulh.at(p)).collect() };
    let t = Ser { lo: -4, c: (-4..=0).map(|p| t_l.at(p) + t_lh.at(p)).collect() };
    Ok(Outcome { uv_l: Ser { lo: -4, c: (-4..=0).map(|p| ul.at(p)).collect() }, uv_lh: Ser { lo: -4, c: (-4..=0).map(|p| ulh.at(p)).collect() }, bn, t_l, t_lh, t })
}

/// Linear worst-case bound over modelled sources (exact linear responses) plus floors.
pub fn error_bounds(i: &Inputs, scheme: &TwoLoopUvScheme, colour: &colour::ColourOps, mom: &[[f64; 4]; 5], base: &Outcome, avail_g: usize)
    -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String> {
    let mut b = [vec![0f64; 5], vec![0f64; 5], vec![0f64; 5], vec![0f64; 5], vec![0f64; 5]]; // t_l, t_lh, uv_l, uv_lh, bn
    let mut add = |o: &Outcome, scale: f64, b: &mut [Vec<f64>; 5]| {
        for p in -4..=0 {
            let k = (p + 4) as usize;
            for (slot, (x, y)) in [(&o.t_l, &base.t_l), (&o.t_lh, &base.t_lh), (&o.uv_l, &base.uv_l), (&o.uv_lh, &base.uv_lh), (&o.bn, &base.bn)].iter().enumerate() {
                let d = absc(&(x.at(p) - y.at(p))).0 * scale;
                if d.is_finite() {
                    b[slot][k] += d;
                }
            }
        }
    };
    for (which, errs) in [("gauge", &i.gerr), ("heavy", &i.herr)] {
        for (k, e) in errs.iter().enumerate() {
            if which == "gauge" && k >= avail_g {
                continue;
            }
            let mut j = i.clone();
            let s = if which == "gauge" { &mut j.g } else { &mut j.h };
            s.c[k] += cx(1., 0.);
            let o = outcome(&j, scheme, colour, mom, false)?;
            add(&o, *e, &mut b);
            let mut j = i.clone();
            let s = if which == "gauge" { &mut j.g } else { &mut j.h };
            s.c[k] += cx(0., 1.);
            let o = outcome(&j, scheme, colour, mom, false)?;
            add(&o, *e, &mut b);
        }
    }
    for k in 0..i.p.c.len() {
        let mut j = i.clone();
        let mag = absc(&j.p.c[k]).0 * ULP16;
        j.p.c[k] += cx(1., 0.);
        let pnew = j.p.clone();
        light_rows_into(&mut j.rows, &pnew, true);
        let o = outcome(&j, scheme, colour, mom, false)?;
        add(&o, mag, &mut b);
    }
    for which in ["bb", "bdb"] {
        let mut j = i.clone();
        let mag = if which == "bb" { absc(&i.bb).0 } else { absc(&i.bdb).0 } * ULP16;
        if which == "bb" {
            j.bb += cx(1., 0.);
        } else {
            j.bdb += cx(1., 0.);
        }
        let o = outcome(&j, scheme, colour, mom, false)?;
        add(&o, mag, &mut b);
    }
    for p in 0..5 {
        let r = absc(&base.bn.at(p as i32 - 4)).0 * ULP16;
        if r.is_finite() {
            b[0][p] += r;
            b[4][p] += r;
        }
    }
    let [a, bb, c, d, e] = b;
    Ok((a, bb, c, d, e))
}

/// Output values for one fill.
pub struct Assembled {
    pub o: Outcome,
    pub sq: [BTreeMap<i32, (F, F)>; 2],
    pub cross: (F, F),
    pub g: Ser,
    pub inputs: Inputs,
}

pub fn assemble(b: &Base, fill: C, colour: &colour::ColourOps) -> Result<Assembled, String> {
    let inp = inputs(b, fill)?;
    let scheme = TwoLoopUvScheme::new(Channel::Qqbar, b.mt, b.mu2)?;
    let o = outcome(&inp, &scheme, colour, b.point.momenta(), false)?;
    let sq = [laurent_square(&inp.rows, 0), laurent_square(&inp.rows, 1)];
    let cross = hard_cross(&inp.rows);
    Ok(Assembled { o, sq, cross, g: inp.g.clone(), inputs: inp })
}

pub struct Computed {
    pub base: Base,
    pub a0: Assembled,
    pub a1: Assembled,
    pub err: (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>),
    pub realization_rel: f64,
    pub provenance: Value,
}

pub fn compute(ev: &Event, clk: &mut Clock, opt: &Options) -> Result<Computed, String> {
    let base = compute_base(ev, clk, opt)?;
    let (a0, a1, err) = with_setup(|s| {
        let a0 = assemble(&base, cx(0., 0.), &s.colour)?;
        let a1 = assemble(&base, cx(1.0e3, -7.0e2), &s.colour)?;
        let scheme = TwoLoopUvScheme::new(Channel::Qqbar, base.mt, base.mu2)?;
        let avail_g = (base.last_avail + 3) as usize;
        let err = error_bounds(&a0.inputs, &scheme, &s.colour, base.point.momenta(), &a0.o, avail_g)?;
        Ok((a0, a1, err))
    })?;
    clk.mark("uv_bn_square_cross_and_error_responses");
    let realization_rel = base.real.chart_offsets.iter().fold(0f64, |m, x| m.max(x.abs()));
    let provenance = crate::provenance::event(&base)?;
    Ok(Computed { base, a0, a1, err, realization_rel, provenance })
}

fn same(a: &C, b: &C) -> bool {
    a.re.0.to_bits() == b.re.0.to_bits() && a.im.0.to_bits() == b.im.0.to_bits()
}
/// Value if independent of the unsupported-order fill, else NaN.
fn pick(a: &C, b: &C) -> C {
    if same(a, b) && avail(a) { *a } else { nan() }
}

/// Error tuple: modelled bound + realization component (64 x max chart offset x |value|) on both parts.
fn err_pair(v: &C, modelled: f64, rel: f64) -> Option<(f64, f64)> {
    if !avail(v) || !modelled.is_finite() {
        return None;
    }
    let real = 64. * rel * absc(v).0;
    let e = modelled + real + ULP16 * absc(v).0;
    Some((e, e))
}

pub fn render(ev: &Event, c: &Computed) -> Result<String, String> {
    let b = &c.base;
    let (a0, a1) = (&c.a0, &c.a1);
    let rel = c.realization_rel;
    let mut issues: Vec<String> = vec![];
    let ser5 = |x: &Ser, y: &Ser, e: &[f64]| -> (Vec<Value>, usize) {
        let mut miss = 0;
        let v = (-4..=0)
            .map(|p| {
                let z = pick(&x.at(p), &y.at(p));
                if !avail(&z) {
                    miss += 1;
                }
                tuple(&z, err_pair(&z, e[(p + 4) as usize], rel))
            })
            .collect();
        (v, miss)
    };
    let (t_tot, m_t) = ser5(&a0.o.t, &a1.o.t, &c.err.0.iter().zip(&c.err.1).map(|(x, y)| x + y).collect::<Vec<_>>());
    let (t_l, _) = ser5(&a0.o.t_l, &a1.o.t_l, &c.err.0);
    let (t_lh, _) = ser5(&a0.o.t_lh, &a1.o.t_lh, &c.err.1);
    let (uv_l, m_uv) = ser5(&a0.o.uv_l, &a1.o.uv_l, &c.err.2);
    let (uv_lh, _) = ser5(&a0.o.uv_lh, &a1.o.uv_lh, &c.err.3);
    let (bn, m_bn) = ser5(&a0.o.bn, &a1.o.bn, &c.err.4);
    let sqv = |s: usize| -> (Vec<Value>, usize) {
        let mut miss = 0;
        let v = (-4..=0)
            .map(|k| {
                let (v0, e0) = a0.sq[s][&k];
                let (v1, _) = a1.sq[s][&k];
                if v0.0.to_bits() == v1.0.to_bits() && v0.0.is_finite() && e0.0.is_finite() {
                    let e = e0.0 + 64. * rel * v0.0.abs() + ULP16 * v0.0.abs();
                    json!([dec(v0.0), dec(e)])
                } else {
                    miss += 1;
                    json!([null, null])
                }
            })
            .collect();
        (v, miss)
    };
    let (sq_bare, m_sqb) = sqv(0);
    let (sq_ren, m_sqr) = sqv(1);
    let cross = if a0.cross.0 .0.to_bits() == a1.cross.0 .0.to_bits() && a0.cross.0 .0.is_finite() {
        let e = a0.cross.1 .0 + 64. * rel * a0.cross.0 .0.abs() + ULP16 * a0.cross.0 .0.abs();
        json!([dec(a0.cross.0 .0), dec(e)])
    } else {
        return Err("refused: hard cross unavailable (depends on an unsupported A order)".into());
    };
    let gvals: Vec<Value> = (-2..=WANT_LAST)
        .map(|p| {
            let z = pick(&a0.g.at(p), &a1.g.at(p));
            let k = (p + 2) as usize;
            tuple(&z, err_pair(&z, a0.inputs.gerr[k], rel))
        })
        .collect();
    let hvals: Vec<Value> = (-2..=WANT_LAST)
        .map(|p| {
            let z = a0.inputs.h.at(p);
            tuple(&z, err_pair(&z, a0.inputs.herr[(p + 2) as usize], rel))
        })
        .collect();
    if b.last_avail < WANT_LAST {
        issues.push(format!(
            "one-loop gauge projection A available through eps^{} only (committed bank boundary reaches eps^{}, epsilon shear {}); orders needing A^{} and above are null",
            b.last_avail, masters::BANK_LAST, b.tr.shear_max, b.last_avail + 1
        ));
    }
    if !b.missing_want.is_empty() {
        if b.graft_meta.is_null() {
            return Err(format!("refused: A^{WANT_LAST} demand {:?} has no in-process supply record", b.missing_want));
        }
        issues.push(format!("A^{WANT_LAST} demand: the bank transport leaves master cells (index, order) {:?} (epsilon shear); they are generated in-process for this exact event by the elementary supply (tadpole/two-point columns only) and checked (exact demand, -1..+1 overlap with the transport, key binding, per-column validation); all other cells are transported", b.missing_want));
        let mut m = b.graft_meta.clone();
        if let Some(e) = m.get_mut("elementary").and_then(|e| e.as_object_mut()) {
            e.remove("per_key");
            e.remove("binding");
        }
        issues.push(format!("in-process elementary supply record: {m}"));
    }
    issues.push(format!("heavy closed-top masters: {}", b.heavy_route));
    issues.push("status is never 'validated' in this build: independent one-loop cross-checks are not attached and the error model is not a certified interval".into());
    let missing = m_t + m_uv + m_bn + m_sqb + m_sqr;
    if missing > 0 {
        return Err(format!("refused: {missing} output coefficients unavailable (they depend on unsupported master orders); no null or zero is substituted"));
    }
    issues.push("Uncertainties are a linear worst-case model (transport-measured master errors, heavy AMF digits floor, 16-ulp roundoff, 64 x realization chart offset), not a certified interval".into());
    issues.push("Projection, Born, BN and light pieces use binary64 momenta realized from the exact line (mt rounded to binary64); masters and closed-top invariants use the exact chart".into());
    issues.push("eps^0 entries of bare_pole_prediction are finite parts of the additive BN and UV pieces only, not a bare finite two-loop prediction".into());
    let status = "diagnostic";
    let lp = loop_factor().0;
    let out = json!({
        "schema": SCHEMA,
        "event_sha256": ev.line_sha256,
        "role": "lower",
        "status": status,
        "method": "HEPKit Rust: exact NL1v1 event -> 256-bit realization -> binary64 momenta; Born and internal-mass derivative; native grouped spin/colour projection of the one-loop q qbar amplitude with masters transported along a certified mass ray from the committed native AMF bank; closed-top masters by gather of the five all-top masters from the same transport (or direct RustFlow AMF with --heavy-direct); the epsilon-shear demand of tadpole/two-point masters through eps^+2 generated in-process for this exact event by the elementary subcrate (checked, never read from outside); analytic massless bubble; TwoLoopUvScheme UV additions (n_l, n_l n_h); own Becher-Neubert light poles and finite subtraction; n_l^1 one-loop square and finite hard cross; exp chart, mu = mt",
        "issues": issues,
        "conventions": {
            "process": "q(p1) qbar(p2) -> t(p3) tbar(p4) H(p5), all momenta realized from s,t13,t14,t23,t24 in mt^2 units, h = 1562500/3003289",
            "masses_GeV": {"mt": "1733/10", "mH": "125"},
            "scheme": "HV, D = 4 - 2 eps, 16 four-dimensional helicities, Feynman gauge, +i0, SU(3), T_F = 1/2, n_h = 1 decoupled top, on-shell masses/Yukawa/fields",
            "couplings_units": "g_s = |g_Htt| = 1; (16 pi^2)^-1 per loop included; unaveraged colour and helicity sums; values in GeV^-2",
            "chart": "exp: (4 pi)^eps e^{-gamma_E eps} stripped per loop, (mu^2)^eps with mu = mt",
            "projection": "2<B|X> = 2 sum_h sum_c conj(B_c) Gram_cc X_c, Gram diag(2,9), signed complex",
            "flavour": "coefficient of n_l^1 at n_h = 1 unless labelled",
            "tuples": "[Re, Im, errRe, errIm] decimal strings for eps^-4..eps^0 (one-loop: eps^-2..eps^1); an unavailable entry refuses the whole evaluation (no null)",
            "pairs": "[value, err] decimal strings for real quantities"
        },
        "born": {"2<B|B>": tuple(&b.bb, Some((ULP16 * absc(&b.bb).0, ULP16 * absc(&b.bb).0))),
                 "2<B|D B>": tuple(&b.bdb, Some((ULP16 * absc(&b.bdb).0, ULP16 * absc(&b.bdb).0))),
                 "D": "m d/dm on internal top propagators only, fixed external states",
                 "loop_factor_(16pi^2)^-1": dec(lp)},
        "one_loop_projections_bare_2<B|X>": {"gauge_G": gvals, "heavy_H_n_h": hvals, "orders": [-2, WANT_LAST]},
        "bare_pole_prediction": {"definition": "T = BN_l - UV_l - UV_lh: predicted coefficients of n_l (at n_h = 1) of the bare 2<B|M2_bare>, eps^-4..-1 poles; eps^0 = finite parts of these additive pieces only",
                                 "T_total": t_tot, "T_l": t_l, "T_l_n_h": t_lh},
        "uv_addition": {"scheme": SCHEME, "loop_factor": NATIVE_LOOP, "n_l": uv_l, "n_l_n_h": uv_lh},
        "bn_ir": {"definition": "minimal Becher-Neubert: eps^-4..-1 = light poles of 2<B|M2_ren>|n_l; eps^0 = minimal finite IR subtraction (Z1 residues on L_ren^+2, L_ren^+1)", "values": bn},
        "one_loop_square_n_l1": {"definition": "sum_{i+j=k} 2Re<A_i|G|L_j>, eps^-4..0", "bare": sq_bare, "uv_renormalized": sq_ren},
        "hard_cross_finite": {"definition": "2 Re sum_h <A_ren^(0)|G|L_ren^(0)>, counted once", "value": cross},
        "uncertainties": {"model": "linear worst-case per order; components: transported gauge masters (measured), heavy closed-top masters (master error + 10^-digits relative floor, digits = transport verified digits for gather or 12 for direct AMF), light/Born/BN 16-ulp roundoff, realization 64 x max chart offset", "max_realization_chart_offset_rel": dec(rel), "transport_verified_digits": b.tr.verified_digits}
    });
    if let Some(p) = first_null(&out, "") {
        return Err(format!("refused: unavailable output entry at {p}; no null is emitted"));
    }
    let mut out = out;
    out["provenance"] = c.provenance.clone();
    serde_json::to_string(&out).map_err(|e| e.to_string())
}

/// Path of the first JSON null (strict output contains none).
pub fn first_null(v: &Value, at: &str) -> Option<String> {
    match v {
        Value::Null => Some(if at.is_empty() { "/".into() } else { at.to_string() }),
        Value::Array(a) => a.iter().enumerate().find_map(|(i, x)| first_null(x, &format!("{at}/{i}"))),
        Value::Object(m) => m.iter().find_map(|(k, x)| first_null(x, &format!("{at}/{k}"))),
        _ => None,
    }
}

pub fn masters_need(b: &Base) -> Value {
    json!({"need_for_last_1": b.need_want, "transported_depth": b.tr.depth, "shear_max": b.tr.shear_max, "last_avail": b.last_avail, "transport": b.tr.meta,
        "per_column_available_last_used": masters::avail_last(&b.series), "missing_cells_for_last_1_graft_targets": b.missing_want, "graft": b.graft_meta,
        "heavy": b.heavy_meta, "heavy_amf_s": b.heavy_amf_s, "masters": b.order.len()})
}

pub fn keep_series(b: &Base) -> &Vec<LaurentExpansion> {
    &b.series
}
