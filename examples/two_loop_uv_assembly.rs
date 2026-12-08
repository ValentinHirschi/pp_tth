//! Amplitude-level two-loop UV counterterm assembly for 2⟨M⁰|M⁽²⁾⟩.
//!
//! 1. Published quark channel (Agarwal et al., arXiv:2402.03301, Tables 1–2
//!    and App. A.1). Physical inputs first: the native CDR Born and Born mass
//!    insertion against the published one-loop poles and renormalized finite
//!    parts. Then the general map, applied to the published bare one-loop
//!    colour components, renormalizes the published bare two-loop n_l², n_l n_h,
//!    n_h², n_h d₃₃, n_l (C_F+C_A+d₃₃) and — new — n_h C_A coefficients, which
//!    are compared with the published UV-renormalized finite values and with
//!    the poles that must vanish. n_h C_F lacks the one-loop heavy mass
//!    derivative; its leading poles are checked and the missing term's finite
//!    value is only *implied*. A rescaled-μ replay tests the RGE.
//!    Every allowance is the bound Σ|response| over independent published
//!    errors (see `IndependentSourceBound`) plus a 1e-12 relative floor.
//! 2. Native 500 GeV event: the map applied to analytic massless one-loop
//!    factors, the native closed-top one-loop amplitude and the archived
//!    complete gg n_l n_h one-loop input reproduces the independently
//!    renormalized native two-loop projections.
//!
//! Usage: no argument prints the full JSON report (timings under the
//! separate key "timings"); `--golden` prints only the compact, timing-free
//! golden result; `--check FILE` compares that golden result with FILE
//! (relative 1e-9) and prints a summary plus timings.
#[allow(dead_code)]
#[path = "support/amplitude_points.rs"]
mod controls;
#[allow(dead_code)]
#[path = "support/closed_top_integrals.rs"]
mod integrals;
#[path = "support/massless_bubble.rs"]
mod massless_bubble;

use controls::Result;
use massless_bubble::light_bubble;
use pp_tth::{
    amplitude::{C64, GgBorn, QqBorn, QqHeavyQuarkProjection},
    families::Channel,
    kinematics::{Orientation, PhaseSpacePoint},
    renormalization::{
        TopCoupling,
        two_loop::{
            BornProjections, ColourFactors, Flavour, IndependentSourceBound, KINDS, Kind, Laurent, MONOMIALS,
            Monomial, MonomialAddition, NATIVE_LOOP, SCHEME, SU3, SourceResponse, TwoLoopUvScheme, UvProjection,
            massless_one_loop_factors,
        },
    },
    transport::ClosedTopPoint,
    two_loop::double_polarization::{MixedFermionProjection, light_squared::LightSquaredProjection},
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, f64::consts::PI, time::Instant};
use symbolica::prelude::Rational;

const EULER: f64 = 0.577_215_664_901_532_9;
const ONE: &str = include_str!("../benchmarks/oracle/two_loop/agarwal_one_loop_components.csv");
const TWO: &str = include_str!("../benchmarks/oracle/two_loop/agarwal_components.csv");
const POINTS: &str = include_str!("../benchmarks/oracle/two_loop/amplitude_points.json");
const MIXED_GG: &str = include_str!("../benchmarks/two-loop-complete-mixed-gg.json");
const BETA0_LIGHT: f64 = -2. / 3.;
const FLOOR: f64 = 1e-12;

/// Published colour column → native weight (a=αs/4π, ×2 interference,
/// C_F N_c T_F=2 restored): one loop 8×colour, two loops 16×colour.
type Colours = &'static [(&'static str, f64)];
const NO: Colours = &[];
const GAUGE_FULL: Colours = &[("C_F", 8. * 4. / 3.), ("C_A", 8. * 3.), ("d_{33}", 8. * 5. / 12.)];
const GAUGE_CF: Colours = &[("C_F", 8. * 4. / 3.)];
const GAUGE_CA: Colours = &[("C_A", 8. * 3.)];
const GAUGE_D33: Colours = &[("d_{33}", 8. * 5. / 12.)];
const LIGHT: Colours = &[("l", 8. * 0.5)];
const HEAVY: Colours = &[("h", 8. * 0.5)];

fn ratio(s: &Value) -> Result<f64> {
    let s = s.as_str().ok_or("expected a rational string")?;
    let (a, b) = s.split_once('/').unwrap_or((s, "1"));
    Ok(a.parse::<f64>()? / b.parse::<f64>()?)
}

/// Multiply a Laurent series by exp(ε l).
fn exp_shift(x: &[f64], l: f64) -> Vec<f64> {
    let mut e = vec![1.; x.len()];
    for i in 1..x.len() {
        e[i] = e[i - 1] * l / i as f64;
    }
    (0..x.len()).map(|i| (0..=i).map(|j| x[i - j] * e[j]).sum()).collect()
}

/// |difference|/allowance, with 0/0 (an exact zero) counted as agreement.
fn over(difference: f64, allowance: f64) -> f64 {
    if difference == 0. { 0. } else { difference.abs() / allowance }
}

fn unit(n: usize, k: usize, size: f64) -> Vec<f64> {
    let mut v = vec![0.; n];
    v[k] = size;
    v
}

fn re(l: &Laurent, p: i32) -> Option<f64> {
    l.at(p).map(|z| z.re)
}

fn series_json(l: &Option<Laurent>, from: i32, to: i32) -> Value {
    match l {
        None => Value::Null,
        Some(l) => Value::Array(
            (from..=to)
                .map(|p| match l.at(p) {
                    Some(z) => json!({"re": z.re, "im": z.im}),
                    None => Value::Null,
                })
                .collect(),
        ),
    }
}

fn addition_json(a: &MonomialAddition, from: i32, to: i32) -> Value {
    let kinds: Vec<Value> = a
        .terms
        .iter()
        .map(|t| json!({"kind": t.kind, "absent": t.absent, "value": series_json(&t.value, from, to), "missing": t.missing}))
        .collect();
    json!({"monomial": a.monomial, "label": a.label, "total": series_json(&a.total, from, to),
           "missing": a.missing, "kinds": kinds})
}

fn monomial(out: &[MonomialAddition], m: Monomial) -> &MonomialAddition {
    out.iter().find(|a| a.monomial == m).expect("all monomials")
}

// ---------------------------------------------------------------- part 1

/// Published entries keyed by (point, scheme, colour, ε power): (value, error).
struct Table(BTreeMap<(String, String, String, i32), (f64, f64)>);

impl Table {
    fn parse(csv: &str) -> Result<Self> {
        let mut rows = BTreeMap::new();
        for line in csv.lines().skip(1) {
            let r: Vec<_> = line.split(',').collect();
            rows.insert((r[0].into(), r[2].into(), r[3].into(), r[4].parse()?), (r[5].parse()?, r[6].parse()?));
        }
        Ok(Self(rows))
    }
    fn get(&self, point: &str, scheme: &str, colour: &str, power: i32) -> Result<(f64, f64)> {
        self.0
            .get(&(point.into(), scheme.into(), colour.into(), power))
            .copied()
            .ok_or_else(|| format!("missing {point} {scheme} {colour} ε^{power}").into())
    }
    /// Weighted sum from ε^low, n entries (blank published cells are exact zeros).
    fn values(&self, point: &str, scheme: &str, colours: &[(&str, f64)], low: i32, n: usize) -> Result<Vec<f64>> {
        let mut v = vec![0.; n];
        for (c, w) in colours {
            for (i, x) in v.iter_mut().enumerate() {
                *x += w * self.get(point, scheme, c, low + i as i32)?.0;
            }
        }
        Ok(v)
    }
}

struct Paper {
    name: &'static str,
    born: QqBorn,
    bp: BornProjections,
    mu_squared: f64,
    /// Table 2 strips S_ε^j (μ²/mt²)^{jε}: restore e^{jε shift}.
    shift: f64,
    one: Table,
    two: Table,
}

#[derive(Clone, Copy, PartialEq)]
enum Extract {
    Total,
    CouplingTerm,
}

struct Case {
    label: &'static str,
    two: Colours,
    monomial: Monomial,
    colour: ColourFactors,
    slots: [Colours; 3],
    /// Supply D M¹_h = 0: exact when C_F = 0, an omitted term otherwise.
    zero_heavy_mass: bool,
    extract: Extract,
    /// Powers whose renormalized coefficient must vanish.
    vanishing: &'static [i32],
    finite_is_check: bool,
    scope: &'static str,
}

const CF_ONLY: ColourFactors = ColourFactors { cf: 4. / 3., ca: 0., tf: 0.5 };
const CA_ONLY: ColourFactors = ColourFactors { cf: 0., ca: 3., tf: 0.5 };

fn cases() -> Vec<Case> {
    let all = &[-4, -3, -2, -1];
    vec![
        Case { label: "ll", two: &[("ll", 16. * 0.25)], monomial: Monomial::LightSquared, colour: SU3,
            slots: [GAUGE_FULL, LIGHT, HEAVY], zero_heavy_mass: false, extract: Extract::Total, vanishing: all,
            finite_is_check: true, scope: "IR-free: all poles vanish" },
        Case { label: "lh", two: &[("lh", 16. * 0.25)], monomial: Monomial::LightHeavy, colour: SU3,
            slots: [GAUGE_FULL, LIGHT, HEAVY], zero_heavy_mass: false, extract: Extract::Total, vanishing: all,
            finite_is_check: true, scope: "IR-free: all poles vanish" },
        Case { label: "hh", two: &[("hh", 16. * 0.25)], monomial: Monomial::HeavySquared, colour: SU3,
            slots: [GAUGE_FULL, LIGHT, HEAVY], zero_heavy_mass: false, extract: Extract::Total, vanishing: all,
            finite_is_check: true, scope: "IR-free: all poles vanish" },
        Case { label: "hd33", two: &[("hd_{33}", 16. * 5. / 24.)], monomial: Monomial::Heavy, colour: SU3,
            slots: [GAUGE_D33, NO, NO], zero_heavy_mass: false, extract: Extract::CouplingTerm, vanishing: &[-4, -3, -2],
            finite_is_check: true,
            scope: "only (z_a¹+Z¹)_h ⊗ M¹_d33 carries d33; Z_IR ε⁻² is C_F-diagonal, so ε⁻⁴..ε⁻² vanish" },
        Case { label: "l (lC_F+lC_A+ld33)",
            two: &[("lC_F", 16. * 2. / 3.), ("lC_A", 16. * 1.5), ("ld_{33}", 16. * 5. / 24.)],
            monomial: Monomial::Light, colour: SU3, slots: [GAUGE_FULL, LIGHT, NO], zero_heavy_mass: false,
            extract: Extract::Total, vanishing: &[], finite_is_check: true,
            scope: "finite only (IR poles not predicted here); D M¹_l = P D B exactly" },
        Case { label: "hC_A", two: &[("hC_A", 16. * 1.5)], monomial: Monomial::Heavy, colour: CA_ONLY,
            slots: [GAUGE_CA, NO, HEAVY], zero_heavy_mass: true, extract: Extract::Total, vanishing: &[-4, -3, -2],
            finite_is_check: true,
            scope: "new: C_A T_F n_h slice (C_F=0, so δ¹=0 and D M¹_h drops exactly); needs two-loop α_s, ζ⁽²⁾_CA; ε⁻⁴..ε⁻² vanish" },
        Case { label: "hC_F (without δ¹ D M¹_h)", two: &[("hC_F", 16. * 2. / 3.)], monomial: Monomial::Heavy,
            colour: CF_ONLY, slots: [GAUGE_CF, NO, HEAVY], zero_heavy_mass: true, extract: Extract::Total,
            vanishing: &[-4, -3], finite_is_check: false,
            scope: "new constants Z_q,Z_Q,Z_m,ζ⁽²⁾ at C_F T_F n_h; δ¹ D M¹_h is not available (starts at ε⁻²): ε⁻⁴, ε⁻³ checked, ε⁻² checked with its exact leading part against Z_IR, finite only implied" },
    ]
}

fn paper_point(name: &str) -> Result<(PhaseSpacePoint, f64)> {
    let points: Value = serde_json::from_str(POINTS)?;
    let k = &points["points"][name];
    let chart: [f64; 5] = k["native_chart"]
        .as_array()
        .ok_or("missing chart")?
        .iter()
        .map(ratio)
        .collect::<Result<Vec<_>>>()?
        .try_into()
        .map_err(|_| "need 5 invariants")?;
    let point = PhaseSpacePoint::from_invariants(
        chart,
        1.,
        ratio(&k["higgs_mass_squared_over_mt_squared"])?.sqrt(),
        Orientation::Negative,
    )?;
    Ok((point, ratio(&k["mu_squared_over_mt_squared"])?))
}

impl Paper {
    fn new(name: &'static str) -> Result<Self> {
        let (point, mu) = paper_point(name)?;
        let born = QqBorn::from_point(&point)?;
        let bp = BornProjections::qqbar(&born);
        Ok(Self {
            name,
            born,
            bp,
            mu_squared: mu,
            shift: mu.ln() - (4. * PI).ln() + EULER,
            one: Table::parse(ONE)?,
            two: Table::parse(TWO)?,
        })
    }

    /// Bare one-loop slot ε⁻²..ε¹ at μ'² = κμ².
    fn slot(&self, colours: Colours, kappa: f64) -> Result<Laurent> {
        if colours.is_empty() {
            return Ok(Laurent::exact(0, &[]));
        }
        let v = self.one.values(self.name, "bare", colours, -2, 4)?;
        Ok(Laurent::real(-2, &exp_shift(&v, self.shift + kappa.ln())))
    }

    fn projection(&self, case: &Case, kappa: f64) -> Result<UvProjection> {
        let (p, _) = massless_one_loop_factors(self.born.s_hat, self.mu_squared * kappa)?;
        Ok(UvProjection {
            born: Some(self.bp.cdr_bb.clone()),
            born_mass: Some(self.bp.cdr_b_db.clone()),
            born_second_mass: None,
            one_loop: [self.slot(case.slots[0], kappa)?, self.slot(case.slots[1], kappa)?, self.slot(case.slots[2], kappa)?]
                .map(Some),
            // M¹_l = P B exactly, hence D M¹_l = P D B (P has no top line).
            one_loop_mass: [None, Some(p.mul(&self.bp.cdr_b_db)), case.zero_heavy_mass.then(Laurent::zero)],
        })
    }

    /// One source per published one-loop entry (colour, ε power) with a
    /// nonzero error; all its uses (every slot holding that colour, every
    /// order reached by the μ restoration) are applied together.
    fn one_loop_sources(
        &self,
        slots: [Colours; 3],
        map: &dyn Fn(&UvProjection) -> Result<Laurent>,
    ) -> Result<Vec<SourceResponse>> {
        let mut colours: Vec<&str> = slots.iter().flat_map(|s| s.iter().map(|c| c.0)).collect();
        colours.sort();
        colours.dedup();
        let mut out = Vec::new();
        for c in colours {
            for k in -2..=1 {
                let (_, e) = self.one.get(self.name, "bare", c, k)?;
                if e == 0. {
                    continue;
                }
                let mut p = UvProjection::zeros();
                for (s, slot) in slots.iter().enumerate() {
                    if let Some((_, w)) = slot.iter().find(|x| x.0 == c) {
                        p.one_loop[s] = Some(Laurent::real(-2, &exp_shift(&unit(4, (k + 2) as usize, w * e), self.shift)));
                    }
                }
                out.push(SourceResponse { label: format!("one-loop {c} ε^{k}"), response: map(&p)? });
            }
        }
        Ok(out)
    }

    /// Restored bare two-loop series ε⁻⁴..ε⁰ and one source per entry.
    fn two_loop_bare(&self, colours: &[(&str, f64)]) -> Result<(Vec<f64>, Vec<SourceResponse>)> {
        let v = self.two.values(self.name, "bare", colours, -4, 5)?;
        let mut sources = Vec::new();
        for (c, w) in colours {
            for k in -4..=0 {
                let (_, e) = self.two.get(self.name, "bare", c, k)?;
                if e > 0. {
                    let r = exp_shift(&unit(5, (k + 4) as usize, w * e), 2. * self.shift);
                    sources.push(SourceResponse { label: format!("two-loop bare {c} ε^{k}"), response: Laurent::real(-4, &r) });
                }
            }
        }
        Ok((exp_shift(&v, 2. * self.shift), sources))
    }

    fn two_loop_finite(&self, colours: &[(&str, f64)]) -> Result<(f64, Vec<SourceResponse>)> {
        let mut v = 0.;
        let mut sources = Vec::new();
        for (c, w) in colours {
            let (x, e) = self.two.get(self.name, "five_flavour_uv_ren", c, 0)?;
            v += w * x;
            sources.push(SourceResponse { label: format!("published finite {c}"), response: Laurent::real(0, &[w * e]) });
        }
        Ok((v, sources))
    }

    fn one_loop_finite(&self, colours: Colours) -> Result<(f64, f64)> {
        let (mut v, mut e) = (0., 0.);
        for (c, w) in colours {
            let (x, err) = self.one.get(self.name, "five_flavour_uv_ren", c, 0)?;
            v += w * x;
            e += w.abs() * err;
        }
        Ok((v, e))
    }
}

/// Physical inputs: native CDR Born and D B against published one-loop data.
fn input_checks(p: &Paper) -> Result<(Value, f64)> {
    let b0 = 2. * p.born.spin_colour_sum;
    let scheme = TwoLoopUvScheme::new(Channel::Qqbar, 1., p.mu_squared)?;
    let mut rows = Vec::new();
    let mut worst = 0_f64;
    let mut push = |what: String, native: f64, published: f64, allowance: f64, rows: &mut Vec<Value>| {
        let r = over(native - published, allowance + FLOOR * native.abs().max(published.abs()));
        worst = worst.max(r);
        rows.push(json!({"check": what, "native": native, "published": published, "allowance": allowance, "difference_over_allowance": r}));
    };
    // IR double pole of the C_F column and UV poles of l and h fix the Born.
    for (what, colours, power, factor) in [
        ("C_F bare ε⁻² = −2C_F·2BB (Z_IR)", GAUGE_CF, -2, -2. * 4. / 3.),
        ("l bare ε⁻¹ = −(4/3)T_F·2BB (UV)", LIGHT, -1, -2. / 3.),
        ("h bare ε⁻¹ = −(4/3)T_F·2BB (UV)", HEAVY, -1, -2. / 3.),
    ] {
        let (c, w) = colours[0];
        let (v, e) = p.one.get(p.name, "bare", c, power)?;
        push(what.into(), factor * b0, w * v, w * e, &mut rows);
    }
    // Analytic P·B against the published l column through ε¹.
    let (pl, _) = massless_one_loop_factors(p.born.s_hat, p.mu_squared)?;
    let analytic = pl.mul(&p.bp.cdr_bb);
    let shifted = p.slot(LIGHT, 1.)?;
    for k in -2..=1 {
        // Restored error: Σ_j 4 e_j |shift|^{k−j}/(k−j)!, one source per entry.
        let mut err = 0.;
        for j in -2..=k {
            let (_, ej) = p.one.get(p.name, "bare", "l", j)?;
            err += 4. * ej * p.shift.abs().powi(k - j) / (1..=(k - j)).map(f64::from).product::<f64>();
        }
        push(format!("l bare ε^{k} = P·B (analytic, native CDR Born)"), re(&analytic, k).ok_or("depth")?, re(&shifted, k).ok_or("depth")?, err, &mut rows);
    }
    // One-loop renormalized finite parts per column: native B, D B and constants.
    let b = &p.bp.cdr_bb;
    let db = &p.bp.cdr_b_db;
    let d1 = scheme.one_loop_mass();
    let ct = |f: Flavour| scheme.one_loop_constant(2, f).mul(b);
    for (c, colours, add) in [
        ("C_F", GAUGE_CF, d1.scale_real(2.).mul(b).add(&d1.mul(db))),
        ("C_A", GAUGE_CA, ct(Flavour::Gauge)),
        ("d_{33}", GAUGE_D33, Laurent::exact(0, &[])),
        ("l", LIGHT, ct(Flavour::Light)),
        ("h", HEAVY, ct(Flavour::Heavy)),
    ] {
        let bare = p.slot(colours, 1.)?;
        let native = re(&bare, 0).ok_or("depth")? + re(&add, 0).ok_or("depth")?;
        let (published, perr) = p.one_loop_finite(colours)?;
        let w = colours[0].1;
        let mut err = perr;
        for j in -2..=0 {
            let (_, ej) = p.one.get(p.name, "bare", c, j)?;
            err += w * ej * p.shift.abs().powi(-j) / (1..=-j).map(f64::from).product::<f64>();
        }
        push(format!("{c} one-loop UV-renormalized ε⁰"), native, published, err, &mut rows);
    }
    Ok((json!({"cdr_born_2BB": [b0, 2. * p.born.cdr_spin_colour_sum_eps],
               "cdr_born_mass_2BDB": series_json(&Some(db.clone()), 0, 1), "checks": rows}), worst))
}

struct CaseResult {
    json: Value,
    finite_ratio: Option<f64>,
    pole_ratio: Option<f64>,
    stress_over_bound: f64,
    stress_over_same_sign: f64,
}

fn run_case(p: &Paper, case: &Case) -> Result<CaseResult> {
    let scheme = TwoLoopUvScheme::with_colour(Channel::Qqbar, 1., p.mu_squared, case.colour)?;
    let map = |proj: &UvProjection| -> Result<Laurent> {
        let out = scheme.addition(proj, 1.);
        let a = monomial(&out, case.monomial);
        let v = match case.extract {
            Extract::Total => a.total.clone(),
            Extract::CouplingTerm => a.term(Kind::OneLoopCouplingAndField).value.clone(),
        };
        v.ok_or_else(|| format!("{}: {:?}", case.label, a.missing).into())
    };
    let ct = map(&p.projection(case, 1.)?)?;
    let ct_sources = p.one_loop_sources(case.slots, &map)?;
    let (bare, bare_sources) = p.two_loop_bare(case.two)?;
    let (finite, finite_sources) = p.two_loop_finite(case.two)?;
    let ren: Vec<f64> = (-4..=0).map(|q| bare[(q + 4) as usize] + re(&ct, q).unwrap_or(f64::NAN)).collect();
    let ct_bound = IndependentSourceBound::new(&ct_sources, -4, 0)?;
    let bare_bound = IndependentSourceBound::new(&bare_sources, -4, 0)?;
    let finite_bound: f64 = finite_sources.iter().map(|s| s.response.at(0).unwrap().re.abs()).sum();
    let all: Vec<SourceResponse> = ct_sources.iter().chain(&bare_sources).chain(&finite_sources).cloned().collect();
    let combined = IndependentSourceBound::new(&all, -4, 0)?;
    let stress = ct_bound.stress(&ct_sources, 2000, 0x2545_f491_4f6c_dd1d);
    // The same-sign estimate is not invariant under flipping half the sources.
    let alternating: Vec<f64> = (-4..=0)
        .map(|q| {
            ct_sources
                .iter()
                .enumerate()
                .fold(C64::new(0., 0.), |s, (i, r)| s + r.response.at(q).unwrap() * if i % 2 == 0 { 1. } else { -1. })
                .norm_squared()
                .sqrt()
        })
        .collect();
    let allowance = |q: i32| {
        let i = (q + 4) as usize;
        let published = if q == 0 { finite.abs() } else { 0. };
        combined.bound[i] + FLOOR * (bare[i].abs() + re(&ct, q).unwrap_or(0.).abs() + published)
    };
    let record = |q: i32, value: f64, allow: f64| {
        let i = (q + 4) as usize;
        json!({"power": q, "difference": value, "allowance": allow, "over_allowance": over(value, allow),
               "dominant_source": combined.dominant[i],
               "difference_over_dominant_source_error": over(value, combined.dominant_size[i])})
    };
    let mut pole_ratio = None::<f64>;
    let mut poles = Vec::new();
    for &q in case.vanishing {
        let v = ren[(q + 4) as usize];
        pole_ratio = Some(pole_ratio.unwrap_or(0.).max(over(v, allowance(q))));
        poles.push(record(q, v, allowance(q)));
    }
    let finite_diff = ren[4] - finite;
    let finite_allowance = allowance(0);
    let finite_ratio = case.finite_is_check.then(|| over(finite_diff, finite_allowance));
    let mut extra = json!({});
    if case.label.starts_with("hC_F") {
        // Exact leading part of δ¹ D M¹_h: M¹_h,−1 = −(4/3)T_F B₀ ⇒ (D M¹_h)_−1 = −(4/3)T_F (D B)₀.
        let db0 = p.bp.cdr_b_db.at(0).unwrap();
        let lead = scheme.one_loop_mass().mul(&Laurent::new(-1, vec![db0 * (-4. / 3. * 0.5)]));
        let got = ren[2] + re(&lead, -2).ok_or("lead")?;
        // Z_IR: M²_ren|n_h ⊃ Z1 M¹_ren,h with Z1 ε⁻² = −2C_F (massless q, q̄).
        let (h_ren, h_err) = p.one_loop_finite(HEAVY)?;
        let want = -2. * 4. / 3. * h_ren;
        let allow = allowance(-2) + 2. * 4. / 3. * h_err + FLOOR * want.abs();
        pole_ratio = Some(pole_ratio.unwrap_or(0.).max(over(got - want, allow)));
        let mut r = record(-2, got - want, allow);
        r["renormalized_with_exact_leading_mass_derivative"] = json!(got);
        r["ir_prediction_minus_2CF_times_published_one_loop_h"] = json!(want);
        poles.push(r);
        extra = json!({"implied_delta1_D_M1h_finite": {"value": -finite_diff, "bound": finite_allowance,
            "note": "published finite − (bare + available counterterm): a derived value of the missing term, not a check"}});
    }
    let json = json!({"structure": case.label, "monomial": case.monomial, "scope": case.scope,
        "colour": case.colour, "bare": bare,
        "counterterm": (-4..=0).map(|q| re(&ct, q)).collect::<Vec<_>>(),
        "counterterm_imaginary": (-4..=0).map(|q| ct.at(q).map(|z| z.im)).collect::<Vec<_>>(),
        "renormalized": ren, "published_renormalized_finite": finite,
        "finite": record(0, finite_diff, finite_allowance),
        "finite_difference_over_allowance": finite_ratio,
        "vanishing_poles": poles,
        "uncertainty": {"one_loop_counterterm_bound": ct_bound.bound, "one_loop_sources": ct_bound.sources,
            "one_loop_same_sign_estimate_not_a_bound": ct_bound.same_sign,
            "one_loop_same_sign_with_alternating_source_signs": alternating,
            "dominant_one_loop_source": ct_bound.dominant,
            "two_loop_bare_bound": bare_bound.bound, "published_finite_bound": finite_bound,
            "stress_trials": stress.trials, "stress_realized_over_bound": stress.over_bound,
            "stress_realized_over_same_sign": stress.over_same_sign},
        "extra": extra});
    let fold = |v: &[f64]| v.iter().copied().filter(|x| x.is_finite()).fold(0_f64, f64::max);
    Ok(CaseResult {
        json,
        finite_ratio,
        pole_ratio,
        stress_over_bound: fold(&stress.over_bound),
        stress_over_same_sign: fold(&stress.over_same_sign),
    })
}

fn paper_closure() -> Result<Value> {
    let mut rows = Vec::new();
    let mut worst = BTreeMap::<String, f64>::new();
    let mut bump = |k: String, v: f64| {
        let e = worst.entry(k).or_insert(0.);
        *e = e.max(v);
    };
    let mut rge = Vec::new();
    let mut worst_rge = 0_f64;
    let mut seconds = BTreeMap::new();
    let (mut stress_bound, mut stress_same) = (0_f64, 0_f64);
    let mut exceptions = Vec::new();
    for name in ["paper1", "paper2", "paper3"] {
        let start = Instant::now();
        let p = Paper::new(name)?;
        let (inputs, input_worst) = input_checks(&p)?;
        bump("physical inputs".into(), input_worst);
        let mut point_rows = Vec::new();
        for case in cases() {
            let r = run_case(&p, &case)?;
            if let Some(v) = r.finite_ratio {
                bump(format!("{} finite", case.label), v);
            }
            if let Some(v) = r.pole_ratio {
                bump(format!("{} poles", case.label), v);
            }
            for rec in r.json["vanishing_poles"].as_array().into_iter().flatten().chain([&r.json["finite"]]) {
                let checked = rec["power"] != json!(0) || case.finite_is_check;
                if checked && rec["over_allowance"].as_f64().unwrap_or(f64::INFINITY) > 1. {
                    exceptions.push(json!({"point": name, "structure": case.label, "power": rec["power"],
                        "over_allowance": rec["over_allowance"], "dominant_source": rec["dominant_source"],
                        "difference_over_dominant_source_error": rec["difference_over_dominant_source_error"]}));
                }
            }
            stress_bound = stress_bound.max(r.stress_over_bound);
            stress_same = stress_same.max(r.stress_over_same_sign);
            point_rows.push(r.json);
        }
        // μ dependence: rescale bare inputs to μ'² = κ μ², renormalize there
        // and compare with the four-dimensional RGE of a^(n_l) (n_h frozen).
        let full = &cases()[0];
        let r0 = |kappa: f64| -> Result<[f64; 3]> {
            let s = TwoLoopUvScheme::new(Channel::Qqbar, 1., p.mu_squared * kappa)?;
            let out = s.addition(&p.projection(full, kappa)?, 1.);
            let mut res = [0.; 3];
            for (k, (lab, m)) in [("ll", Monomial::LightSquared), ("lh", Monomial::LightHeavy), ("hh", Monomial::HeavySquared)]
                .iter()
                .enumerate()
            {
                let (bare, _) = p.two_loop_bare(&[(*lab, 16. * 0.25)])?;
                let bare = exp_shift(&bare, 2. * kappa.ln());
                res[k] = bare[4] + re(monomial(&out, *m).total.as_ref().ok_or("total")?, 0).ok_or("depth")?;
            }
            Ok(res)
        };
        let base = r0(1.)?;
        let born0 = 2. * p.born.spin_colour_sum;
        let born1 = 2. * p.born.cdr_spin_colour_sum_eps;
        let l1 = p.slot(LIGHT, 1.)?;
        let h1 = p.slot(HEAVY, 1.)?;
        // Renormalized one-loop finite parts (mt=1): z_l=(2/3)/ε is a pure pole,
        // z_h=(2/3)(1/ε + ln μ² + …), and the CDR Born is B0 + ε B1.
        let r1l = re(&l1, 0).ok_or("l")? + (2. / 3.) * born1;
        let r1h = re(&h1, 0).ok_or("h")? + (2. / 3.) * (p.mu_squared.ln() * born0 + born1);
        for kappa in [0.25, 4., 16.] {
            let got = r0(kappa)?;
            let ell = -kappa.ln(); // ln(μ²/μ'²)
            let expected = [
                base[0] - 2. * BETA0_LIGHT * ell * r1l + BETA0_LIGHT * BETA0_LIGHT * ell * ell * born0,
                base[1] - 2. * BETA0_LIGHT * ell * r1h,
                base[2],
            ];
            let scale = born0.abs() * 100.;
            for k in 0..3 {
                worst_rge = worst_rge.max((got[k] - expected[k]).abs() / scale);
            }
            rge.push(json!({"point": name, "kappa": kappa, "renormalized_finite_ll_lh_hh": got, "rge_prediction": expected}));
        }
        seconds.insert(name, start.elapsed().as_secs_f64());
        rows.push(json!({"point": name, "mu_squared_over_mt_squared": p.mu_squared,
            "physical_inputs": inputs, "structures": point_rows}));
    }
    Ok(json!({
        "reference": "Agarwal et al., arXiv:2402.03301v3 Tables 1-2 and App. A.1 eqs. (39)-(50) (CDR, five-flavour decoupled, on-shell top)",
        "normalization": "native a=αs/(4π) units: one-loop ×8, two-loop ×16 times SU(3) colour weights; bare series multiplied by exp(jε(ln μ² − ln 4π + γ_E))",
        "allowance": "Σ over independent published errors of |signed response| (one-loop counterterm inputs, two-loop bare, published finite) + 1e-12 relative floor; ratios ≤ 1 pass",
        "maximum_over_allowance": worst,
        "strict_bound_exceptions": exceptions,
        "error_bound_stress": {"max_realized_over_bound": stress_bound, "max_realized_over_same_sign_estimate": stress_same},
        "rge_maximum_difference_over_100_born": worst_rge,
        "rge_checks": rge,
        "points": rows,
        "seconds": seconds}))
}

// ---------------------------------------------------------------- part 2

fn hv_cdr_inputs(
    channel: Channel,
    bp: &BornProjections,
    s_hat: f64,
    mu2: f64,
    cdr: bool,
) -> Result<(UvProjection, Laurent)> {
    let (p, w) = massless_one_loop_factors(s_hat, mu2)?;
    let loop_ = NATIVE_LOOP;
    let (bb, bdb, bj) = if cdr {
        (bp.cdr_bb.clone(), bp.cdr_b_db.clone(), bp.cdr_b_j.clone())
    } else {
        (bp.hv_bb.clone(), bp.hv_b_db.clone(), bp.hv_b_j.clone())
    };
    let (light, light_mass) = match channel {
        Channel::Qqbar => (p.mul(&bb).scale_real(loop_), Some(p.mul(&bdb).scale_real(loop_))),
        Channel::Gg => (w.mul(&bj.ok_or("gg current")?).scale_real(loop_), None),
    };
    Ok((
        UvProjection {
            born: Some(bb),
            born_mass: Some(bdb),
            born_second_mass: None,
            one_loop: [None, Some(light.clone()), None],
            one_loop_mass: [None, light_mass, None],
        },
        light,
    ))
}

fn native_series(v: &[C64], low: i32) -> Laurent {
    Laurent::new(low, v.to_vec())
}

fn diff_report(label: &str, native_bare: &Laurent, native_ren: &Laurent, ct: &Laurent, from: i32, to: i32, scale: f64, worst: &mut f64) -> Value {
    let mut rows = Vec::new();
    for q in from..=to {
        let (Some(b), Some(r), Some(c)) = (native_bare.at(q), native_ren.at(q), ct.at(q)) else {
            continue;
        };
        let d = (r - b - c).norm_squared().sqrt();
        *worst = worst.max(d / scale);
        rows.push(json!({"power": q, "native_ren_minus_bare": {"re": (r - b).re, "im": (r - b).im},
                         "map_counterterm": {"re": c.re, "im": c.im}, "abs_difference": d}));
    }
    json!({"check": label, "rows": rows})
}

fn native_500() -> Result<Value> {
    let start_all = Instant::now();
    let events = controls::events()?;
    let e = events.iter().find(|e| e.name == "archived").ok_or("archived event")?;
    let mt = e.point.top_mass();
    let qq = QqBorn::from_point(&e.point)?;
    let gg = GgBorn::from_point(&e.point)?;
    let t0 = Instant::now();
    let bq = BornProjections::qqbar(&qq);
    let bg = BornProjections::gg(&gg)?;
    let born_seconds = t0.elapsed().as_secs_f64();
    let [s, u, h] = qq.closed_top_invariants;
    let t0 = Instant::now();
    let point = ClosedTopPoint {
        s: Rational::try_from(s)?,
        u: Rational::try_from(u)?,
        h: Rational::try_from(h)?,
    };
    let heavy = integrals::adaptive_closed_top_spectra(&point, [s, u, h])?;
    let heavy_projection = QqHeavyQuarkProjection::prepare(qq.closed_top_invariants)?;
    let heavy_seconds = t0.elapsed().as_secs_f64();
    let t0 = Instant::now();
    let light_squared = LightSquaredProjection::prepare()?;
    let mixed = MixedFermionProjection::prepare()?;
    let prepare_seconds = t0.elapsed().as_secs_f64();
    let ps = light_bubble(s);
    let pu = ps.at_virtuality(u)?;
    let mixed_gg: Value = serde_json::from_str(MIXED_GG)?;
    let archive = mixed_gg["points"]
        .as_array()
        .ok_or("points")?
        .iter()
        .find(|p| p["point"] == "archived")
        .ok_or("archived mixed gg")?;
    let archive_mu2 = archive["mu_squared_GeV2"].as_f64().ok_or("mu")?;
    let mut worst = 0_f64;
    let mut checks = Vec::new();
    let mut subtotals = Vec::new();
    let mut timings = json!({"born_projections": born_seconds, "closed_top_scalars": heavy_seconds,
                             "trace_factor_preparation": prepare_seconds});
    let c = |v: &Value| C64::new(v["re"].as_f64().unwrap_or(f64::NAN), v["im"].as_f64().unwrap_or(f64::NAN));
    for mu2 in [1., mt * mt] {
        let tag = if mu2 == 1. { "mu2=1GeV2" } else { "mu=mt" };
        // -------- qq
        let t0 = Instant::now();
        let scheme_q = TwoLoopUvScheme::new(Channel::Qqbar, mt, mu2)?;
        let one_h = heavy_projection.evaluate(&qq, &heavy, mu2, TopCoupling::Decoupled)?;
        let m1h_hv = native_series(&one_h.bare_interference, -2);
        let ls_q = light_squared.qqbar(&qq, &ps, mu2, 1)?;
        let mx_q = mixed.qqbar(&qq, &ps, &pu, &heavy, mu2, 1)?;
        for cdr in [false, true] {
            let (mut proj, light) = hv_cdr_inputs(Channel::Qqbar, &bq, qq.s_hat, mu2, cdr)?;
            // The native closed-top amplitude is projected in HV only.
            proj.one_loop[2] = if cdr { None } else { Some(m1h_hv.clone()) };
            let out = scheme_q.addition(&proj, NATIVE_LOOP);
            let scale = 2. * qq.spin_colour_sum * NATIVE_LOOP * NATIVE_LOOP;
            let scheme_name = if cdr { "CDR" } else { "HV" };
            // n_l²: analytic bare P²B and counterterm against native.
            let (nb, nr) = if cdr {
                (&ls_q.cdr_bare_interference, &ls_q.cdr_renormalized_interference)
            } else {
                (&ls_q.bare_interference, &ls_q.renormalized_interference)
            };
            let nb = native_series(nb, -4);
            let nr = native_series(nr, -4);
            let ll = monomial(&out, Monomial::LightSquared).total.clone().ok_or("ll")?;
            checks.push(json!({"channel":"qqbar","scheme":scheme_name,"scale":tag,"monomial":"n_l^2",
                "counterterm": diff_report("native ren − bare vs map", &nb, &nr, &ll, -4, 0, scale, &mut worst)}));
            let (p, _) = massless_one_loop_factors(qq.s_hat, mu2)?;
            let bb = if cdr { &bq.cdr_bb } else { &bq.hv_bb };
            let analytic_bare = p.mul(&p).mul(bb).scale_real(NATIVE_LOOP * NATIVE_LOOP);
            let mut w2 = 0_f64;
            let bare_check = diff_report("native bare vs analytic P²B", &nb, &nb.add(&analytic_bare), &analytic_bare, -2, 0, scale, &mut w2);
            checks.push(json!({"channel":"qqbar","scheme":scheme_name,"scale":tag,"monomial":"n_l^2","bare_analytic": bare_check, "max_scaled": w2}));
            worst = worst.max(w2);
            let lh = monomial(&out, Monomial::LightHeavy);
            if let Some(lh_total) = &lh.total {
                let nb = native_series(&mx_q.bare_interference, -4);
                let nr = native_series(&mx_q.renormalized_interference, -4);
                checks.push(json!({"channel":"qqbar","scheme":scheme_name,"scale":tag,"monomial":"n_l n_h",
                    "counterterm": diff_report("native ren − bare vs map", &nb, &nr, lh_total, -4, 0, scale, &mut worst)}));
            }
            let _ = light;
            subtotals.push(json!({"channel":"qqbar","projection":scheme_name,"scale":tag,
                "bare_two_loop_available": {"n_l^2": true, "n_l n_h": !cdr, "n_h^2": false, "n_l": false, "n_h": false, "n_l^0 n_h^0": false},
                "native_bare": {"n_l^2": series_json(&Some(nb.clone()), -4, 0),
                                "n_l n_h": if cdr { Value::Null } else { series_json(&Some(native_series(&mx_q.bare_interference, -4)), -4, 0) }},
                "native_renormalized": {"n_l^2": series_json(&Some(nr.clone()), -4, 0),
                                "n_l n_h": if cdr { Value::Null } else { series_json(&Some(native_series(&mx_q.renormalized_interference, -4)), -4, 0) }},
                "counterterm_by_monomial": MONOMIALS.iter().map(|m| addition_json(monomial(&out, *m), -4, 0)).collect::<Vec<_>>()}));
        }
        timings[format!("qqbar_{tag}")] = json!(t0.elapsed().as_secs_f64());
        // -------- gg
        let t0 = Instant::now();
        let scheme_g = TwoLoopUvScheme::new(Channel::Gg, mt, mu2)?;
        let ls_g = light_squared.gg(&gg, &ps, mu2, 1)?;
        let at_archive = (mu2 - archive_mu2).abs() < 1e-9 * archive_mu2;
        for cdr in [false, true] {
            let (mut proj, _) = hv_cdr_inputs(Channel::Gg, &bg, gg.s_hat, mu2, cdr)?;
            if at_archive {
                // Complete closed-top one-loop gg amplitude (UV and IR finite in this
                // scheme: Z¹_h = 0), archived through ε¹ with the 50-parent result.
                let src = if cdr { &archive["CDR_per_light"]["spin_sum"] } else { &archive["per_light"] };
                proj.one_loop[2] = Some(Laurent::new(0, vec![c(&src["heavy_one_loop_finite"]), c(&src["heavy_one_loop_epsilon_one"])]));
            }
            let out = scheme_g.addition(&proj, NATIVE_LOOP);
            let scale = gg.spin_colour_sum * NATIVE_LOOP * NATIVE_LOOP;
            let scheme_name = if cdr { "CDR" } else { "HV" };
            let (nb, nr) = if cdr {
                (&ls_g.cdr_bare_interference, &ls_g.cdr_renormalized_interference)
            } else {
                (&ls_g.bare_interference, &ls_g.renormalized_interference)
            };
            let nb = native_series(nb, -4);
            let nr = native_series(nr, -4);
            let ll = monomial(&out, Monomial::LightSquared).total.clone().ok_or("gg ll")?;
            checks.push(json!({"channel":"gg","scheme":scheme_name,"scale":tag,"monomial":"n_l^2",
                "counterterm": diff_report("native ren − bare vs map", &nb, &nr, &ll, -4, 0, scale, &mut worst)}));
            let (p, w) = massless_one_loop_factors(gg.s_hat, mu2)?;
            let bj = if cdr { bg.cdr_b_j.clone() } else { bg.hv_b_j.clone() }.ok_or("bj")?;
            let analytic_bare = p.mul(&w).mul(&bj).scale_real(NATIVE_LOOP * NATIVE_LOOP);
            let mut w2 = 0_f64;
            let bare_check = diff_report("native bare vs analytic P W ⟨B|J⟩", &nb, &nb.add(&analytic_bare), &analytic_bare, -2, 0, scale, &mut w2);
            checks.push(json!({"channel":"gg","scheme":scheme_name,"scale":tag,"monomial":"n_l^2","bare_analytic": bare_check, "max_scaled": w2}));
            worst = worst.max(w2);
            let mut gg_lh_bare = Value::Null;
            let mut gg_lh_ren = Value::Null;
            if at_archive {
                let src = if cdr { &archive["CDR_per_light"]["spin_sum"] } else { &archive["per_light"] };
                let lh = monomial(&out, Monomial::LightHeavy).total.clone().ok_or("gg lh")?;
                // Archived single and finite; the mixed ε⁻⁴..ε⁻² vanish.
                let zero = C64::new(0., 0.);
                let nb = Laurent::new(-4, vec![zero, zero, zero, c(&src["bare_single"]), c(&src["bare_finite"])]);
                let nr = Laurent::new(-4, vec![zero, zero, zero, c(&src["uv_renormalized_single"]), c(&src["uv_renormalized_finite"])]);
                gg_lh_bare = series_json(&Some(nb.clone()), -4, 0);
                gg_lh_ren = series_json(&Some(nr.clone()), -4, 0);
                checks.push(json!({"channel":"gg","scheme":scheme_name,"scale":tag,"monomial":"n_l n_h",
                    "source":"benchmarks/two-loop-complete-mixed-gg.json (50 parents; one-loop heavy through ε¹)",
                    "counterterm": diff_report("archived ren − bare vs map", &nb, &nr, &lh, -4, 0, scale, &mut worst)}));
            }
            subtotals.push(json!({"channel":"gg","projection":scheme_name,"scale":tag,
                "bare_two_loop_available": {"n_l^2": true, "n_l n_h": at_archive, "n_h^2": false, "n_l": false, "n_h": false, "n_l^0 n_h^0": false},
                "native_bare": {"n_l^2": series_json(&Some(nb.clone()), -4, 0), "n_l n_h": gg_lh_bare},
                "native_renormalized": {"n_l^2": series_json(&Some(nr.clone()), -4, 0), "n_l n_h": gg_lh_ren},
                "counterterm_by_monomial": MONOMIALS.iter().map(|m| addition_json(monomial(&out, *m), -4, 0)).collect::<Vec<_>>()}));
        }
        timings[format!("gg_{tag}")] = json!(t0.elapsed().as_secs_f64());
    }
    timings["total"] = json!(start_all.elapsed().as_secs_f64());
    Ok(json!({"event": "archived 500 GeV", "top_mass": mt, "higgs_mass": 125.0,
        "normalization": "unaveraged 2⟨B|·⟩, unit g_s and Htt, both (16π²)⁻¹ loop factors included, GeV⁻²; per unit flavour multiplicity",
        "maximum_scaled_difference": worst, "scale_note": "difference divided by (spin-summed 2BB or BB) × (16π²)⁻²",
        "checks": checks, "subtotals": subtotals, "seconds": timings}))
}

/// Compact, timing-free golden result: the compared numbers only.
fn golden(paper: &Value, native: &Value) -> Value {
    let mut cases = Vec::new();
    for p in paper["points"].as_array().into_iter().flatten() {
        for s in p["structures"].as_array().into_iter().flatten() {
            cases.push(json!({"point": p["point"], "structure": s["structure"],
                "renormalized": s["renormalized"], "counterterm": s["counterterm"],
                "published_finite": s["published_renormalized_finite"],
                "finite_difference_over_allowance": s["finite_difference_over_allowance"],
                "implied_delta1_D_M1h_finite": s["extra"]["implied_delta1_D_M1h_finite"]["value"]}));
        }
    }
    json!({"schema": "pp-tth.two-loop-uv.golden.v1",
        "maximum_over_allowance": paper["maximum_over_allowance"],
        "strict_bound_exceptions": paper["strict_bound_exceptions"],
        "error_bound_stress": paper["error_bound_stress"],
        "rge_maximum_difference_over_100_born": paper["rge_maximum_difference_over_100_born"],
        "published_cases": cases,
        "native_500_gev_maximum_scaled_difference": native["maximum_scaled_difference"]})
}

/// Relative comparison of two JSON trees; returns the mismatching paths.
fn compare(a: &Value, b: &Value, path: &str, out: &mut Vec<String>) {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            // Ratios of tiny quantities (stress, scaled differences) only need magnitude.
            let loose = path.contains("stress") || path.contains("scaled_difference") || path.contains("rge_maximum") || path.ends_with("poles");
            let tol = if loose { 1e-3 * x.abs().max(y.abs()) + 1e-13 } else { 1e-9 * x.abs().max(y.abs()) + 1e-12 };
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
    let t = Instant::now();
    let paper = paper_closure()?;
    let paper_seconds = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let native = native_500()?;
    let native_seconds = t.elapsed().as_secs_f64();
    let timings = json!({"published_closure_seconds": paper_seconds, "published_per_point_seconds": paper["seconds"],
        "native_500_gev_seconds": native_seconds, "native_breakdown_seconds": native["seconds"]});
    let gold = golden(&paper, &native);
    match args.first().map(String::as_str) {
        Some("--golden") => println!("{}", serde_json::to_string_pretty(&gold)?),
        Some("--check") => {
            let path = args.get(1).ok_or("--check needs a file")?;
            let stored: Value = serde_json::from_str(&std::fs::read_to_string(path)?)?;
            let mut bad = Vec::new();
            compare(&gold, &stored, "$", &mut bad);
            println!("{}", serde_json::to_string_pretty(&json!({"golden": path, "mismatches": bad,
                "maximum_over_allowance": gold["maximum_over_allowance"], "timings": timings}))?);
            if !bad.is_empty() {
                return Err(format!("{} golden mismatches", bad.len()).into());
            }
        }
        _ => {
            let kinds: Vec<_> = KINDS.iter().map(|k| json!(k)).collect();
            println!(
                "{}",
                serde_json::to_string_pretty(&json!({
                    "scheme": SCHEME,
                    "kinds": kinds,
                    "monomials": MONOMIALS.iter().map(|m| m.label()).collect::<Vec<_>>(),
                    "epsilon_powers": [-4, -3, -2, -1, 0],
                    "published_quark_closure": paper,
                    "native_500_gev": native,
                    "timings": timings,
                }))?
            );
        }
    }
    Ok(())
}
