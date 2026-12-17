//! Live exact-event route for contract pp-tth-nl1-v1 (roles q36 and mixed8). DIAGNOSTIC.
//!
//! Input: one ASCII line `NL1v1 s t13 t14 t23 t24 orientation\n` (at most 4096 bytes), invariants in units
//! of m_t^2, t_ij = (p_i - p_j)^2, p1 = q, p2 = qbar incoming, p3 = t, p4 = tbar, p5 = H outgoing.
//! m_t = 1733/10 GeV and m_H = 125 GeV are the contract constants; h = m_H^2/m_t^2 is used exactly.
//!
//! q36: all dot products are exact rationals (from the five invariants and h); the Born overlaps are exact
//! rationals and the 24 grouped units use the exact coefficient algebra of the committed benchmark tables.
//! mixed8: explicit CM-frame momenta are built at (m_prec + 128) bits from the same exact invariants (every
//! squared frame component is an exact rational, only square roots are rounded) and passed as decimal strings
//! (kind High, exact m_H = 125, m_t = 1733/10) to the m8fast FastKernel (production: one real shear chart for
//! both triangle orientations, levels J and J-1 from one pass) or, as a named legacy control only, to the slow
//! m8hpc deformed-contour kernel on the identical momenta.
//!
//! Every per-event check is an explicit [`Gate`] with its residual and bound. The packet status is always
//! `diagnostic`: gates are internal consistency checks, not an independent admission. Failed gates are listed
//! as issues; they never abort the evaluation, so a complete diagnostic packet is still produced.
use crate::q36::kin::Event as QEvent;
use crate::q36::phys as qp;
use crate::strict;
use m8hpc::num::{add, div, f, fi, mul, sub, FAbs, C as MC, F};
use m8fast::kernel::{FastCfg, FastKernel, Mutation};
use m8hpc::{Config, EventInput, InputKind, Kernel, Output};
use std::collections::BTreeMap;
use std::sync::OnceLock;
use std::time::Instant;
use symbolica::prelude::*;

pub const SCHEMA: &str = "pp-tth-nl1-v1";
/// real-part labels
pub const PART_NAMES: [&str; 2] = ["Re", "Im"];
pub const TAG: &str = "NL1v1";
/// maximum event line length in bytes, LF included (same limit as the qqlive-core event intake)
pub const MAX_LINE: usize = 4096;
/// contract constants (GeV)
pub const MT_NUM: i64 = 1733;
pub const MT_DEN: i64 = 10;
pub const MH_GEV: i64 = 125;
/// first issue of every packet: the status is diagnostic by construction, not because a gate failed
pub const PERMANENT_LIMITATION: &str = "permanent diagnostic: internal consistency gates only, no independent admission; no independent derivation of the q36 coefficients K, no independent physical C0 check at eps^+1; precision and quadrature uncertainties are model estimates, not certified bounds; the mixed8 fast shear chart is reviewed for supported interior events only";
/// q36 own-order bookkeeping gate (|all36 - sum of 24 units| / |all36| per order and part)
pub const Q36_SUM_BOUND: f64 = 1e-100;
/// Born, invariant and realization witnesses (relative)
pub const WITNESS_BOUND: f64 = 1e-90;
/// mixed8 quadrature/resolution gate, own order and own part, relative to max(|part|, near-zero floor)
pub const QUAD_BOUND: f64 = 1e-12;

pub fn mt_q() -> Rational {
    Rational::from((MT_NUM, MT_DEN))
}
pub fn h_q() -> Rational {
    let mh = Rational::from(MH_GEV);
    let mt = mt_q();
    (mh.clone() * &mh) / &(mt.clone() * &mt)
}

// ------------------------------------------------------------------ input
#[derive(Clone, Debug)]
pub struct LiveEvent {
    pub line_sha256: String,
    /// s, t13, t14, t23, t24 in units of m_t^2 (exact)
    pub inv: [Rational; 5],
    pub orientation: i32,
}

fn parse_rat_strict(tok: &str, what: &str) -> Result<Rational, String> {
    let (n, d) = tok.split_once('/').ok_or_else(|| format!("{what}: '{tok}' is not NUM/DEN"))?;
    let digits_ok = |s: &str| !s.is_empty() && s.len() <= 1000 && s.bytes().all(|b| b.is_ascii_digit());
    let nd = n.strip_prefix('-').unwrap_or(n);
    if !digits_ok(nd) || !digits_ok(d) {
        return Err(format!("{what}: '{tok}' malformed"));
    }
    let r = crate::q36::alg::parse_q(tok).map_err(|e| format!("{what}: {e}"))?;
    // canonical reduced form NUM/DEN with DEN > 0 (incl /1), no leading zeros, no '+', no -0
    let canon = if r.is_integer() { format!("{}/1", r) } else { format!("{}", r) };
    if canon != tok {
        return Err(format!("{what}: '{tok}' is not the reduced canonical form '{canon}'"));
    }
    Ok(r)
}

pub fn parse_line(input: &str) -> Result<LiveEvent, String> {
    if input.len() > MAX_LINE {
        return Err(format!("input: longer than {MAX_LINE} bytes"));
    }
    if !input.is_ascii() {
        return Err("input: not ASCII".into());
    }
    let body = input.strip_suffix('\n').ok_or("input: line must end with exactly one LF")?;
    if body.contains('\n') || body.contains('\r') {
        return Err("input: exactly one line (no CR, no extra lines)".into());
    }
    let toks: Vec<&str> = body.split(' ').collect();
    if toks.len() != 7 || toks.iter().any(|t| t.is_empty()) {
        return Err("input: need 7 tokens separated by single spaces".into());
    }
    if toks[0] != TAG {
        return Err(format!("input: first token must be {TAG}"));
    }
    let names = ["s", "t13", "t14", "t23", "t24"];
    let mut inv: Vec<Rational> = vec![];
    for (i, nm) in names.iter().enumerate() {
        inv.push(parse_rat_strict(toks[1 + i], nm)?);
    }
    let orientation = match toks[6] {
        "1" => 1,
        "-1" => -1,
        o => return Err(format!("orientation: '{o}' must be 1 or -1")),
    };
    Ok(LiveEvent { line_sha256: qp::sha_hex(input.as_bytes()), inv: [inv[0].clone(), inv[1].clone(), inv[2].clone(), inv[3].clone(), inv[4].clone()], orientation })
}

/// exact dimensionless dot products (units m_t^2) and the exact physical-region data
pub struct Kin {
    pub d: [[Rational; 5]; 5],
    pub h: Rational,
    /// x3^2, (x3 x4) and y4^2 in m_t^2 units (exact)
    pub x3sq: Rational,
    pub c34: Rational,
    pub y4sq: Rational,
    pub u: Rational,
}

fn half(x: Rational) -> Rational {
    x / &Rational::from(2)
}

pub fn kinematics(ev: &LiveEvent) -> Result<Kin, String> {
    let one = Rational::from(1);
    let two = Rational::from(2);
    let h = h_q();
    let [s, t13, t14, t23, t24] = ev.inv.clone();
    let a3 = half(one.clone() - &t13);
    let b3 = half(one.clone() - &t23);
    let a4 = half(one.clone() - &t14);
    let b4 = half(one.clone() - &t24);
    let a5 = half(s.clone()) - &a3 - &a4;
    let b5 = half(s.clone()) - &b3 - &b4;
    let pp5 = a5.clone() + &b5;
    let p34 = half(s.clone() - &(two.clone() * &pp5) + &h - &two);
    let p35 = a3.clone() + &b3 - &one - &p34;
    let p45 = a4.clone() + &b4 - &one - &p34;
    let z = Rational::zero();
    let d = [
        [z.clone(), half(s.clone()), a3.clone(), a4.clone(), a5.clone()],
        [half(s.clone()), z.clone(), b3.clone(), b4.clone(), b5.clone()],
        [a3.clone(), b3.clone(), one.clone(), p34.clone(), p35.clone()],
        [a4.clone(), b4.clone(), p34.clone(), one.clone(), p45.clone()],
        [a5.clone(), b5.clone(), p35.clone(), p45.clone(), h.clone()],
    ];
    // exact physical-region guards (fail closed, fixed order)
    if !(s > z) {
        return Err("physical: s <= 0".into());
    }
    for (nm, x) in [("p1.p3", &a3), ("p2.p3", &b3), ("p1.p4", &a4), ("p2.p4", &b4), ("p1.p5", &a5), ("p2.p5", &b5)] {
        if !(*x > z) {
            return Err(format!("physical: {nm} <= 0 (non-positive energy or collinear)"));
        }
    }
    let four = Rational::from(4);
    let x3sq = four.clone() * &a3 * &b3 / &s - &one;
    if !(x3sq > z) {
        return Err("physical: top transverse momentum squared <= 0".into());
    }
    let c34 = two.clone() * &(a3.clone() * &b4 + &(b3.clone() * &a4)) / &s - &p34;
    let y4sq = four.clone() * &a4 * &b4 / &s - &one - &(c34.clone() * &c34 / &x3sq);
    if !(y4sq > z) {
        return Err("physical: planar or unphysical event (y4^2 <= 0); orientation undefined".into());
    }
    // threshold s > (2 + sqrt h)^2  <=>  s-4-h > 0 and (s-4-h)^2 > 16 h
    let w = s.clone() - &four - &h;
    if !(w > z) || !(w.clone() * &w > Rational::from(16) * &h) {
        return Err("physical: below t tbar H threshold".into());
    }
    // Born propagator denominators (p3+p5)^2 - 1 = h + 2 p35, (p4+p5)^2 - 1
    for (nm, x) in [("t H", h.clone() + &(two.clone() * &p35)), ("tbar H", h.clone() + &(two.clone() * &p45))] {
        if x.is_zero() {
            return Err(format!("physical: vanishing {nm} Born denominator"));
        }
    }
    let u = two.clone() + &(two.clone() * &p34);
    Ok(Kin { d, h, x3sq, c34, y4sq, u })
}

/// q36 event (GeV units): exact dot products times m_t^2
pub fn q_event(kin: &Kin) -> QEvent {
    let mt = mt_q();
    let m2 = mt.clone() * &mt;
    let d = kin.d.clone().map(|r| r.map(|x| x * &m2));
    let mh = Rational::from(MH_GEV);
    QEvent { name: "NL1v1".into(), mt: mt.clone(), mh: mh.clone(), mh2: mh.clone() * &mh, p: None, d, route: "NL1v1 exact invariants".into(), scales: vec![("mu2=mt2".into(), "mt2".into(), m2)] }
}

/// exact rational -> Float at `p` bits (numerator and denominator converted separately, one rounded division)
pub fn ff(p: u32, x: &Rational) -> F {
    div(&Float::with_val(p, 0).from_rational(&Rational::from(x.numerator())), &Float::with_val(p, 0).from_rational(&Rational::from(x.denominator())))
}

/// decimal string -> Float at `p` bits, refusing malformed text
pub fn parse_float(s: &str, p: u32) -> Result<F, String> {
    let mut x = Float::parse(s, Some(p + 64)).map_err(|e| format!("float parse {s:?}: {e:?}"))?;
    x.set_prec(p);
    Ok(x)
}

/// explicit momenta at `wp` bits in GeV; frame: p1 +z, p2 -z, p3 px>0 py=0, sign(py4) = orientation
/// = sign det[p1;p2;p3;p4]. Returns 20 decimal strings (E,x,y,z per leg) with `digits` significant digits.
pub fn momenta(kin: &Kin, orientation: i32, wp: u32, digits: usize) -> Result<Vec<[String; 4]>, String> {
    let d = &kin.d;
    let sq = |x: &Rational| -> F { ff(wp, x).sqrt() };
    let rs = sq(&(d[0][1].clone() * &Rational::from(2)));
    let mt = ff(wp, &mt_q());
    let e = div(&rs, &f(wp, 2.0));
    let en = |a: &Rational, b: &Rational| div(&ff(wp, &(a.clone() + b)), &rs);
    let zz = |a: &Rational, b: &Rational| div(&ff(wp, &(b.clone() - a)), &rs);
    let e3 = en(&d[0][2], &d[1][2]);
    let z3 = zz(&d[0][2], &d[1][2]);
    let e4 = en(&d[0][3], &d[1][3]);
    let z4 = zz(&d[0][3], &d[1][3]);
    let x3 = sq(&kin.x3sq);
    let x4 = div(&ff(wp, &kin.c34), &x3);
    let y4a = sq(&kin.y4sq);
    let zero = f(wp, 0.0);
    let p1 = [e.clone(), zero.clone(), zero.clone(), e.clone()];
    let p2 = [e.clone(), zero.clone(), zero.clone(), sub(&zero, &e)];
    let p3 = [e3, x3, zero.clone(), z3];
    let det_for = |y: &F| -> F {
        let p4 = [e4.clone(), x4.clone(), y.clone(), z4.clone()];
        m8hpc::det4(&[p1.clone(), p2.clone(), p3.clone(), p4])
    };
    let dp = det_for(&y4a);
    if dp.is_zero() {
        return Err("orientation: det[p1..p4] numerically zero".into());
    }
    let pos = dp > zero;
    let y4 = if pos == (orientation > 0) { y4a } else { sub(&zero, &y4a) };
    let p4 = [e4, x4, y4, z4];
    let p5: Vec<F> = (0..4).map(|k| sub(&add(&p1[k], &p2[k]), &add(&p3[k], &p4[k]))).collect();
    let legs = [p1.to_vec(), p2.to_vec(), p3.to_vec(), p4.to_vec(), p5];
    Ok(legs.iter().map(|l| [0, 1, 2, 3].map(|k| fmt_sig(&mul(&l[k], &mt), digits))).collect())
}

/// decimal scientific string with `n - 1` significant digits ("0" for exact zero). rug counts significant digits;
/// the `n - 1` is kept unchanged from the earlier candidate so the kernel receives identical momentum strings.
pub fn fmt_sig(x: &F, n: usize) -> String {
    if x.is_zero() {
        "0".into()
    } else {
        format!("{:.*e}", n - 1, x)
    }
}

fn mdot(a: &[F; 4], b: &[F; 4]) -> F {
    sub(&mul(&a[0], &b[0]), &add(&add(&mul(&a[1], &b[1]), &mul(&a[2], &b[2])), &mul(&a[3], &b[3])))
}

/// Event-realization witness on the momenta actually handed to the kernel: recompute s, t13, t14, t23, t24 and the
/// five mass shells from the decimal strings at `p` bits, compare with the exact input (residuals relative to s),
/// and check sign det[p1;p2;p3;p4] = orientation. Returns (max relative residual, sign ok).
pub fn realization_witness(kin: &Kin, ev: &LiveEvent, mom: &[[String; 4]], p: u32) -> Result<(F, bool), String> {
    if mom.len() != 5 {
        return Err("realization: need 5 legs".into());
    }
    let mut v: Vec<[F; 4]> = vec![];
    for leg in mom {
        let mut c = vec![];
        for x in leg {
            c.push(parse_float(x, p)?);
        }
        v.push([c[0].clone(), c[1].clone(), c[2].clone(), c[3].clone()]);
    }
    let m2 = ff(p, &(mt_q() * &mt_q()));
    let sx = ff(p, &ev.inv[0]);
    let vs = |a: &[F; 4], b: &[F; 4], sg: bool| -> [F; 4] { [0, 1, 2, 3].map(|k| if sg { add(&a[k], &b[k]) } else { sub(&a[k], &b[k]) }) };
    let mut worst = f(p, 0.0);
    let mut upd = |num: F, exact: &Rational| {
        let r = div(&sub(&div(&num, &m2), &ff(p, exact)).fabs(), &sx);
        if r > worst {
            worst = r;
        }
    };
    upd(mdot(&vs(&v[0], &v[1], true), &vs(&v[0], &v[1], true)), &ev.inv[0]);
    let pairs = [(0usize, 2usize, 1usize), (0, 3, 2), (1, 2, 3), (1, 3, 4)];
    for (i, j, k) in pairs {
        let q = vs(&v[i], &v[j], false);
        upd(mdot(&q, &q), &ev.inv[k]);
    }
    let shells = [Rational::zero(), Rational::zero(), Rational::from(1), Rational::from(1), kin.h.clone()];
    for (i, sh) in shells.iter().enumerate() {
        upd(mdot(&v[i], &v[i]), sh);
    }
    // momentum conservation (p5 was built as p1+p2-p3-p4 before rounding to decimal)
    let e0 = v[0][0].clone();
    for k in 0..4 {
        let c = sub(&add(&v[0][k], &v[1][k]), &add(&add(&v[2][k], &v[3][k]), &v[4][k]));
        let r = div(&div(&c.fabs(), &e0), &sx);
        if r > worst {
            worst = r;
        }
    }
    let det = m8hpc::det4(&[v[0].clone(), v[1].clone(), v[2].clone(), v[3].clone()]);
    let zero = f(p, 0.0);
    let sign_ok = !det.is_zero() && ((det > zero) == (ev.orientation > 0));
    Ok((worst, sign_ok))
}

// ------------------------------------------------------------------ engine (event-independent setup)
/// mixed8 engine settings
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MixedCfg {
    /// m8fast FastKernel: working precision (bits) and tanh-sinh level J; level J-1 from the same pass gives the
    /// resolution estimate 2|v_J - v_{J-1}|
    Fast { prec: u32, j: u32 },
    /// m8hpc deformed Gauss-Legendre kernel (legacy slow integral, comparison control only): precision, base and
    /// alternative grids (n_tri, n_heavy); quadrature estimate |base - alternative|
    Slow { prec: u32, base: (usize, usize), alt: (usize, usize) },
}

/// Precision and engine settings. All settings are declared here; none is chosen from a comparison with
/// reference values.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EngineCfg {
    pub label: &'static str,
    /// q36 working precision (bits)
    pub q_prec: u32,
    pub mixed: MixedCfg,
    /// FastKernel mutation (adverse controls only; must be detected). `Mutation::None` in every declared setting.
    pub mutation: Mutation,
}
impl EngineCfg {
    /// production: q36 at 448 bits; mixed8 FastKernel at the registered (p = 320, J = 7) fallback. The frozen
    /// (p, J) selector of the fast kernel's protocol passed no candidate (UNMET, kept); the fallback is used.
    pub const PRODUCTION: EngineCfg = EngineCfg { label: "production", q_prec: 448, mixed: MixedCfg::Fast { prec: 320, j: 7 }, mutation: Mutation::None };
    /// q36 at 320 bits (kept outcome: the 1e-100 own-order gate is out of reach), mixed8 as production
    pub const REFERENCE_320: EngineCfg = EngineCfg { label: "reference320", q_prec: 320, mixed: MixedCfg::Fast { prec: 320, j: 7 }, mutation: Mutation::None };
    /// precision and level control (p + 128, J + 1)
    pub const CONTROL_PREC: EngineCfg = EngineCfg { label: "control-prec", q_prec: 640, mixed: MixedCfg::Fast { prec: 448, j: 8 }, mutation: Mutation::None };
    /// precision-only control: same mixed8 level J = 7 (same nodes) as production, p + 128, q36 640 bits
    pub const CONTROL_PREC_P: EngineCfg = EngineCfg { label: "control-prec-p", q_prec: 640, mixed: MixedCfg::Fast { prec: 448, j: 7 }, mutation: Mutation::None };
    /// 256-bit control: expected to fail exactly the gates whose bounds (1e-90, 1e-100) lie below 256-bit
    /// resolution: Born witness, event realization invariants, kernel invariants s and u, q36 own-order (kept failure)
    pub const CONTROL_256: EngineCfg = EngineCfg { label: "control-256", q_prec: 256, mixed: MixedCfg::Fast { prec: 256, j: 7 }, mutation: Mutation::None };
    /// legacy slow integral (m8hpc deformed contours, earlier release grids) on identical momenta; comparison only
    pub const SLOW_PRODUCTION: EngineCfg = EngineCfg { label: "slow-production", q_prec: 448, mixed: MixedCfg::Slow { prec: 320, base: (384, 512), alt: (256, 384) }, mutation: Mutation::None };
    pub const ALL: [EngineCfg; 6] = [Self::PRODUCTION, Self::REFERENCE_320, Self::CONTROL_PREC, Self::CONTROL_PREC_P, Self::CONTROL_256, Self::SLOW_PRODUCTION];
    pub fn by_label(s: &str) -> Option<EngineCfg> {
        Self::ALL.iter().find(|c| c.label == s).copied()
    }
    /// mixed8 working precision (bits)
    pub fn m_prec(&self) -> u32 {
        match self.mixed {
            MixedCfg::Fast { prec, .. } | MixedCfg::Slow { prec, .. } => prec,
        }
    }
    /// the same settings with a FastKernel mutation (adverse controls)
    pub fn with_mutation(mut self, m: Mutation) -> EngineCfg {
        self.mutation = m;
        self
    }
    pub fn describe(&self) -> String {
        let m = match self.mixed {
            MixedCfg::Fast { prec, j } => format!("mixed8 fast shear chart {prec} bits, level J {j} with J-1 resolution estimate"),
            MixedCfg::Slow { prec, base, alt } => format!("mixed8 slow m8hpc {prec} bits, n_tri {} n_heavy {}, alternative n_tri {} n_heavy {}", base.0, base.1, alt.0, alt.1),
        };
        let mu = if self.mutation == Mutation::None { String::new() } else { format!("; MUTATION {:?}", self.mutation) };
        format!("{} (q36 {} bits; {m}{mu})", self.label, self.q_prec)
    }
}

/// mixed8 kernel of an engine
pub enum MixedEngine {
    Fast(FastKernel),
    Slow { base: Kernel, alt: Kernel },
}

/// Reusable initialized context: event-independent setup (q36 coefficient algebra and tables, mixed8 kernel
/// constants, quadrature rules and series tables). Holds no event data; build once, evaluate many events.
pub struct Engine {
    pub cfg: EngineCfg,
    pub q: qp::Setup,
    pub mixed: MixedEngine,
    /// derived at setup from the exact coefficient atoms: every unit has K_{-4} == 0 exactly
    pub q36_km4_zero: bool,
    pub setup_s: f64,
}

impl Engine {
    pub fn new(c: &EngineCfg) -> Result<Engine, String> {
        let t = Instant::now();
        let q = qp::setup(c.q_prec, false)?;
        let mixed = match c.mixed {
            MixedCfg::Fast { prec, j } => {
                if !(2..=12).contains(&j) || !(128..=2048).contains(&prec) {
                    return Err(format!("settings: fast kernel prec {prec} / level {j} outside the supported range"));
                }
                let mut fc = FastCfg::production(prec, j);
                fc.mutate = c.mutation;
                MixedEngine::Fast(FastKernel::new(fc))
            }
            MixedCfg::Slow { prec, base, alt } => {
                if c.mutation != Mutation::None {
                    return Err("settings: mutations apply to the fast kernel only".into());
                }
                let mk = |n: (usize, usize)| {
                    let mut cfg = Config::base();
                    cfg.prec = prec;
                    cfg.n_tri = n.0;
                    cfg.n_heavy = n.1;
                    Kernel::new(cfg)
                };
                MixedEngine::Slow { base: mk(base), alt: mk(alt) }
            }
        };
        let q36_km4_zero = q.units.iter().all(|u| u.exact.first().map(|a| a.is_zero()).unwrap_or(false));
        Ok(Engine { cfg: *c, q, mixed, q36_km4_zero, setup_s: t.elapsed().as_secs_f64() })
    }
    /// the production context
    pub fn production() -> Result<Engine, String> {
        Engine::new(&EngineCfg::PRODUCTION)
    }
}

static ENGINE: OnceLock<Result<Engine, String>> = OnceLock::new();
/// the process-wide production engine (built once on first use; holds no event data)
pub fn engine() -> Result<&'static Engine, String> {
    ENGINE.get_or_init(|| Engine::new(&EngineCfg::PRODUCTION)).as_ref().map_err(|e| e.clone())
}

// ------------------------------------------------------------------ gates and budgets
#[derive(Clone, Debug)]
pub struct Gate {
    pub name: String,
    /// "q36", "mixed8" or "both"
    pub role: &'static str,
    pub pass: bool,
    pub residual: String,
    pub bound: String,
}
impl Gate {
    fn new(name: &str, role: &'static str, pass: bool, residual: String, bound: String) -> Gate {
        Gate { name: name.into(), role, pass, residual, bound }
    }
    pub fn issue(&self) -> String {
        format!("gate failed: {} (residual {} vs bound {})", self.name, self.residual, self.bound)
    }
}

/// one real component (Re or Im of one eps order) with its separate uncertainty budget (unrounded)
#[derive(Clone, Debug)]
pub struct Part {
    pub value: F,
    /// quadrature estimate |base - alternative|; zero for q36 (no quadrature); None if unavailable
    pub quad: Option<F>,
    /// precision model estimate
    pub prec: F,
    /// exact quantization residual of the printed value
    pub quant: F,
    /// |value| below the near-zero floor: the reported uncertainty is at least |value|
    pub near_zero: bool,
    /// exact zero derived structurally (all budgets zero, printed "0")
    pub structural_zero: bool,
    pub printed: String,
}
impl Part {
    /// total uncertainty quad + prec + quant (near-zero: at least |value|); None if the quadrature estimate is missing
    pub fn total(&self) -> Option<F> {
        if self.structural_zero {
            return Some(f(self.value.prec(), 0.0));
        }
        let q = self.quad.as_ref()?;
        let t = add(&add(q, &self.prec), &self.quant);
        Some(if self.near_zero { maxf(t, self.value.fabs()) } else { t })
    }
}

pub struct RoleEval {
    pub role: &'static str,
    pub ids: BTreeMap<String, String>,
    pub method: String,
    pub notes: Vec<String>,
    /// [order -4..0][0 = Re, 1 = Im]
    pub coeffs: Vec<[Part; 2]>,
}

pub struct Evaluation {
    pub event_sha256: String,
    pub cfg: EngineCfg,
    pub q36: RoleEval,
    pub mixed8: RoleEval,
    pub gates: Vec<Gate>,
    /// per-part residual records for the report
    pub residuals: Vec<(String, String)>,
    /// q36 exact rational Born overlap 2<B|B> summed over both sides (same normalization as the kernel's born2)
    pub born_exact: Rational,
    pub stages: Vec<(String, f64)>,
}

fn maxf(a: F, b: F) -> F {
    if b > a {
        b
    } else {
        a
    }
}
fn sci(x: &F) -> String {
    if x.is_zero() {
        "0".into()
    } else {
        format!("{:.3e}", x)
    }
}
fn pow2neg(n: u32, p: u32) -> F {
    m8hpc::util::pow2neg(n, p)
}
fn pow2(n: u32, p: u32) -> F {
    div(&f(p, 1.0), &pow2neg(n, p))
}

/// print a value with 34 significant digits and return the exact quantization residual |x - printed|.
/// (numerica/rug format precision counts significant digits: `{:.34e}` prints 34.)
pub fn fmt_value(x: &F) -> Result<(String, F), String> {
    if !(x == x) {
        return Err("value is NaN".into());
    }
    if x.is_zero() {
        return Ok(("0".into(), f(x.prec(), 0.0)));
    }
    let s = format!("{:.34e}", x);
    strict::check_decimal(&s).map_err(|e| format!("value {e}"))?;
    let y = parse_float(&s, x.prec() + 64)?;
    let d = sub(&y, x).fabs();
    Ok((s, d))
}

/// Round a nonnegative uncertainty OUTWARD to 3 significant digits. The input is first inflated by 2^-(p-8)
/// to cover its own rounding; the printed decimal is checked to be >= the inflated value at p+64 bits and bumped by
/// one unit of the last digit if needed (9.99 -> 1.00e+1 carries into the exponent).
pub fn round_up_3(x: &F) -> Result<String, String> {
    if !(x == x) {
        return Err("uncertainty is NaN".into());
    }
    let p = x.prec();
    let zero = f(p, 0.0);
    if *x < zero {
        return Err("negative uncertainty".into());
    }
    if x.is_zero() {
        return Ok("0".into());
    }
    let xi = mul(&{
        let mut y = x.clone();
        y.set_prec(p + 64);
        y
    }, &add(&f(p + 64, 1.0), &pow2neg(p.saturating_sub(8).max(8), p + 64)));
    // rug precision = significant digits: three
    let s = format!("{:.3e}", xi);
    strict::check_decimal(&s).map_err(|e| format!("uncertainty {e}"))?;
    let (mant, exp) = s.split_once(['e', 'E']).unwrap_or((s.as_str(), "0"));
    let mut ex: i64 = exp.parse().map_err(|_| "uncertainty: exponent")?;
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit()).collect();
    if digits.len() != 3 || mant.starts_with('-') {
        return Err(format!("uncertainty: unexpected mantissa {mant:?}"));
    }
    let mut m: u32 = digits.parse().map_err(|_| "uncertainty: mantissa")?;
    for _ in 0..3 {
        let cand = format!("{}.{:02}e{}", m / 100, m % 100, ex);
        let y = parse_float(&cand, p + 64)?;
        if y >= xi {
            strict::check_decimal(&cand)?;
            return Ok(cand);
        }
        m += 1;
        if m == 1000 {
            m = 100;
            ex += 1;
        }
    }
    Err("uncertainty: outward rounding did not converge".into())
}

// ------------------------------------------------------------------ evaluation
/// Evaluate both roles for one event line from one shared preparation.
pub fn evaluate_full(en: &Engine, input: &str) -> Result<Evaluation, String> {
    let mut st = vec![];
    let mut gates: Vec<Gate> = vec![];
    let mut residuals: Vec<(String, String)> = vec![];
    let t = Instant::now();
    let ev = parse_line(input)?;
    let kin = kinematics(&ev)?;
    let qev = q_event(&kin);
    st.push(("parse_exact_kinematics".to_string(), t.elapsed().as_secs_f64()));

    // ---------------- q36
    let t = Instant::now();
    let p = en.q.prec;
    let mus: Vec<(&str, Rational)> = qev.scales.iter().map(|(l, _, x)| (l.as_str(), x.clone())).collect();
    let qr = qp::evaluate(&en.q, &qev, &mus, qp::Mut::None, false);
    let tab = qr.charts.get("mu2=mt2|exp").ok_or("q36: chart mu2=mt2|exp missing")?;
    let all36 = tab.get("group:all36").ok_or("q36: group all36 missing")?;
    // explicit unit sum with explicitly rounded additions (independent association from the group tables)
    let mut usum: Vec<[F; 2]> = (0..5).map(|_| [f(p, 0.0), f(p, 0.0)]).collect();
    let mut uabs: Vec<[F; 2]> = (0..5).map(|_| [f(p, 0.0), f(p, 0.0)]).collect();
    let mut nunits = 0usize;
    for u in &en.q.units {
        let s = tab.get(&format!("unit:{}", u.key)).ok_or("q36: unit missing")?;
        nunits += 1;
        for k in 0..5 {
            usum[k][0] = add(&usum[k][0], &s[k].re);
            usum[k][1] = add(&usum[k][1], &s[k].im);
            uabs[k][0] = add(&uabs[k][0], &s[k].re.fabs());
            uabs[k][1] = add(&uabs[k][1], &s[k].im.fabs());
        }
    }
    if nunits != qp::N_GROUPED_UNITS {
        return Err(format!("q36: {nunits} units, expected {}", qp::N_GROUPED_UNITS));
    }
    let qeps = pow2neg(p - 32, p);
    let nu = fi(p, nunits as i64);
    let mut worst_sum = f(p, 0.0);
    let mut sum_ok = true;
    let mut zero_ok = true;
    let mut zero_msgs = vec![];
    let mut q_coefs: Vec<[Part; 2]> = vec![];
    for k in 0..5 {
        let order = k as i32 - 4;
        let vals = [all36[k].re.clone(), all36[k].im.clone()];
        let mut parts = vec![];
        for j in 0..2 {
            let part = ["Re", "Im"][j];
            let x = &vals[j];
            if !(x == x) {
                return Err(format!("q36 order {order} {part}: NaN"));
            }
            // own-order bookkeeping residual
            let d = sub(x, &usum[k][j]).fabs();
            let r = if x.is_zero() {
                if d.is_zero() {
                    f(p, 0.0)
                } else {
                    sum_ok = false;
                    f(p, 1.0)
                }
            } else {
                div(&d, &x.fabs())
            };
            if !(r <= f(p, Q36_SUM_BOUND)) {
                sum_ok = false;
            }
            residuals.push((format!("q36 order {order} {part} |all36-sum units|/|all36|"), sci(&r)));
            if r > worst_sum {
                worst_sum = r.clone();
            }
            // derived exact-zero pattern
            let expect_zero = en.q36_km4_zero && (order == -4 || (order == -3 && j == 1));
            if expect_zero != x.is_zero() {
                zero_ok = false;
                zero_msgs.push(format!("order {order} {part}: computed exact zero {} vs derived {}", x.is_zero(), expect_zero));
            }
            let structural = expect_zero && x.is_zero();
            let (printed, quant) = fmt_value(x)?;
            let prec = if structural { f(p, 0.0) } else { mul(&mul(&qeps, &nu), &uabs[k][j]) };
            parts.push(Part { value: x.clone(), quad: Some(f(p, 0.0)), prec, quant, near_zero: false, structural_zero: structural, printed });
        }
        let im = parts.pop().unwrap();
        let re = parts.pop().unwrap();
        q_coefs.push([re, im]);
    }
    gates.push(Gate::new("q36 own-order unit sum equals all36", "q36", sum_ok, sci(&worst_sum), format!("{Q36_SUM_BOUND:e}")));
    gates.push(Gate::new("q36 derived exact-zero pattern", "q36", zero_ok && en.q36_km4_zero, if zero_msgs.is_empty() { "0".into() } else { zero_msgs.join("; ") }, "exact".into()));
    st.push(("q36_exact_born_and_series".to_string(), t.elapsed().as_secs_f64()));

    // ---------------- mixed8
    let t = Instant::now();
    let pm = en.cfg.m_prec();
    let fast = matches!(en.mixed, MixedEngine::Fast(_));
    let digits = ((pm + 64) as f64 * 0.30103) as usize + 8;
    let mom = momenta(&kin, ev.orientation, pm + 128, digits)?;
    // binary64 binding words, rounded exactly as the kernel checks its high inputs: the fast kernel re-checks every
    // word against the 320-bit parse at any working precision; the slow kernel uses its own precision
    let wp = if fast { 320 } else { pm };
    let word = |s: &str| -> Result<u64, String> {
        let pz = |t: &str| Float::parse(t, Some(wp + 64)).map_err(|e| format!("{e:?}"));
        let mut x = if let Some((a, b)) = s.split_once('/') { div(&pz(a)?, &pz(b)?) } else { pz(s)? };
        x.set_prec(wp);
        Ok(x.to_f64().to_bits())
    };
    let mt_s = format!("{MT_NUM}/{MT_DEN}");
    let mh_s = format!("{MH_GEV}");
    let mut words = [[0u64; 4]; 5];
    for i in 0..5 {
        for k in 0..4 {
            words[i][k] = word(&mom[i][k])?;
        }
    }
    let inp = EventInput { label: "NL1v1".into(), kind: InputKind::High, mt_word: word(&mt_s)?, mh_word: word(&mh_s)?, words, high_mt: Some(mt_s), high_mh: Some(mh_s), high_mom: Some(mom.clone()), p5_mode: 0 };
    let (rw, sign_ok) = realization_witness(&kin, &ev, &mom, pm)?;
    gates.push(Gate::new("event realization: invariants, shells, conservation", "mixed8", rw <= f(pm, WITNESS_BOUND), sci(&rw), format!("{WITNESS_BOUND:e}")));
    gates.push(Gate::new("event realization: sign det[p1..p4] = orientation", "mixed8", sign_ok, if sign_ok { "0".into() } else { "sign mismatch".into() }, "exact".into()));
    st.push(("mixed8_momenta_and_realization".to_string(), t.elapsed().as_secs_f64()));
    // (level J or base grid, level J-1 or alternative grid, factor of the resolution estimate)
    let (ob, oa, qfac): (Output, Result<Output, Vec<String>>, i64) = match &en.mixed {
        MixedEngine::Fast(k) => {
            let t = Instant::now();
            let fo = k.eval(&inp).map_err(|e| format!("mixed8 fast kernel refused: {}", e.join("; ")))?;
            st.push(("mixed8_fast_kernel_two_levels".to_string(), t.elapsed().as_secs_f64()));
            for (n, x) in [("born", fo.born_s), ("numerators", fo.numer_s), ("triangle_chart", fo.chart_s), ("heavy", fo.heavy_s), ("assembly_two_levels", fo.assembly_s)] {
                st.push((format!("  mixed8_fast_{n}"), x));
            }
            (fo.out, Ok(fo.out_lo), 2)
        }
        MixedEngine::Slow { base, alt } => {
            let t = Instant::now();
            let ob = base.eval(&inp).map_err(|e| format!("mixed8 kernel refused: {}", e.join("; ")))?;
            st.push(("mixed8_base_kernel".to_string(), t.elapsed().as_secs_f64()));
            let t = Instant::now();
            let oa = alt.eval(&inp);
            st.push(("mixed8_alternative_quadrature_kernel".to_string(), t.elapsed().as_secs_f64()));
            (ob, oa, 1)
        }
    };
    let t = Instant::now();
    let ci = m8hpc::CHARTS.iter().position(|c| *c == "mu2=mt2|HV|exp").ok_or("mixed8 chart missing")?;
    let ri = |n: &str| m8hpc::ROWS.iter().position(|r| *r == n).ok_or_else(|| format!("mixed8 row {n} missing"));
    // completeness and finiteness of every chart, row and order at both levels (before any value is used)
    let finite = |x: &F| x == x && mul(x, &f(x.prec(), 0.0)).is_zero();
    let shape_ok = |o: &Output| o.charts.len() == m8hpc::CHARTS.len() && o.charts.iter().all(|c| c.len() == m8hpc::ROWS.len() && c.iter().all(|r| r.len() == 5 && r.iter().all(|z| finite(&z.re) && finite(&z.im))));
    let lv_ok = shape_ok(&ob) && finite(&ob.born2) && finite(&ob.s) && finite(&ob.u);
    if !lv_ok {
        return Err("mixed8: incomplete or non-finite kernel output (level J / base grid)".into());
    }
    let lo_ok = match &oa {
        Ok(o) => shape_ok(o),
        Err(_) => false,
    };
    gates.push(Gate::new(if fast { "mixed8 both levels complete and finite" } else { "mixed8 both grids complete and finite" }, "mixed8", lo_ok, if lo_ok { "ok".into() } else { "second level unavailable or non-finite".into() }, "complete".into()));
    let rows = &ob.charts[ci];
    let (tot, vp, ta, tb) = (&rows[ri("total")?], &rows[ri("VP")?], &rows[ri("TRI_A")?], &rows[ri("TRI_B")?]);
    let bnd = pow2neg(pm - 40, pm);
    let kernel_gates = |c: &m8hpc::Ctl, pre: &str| -> Vec<Gate> {
        let viol_name = if fast { "shear chart linearity" } else { "contour zero violations" };
        let mut g = vec![];
        for (n, r, b, pass) in [
            ("structural zeros at orders -4,-3".to_string(), if c.struct_zero_ok { "0".to_string() } else { "nonzero".into() }, "exact".to_string(), c.struct_zero_ok),
            ("analytic eps^-2 Re".to_string(), sci(&c.lead_pole_rel_re), sci(&bnd), c.lead_pole_rel_re <= bnd),
            ("analytic eps^-2 Im (relative to |Re|)".to_string(), sci(&c.lead_pole_rel_im), sci(&bnd), c.lead_pole_rel_im <= bnd),
            ("triangle A UV cancellation".to_string(), sci(&c.tri_uv_rel[0]), sci(&bnd), c.tri_uv_rel[0] <= bnd),
            ("triangle B UV cancellation".to_string(), sci(&c.tri_uv_rel[1]), sci(&bnd), c.tri_uv_rel[1] <= bnd),
            ("heavy H0 = 1/6".to_string(), sci(&c.heavy_h0_dev), sci(&bnd), c.heavy_h0_dev <= bnd),
            ("heavy Im H1 analytic".to_string(), sci(&c.heavy_imh1_dev), "1e-25".to_string(), c.heavy_imh1_dev <= f(pm, 1e-25)),
            (viol_name.to_string(), format!("{}", c.viol), "0".to_string(), c.viol == 0),
        ] {
            g.push(Gate::new(&format!("{pre}{n}"), "mixed8", pass, r, b));
        }
        g
    };
    gates.extend(kernel_gates(&ob.ctl, "mixed8 "));
    if let Ok(o) = &oa {
        gates.extend(kernel_gates(&o.ctl, if fast { "mixed8 level J-1 " } else { "mixed8 alternative grid " }));
    }
    // Born witness: q36 exact rational overlap vs mixed8 numeric Clifford traces on the explicit momenta
    let born_exact = qr.ov_exact[0].clone() + &qr.ov_exact[1];
    let qb = ff(pm + 64, &born_exact);
    let rb = div(&sub(&qb, &ob.born2).fabs(), &qb.fabs());
    gates.push(Gate::new("Born witness q36 exact vs mixed8 numeric", "both", rb <= f(pm, WITNESS_BOUND), sci(&rb), format!("{WITNESS_BOUND:e}")));
    // invariant witness: kernel s and u vs exact
    let m2 = ff(pm, &(mt_q() * &mt_q()));
    for (nm, kv, ex) in [("s", &ob.s, ff(pm, &(kin.d[0][1].clone() * &Rational::from(2)))), ("u", &ob.u, ff(pm, &kin.u))] {
        let r = div(&sub(kv, &mul(&ex, &m2)).fabs(), &mul(&ex, &m2));
        gates.push(Gate::new(&format!("mixed8 kernel invariant {nm}"), "mixed8", r <= f(pm, WITNESS_BOUND), sci(&r), format!("{WITNESS_BOUND:e}")));
    }
    let alt_rows: Option<&Vec<MC>> = match &oa {
        Ok(o) if lo_ok => Some(&o.charts[ci][ri("total")?]),
        Ok(_) => None,
        Err(e) => {
            gates.push(Gate::new("mixed8 alternative quadrature available", "mixed8", false, format!("refused: {}", e.join("; ")), "available".into()));
            None
        }
    };
    let qf = fi(pm, qfac);
    let mut m_notes = vec![];
    if let MixedCfg::Fast { prec, j } = en.cfg.mixed {
        m_notes.push(format!("mixed8 fast settings p={prec} J={j}; the fast kernel's frozen (p,J) selector passed no candidate (UNMET kept), production uses the registered (320,7) fallback"));
    } else {
        m_notes.push("mixed8 legacy slow m8hpc control engine (comparison only)".to_string());
    }
    let mut m_coefs: Vec<[Part; 2]> = vec![];
    let mut worst_quad = f(pm, 0.0);
    let mut quad_ok = true;
    let mut cond_ok = true;
    let mut worst_cond = f(pm, 0.0);
    let mut struct_ok = true;
    let mut unexpected_near_zero = vec![];
    for k in 0..5 {
        let order = k as i32 - 4;
        let x = &tot[k];
        let sabs = add(&add(&vp[k].abs(), &ta[k].abs()), &add(&tb[k].abs(), &x.abs()));
        let prec_e = mul(&bnd, &sabs);
        let floor = mul(&fi(pm, 16), &prec_e);
        let xabs = x.abs();
        // complex conditioning (as before) and per-part conditioning below
        if !xabs.is_zero() {
            let cc = div(&sabs, &xabs);
            if cc > worst_cond {
                worst_cond = cc.clone();
            }
            if cc > pow2(pm - 120, pm) {
                cond_ok = false;
            }
        }
        let mut parts: Vec<Part> = vec![];
        for j in 0..2 {
            let part = ["Re", "Im"][j];
            let v = if j == 0 { &x.re } else { &x.im };
            if !(v == v) {
                return Err(format!("mixed8 order {order} {part}: NaN"));
            }
            let va: Option<F> = alt_rows.map(|a| if j == 0 { a[k].re.clone() } else { a[k].im.clone() });
            let (printed, quant) = fmt_value(v)?;
            if order <= -3 {
                // structural zeros: exact in both grids
                let alt_zero = va.as_ref().map(|a| a.is_zero()).unwrap_or(false);
                let ok = v.is_zero() && alt_zero;
                if !ok {
                    struct_ok = false;
                }
                parts.push(Part { value: v.clone(), quad: if ok { Some(f(pm, 0.0)) } else { None }, prec: f(pm, 0.0), quant, near_zero: false, structural_zero: ok, printed });
                continue;
            }
            let quad = va.as_ref().map(|a| mul(&qf, &sub(v, a).fabs()));
            let near_zero = v.fabs() <= floor;
            if near_zero {
                if order == -2 && j == 1 {
                    m_notes.push(format!("order -2 Im is analytically zero; computed residue {} kept with uncertainty >= |value|", sci(v)));
                } else {
                    unexpected_near_zero.push(format!("order {order} {part}"));
                }
            } else {
                let pa = |z: &MC| if j == 0 { z.re.fabs() } else { z.im.fabs() };
                let ps = add(&add(&pa(&vp[k]), &pa(&ta[k])), &pa(&tb[k]));
                let cc = div(&ps, &v.fabs());
                if cc > worst_cond {
                    worst_cond = cc.clone();
                }
                if cc > pow2(pm - 120, pm) {
                    cond_ok = false;
                }
            }
            if let Some(q) = &quad {
                let den = maxf(v.fabs(), floor.clone());
                let rq = div(q, &den);
                residuals.push((format!("mixed8 order {order} {part} {}/max(|value|,floor)", if fast { "2|J-(J-1)|" } else { "|base-alt|" }), sci(&rq)));
                if rq > worst_quad {
                    worst_quad = rq.clone();
                }
                if rq > f(pm, QUAD_BOUND) {
                    quad_ok = false;
                }
            }
            parts.push(Part { value: v.clone(), quad, prec: prec_e.clone(), quant, near_zero, structural_zero: false, printed });
        }
        let im = parts.pop().unwrap();
        let re = parts.pop().unwrap();
        m_coefs.push([re, im]);
    }
    gates.push(Gate::new("mixed8 exact structural zeros in both grids at orders -4,-3", "mixed8", struct_ok, if struct_ok { "0".into() } else { "nonzero".into() }, "exact".into()));
    if alt_rows.is_some() {
        gates.push(Gate::new(if fast { "mixed8 resolution 2|J-(J-1)| own order and part" } else { "mixed8 quadrature own order and part" }, "mixed8", quad_ok, sci(&worst_quad), format!("{QUAD_BOUND:e}")));
    }
    gates.push(Gate::new("mixed8 conditioning sum|parts|/|total| (complex and per part)", "mixed8", cond_ok, sci(&worst_cond), sci(&pow2(pm - 120, pm))));
    gates.push(Gate::new("mixed8 no unexpected near-zero component", "mixed8", unexpected_near_zero.is_empty(), if unexpected_near_zero.is_empty() { "none".into() } else { unexpected_near_zero.join(", ") }, "none".into()));
    st.push(("assembly_checks".to_string(), t.elapsed().as_secs_f64()));

    let q_ids: BTreeMap<String, String> = qp::REG.iter().map(|r| (r.1.to_string(), r.2.to_string())).collect();
    let m_ids: BTreeMap<String, String> = m8hpc::GROUP_IDS.iter().map(|(n, i)| (n.to_string(), i.to_string())).collect();
    let cfgd = en.cfg.describe();
    let q_role = RoleEval {
        role: "q36",
        ids: q_ids,
        method: format!(
            "DIAGNOSTIC. Exact live event: NL1v1 invariants -> exact rational dot products (h = 125^2/(1733/10)^2 exact); Born overlaps <B|B_t>, <B|B_tbar> exact rational traces; 24 grouped units from the exact coefficient algebra of the committed tables qqbar-incoming-nonabelian/coeffs.json and qqbar-light-gluon-polarization14/forms.json (compiled in, SHA-256 checked); value = 2<B|B_side>/(16pi^2)^2 K(eps) exp(2 eps(ln(mt^2/s)+i pi)) e^(2 gE eps) at {p} bits; group sum all36, bare HV, exp measure, mu=mt, GeV^-2. Settings {cfgd}. Uncertainty = precision model 2^-(p-32) x n_units x sum|unit| + exact print quantization, rounded outward to 3 digits; derived exact zeros carry 0."
        ),
        notes: vec![],
        coeffs: q_coefs,
    };
    let m_method = match en.cfg.mixed {
        MixedCfg::Fast { .. } => format!(
            "DIAGNOSTIC. Exact live event: NL1v1 invariants -> CM momenta at {} bits from exact squared components -> m8fast kernel (m8hpc physics: HV Feynman gauge, contracted analytic traces, light bubble x [heavy bubble + top-loop triangles both orientations]; both triangle orientations from one real shear chart via the exact Feynman-parameter permutation x0<->x1, exact one-coordinate primitives, nested tanh-sinh split at vertices and edge zeros; heavy bubble real-axis tanh-sinh with exact -i0 logs) at {pm} bits; group sum of 8 IDs, bare HV, exp measure, mu=mt, GeV^-2. Settings {cfgd}. Uncertainty = resolution 2|level J - level J-1| through the full assembly + precision model 2^-(p-40) x sum|parts| + exact print quantization, rounded outward to 3 digits; near-zero parts carry >= |value|.",
            pm + 128
        ),
        MixedCfg::Slow { .. } => format!(
            "DIAGNOSTIC legacy control. Exact live event: NL1v1 invariants -> CM momenta at {} bits from exact squared components -> m8hpc kernel (HV Feynman gauge, contracted analytic traces, light bubble x [heavy bubble + top-loop triangles both orientations], deformed Gauss-Legendre Feynman-parameter integration) at {pm} bits; group sum of 8 IDs, bare HV, exp measure, mu=mt, GeV^-2. Settings {cfgd}. Uncertainty = quadrature |base - alternative grid| + precision model 2^-(p-40) x sum|parts| + exact print quantization, rounded outward to 3 digits; near-zero parts carry >= |value|.",
            pm + 128
        ),
    };
    let m_role = RoleEval {
        role: "mixed8",
        ids: m_ids,
        method: m_method,
        notes: m_notes,
        coeffs: m_coefs,
    };
    Ok(Evaluation { event_sha256: ev.line_sha256, cfg: en.cfg, q36: q_role, mixed8: m_role, gates, residuals, born_exact, stages: st })
}

impl Evaluation {
    pub fn failed_gates(&self) -> Vec<&Gate> {
        self.gates.iter().filter(|g| !g.pass).collect()
    }
    fn issues_for(&self, r: &RoleEval) -> Vec<String> {
        let mut v = vec![PERMANENT_LIMITATION.to_string()];
        for g in self.gates.iter().filter(|g| !g.pass && (g.role == r.role || g.role == "both")) {
            v.push(g.issue());
        }
        v.extend(r.notes.iter().cloned());
        v
    }
    /// strict compact packet for one role (keys in contract order; refuses malformed numbers)
    pub fn packet(&self, r: &RoleEval) -> Result<String, String> {
        let mut coeffs: Vec<[Option<String>; 4]> = vec![];
        for (k, c) in r.coeffs.iter().enumerate() {
            let mut row: [Option<String>; 4] = [Some(c[0].printed.clone()), Some(c[1].printed.clone()), None, None];
            for j in 0..2 {
                row[2 + j] = match c[j].total() {
                    Some(e) => Some(round_up_3(&e).map_err(|e| format!("{} order {} uncertainty: {e}", r.role, k as i32 - 4))?),
                    None => None,
                };
            }
            coeffs.push(row);
        }
        render_packet(&self.event_sha256, r.role, &r.ids, &r.method, &self.issues_for(r), &coeffs)
    }
    /// both packets, q36 first
    pub fn packets(&self) -> Result<[String; 2], String> {
        Ok([self.packet(&self.q36)?, self.packet(&self.mixed8)?])
    }
    /// compact JSON report: settings, gates with residuals, separate budgets per part, stage timings
    pub fn report_json(&self) -> String {
        use serde_json::json;
        let budget = |r: &RoleEval| -> Vec<serde_json::Value> {
            r.coeffs
                .iter()
                .enumerate()
                .flat_map(|(k, c)| {
                    (0..2).map(move |j| {
                        let p = &c[j];
                        json!({"order": k as i32 - 4, "part": PART_NAMES[j], "value": p.printed, "quadrature": p.quad.as_ref().map(sci), "precision_model": sci(&p.prec), "quantization": sci(&p.quant), "near_zero": p.near_zero, "structural_zero": p.structural_zero})
                    })
                })
                .collect()
        };
        let gates: Vec<serde_json::Value> = self.gates.iter().map(|g| json!({"gate": g.name, "role": g.role, "pass": g.pass, "residual": g.residual, "bound": g.bound})).collect();
        let res: Vec<serde_json::Value> = self.residuals.iter().map(|(a, b)| json!([a, b])).collect();
        json!({"schema": "nl1q44-report-v1", "event_sha256": self.event_sha256, "settings": self.cfg.describe(), "status": "diagnostic", "gates_failed": self.failed_gates().len(), "gates": gates, "residuals": res, "budgets": {"q36": budget(&self.q36), "mixed8": budget(&self.mixed8)}, "stages_s": self.stages}).to_string()
    }
}

/// Render one packet from already-printed strings, validating every field first (no NaN/Inf, strict decimals,
/// nonnegative uncertainties, printable ASCII text). Status is always "diagnostic".
pub fn render_packet(event_sha256: &str, role: &str, ids: &BTreeMap<String, String>, method: &str, issues: &[String], coeffs: &[[Option<String>; 4]]) -> Result<String, String> {
    if coeffs.len() != 5 {
        return Err("render: need five eps orders".into());
    }
    for (k, row) in coeffs.iter().enumerate() {
        for (j, x) in row.iter().enumerate() {
            match x {
                None if j < 2 => return Err(format!("render: order {} value missing", k as i32 - 4)),
                None => {}
                Some(s) => {
                    strict::check_decimal(s).map_err(|e| format!("render: order {} field {j}: {e}", k as i32 - 4))?;
                    if j >= 2 && s.starts_with('-') {
                        return Err(format!("render: order {} negative uncertainty {s}", k as i32 - 4));
                    }
                }
            }
        }
    }
    strict::check_text(method, "method")?;
    if issues.len() > strict::MAX_ISSUES {
        return Err("render: too many issues".into());
    }
    for i in issues {
        strict::check_text(i, "issue")?;
    }
    let js = |x: &str| serde_json::to_string(x).unwrap();
    let on = |x: &Option<String>| x.as_ref().map(|s| js(s)).unwrap_or_else(|| "null".into());
    let cs: Vec<String> = coeffs.iter().map(|c| format!("[{},{},{},{}]", on(&c[0]), on(&c[1]), on(&c[2]), on(&c[3]))).collect();
    let line = format!(
        "{{\"schema\":{},\"event_sha256\":{},\"role\":{},\"ids\":{},\"method\":{},\"status\":{},\"issues\":{},\"coeffs\":[{}]}}",
        js(SCHEMA),
        js(event_sha256),
        js(role),
        serde_json::to_string(ids).map_err(|e| e.to_string())?,
        js(method),
        js("diagnostic"),
        serde_json::to_string(issues).map_err(|e| e.to_string())?,
        cs.join(",")
    );
    strict::check_packet(&line, role, Some(event_sha256))?;
    Ok(line)
}
