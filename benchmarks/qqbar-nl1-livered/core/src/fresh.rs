//! Construction of fresh physical NL1v1 test events from FROZEN geometric parameters (fixed before any run).
//! binary64 is used ONLY to choose the four t-invariants, which are then rounded to a fixed rational grid;
//! s is exact from the exact sqrt(s) in GeV, masses are the exact contract constants. The resulting line is
//! re-parsed and must pass every exact physicality check; the event IS the rational line, nothing else.
use crate::event::*;
use crate::util::*;
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;

pub struct FreshSpec {
    pub label: &'static str,
    /// sqrt(s) in GeV (integer, exact)
    pub sqrt_s_gev: i64,
    /// final-state energy fractions of sqrt(s) for t and tbar
    pub f3: f64,
    pub f4: f64,
    /// polar angle of t w.r.t. +z, azimuth of the tbar direction around t
    pub alpha: f64,
    pub phi: f64,
    pub orientation: i32,
    /// grid denominator for the t-invariants
    pub den: i64,
}

/// frozen selection (values-independent: chosen from geometry only, before any realization or packet run)
pub const FRESH: [FreshSpec; 3] = [
    FreshSpec { label: "C_sqrts1000", sqrt_s_gev: 1000, f3: 0.36, f4: 0.31, alpha: 1.1, phi: 0.7, orientation: -1, den: 1_000_000 },
    FreshSpec { label: "D_sqrts600", sqrt_s_gev: 600, f3: 0.38, f4: 0.36, alpha: 2.3, phi: -1.9, orientation: 1, den: 100_000 },
    FreshSpec { label: "E_sqrts520", sqrt_s_gev: 520, f3: 0.36, f4: 0.35, alpha: 0.4, phi: 2.6, orientation: -1, den: 1_000_000 },
];

pub fn fresh_line(sp: &FreshSpec) -> Result<String, String> {
    // exact s in units mt^2
    let sg = ri(sp.sqrt_s_gev);
    let s = &(&sg * &sg) / &mt2();
    // binary64 geometry in units of mt (used only to pick t-invariants)
    let mtf = MT_NUM as f64 / MT_DEN as f64;
    let sf = sp.sqrt_s_gev as f64 / mtf;
    let hf = (MH as f64 / mtf).powi(2);
    let (e3, e4) = (sp.f3 * sf, sp.f4 * sf);
    let e5 = sf - e3 - e4;
    if !(e3 > 1.0 && e4 > 1.0 && e5 * e5 > hf) {
        return Err(format!("{}: energies infeasible", sp.label));
    }
    let (k3, k4) = ((e3 * e3 - 1.0).sqrt(), (e4 * e4 - 1.0).sqrt());
    let k5sq = e5 * e5 - hf;
    let ct = (k5sq - k3 * k3 - k4 * k4) / (2.0 * k3 * k4);
    if !(ct.abs() < 0.999) {
        return Err(format!("{}: opening angle infeasible ({ct})", sp.label));
    }
    let st = (1.0 - ct * ct).sqrt();
    let n3 = [sp.alpha.sin(), 0.0, sp.alpha.cos()];
    let u = [sp.alpha.cos(), 0.0, -sp.alpha.sin()];
    let w = [0.0, 1.0, 0.0];
    let n4: Vec<f64> = (0..3).map(|i| ct * n3[i] + st * (sp.phi.cos() * u[i] + sp.phi.sin() * w[i])).collect();
    let p3z = k3 * n3[2];
    let p4z = k4 * n4[2];
    // tij = 1 - 2 pi.pj, p1 = S/2 (1,0,0,1), p2 = S/2 (1,0,0,-1)
    let t = |ej: f64, pz: f64, sgn: f64| 1.0 - sf * (ej - sgn * pz);
    let vals = [t(e3, p3z, 1.0), t(e4, p4z, 1.0), t(e3, p3z, -1.0), t(e4, p4z, -1.0)];
    let mut vars: [Rational; 5] = Default::default();
    vars[0] = s;
    for i in 0..4 {
        let n = (vals[i] * sp.den as f64).round();
        if !n.is_finite() || n.abs() > 9.0e15 {
            return Err("grid overflow".into());
        }
        vars[i + 1] = &Rational::from(Integer::new(n as i64)) / &ri(sp.den);
    }
    let line = Nl1Event::line_of(&vars, sp.orientation);
    parse_line(&line)?;
    Ok(line)
}
