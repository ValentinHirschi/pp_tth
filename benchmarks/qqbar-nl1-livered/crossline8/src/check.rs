//! One-loop maximal-box control: the integer-power scalar box of every distinct box family (the one-loop boxes the
//! dressed graphs are built on) through the same kernel, against the analytic soft/collinear poles.
//! On shell (exact): EZ box 7 (our reflection), eps^-2 = (3/2) B, B = 1/[s02 (s13 - M)],
//!   eps^-1 = B [-(2 L13 + L02 - L23) - (3/2) ln M].
//! Off-shell control (top line mass^2 M' = M (1 + delta), so (q0 - q3)^2 = M != M'): EZ box 8, eps^-2 = B',
//!   eps^-1 = B' [-(2 L13 + L02 - L23 - L03) - ln M'] with Lij = ln((M' - sij - i0)/M'), L02 = ln((-s02 - i0)/M').
//! Library normalisation (mu^2 = 1): kernel raw = r_Gamma x library, i.e. eps^-1 raw = eps^-1 lib - gamma_E eps^-2.
//! The kernel is never told which case applies: the shell decision comes only from the exact kinematic matrix.
//! Negative control: the same on-shell box with the +i0 (wrong) branch must miss the analytic eps^-1 by >= 1e-3.
use crate::cx::*;
use crate::exact::*;
use crate::graph::*;
use crate::*;

fn lnm(a: f64) -> C {
    c(a.abs().ln(), if a < 0.0 { -std::f64::consts::PI } else { 0.0 })
}

pub fn scalar_box_check(input: &str, n: usize, delta: (i64, i64)) -> Result<String, String> {
    scalar_box_check_with(input, n, delta, Engine::Circle)
}

/// the same control on either eps engine (series: exact Laurent route of the production kernel)
pub fn scalar_box_check_with(input: &str, n: usize, delta: (i64, i64), engine: Engine) -> Result<String, String> {
    let su = setup()?;
    let ev = event::parse(input).map_err(|e| format!("invalid input: {e}"))?;
    let kin = kin_of(&ev);
    let m2 = ev.m2.clone();
    let mut seen: Vec<(secdec::Family, Vec<String>, Vec<Prop>)> = vec![];
    for (name, _, r) in &su.routes {
        let b = build(r, &kin, "int", false)?;
        if b.props.len() != 4 {
            continue;
        }
        if let Some(f) = seen.iter_mut().find(|x| x.0.matches(&b.props, &kin).is_some()) {
            f.1.push(name.clone());
            continue;
        }
        let f = secdec::Family::new("box", &b.props, &kin)?;
        seen.push((f, vec![name.clone()], b.props.clone()));
    }
    let ge = 0.577_215_664_901_532_9_f64;
    let st = secdec::Settings { n, k: 24, rho: 0.1, lam: 8.0, conj_i0: false, threads: 1, strat_last: false };
    let mut out = vec![];
    let mut all = true;
    for (_, graphs, props) in &seen {
        let sq = |i: usize, j: usize| -> Rational {
            let d = xsub(&props[i].qx, &props[j].qx);
            kin.dot(&d, &d)
        };
        let t = props.iter().position(|p| !p.m2x.is_zero()).ok_or("no massive line")?;
        let ml: Vec<usize> = (0..4).filter(|i| *i != t).collect();
        let mut soft = None;
        for &s in &ml {
            let nb: Vec<usize> = ml.iter().cloned().filter(|&j| j != s && sq(s, j).is_zero()).collect();
            if nb.len() == 2 {
                soft = Some((s, nb[0], nb[1]));
            }
        }
        let (s1, a, b) = soft.ok_or("no soft line with two null neighbours")?;
        let ona = (sq(a, t) - &m2).is_zero();
        let onb = (sq(b, t) - &m2).is_zero();
        let (l0, l2) = match (ona, onb) {
            (true, false) => (a, b),
            (false, true) => (b, a),
            _ => return Err("unsupported shell pattern".into()),
        };
        let inv = |i, j| round1(&sq(i, j));
        let (s02, s13, s23, s03) = (inv(l0, l2), inv(s1, t), inv(l2, t), inv(l0, t));
        let mut res = vec![];
        let off = m2.clone() * &(q(1) + &qq(delta.0, delta.1));
        for (case, mm, conj) in [("on_shell_box7", m2.clone(), false), ("off_shell_box8", off, false), ("negative_wrong_branch_plus_i0_vs_box7", m2.clone(), true)] {
            let mut pr = props.clone();
            pr[t].m2x = mm.clone();
            let mut f = secdec::Family::new(case, &pr, &kin)?;
            let mut tab = dirac::Table::new();
            tab.entry(0).or_default().insert(vec![0; 4], vec![ONE]);
            let perm: Vec<usize> = (0..4).collect();
            f.add_member("scalar", &pr, &tab, ONE, false, &perm);
            let st2 = secdec::Settings { conj_i0: conj, ..st };
            let l = match engine {
                Engine::Circle => {
                    let r = f.integrate(&st2)?;
                    laurent(&r.eps, &r.vals[0], -4, 2)
                }
                Engine::Series => f.integrate_series(&st2, -4, 2)?.lau[0].clone(),
            };
            let k = |n: i32| l.iter().find(|x| x.0 == n).unwrap().1;
            let m = round1(&mm);
            let pre = 1.0 / (s02 * (s13 - m));
            let la = lnm((m - s13) / m);
            let lb = lnm(-s02 / m);
            let lc = lnm((m - s23) / m);
            let (lead, br) = if case != "off_shell_box8" { (1.5, la * 2.0 + lb - lc) } else { (1.0, la * 2.0 + lb - lc - lnm((m - s03) / m)) };
            let k2 = cr(pre * lead);
            let k1 = (ZERO - br - cr(lead * m.ln())) * pre - k2 * ge;
            let r2 = cabs(k(-2) - k2) / cabs(k2);
            let r1 = cabs(k(-1) - k1) / cabs(k1);
            let other = cr(pre * if lead == 1.5 { 1.0 } else { 1.5 });
            let ratio = cabs(k(-2)) / cabs(k2);
            // negative control: the +i0 branch must be detected at eps^-1 by >= 1e3 x the tolerance
            let pass = if conj { r1 >= 1e-3 } else { r2 <= 1e-8 && r1 <= 1e-6 && cabs(k(-4)) <= 1e-12 * cabs(k2) && cabs(k(-3)) <= 1e-9 * cabs(k2) };
            all &= pass;
            res.push(format!(
                "{{\"case\":{},\"M\":\"{m:e}\",\"tiny_terms_kept\":{},\"kernel_eps-2\":[\"{:e}\",\"{:e}\"],\"kernel_eps-1\":[\"{:e}\",\"{:e}\"],\"analytic_eps-2\":[\"{:e}\",\"{:e}\"],\"analytic_eps-1\":[\"{:e}\",\"{:e}\"],\"rel_eps-2\":\"{r2:e}\",\"rel_eps-1\":\"{r1:e}\",\"eps-3_over_lead\":\"{:e}\",\"eps-4_over_lead\":\"{:e}\",\"kernel_over_other_case_lead\":\"{:e}\",\"kernel_over_own_lead\":\"{ratio:e}\",\"pass\":{pass}}}",
                json::esc(case),
                f.cleaned.len(),
                k(-2).re,
                k(-2).im,
                k(-1).re,
                k(-1).im,
                k2.re,
                k2.im,
                k1.re,
                k1.im,
                cabs(k(-3)) / cabs(k2),
                cabs(k(-4)) / cabs(k2),
                cabs(k(-2)) / cabs(other)
            ));
        }
        out.push(format!("{{\"graphs\":[{}],\"lines\":{{\"soft\":{s1},\"l0_onshell_partner\":{l0},\"l2\":{l2},\"top\":{t}}},\"s02\":\"{s02:e}\",\"s13\":\"{s13:e}\",\"s23\":\"{s23:e}\",\"s03\":\"{s03:e}\",\"cases\":[{}]}}", graphs.iter().map(|g| json::esc(g)).collect::<Vec<_>>().join(","), res.join(",")));
    }
    Ok(format!("{{\"check\":\"maximal_scalar_boxes\",\"engine\":\"{engine:?}\",\"event_sha256\":{},\"n\":{n},\"delta\":\"{}/{}\",\"all_pass\":{all},\"families\":[{}]}}", json::esc(&ev.sha256), delta.0, delta.1, out.join(",")))
}
