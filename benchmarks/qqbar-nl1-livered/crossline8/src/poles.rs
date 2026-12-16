//! Route-independent controls (adapted from the earlier route-A kernel): analytic leading (eps^-3) soft pole and the
//! closed-form massless bubble I(1, 2+eps) for Ward-reduced bubble pieces. Shell decisions are exact (Gram matrix).
use crate::cx::*;
use crate::dirac::{Table, eval_tab};
use crate::exact::*;
use crate::graph::{Kin, Prop};

pub fn bprime_m1() -> f64 {
    // b' = c(D) G(eps)/(16 pi^2), c(4) = -4/3, G = 1/eps + O(1)
    -4.0 / 3.0 / (16.0 * std::f64::consts::PI * std::f64::consts::PI)
}

/// soft structure of the dressed box, decided exactly: 'A' if (q_T - q_A)^2 = mt^2, 'C' if (q_T - q_C)^2 = mt^2
pub fn soft_type(props: &[Prop], k: &Kin) -> Result<char, String> {
    let q = |l: &str| props.iter().find(|p| p.label == l).map(|p| p.qx).ok_or(format!("no {l}"));
    let (qa, qc, qt) = (q("A_gluon")?, q("C_dressed")?, q("T_top")?);
    let ta = k.dot(&xsub(&qt, &qa), &xsub(&qt, &qa)) - &k.m2;
    let tc = k.dot(&xsub(&qt, &qc), &xsub(&qt, &qc)) - &k.m2;
    match (ta.is_zero(), tc.is_zero()) {
        (true, false) => Ok('A'),
        (false, true) => Ok('C'),
        _ => Err("unexpected soft structure".into()),
    }
}

/// colour-stripped prediction of the metric eps^-3 coefficient
pub fn p3(props: &[Prop], tab: &Table, pref: C, k: &Kin, st: char) -> Result<C, String> {
    let lab: Vec<&str> = props.iter().map(|p| p.label).collect();
    let pos = |l: &str| lab.iter().position(|x| *x == l).ok_or(format!("no {l}"));
    let (ia, ib, ic, it) = (pos("A_gluon")?, pos("B_quark")?, pos("C_dressed")?, pos("T_top")?);
    let qa = &props[ia].qx;
    let qb = xsub(&props[ib].qx, qa);
    let qc = xsub(&props[ic].qx, qa);
    let qt = xsub(&props[it].qx, qa);
    let m2x = props[it].m2x.clone();
    let s = round1(&k.dot(&qc, &qc));
    let n = props.len();
    let tab0 = tab.get(&0).ok_or("no rank-0 table")?;
    let mut w = vec![0.0; n];
    let box_m2 = if st == 'A' {
        w[ia] = 1.0;
        let n0 = eval_tab(tab0, &w, cr(4.0));
        let d = xsub(&qb, &qt);
        let ap = round1(&(m2x.clone() - &k.dot(&d, &d)));
        n0 / cr(-s) / cr(2.0 * ap)
    } else {
        w[ic] = 1.0;
        let n0 = eval_tab(tab0, &w, cr(4.0));
        let qb2 = xsub(&qb, &qc);
        let qt2 = xsub(&qt, &qc);
        let a = round1(&(q(2) * &k.dot(&qb2, &qt2)));
        n0 / cr(-s) / cr(8.0 * a)
    };
    Ok(cmul(pref, box_m2) * bprime_m1())
}

/// exact pref * N(D) * I(1, 2+eps; Q^2) * b'(eps) for a bubble piece (A, C^{2+eps}) with constant numerator
pub fn bubble_closed(props: &[Prop], tab: &Table, pref: C, eps: &[C], k: &Kin) -> Result<Vec<C>, String> {
    if tab.keys().any(|r| *r != 0) || tab[&0].len() != 1 {
        return Err("bubble numerator not constant".into());
    }
    let arr = tab[&0].values().next().unwrap();
    let qd = xsub(&props[1].qx, &props[0].qx);
    let q2 = round1(&k.dot(&qd, &qd));
    let lg = if q2 > 0.0 { c(q2.ln(), -std::f64::consts::PI) } else { cr((-q2).ln()) };
    let (n1, nu2) = (1.0, 2.0);
    Ok(eps
        .iter()
        .map(|e| {
            let d = cr(4.0) - *e * 2.0;
            let n2 = cr(nu2) + *e;
            let i = cgamma(cr(n1) + n2 - d * 0.5) * cgamma(d * 0.5 - cr(n1)) * cgamma(d * 0.5 - n2) / (cgamma(cr(n1)) * cgamma(n2) * cgamma(d - cr(n1) - n2)) * cexp((d * 0.5 - cr(n1) - n2) * lg);
            let mut nd = ZERO;
            let mut dp = ONE;
            for a in arr {
                nd += cmul(*a, dp);
                dp = cmul(dp, d);
            }
            cmul(cmul(cmul(i, nd), pref), bubble_factor(*e))
        })
        .collect())
}
