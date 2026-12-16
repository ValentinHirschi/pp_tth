//! Exact algebraic momentum realization.
//! Every component of the axial CM construction is c*sqrt(r) with c, r exact rationals (GeV):
//! E, z ~ sqrt(s); x ~ sqrt(Q); y ~ sqrt(Y); mH = mt sqrt(h) = 125 exactly. Within one component index all
//! legs share the radicand, so Minkowski products are exact rationals. Binary64 rounding is PROVEN by exact
//! signed squared inequalities at the bin midpoints; no floating enclosure is trusted.
//! Masses are the fixed constants of `event`; near-planarity (y4^2 <= 1e-3 E4^2) is reported as an exact margin
//! flag, not enforced (any physical non-planar event is accepted); energies of all five legs are checked exactly
//! before the identities.
use crate::event::*;
use crate::round::{Mode, q_of};
use crate::util::*;
use numerica::domains::float::{Float, Real, RealLike, RoundingDirection};
use numerica::domains::rational::Rational;
use serde_json::{Value, json};
use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq)]
pub struct Rad {
    pub c: Rational,
    pub r: Rational,
}

impl Rad {
    pub fn rat(q: Rational) -> Rad {
        Rad { c: q, r: ri(1) }
    }
    pub fn sign(&self) -> i32 {
        sign(&self.c)
    }
    /// exact ordering of self against rational b (signed squared inequality)
    pub fn cmp_rat(&self, b: &Rational) -> Ordering {
        let s = self.sign();
        if s == 0 {
            return rz().partial_cmp(b).unwrap();
        }
        let x2 = &(&self.c * &self.c) * &self.r;
        if s > 0 {
            if !(b > &rz()) {
                return Ordering::Greater;
            }
            x2.partial_cmp(&(b * b)).unwrap()
        } else {
            if !b.is_negative() {
                return Ordering::Less;
            }
            (b * b).partial_cmp(&x2).unwrap()
        }
    }
    pub fn to_json(&self) -> Value {
        json!({"c": rstr(&self.c), "r": rstr(&self.r)})
    }
}

pub struct ExactMom {
    pub p: [[Rad; 4]; 5],
    pub mt: Rad,
    pub mh: Rad,
    /// radicands per component index (E, x, y, z)
    pub rad: [Rational; 4],
    /// exact y4^2 / E4^2 (near-planarity margin; the 1/1000 reference threshold is reported, not enforced)
    pub planarity_margin: Rational,
}

fn err<T>(m: &str) -> Result<T, String> {
    Err(format!("exact_route: {m}"))
}

pub fn exact_momenta(ev: &Nl1Event) -> Result<ExactMom, String> {
    ev.check_physical()?;
    let native = ev.native();
    let g = gram_from_native(&native);
    let mt = mt();
    let mt2 = &mt * &mt;
    let s = ev.s().clone();
    let ms = &mt * &s;
    let ce = |j: usize| {
        let a = &mt2 * &g[0][j];
        let b = &mt2 * &g[1][j];
        (&(&a + &b) / &ms, &(&b - &a) / &ms)
    };
    let (e3, z3) = ce(2);
    let (e4, z4) = ce(3);
    let q = &(&(&(&e3 * &e3) - &(&z3 * &z3)) * &s) - &mt2;
    if !(q > rz()) {
        return err("x3^2 <= 0 (unphysical)");
    }
    let n = &(&(&(&e3 * &e4) - &(&z3 * &z4)) * &s) - &(&mt2 * &g[2][3]);
    let y = &(&(&(&(&e4 * &e4) - &(&z4 * &z4)) * &s) - &(&(&n * &n) / &q)) - &mt2;
    if !(y > rz()) {
        return err("y4^2 <= 0 (planar/unphysical)");
    }
    let e5 = &(&mt - &e3) - &e4;
    if !(e3 > rz()) || !(e4 > rz()) || !(e5 > rz()) {
        return err("non-positive final-state energy (unphysical)");
    }
    let margin = &y / &(&(&e4 * &e4) * &s);
    let o = ri(ev.orientation as i64);
    let hm = &mt * &rq(1, 2);
    let z0 = || Rad::rat(rz());
    let rs = |c: Rational| Rad { c, r: s.clone() };
    let rq_ = |c: Rational| Rad { c, r: q.clone() };
    let ry = |c: Rational| Rad { c, r: y.clone() };
    let nq = &n / &q;
    let p = [
        [rs(hm.clone()), z0(), z0(), rs(hm.clone())],
        [rs(hm.clone()), z0(), z0(), rs(-hm.clone())],
        [rs(e3.clone()), rq_(ri(1)), z0(), rs(z3.clone())],
        [rs(e4.clone()), rq_(nq.clone()), ry(-o.clone()), rs(z4.clone())],
        [rs(e5), rq_(-(&ri(1) + &nq)), ry(o.clone()), rs(-(&z3 + &z4))],
    ];
    Ok(ExactMom { p, mt: Rad::rat(mt.clone()), mh: Rad { c: mt.clone(), r: h() }, rad: [s.clone(), q, y, s], planarity_margin: margin })
}

/// exact Minkowski dot of two legs of the exact route
pub fn xdot(m: &ExactMom, a: usize, b: usize) -> Rational {
    let mut d = rz();
    for mu in 0..4 {
        let (x, w) = (&m.p[a][mu], &m.p[b][mu]);
        let t = &(&x.c * &w.c) * &m.rad[mu];
        d = if mu == 0 { &d + &t } else { &d - &t };
    }
    d
}

/// exact identities of the algebraic route (all must hold exactly)
pub fn exact_identities(ev: &Nl1Event, m: &ExactMom) -> Result<Value, String> {
    for i in 0..5 {
        for mu in 0..4 {
            let x = &m.p[i][mu];
            if !x.c.is_zero() && x.r != m.rad[mu] {
                return err("radicand mismatch");
            }
        }
    }
    // mH = mt sqrt(h) must be exactly 125: (mt^2 h) == 125^2 and mt > 0
    if &(&m.mh.c * &m.mh.c) * &m.mh.r != ri(MH * MH) || !(m.mh.c > rz()) {
        return err("mH != 125 exactly");
    }
    let mt2 = mt2();
    let m2 = [rz(), rz(), mt2.clone(), mt2.clone(), ri(MH * MH)];
    for i in 0..5 {
        if xdot(m, i, i) != m2[i] {
            return err(&format!("shell p{} not exact", i + 1));
        }
    }
    for mu in 0..4 {
        let c = &(&(&(&m.p[0][mu].c + &m.p[1][mu].c) - &m.p[2][mu].c) - &m.p[3][mu].c) - &m.p[4][mu].c;
        if !c.is_zero() {
            return err("conservation not exact");
        }
    }
    let inv = |a: usize, b: usize, sg: i64| &(&(&m2[a] + &m2[b]) + &(&ri(2 * sg) * &xdot(m, a, b))) / &mt2;
    let nat = [&m2[4] / &mt2, inv(0, 1, 1), inv(0, 2, -1), inv(0, 3, -1), inv(1, 2, -1), inv(1, 3, -1)];
    let en = ev.native();
    for i in 0..6 {
        if nat[i] != en[i] {
            return err(&format!("native {} not exact", native_names()[i]));
        }
    }
    let sgn = [-1i64, -1, -1, 1, 1];
    let leg = [3usize, 4, 2, 0, 1];
    let v = |i: usize, j: usize| &(&ri(2 * sgn[i] * sgn[j]) * &xdot(m, leg[i], leg[j])) / &mt2;
    let chart = [v(0, 1), v(1, 2), v(2, 3), v(3, 4), v(0, 4), &xdot(m, 2, 2) / &mt2, &xdot(m, 4, 4) / &mt2];
    let cx = ev.chart();
    for i in 0..7 {
        if chart[i] != cx[i] {
            return err(&format!("chart {} not exact", chart_names()[i]));
        }
    }
    // det[p1;p2;p3;p4] = s*sqrt(Q Y) * det(C) with s, Q, Y > 0: sign = sign det(C)
    let cm: Vec<[Rational; 4]> = (0..4).map(|i| [m.p[i][0].c.clone(), m.p[i][1].c.clone(), m.p[i][2].c.clone(), m.p[i][3].c.clone()]).collect();
    let d = det4([&cm[0], &cm[1], &cm[2], &cm[3]]);
    let ds = sign(&d);
    if ds != ev.orientation {
        return err("det sign != orientation");
    }
    if !(0..5).all(|i| m.p[i][0].sign() == 1) {
        return err("energies not positive");
    }
    let axes = m.p[0][1].sign() == 0 && m.p[0][2].sign() == 0 && m.p[1][1].sign() == 0 && m.p[1][2].sign() == 0 && m.p[0][3].sign() == 1 && m.p[1][3].sign() == -1 && m.p[2][2].sign() == 0 && m.p[2][1].sign() == 1 && m.p[3][2].sign() == -ev.orientation;
    if !axes {
        return err("axes/orientation conventions violated");
    }
    Ok(json!({"radicands_E_x_y_z": m.rad.iter().map(rstr).collect::<Vec<_>>(), "shells_exact": true, "conservation_exact": true,
        "native_exact": true, "chart_direct_from_exact_legs_exact": true, "mH_exact_125": true, "det_sign_exact": ds,
        "energies_positive": true, "axes_p1p2_beam_p3_y0_x3pos_y4_sign": true}))
}

/// Typed binary64 rounding proof of an exact value x: `f` is the proven rounding and [`lo`, `hi`] is the exact
/// rational isolating interval of its bin (nearest: the two adjacent midpoints, closed when the tie goes to the
/// even `f`; toward zero: the bin edges). For an exact zero, `f` = +0 and `lo` = `hi` = 0. The bounds are the
/// internal rationals themselves (never re-parsed from text), so their size is not limited by the event grammar.
#[derive(Clone, Debug, PartialEq)]
pub struct BinProof {
    pub f: f64,
    pub mode: Mode,
    /// "exact_zero", "strict_interior", "tie_to_even" or "toward_zero_bin"
    pub kind: &'static str,
    pub lo: Rational,
    pub hi: Rational,
}

impl BinProof {
    /// JSON form of the proof (same keys and strings as previous revisions)
    pub fn to_json(&self) -> Value {
        match self.kind {
            "exact_zero" => json!({"kind": "exact_zero", "lo": "0", "hi": "0"}),
            "toward_zero_bin" => json!({"kind": self.kind, "lo": rstr(&self.lo), "hi": rstr(&self.hi), "method": "signed squared inequality at bin edges"}),
            _ => json!({"kind": self.kind, "lo": rstr(&self.lo), "hi": rstr(&self.hi), "method": "signed squared inequality c^2 r vs b^2 at both bin midpoints"}),
        }
    }

    /// Exact upper bound of |f - x| / |x| over every x in the closed interval [lo, hi] (covers ties):
    /// max(|f - lo|, |hi - f|) / min(|lo|, |hi|). The two distances differ at binade boundaries (f a power of
    /// two, either sign), so the larger one is used, never the mean. None for an exact zero (no relative
    /// error) or if the interval is not strictly on one side of zero (cannot happen for a normal `f`).
    pub fn rel_err_bound(&self) -> Option<Rational> {
        if self.kind == "exact_zero" || self.lo.is_zero() || self.hi.is_zero() || self.lo.is_negative() != self.hi.is_negative() {
            return None;
        }
        let fq = q_of(self.f);
        let (dl, dh) = ((&fq - &self.lo).abs(), (&self.hi - &fq).abs());
        let num = if dl > dh { dl } else { dh };
        let (al, ah) = (self.lo.abs(), self.hi.abs());
        let den = if al < ah { al } else { ah };
        Some(&num / &den)
    }
}

/// binary64 candidate for c*sqrt(r): exact for r == 1 (Numerica rounding), otherwise a 256-bit MPFR sqrt;
/// the candidate is only accepted through `prove_bin` (neighbours tried if the proof fails). Values whose
/// rounding is zero, subnormal or infinite are refused with `Err` (outside the realization range).
pub fn certified_bin(x: &Rad, mode: Mode) -> Result<BinProof, String> {
    if x.sign() == 0 {
        return prove_bin(x, 0.0, mode);
    }
    let cand = if x.r == ri(1) {
        crate::round::round(&x.c, mode)?
    } else {
        let x2 = &(&x.c * &x.c) * &x.r;
        let f = Float::from_rational_round(&x2, 256, RoundingDirection::Nearest).sqrt().to_f64();
        if x.sign() < 0 { -f } else { f }
    };
    let mut last = String::new();
    for f in [cand, cand.next_up(), cand.next_down()] {
        match prove_bin(x, f, mode) {
            Ok(p) => return Ok(p),
            Err(e) => last = e,
        }
    }
    Err(last)
}

/// as `certified_bin`, returning the value and the JSON proof (compatibility form)
pub fn certified_f64(x: &Rad, mode: Mode) -> Result<(f64, Value), String> {
    certified_bin(x, mode).map(|p| (p.f, p.to_json()))
}

/// proof that f is the binary64 rounding of x in `mode`; returns the JSON form of the isolating interval
pub fn prove(x: &Rad, f: f64, mode: Mode) -> Result<Value, String> {
    prove_bin(x, f, mode).map(|p| p.to_json())
}

/// proof that f is the binary64 rounding of x in `mode`; returns the typed exact isolating interval
pub fn prove_bin(x: &Rad, f: f64, mode: Mode) -> Result<BinProof, String> {
    if x.sign() == 0 {
        if f.to_bits() != 0 {
            return Err("rounding_proof: zero component must be +0".into());
        }
        return Ok(BinProof { f, mode, kind: "exact_zero", lo: rz(), hi: rz() });
    }
    if !f.is_finite() || f == 0.0 || f.abs() < f64::MIN_POSITIVE || !f.next_up().is_finite() || !f.next_down().is_finite() {
        return Err("rounding_proof: candidate outside normal binary64 range".into());
    }
    let fq = q_of(f);
    let half = rq(1, 2);
    match mode {
        Mode::NearestEven => {
            let lo = &(&fq + &q_of(f.next_down())) * &half;
            let hi = &(&fq + &q_of(f.next_up())) * &half;
            let cl = x.cmp_rat(&lo);
            let ch = x.cmp_rat(&hi);
            let even = f.to_bits() & 1 == 0;
            let ok = (cl == Ordering::Greater || (cl == Ordering::Equal && even)) && (ch == Ordering::Less || (ch == Ordering::Equal && even));
            if !ok {
                return Err(format!("rounding_proof: x not in nearest bin of {f:e} (lo {cl:?}, hi {ch:?})"));
            }
            let kind = if cl == Ordering::Equal || ch == Ordering::Equal { "tie_to_even" } else { "strict_interior" };
            Ok(BinProof { f, mode, kind, lo, hi })
        }
        Mode::TowardZero => {
            let (lo, hi, okl, okh) = if x.sign() > 0 {
                let hi = q_of(f.next_up());
                (fq.clone(), hi.clone(), x.cmp_rat(&fq) != Ordering::Less, x.cmp_rat(&hi) == Ordering::Less)
            } else {
                let lo = q_of(f.next_down());
                (lo.clone(), fq.clone(), x.cmp_rat(&lo) == Ordering::Greater, x.cmp_rat(&fq) != Ordering::Greater)
            };
            if !(okl && okh) || (f < 0.0) != (x.sign() < 0) {
                return Err(format!("rounding_proof: x not in toward-zero bin of {f:e}"));
            }
            Ok(BinProof { f, mode, kind: "toward_zero_bin", lo, hi })
        }
    }
}
