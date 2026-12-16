//! NL1v1 event: strict parsing, exact physical validation, exact Gram matrix and a 256-bit momentum realisation.
//!
//! Line: `NL1v1 s t13 t14 t23 t24 orientation\n`, invariants in units of mt^2 (exact reduced `NUM/DEN`, DEN > 0),
//! s = (p1+p2)^2, tij = (pi-pj)^2; p1 = q, p2 = qbar incoming, p3 = t, p4 = tbar, p5 = H outgoing;
//! orientation = sign det[p1;p2;p3;p4] (rows (E,x,y,z)). mt = 1733/10 GeV, h = mH^2/mt^2 = 1562500/3003289 fixed.
use crate::exact::*;
use numerica::domains::float::{Float, Real, RoundingDirection};
use std::str::FromStr;

pub const MT: (i64, i64) = (1733, 10);
pub const H: (i64, i64) = (1562500, 3003289);
pub const MAX_DIGITS: usize = 120;
const PREC: u32 = 256;

#[derive(Clone, Debug)]
pub struct Event {
    pub line: String,
    pub sha256: String,
    /// s, t13, t14, t23, t24 (units mt^2)
    pub inv: [Rational; 5],
    pub orientation: i32,
    pub mt: Rational,
    pub m2: Rational,
    pub gram: Gram,
    /// realised momenta (GeV), each component the nearest binary64 of a 256-bit construction
    pub p: [[f64; 4]; 5],
    /// max |exact - realised| over the 15 products p_i.p_j, relative to the largest |p_i.p_j|
    pub realisation_rel: f64,
}

fn parse_rat(tok: &str) -> Result<Rational, String> {
    let (a, b) = tok.split_once('/').ok_or(format!("token {tok:?} is not NUM/DEN"))?;
    let body = a.strip_prefix('-').unwrap_or(a);
    let digits = |x: &str| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit());
    if !digits(body) || !digits(b) {
        return Err(format!("token {tok:?} is not NUM/DEN with decimal digits"));
    }
    if body.len() > MAX_DIGITS || b.len() > MAX_DIGITS {
        return Err(format!("token {tok:?} longer than {MAX_DIGITS} digits"));
    }
    if (body.len() > 1 && body.starts_with('0')) || b.starts_with('0') {
        return Err(format!("token {tok:?} has leading zeros or zero denominator"));
    }
    if body == "0" && (a.starts_with('-') || b != "1") {
        return Err(format!("token {tok:?}: zero must be written 0/1"));
    }
    let n = Integer::from_str(a).map_err(|_| format!("bad numerator {tok:?}"))?;
    let d = Integer::from_str(b).map_err(|_| format!("bad denominator {tok:?}"))?;
    let r = Rational::new(n, d);
    if rstr(&r) != tok {
        return Err(format!("token {tok:?} is not reduced"));
    }
    Ok(r)
}

fn fq(x: &Rational) -> Float {
    Float::from_rational_round(x, PREC, RoundingDirection::Nearest)
}

/// exact 4x4 determinant (Laplace)
pub fn det4(m: &[[Rational; 4]; 4]) -> Rational {
    let det3 = |r: [usize; 3], c: [usize; 3]| -> Rational {
        let a = |i: usize, j: usize| m[r[i]][c[j]].clone();
        a(0, 0) * &(a(1, 1) * &a(2, 2) - &(a(1, 2) * &a(2, 1))) - &(a(0, 1) * &(a(1, 0) * &a(2, 2) - &(a(1, 2) * &a(2, 0))))
            + &(a(0, 2) * &(a(1, 0) * &a(2, 1) - &(a(1, 1) * &a(2, 0))))
    };
    let mut d = rz();
    for j in 0..4 {
        let cols: Vec<usize> = (0..4).filter(|&c| c != j).collect();
        let t = m[0][j].clone() * &det3([1, 2, 3], [cols[0], cols[1], cols[2]]);
        d = if j % 2 == 0 { d + &t } else { d - &t };
    }
    d
}

pub fn parse(input: &str) -> Result<Event, String> {
    if !input.is_ascii() {
        return Err("input is not ASCII".into());
    }
    let line = input.strip_suffix('\n').ok_or("input must be one line terminated by LF")?;
    if line.contains('\n') || line.contains('\r') || line.contains('\t') {
        return Err("input must be exactly one line (no CR, TAB or extra LF)".into());
    }
    let toks: Vec<&str> = line.split(' ').collect();
    if toks.len() != 7 || toks.iter().any(|t| t.is_empty()) {
        return Err("expected 7 single-space separated tokens: NL1v1 s t13 t14 t23 t24 orientation".into());
    }
    if toks[0] != "NL1v1" {
        return Err("first token must be NL1v1".into());
    }
    let mut inv: [Rational; 5] = std::array::from_fn(|_| rz());
    for i in 0..5 {
        inv[i] = parse_rat(toks[1 + i])?;
    }
    let orientation = match toks[6] {
        "1" => 1,
        "-1" => -1,
        _ => return Err("orientation must be 1 or -1".into()),
    };
    let mt = qq(MT.0, MT.1);
    let m2 = mt.clone() * &mt;
    let h = qq(H.0, H.1);
    let [s, t13, t14, t23, t24] = inv.clone();
    // exact physical region
    let one = q(1);
    let thr = s.clone() - &q(4) - &h; // s - (2+sqrt h)^2 > 0  <=>  s-4-h > 0 and (s-4-h)^2 > 16 h
    if !(thr > rz() && thr.clone() * &thr > q(16) * &h) {
        return Err("unphysical: s at or below the t tbar H threshold".into());
    }
    let half = qq(1, 2);
    let a3 = (one.clone() - &t13) * &half; // p1.p3 / mt^2
    let a4 = (one.clone() - &t14) * &half;
    let b3 = (one.clone() - &t23) * &half;
    let b4 = (one.clone() - &t24) * &half;
    let c34 = (h.clone() - &s - &q(2) + &(q(2) * &(a3.clone() + &a4 + &b3 + &b4))) * &half;
    let p12 = s.clone() * &half;
    let g_unit = [
        [rz(), p12.clone(), a3.clone(), a4.clone()],
        [p12.clone(), rz(), b3.clone(), b4.clone()],
        [a3.clone(), b3.clone(), one.clone(), c34.clone()],
        [a4.clone(), b4.clone(), c34.clone(), one.clone()],
    ];
    for (nm, a, b) in [("p3", &a3, &b3), ("p4", &a4, &b4)] {
        if !(a > &rz() && b > &rz()) {
            return Err(format!("unphysical: {nm} has non-positive products with the beams"));
        }
        // transverse momentum squared / mt^2 = 4 a b / s - 1 > 0 (real, non-collinear)
        let pt2 = q(4) * a * b / &s - &one;
        if !(pt2 > rz()) {
            return Err(format!("unphysical: {nm} transverse momentum squared <= 0"));
        }
    }
    // Higgs energy: P.p5 = s - (a3+b3) - (a4+b4) > 0 (units mt^2)
    let pp5 = s.clone() - &a3 - &b3 - &a4 - &b4;
    if !(pp5 > rz()) {
        return Err("unphysical: Higgs energy <= 0".into());
    }
    let gd = det4(&g_unit);
    if !gd.is_negative() {
        return Err("unphysical or planar: Gram determinant of (p1,p2,p3,p4) is not negative".into());
    }
    let mut g: [[Rational; 4]; 4] = std::array::from_fn(|_| std::array::from_fn(|_| rz()));
    for i in 0..4 {
        for j in 0..4 {
            g[i][j] = g_unit[i][j].clone() * &m2;
        }
    }
    let gram = Gram { g };
    // 256-bit realisation (GeV): p1 = (E,0,0,E), p2 = (E,0,0,-E), p3 = (E3,x3,0,z3), p4 = (E4,x4,y4,z4)
    let fm2 = fq(&m2);
    let e = fq(&mt) * &fq(&s).sqrt() / &fq(&q(2));
    let two_e = e.clone() * &fq(&q(2));
    let ej = |a: &Rational, b: &Rational| -> (Float, Float) {
        let fa = fq(&(a.clone() * &m2));
        let fb = fq(&(b.clone() * &m2));
        ((fa.clone() + &fb) / &two_e, (fb - &fa) / &two_e)
    };
    let (e3, z3) = ej(&a3, &b3);
    let (e4, z4) = ej(&a4, &b4);
    let x3 = (e3.clone() * &e3 - &(z3.clone() * &z3) - &fm2).sqrt();
    let p34 = fq(&(c34.clone() * &m2));
    let x4 = (e3.clone() * &e4 - &(z3.clone() * &z4) - &p34) / &x3;
    let y4sq = e4.clone() * &e4 - &(x4.clone() * &x4) - &(z4.clone() * &z4) - &fm2;
    if !(y4sq > fq(&rz())) {
        return Err("realisation failed: y4^2 <= 0 at 256 bits".into());
    }
    let y4a = y4sq.sqrt();
    // det[p1;p2;p3;p4] = -2 E^2 x3 y4 with x3 > 0  =>  sign(y4) = -orientation
    let y4 = if orientation == 1 { -y4a } else { y4a };
    let z = fq(&rz());
    let p1 = [e.clone(), z.clone(), z.clone(), e.clone()];
    let p2 = [e.clone(), z.clone(), z.clone(), -e.clone()];
    let p3 = [e3.clone(), x3.clone(), z.clone(), z3.clone()];
    let p4 = [e4.clone(), x4.clone(), y4.clone(), z4.clone()];
    let p5 = [two_e.clone() - &e3 - &e4, -(x3.clone() + &x4), -y4.clone(), -(z3.clone() + &z4)];
    let mut p = [[0f64; 4]; 5];
    let mut pr: [[Rational; 4]; 5] = std::array::from_fn(|_| std::array::from_fn(|_| rz()));
    for (i, v) in [p1, p2, p3, p4, p5].iter().enumerate() {
        for mu in 0..4 {
            p[i][mu] = round1(&v[mu].to_rational());
            pr[i][mu] = Rational::try_from(p[i][mu]).map_err(|_| "non-finite momentum")?;
        }
    }
    // realisation check: exact products of the rounded momenta vs the exact Gram (incl. p5)
    let md = |a: &[Rational; 4], b: &[Rational; 4]| a[0].clone() * &b[0] - &(a[1].clone() * &b[1]) - &(a[2].clone() * &b[2]) - &(a[3].clone() * &b[3]);
    let basis: [XV; 5] = [xunit(0), xunit(1), xunit(2), xunit(3), P5];
    let mut scale = rz();
    let mut worst = rz();
    for i in 0..5 {
        for j in i..5 {
            let ex = gram.dot(&basis[i], &basis[j]);
            let d = (md(&pr[i], &pr[j]) - &ex).abs();
            if ex.abs() > scale {
                scale = ex.abs();
            }
            if d > worst {
                worst = d;
            }
        }
    }
    let realisation_rel = round1(&(worst / &scale));
    if !(realisation_rel < 1e-12) {
        return Err(format!("realisation check failed ({realisation_rel:e})"));
    }
    // orientation check on the rounded momenta (exact determinant)
    let d = det4(&[pr[0].clone(), pr[1].clone(), pr[2].clone(), pr[3].clone()]);
    let ds = if d.is_negative() { -1 } else if d.is_zero() { 0 } else { 1 };
    if ds != orientation {
        return Err("realisation orientation mismatch".into());
    }
    Ok(Event { line: input.to_string(), sha256: sha_hex(input.as_bytes()), inv, orientation, mt, m2, gram, p, realisation_rel })
}
