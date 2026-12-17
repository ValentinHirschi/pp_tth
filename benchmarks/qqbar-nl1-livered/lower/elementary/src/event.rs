//! NL1v1 event intake: one ASCII line "NL1v1 s t13 t14 t23 t24 orientation\n", invariants in units
//! mt^2 with fixed mt = 1733/10 GeV and mH = 125 GeV, so h = mH^2/mt^2 = 1562500/3003289 exactly.
//! p1, p2 incoming massless, p3, p4 outgoing tops, p5 Higgs; s = (p1+p2)^2, tij = (pi - pj)^2.
use crate::util::*;
use numerica::domains::rational::Rational;

pub const TAG: &str = "NL1v1";
pub const MAX_LINE: usize = 4096;

/// h from the fixed masses, exactly
pub fn contract_h() -> Rational {
    let mt = Rational::new(1733, 10);
    let mh = Rational::new(125, 1);
    let h = &(&mh * &mh) / &(&mt * &mt);
    assert!(h == Rational::new(1562500, 3003289), "h constant mismatch");
    h
}

#[derive(Clone, Debug)]
pub struct Event {
    /// h = mH^2/mt^2
    pub h: Rational,
    /// (s, t13, t14, t23, t24) in units mt^2
    pub vars: [Rational; 5],
    /// +1 or -1 for line input; 0 for a bare coordinate chart (no orientation given)
    pub orientation: i32,
    /// SHA-256 of the complete input line including LF, or of the canonical chart line
    pub sha256: String,
    pub line: String,
}

impl Event {
    /// x = [1, h, s, t13, t14, t23, t24]
    pub fn coords(&self) -> [Rational; 7] {
        [
            Rational::new(1, 1),
            self.h.clone(),
            self.vars[0].clone(),
            self.vars[1].clone(),
            self.vars[2].clone(),
            self.vars[3].clone(),
            self.vars[4].clone(),
        ]
    }
}

/// Strict intake: exactly one ASCII line terminated by a single LF, single spaces, 7 tokens.
pub fn parse_line(input: &str) -> Result<Event, String> {
    if input.len() > MAX_LINE {
        return Err("event: line too long".into());
    }
    if !input.is_ascii() {
        return Err("event: non-ASCII bytes".into());
    }
    let body = input.strip_suffix('\n').ok_or("event: line must end with a single LF")?;
    if body.bytes().any(|c| !(0x20..0x7f).contains(&c)) {
        return Err("event: exactly one line of printable ASCII required (no CR/TAB/extra LF)".into());
    }
    let toks: Vec<&str> = body.split(' ').collect();
    if toks.len() != 7 || toks.iter().any(|t| t.is_empty()) {
        return Err("event: need exactly 7 tokens separated by single spaces".into());
    }
    if toks[0] != TAG {
        return Err(format!("event: first token must be {TAG}"));
    }
    let names = ["s", "t13", "t14", "t23", "t24"];
    let mut vars: [Rational; 5] = Default::default();
    for i in 0..5 {
        vars[i] = parse_reduced_rat(toks[i + 1]).map_err(|e| format!("event: {}: {e}", names[i]))?;
    }
    let orientation = match toks[6] {
        "1" => 1,
        "-1" => -1,
        _ => return Err("event: orientation must be 1 or -1".into()),
    };
    let ev = Event { h: contract_h(), vars, orientation, sha256: sha_hex(input.as_bytes()), line: input.to_string() };
    check_physical(&ev.h, &ev.vars)?;
    Ok(ev)
}

/// A bare coordinate chart [h, s, t13, t14, t23, t24] (exact rationals, e.g. a binary64 anchor).
/// The same physical-region checks apply; orientation is not part of a chart.
pub fn chart(h: Rational, vars: [Rational; 5]) -> Result<Event, String> {
    if !(h > Rational::new(0, 1)) {
        return Err("chart: h must be positive".into());
    }
    check_physical(&h, &vars)?;
    let mut line = String::from("chart");
    line.push(' ');
    line += &rstr(&h);
    for v in &vars {
        line.push(' ');
        line += &rstr(v);
    }
    line.push('\n');
    Ok(Event { h, vars, orientation: 0, sha256: sha_hex(line.as_bytes()), line })
}

/// Physical region: s > (2+sqrt h)^2 and a strictly negative Gram determinant of (p1,p2,p3,p4).
pub fn check_physical(h: &Rational, vars: &[Rational; 5]) -> Result<(), String> {
    let s = &vars[0];
    let x = &(s - &Rational::new(4, 1)) - h;
    if !(x > Rational::new(0, 1)) || !(&x * &x > &Rational::new(16, 1) * h) {
        return Err("unphysical: below production threshold s <= (2+sqrt h)^2".into());
    }
    let g = gram(h, vars);
    let d = det4(&g);
    if !d.is_negative() {
        return Err(if d.is_zero() {
            "unphysical: planar configuration (Gram determinant 0)".into()
        } else {
            "unphysical: Gram determinant > 0 (no real momenta)".into()
        });
    }
    Ok(())
}

/// Gram matrix of (p1, p2, p3, p4) in units mt^2; p5 on the Higgs shell fixes p3.p4.
pub fn gram(h: &Rational, v: &[Rational; 5]) -> [[Rational; 4]; 4] {
    let (s, t13, t14, t23, t24) = (&v[0], &v[1], &v[2], &v[3], &v[4]);
    let half = Rational::new(1, 2);
    let one = Rational::new(1, 1);
    let mut g: [[Rational; 4]; 4] = Default::default();
    g[2][2] = one.clone();
    g[3][3] = one.clone();
    g[0][1] = s * &half;
    g[0][2] = &(&one - t13) * &half;
    g[0][3] = &(&one - t14) * &half;
    g[1][2] = &(&one - t23) * &half;
    g[1][3] = &(&one - t24) * &half;
    let sum = &(&(&g[0][2] + &g[0][3]) + &g[1][2]) + &g[1][3];
    g[2][3] = &(&(&(h - s) * &half) - &one) + &sum;
    for i in 0..4 {
        for j in i + 1..4 {
            g[j][i] = g[i][j].clone();
        }
    }
    g
}

pub fn det4(m: &[[Rational; 4]; 4]) -> Rational {
    let det3 = |r: [usize; 3], c: [usize; 3]| -> Rational {
        let a = |i: usize, j: usize| &m[r[i]][c[j]];
        &(&(a(0, 0) * &(&(a(1, 1) * a(2, 2)) - &(a(1, 2) * a(2, 1)))) - &(a(0, 1) * &(&(a(1, 0) * a(2, 2)) - &(a(1, 2) * a(2, 0)))))
            + &(a(0, 2) * &(&(a(1, 0) * a(2, 1)) - &(a(1, 1) * a(2, 0))))
    };
    let mut d = Rational::new(0, 1);
    for j in 0..4 {
        let cols: Vec<usize> = (0..4).filter(|&c| c != j).collect();
        let minor = det3([1, 2, 3], [cols[0], cols[1], cols[2]]);
        let t = &m[0][j] * &minor;
        d = if j % 2 == 0 { &d + &t } else { &d - &t };
    }
    d
}
