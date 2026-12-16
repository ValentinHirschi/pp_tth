//! NL1v1 event: one ASCII line "NL1v1 s t13 t14 t23 t24 orientation\n" in the native conventions of
//! docs/conventions.md, units mt^2, fixed mt = 1733/10 GeV, mH = 125 GeV, h = mH^2/mt^2 = 1562500/3003289
//! (exact, never from f64). Kinematics: p1 = q, p2 = qbar incoming massless; p3 = t, p4 = tbar outgoing
//! (mass mt), p5 = H; s = (p1+p2)^2, tij = (pi - pj)^2.
use crate::util::*;
use numerica::domains::rational::Rational;

pub const TAG: &str = "NL1v1";
pub const MT_NUM: i64 = 1733;
pub const MT_DEN: i64 = 10;
pub const MH: i64 = 125;
pub const H_NUM: i64 = 1562500;
pub const H_DEN: i64 = 3003289;
pub const MAX_LINE: usize = 4096;

pub fn mt() -> Rational {
    rq(MT_NUM, MT_DEN)
}
pub fn mt2() -> Rational {
    let m = mt();
    &m * &m
}
/// h derived exactly from the fixed masses and cross-checked against the contract constant
pub fn h() -> Rational {
    let mh = ri(MH);
    let hv = &(&mh * &mh) / &mt2();
    assert!(hv == rq(H_NUM, H_DEN), "h constant mismatch");
    hv
}

#[derive(Clone, Debug, PartialEq)]
pub struct Nl1Event {
    /// (s, t13, t14, t23, t24) in units mt^2
    pub vars: [Rational; 5],
    pub orientation: i32,
    /// sha256 (lowercase hex) of the complete line including the LF
    pub sha256: String,
    pub line: String,
}

pub fn var_names() -> [&'static str; 5] {
    ["s", "t13", "t14", "t23", "t24"]
}
pub fn native_names() -> [&'static str; 6] {
    ["h", "s", "t13", "t14", "t23", "t24"]
}
pub fn chart_names() -> [&'static str; 7] {
    ["v12", "v23", "v34", "v45", "v15", "mt2", "q2"]
}

/// strict intake: exactly one ASCII line terminated by a single LF, single spaces, 7 tokens, no lookup.
pub fn parse_line(input: &str) -> Result<Nl1Event, String> {
    if input.len() > MAX_LINE {
        return Err("event: line too long".into());
    }
    if !input.is_ascii() {
        return Err("event: non-ASCII bytes".into());
    }
    let body = input.strip_suffix('\n').ok_or("event: line must end with a single LF")?;
    if body.bytes().any(|c| c == b'\n' || c == b'\r' || c == b'\t' || !(0x20..0x7f).contains(&c)) {
        return Err("event: exactly one line of printable ASCII required (no CR/TAB/extra LF)".into());
    }
    let toks: Vec<&str> = body.split(' ').collect();
    if toks.len() != 7 || toks.iter().any(|t| t.is_empty()) {
        return Err("event: need exactly 7 tokens separated by single spaces".into());
    }
    if toks[0] != TAG {
        return Err(format!("event: first token must be {TAG}"));
    }
    let mut vars: [Rational; 5] = Default::default();
    for i in 0..5 {
        vars[i] = parse_reduced_rat(toks[i + 1]).map_err(|e| format!("event: {}: {e}", var_names()[i]))?;
    }
    let orientation = match toks[6] {
        "1" => 1,
        "-1" => -1,
        _ => return Err("event: orientation must be 1 or -1".into()),
    };
    let ev = Nl1Event { vars, orientation, sha256: sha_hex(input.as_bytes()), line: input.to_string() };
    ev.check_physical()?;
    // complete physicality: the exact algebraic construction (real x3, y4, positive energies) must exist
    crate::radical::exact_momenta(&ev)?;
    Ok(ev)
}

impl Nl1Event {
    /// canonical line from exact values (used to construct fresh events; round-trips through parse_line)
    pub fn line_of(vars: &[Rational; 5], orientation: i32) -> String {
        let mut t = String::from(TAG);
        for v in vars {
            t.push(' ');
            t += &rstr(v);
        }
        t += if orientation == 1 { " 1\n" } else { " -1\n" };
        t
    }
    pub fn native(&self) -> [Rational; 6] {
        [h(), self.vars[0].clone(), self.vars[1].clone(), self.vars[2].clone(), self.vars[3].clone(), self.vars[4].clone()]
    }
    pub fn s(&self) -> &Rational {
        &self.vars[0]
    }
    /// exact physicality: threshold s > (2+sqrt h)^2, strictly negative 4x4 Gram determinant of (p1..p4)
    /// (real, non-planar momenta), positive energies; the algebraic realization re-checks all of these.
    pub fn check_physical(&self) -> Result<(), String> {
        let h = h();
        let s = self.s();
        let x = &(s - &ri(4)) - &h;
        if !(x > rz()) || !(&x * &x > &ri(16) * &h) {
            return Err("unphysical: threshold s <= (2+sqrt h)^2".into());
        }
        let g = gram_from_native(&self.native());
        let d = det4([&g[0], &g[1], &g[2], &g[3]]);
        if !d.is_negative() {
            return Err(if d.is_zero() { "unphysical: planar configuration (Gram det = 0), orientation undefined".into() } else { "unphysical: Gram det > 0 (no real momenta)".into() });
        }
        Ok(())
    }
    pub fn chart(&self) -> [Rational; 7] {
        chart_from_native(&self.native())
    }
}

/// Gram matrix (units mt^2) of (p1, p2, p3, p4); p5 on the Higgs shell fixes p3.p4
pub fn gram_from_native(n: &[Rational; 6]) -> [[Rational; 4]; 4] {
    let (h, s, t13, t14, t23, t24) = (&n[0], &n[1], &n[2], &n[3], &n[4], &n[5]);
    let half = rq(1, 2);
    let one = ri(1);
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

/// crossed T1 chart (p3 <-> p4 crossing) of the native invariants;
/// independently re-derived from the exact legs in `radical::exact_identities`.
pub fn chart_from_native(n: &[Rational; 6]) -> [Rational; 7] {
    let g0 = gram_from_native(n);
    let perm = [0usize, 1, 3, 2];
    let mut g: [[Rational; 4]; 4] = Default::default();
    for i in 0..4 {
        for j in 0..4 {
            g[i][j] = g0[perm[i]][perm[j]].clone();
        }
    }
    let dot = |a: &[i64; 4], b: &[i64; 4]| -> Rational {
        let mut r = rz();
        for i in 0..4 {
            for j in 0..4 {
                if a[i] != 0 && b[j] != 0 {
                    r = &r + &(&ri(a[i] * b[j]) * &g[i][j]);
                }
            }
        }
        r
    };
    let c1 = [0, 0, -1, 0];
    let c2 = [-1, -1, 1, 1];
    let c3 = [0, 0, 0, -1];
    let c4 = [1, 0, 0, 0];
    let c5 = [0, 1, 0, 0];
    let two = ri(2);
    [&two * &dot(&c1, &c2), &two * &dot(&c2, &c3), &two * &dot(&c3, &c4), &two * &dot(&c4, &c5), &two * &dot(&c1, &c5), ri(1), dot(&c2, &c2)]
}

pub fn det4(m: [&[Rational; 4]; 4]) -> Rational {
    let det3 = |r: [usize; 3], c: [usize; 3]| -> Rational {
        let a = |i: usize, j: usize| &m[r[i]][c[j]];
        &(&(a(0, 0) * &(&(a(1, 1) * a(2, 2)) - &(a(1, 2) * a(2, 1)))) - &(a(0, 1) * &(&(a(1, 0) * a(2, 2)) - &(a(1, 2) * a(2, 0)))))
            + &(a(0, 2) * &(&(a(1, 0) * a(2, 1)) - &(a(1, 1) * a(2, 0))))
    };
    let mut d = rz();
    for j in 0..4 {
        let cols: Vec<usize> = (0..4).filter(|&c| c != j).collect();
        let minor = det3([1, 2, 3], [cols[0], cols[1], cols[2]]);
        let t = &m[0][j] * &minor;
        d = if j % 2 == 0 { &d + &t } else { &d - &t };
    }
    d
}
