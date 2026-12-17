//! Strict NL1v1 event line parsing, exact chart, and independent multiprecision momentum realization
//! (same rules as the qqlive-core event intake: construct, gram_from_native, validate).
use pp_tth::master_bank::BankPoint;
use sha2::{Digest, Sha256};
use symbolica::domains::{
    float::{Float, Real, RoundingDirection},
    integer::Integer,
    rational::Rational,
};

pub const MT: (i64, i64) = (1733, 10);
pub const MH: i64 = 125;
pub const H_EXACT: (i64, i64) = (1562500, 3003289);
pub const REAL_BITS: u32 = 256;

pub fn rq(a: i64, b: i64) -> Rational {
    Rational::from((a, b))
}

#[derive(Clone, Debug)]
pub struct Event {
    /// The exact input line (incl. LF); empty for internal calibration charts that are not NL1v1 events.
    pub line: String,
    pub line_sha256: String,
    /// [h, s, t13, t14, t23, t24] in mt^2 units, exact.
    pub native: [Rational; 6],
    pub mt: Rational,
    pub orientation: i32,
}

fn canonical_int(tok: &str, positive: bool) -> Result<Integer, String> {
    let (neg, digits) = match tok.strip_prefix('-') {
        Some(d) => (true, d),
        None => (false, tok),
    };
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Err(format!("non-canonical integer {tok:?}"));
    }
    if digits.len() > 1 && digits.starts_with('0') {
        return Err(format!("leading zero in {tok:?}"));
    }
    if neg && (positive || digits == "0") {
        return Err(format!("sign not allowed in {tok:?}"));
    }
    if digits.len() > 400 {
        return Err("integer too long".into());
    }
    let v: Integer = tok.parse().map_err(|_| format!("bad integer {tok:?}"))?;
    Ok(v)
}

/// NUM/DEN, DEN > 0, reduced, canonical digits (zero must be 0/1).
pub fn parse_exact_rational(tok: &str) -> Result<Rational, String> {
    let (n, d) = tok.split_once('/').ok_or(format!("rational {tok:?} must be NUM/DEN"))?;
    let num = canonical_int(n, false)?;
    let den = canonical_int(d, true)?;
    if den.is_zero() {
        return Err(format!("zero denominator in {tok:?}"));
    }
    let r = Rational::from((num.clone(), den.clone()));
    // reduced form check: the normalized rational must reproduce numerator and denominator exactly
    if r.numerator() != num || r.denominator() != den {
        return Err(format!("rational {tok:?} is not reduced"));
    }
    Ok(r)
}

pub fn sha256_hex(b: &[u8]) -> String {
    Sha256::digest(b).iter().map(|x| format!("{x:02x}")).collect()
}

pub fn parse_line(input: &str) -> Result<Event, String> {
    if !input.is_ascii() {
        return Err("event line must be ASCII".into());
    }
    let body = input.strip_suffix('\n').ok_or("event line must end with exactly one LF")?;
    if body.contains('\n') || body.contains('\r') || body.contains('\t') {
        return Err("event must be one line with single LF and no CR/TAB".into());
    }
    let toks: Vec<&str> = body.split(' ').collect();
    if toks.len() != 7 || toks.iter().any(|t| t.is_empty()) {
        return Err("event must be 7 tokens separated by single spaces".into());
    }
    if toks[0] != "NL1v1" {
        return Err("first token must be NL1v1".into());
    }
    let mut x: Vec<Rational> = Vec::with_capacity(5);
    for t in &toks[1..6] {
        x.push(parse_exact_rational(t)?);
    }
    let orientation = match toks[6] {
        "1" => 1,
        "-1" => -1,
        _ => return Err("orientation must be 1 or -1".into()),
    };
    let h = rq(H_EXACT.0, H_EXACT.1);
    let ev = Event {
        line: input.to_string(),
        line_sha256: sha256_hex(input.as_bytes()),
        native: [h, x[0].clone(), x[1].clone(), x[2].clone(), x[3].clone(), x[4].clone()],
        mt: rq(MT.0, MT.1),
        orientation,
    };
    check_physical(&ev)?;
    Ok(ev)
}

pub fn chart(ev: &Event) -> BankPoint {
    BankPoint {
        higgs_mass_squared: ev.native[0].clone(),
        coordinates: [ev.native[1].clone(), ev.native[2].clone(), ev.native[3].clone(), ev.native[4].clone(), ev.native[5].clone()],
    }
}

/// Gram matrix of (p1,p2,p3,p4) in mt^2 units from native invariants (pinned hepkit-event rule).
pub fn gram_from_native(n: &[Rational; 6]) -> [[Rational; 4]; 4] {
    let (h, s, t13, t14, t23, t24) = (&n[0], &n[1], &n[2], &n[3], &n[4], &n[5]);
    let half = rq(1, 2);
    let one = rq(1, 1);
    let z = rq(0, 1);
    let mut g: [[Rational; 4]; 4] = std::array::from_fn(|_| std::array::from_fn(|_| z.clone()));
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

/// Exact physical-region checks (all exact): s > (2 + sqrt h)^2 via s > 4 and energies/Gram in construct.
pub fn check_physical(ev: &Event) -> Result<(), String> {
    let s = &ev.native[1];
    if *s <= rq(4, 1) {
        return Err("unphysical: s <= 4 mt^2".into());
    }
    for (i, t) in ev.native[2..].iter().enumerate() {
        if *t >= rq(0, 1) {
            return Err(format!("unphysical: t{} >= 0", ["13", "14", "23", "24"][i]));
        }
    }
    construct(ev, REAL_BITS).map(|_| ())
}

fn fq(q: &Rational, p: u32) -> Float {
    Float::from_rational_round(q, p, RoundingDirection::Nearest)
}

pub type Mom = [[Rational; 4]; 5];

/// Momenta in GeV at `prec` bits; every component is the exact dyadic value of the Float.
/// E = mt sqrt(s)/2, p1 = (E,0,0,E), p2 = (E,0,0,-E); sign(det[p1;p2;p3;p4]) = orientation.
pub fn construct(ev: &Event, prec: u32) -> Result<Mom, String> {
    let g = gram_from_native(&ev.native);
    let mt = fq(&ev.mt, prec);
    let mt2 = mt.clone() * &mt;
    let s = fq(&ev.native[1], prec);
    let e = mt.clone() * &s.sqrt() / fq(&rq(2, 1), prec);
    let two_e = e.clone() * fq(&rq(2, 1), prec);
    let ej = |j: usize| -> (Float, Float) {
        let a = mt2.clone() * fq(&g[0][j], prec);
        let b = mt2.clone() * fq(&g[1][j], prec);
        ((a.clone() + &b) / &two_e, (b - &a) / &two_e)
    };
    let (e3, z3) = ej(2);
    let (e4, z4) = ej(3);
    let zero = fq(&rq(0, 1), prec);
    let x3sq = e3.clone() * &e3 - z3.clone() * &z3 - mt2.clone();
    if !(x3sq > zero) {
        return Err("unphysical: x3^2 <= 0".into());
    }
    let x3 = x3sq.sqrt();
    let p34 = mt2.clone() * fq(&g[2][3], prec);
    let x4 = (e3.clone() * &e4 - z3.clone() * &z4 - p34) / &x3;
    let y4sq = e4.clone() * &e4 - x4.clone() * &x4 - z4.clone() * &z4 - mt2.clone();
    if !(y4sq > zero) {
        return Err("unphysical/planar: y4^2 <= 0 (Gram determinant not negative)".into());
    }
    if !(y4sq.clone() > e4.clone() * &e4 * fq(&rq(1, 1000), prec)) {
        return Err("near-planar: y4^2 <= 1e-3 E4^2 (refused, outside the certified realization margin)".into());
    }
    let y4abs = y4sq.sqrt();
    let y4 = if ev.orientation == 1 { -y4abs } else { y4abs };
    let p1 = [e.clone(), zero.clone(), zero.clone(), e.clone()];
    let p2 = [e.clone(), zero.clone(), zero.clone(), -e.clone()];
    let p3 = [e3.clone(), x3.clone(), zero.clone(), z3.clone()];
    let p4 = [e4.clone(), x4.clone(), y4.clone(), z4.clone()];
    let p5 = [two_e.clone() - &e3 - &e4, -(x3.clone() + &x4), -y4.clone(), -(z3.clone() + &z4)];
    if !(p5[0] > zero) || !(e3 > zero) || !(e4 > zero) {
        return Err("unphysical: nonpositive energy".into());
    }
    let mut out: Mom = std::array::from_fn(|_| std::array::from_fn(|_| rq(0, 1)));
    for (i, v) in [p1, p2, p3, p4, p5].iter().enumerate() {
        for mu in 0..4 {
            out[i][mu] = v[mu].to_rational();
        }
    }
    Ok(out)
}

pub fn mdot(a: &[Rational; 4], b: &[Rational; 4]) -> Rational {
    &(&(&(&a[0] * &b[0]) - &(&a[1] * &b[1])) - &(&a[2] * &b[2])) - &(&a[3] * &b[3])
}

pub fn det4(m: [&[Rational; 4]; 4]) -> Rational {
    let det3 = |r: [usize; 3], c: [usize; 3]| -> Rational {
        let a = |i: usize, j: usize| &m[r[i]][c[j]];
        &(&(a(0, 0) * &(&(a(1, 1) * a(2, 2)) - &(a(1, 2) * a(2, 1)))) - &(a(0, 1) * &(&(a(1, 0) * a(2, 2)) - &(a(1, 2) * a(2, 0)))))
            + &(a(0, 2) * &(&(a(1, 0) * a(2, 1)) - &(a(1, 1) * a(2, 0))))
    };
    let mut d = rq(0, 1);
    for j in 0..4 {
        let cols: Vec<usize> = (0..4).filter(|&c| c != j).collect();
        let minor = det3([1, 2, 3], [cols[0], cols[1], cols[2]]);
        let t = &m[0][j] * &minor;
        d = if j % 2 == 0 { &d + &t } else { &d - &t };
    }
    d
}

/// Exact chart [h, s, t13, t14, t23, t24] of a momentum set with given masses.
pub fn chart_of(mom: &Mom, mt: &Rational, mh: &Rational) -> [Rational; 6] {
    let mt2 = mt * mt;
    let two = rq(2, 1);
    let one = rq(1, 1);
    let t = |i: usize, j: usize| &one - &(&(&two * &mdot(&mom[i], &mom[j])) / &mt2);
    [&(mh * mh) / &mt2, &(&two * &mdot(&mom[0], &mom[1])) / &mt2, t(0, 2), t(0, 3), t(1, 2), t(1, 3)]
}

pub struct Realized {
    pub mom64: [[f64; 4]; 5],
    pub mt64: f64,
    pub mh64: f64,
    /// relative offsets of the binary64 chart from the exact chart, order h,s,t13,t14,t23,t24
    pub chart_offsets: [f64; 6],
    pub hp_chart_offsets: [f64; 6],
    pub max_shell_rel_hp: f64,
    pub max_conservation_rel_hp: f64,
    pub det_sign_binary64: i32,
}

fn relq(a: &Rational, b: &Rational) -> f64 {
    if b.is_zero() {
        return if a.is_zero() { 0.0 } else { f64::INFINITY };
    }
    (&(a - b) / b).to_f64()
}

/// Realize at REAL_BITS, round each component to nearest binary64, recompute everything exactly.
pub fn realize(ev: &Event) -> Result<Realized, String> {
    let hp = construct(ev, REAL_BITS)?;
    let mt64 = ev.mt.to_f64();
    let mh64 = MH as f64;
    let mut mom64 = [[0f64; 4]; 5];
    let mut m64q: Mom = std::array::from_fn(|_| std::array::from_fn(|_| rq(0, 1)));
    for i in 0..5 {
        for mu in 0..4 {
            let f = hp[i][mu].to_f64();
            if !f.is_finite() {
                return Err("non-finite realized momentum".into());
            }
            mom64[i][mu] = f;
            m64q[i][mu] = Rational::try_from(f).map_err(|_| "binary64 to rational".to_string())?;
        }
    }
    let mhq = rq(MH, 1);
    let exact = &ev.native;
    let mt64q = Rational::try_from(mt64).map_err(|_| "mt64")?;
    let c64 = chart_of(&m64q, &mt64q, &mhq);
    let chp = chart_of(&hp, &ev.mt, &mhq);
    let mut chart_offsets = [0f64; 6];
    let mut hp_chart_offsets = [0f64; 6];
    for k in 0..6 {
        chart_offsets[k] = relq(&c64[k], &exact[k]);
        hp_chart_offsets[k] = relq(&chp[k], &exact[k]);
    }
    let mt2 = &ev.mt * &ev.mt;
    let m2 = [rq(0, 1), rq(0, 1), mt2.clone(), mt2.clone(), &mhq * &mhq];
    let escale = &hp[0][0] + &hp[1][0];
    let e2 = &escale * &escale;
    let mut shell = 0f64;
    for i in 0..5 {
        shell = shell.max((&(&mdot(&hp[i], &hp[i]) - &m2[i]) / &e2).to_f64().abs());
    }
    let mut cons = 0f64;
    for mu in 0..4 {
        let r = &(&(&(&hp[0][mu] + &hp[1][mu]) - &hp[2][mu]) - &hp[3][mu]) - &hp[4][mu];
        cons = cons.max((&r / &escale).to_f64().abs());
    }
    let d = det4([&m64q[0], &m64q[1], &m64q[2], &m64q[3]]);
    let det_sign_binary64 = if d.is_zero() { 0 } else if d > rq(0, 1) { 1 } else { -1 };
    if det_sign_binary64 != ev.orientation {
        return Err("realized binary64 orientation differs from the requested orientation".into());
    }
    Ok(Realized { mom64, mt64, mh64, chart_offsets, hp_chart_offsets, max_shell_rel_hp: shell, max_conservation_rel_hp: cons, det_sign_binary64 })
}
