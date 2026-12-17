// event input, exact Gram checks and native chart
// ------------------------------------------------------------------------------------------ input
fn sha_hex(b: &[u8]) -> String {
    use sha2::Digest;
    sha2::Sha256::digest(b).iter().map(|x| format!("{:02x}", x)).collect()
}
fn canon_rat(q: &Rational) -> String {
    format!("{}/{}", q.numerator(), q.denominator())
}
/// strict reduced signed rational NUM/DEN, DEN > 0, "/1" required for integers, no '+', no leading zeros
fn parse_token(t: &str) -> Result<Rational, String> {
    let (n, d) = t.split_once('/').ok_or_else(|| format!("token {t:?}: missing /DEN"))?;
    let digits = |x: &str| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit()) && (x == "0" || !x.starts_with('0'));
    let nb = n.strip_prefix('-').unwrap_or(n);
    if !digits(nb) || !digits(d) || d == "0" || n == "-0" {
        return Err(format!("token {t:?}: not a signed rational NUM/DEN"));
    }
    let q = Rational::from((Integer::from_str(n).map_err(|e| format!("{e:?}"))?, Integer::from_str(d).map_err(|e| format!("{e:?}"))?));
    if canon_rat(&q) != t {
        return Err(format!("token {t:?}: not reduced"));
    }
    Ok(q)
}

/// parsed event: native (h, s, t13, t14, t23, t24) in mt^2 units, orientation, SHA256 of the full line
pub struct NlEvent {
    pub native: [Rational; 6],
    pub orientation: i32,
    pub sha256: String,
}
/// longest accepted event line in bytes (including the LF); longer inputs are rejected before parsing
pub const MAX_INPUT_BYTES: usize = 4096;
pub fn parse_event(input: &str) -> Result<NlEvent, String> {
    if input.len() > MAX_INPUT_BYTES {
        return Err(format!("input longer than {MAX_INPUT_BYTES} bytes"));
    }
    if !input.is_ascii() {
        return Err("input is not ASCII".into());
    }
    let body = input.strip_suffix('\n').ok_or("input must be exactly one line terminated by LF")?;
    if body.bytes().any(|c| c.is_ascii_control()) {
        return Err("input must be exactly one line (no CR, TAB, NUL, other control bytes or extra LF)".into());
    }
    let tok: Vec<&str> = body.split(' ').collect();
    if tok.len() != 7 {
        return Err(format!("expected 7 single-space separated tokens, got {}", tok.len()));
    }
    if tok[0] != "NL1v1" {
        return Err("first token must be NL1v1".into());
    }
    let mut native: [Rational; 6] = Default::default();
    native[0] = Rational::from((Integer::from(H_EXACT.0), Integer::from(H_EXACT.1)));
    for i in 0..5 {
        native[i + 1] = parse_token(tok[i + 1])?;
    }
    let orientation = match tok[6] {
        "1" => 1,
        "-1" => -1,
        o => return Err(format!("orientation must be 1 or -1, got {o:?}")),
    };
    Ok(NlEvent { native, orientation, sha256: sha_hex(input.as_bytes()) })
}

fn gram5(nat: &[Rational; 6]) -> Vec<Vec<Rational>> {
    let (h, s, t13, t14, t23, t24) = (&nat[0], &nat[1], &nat[2], &nat[3], &nat[4], &nat[5]);
    let half = qr("1/2");
    let mut g = vec![vec![rz(); 5]; 5];
    g[2][2] = ri(1);
    g[3][3] = ri(1);
    g[4][4] = h.clone();
    g[0][1] = s.clone() * &half;
    g[0][2] = (ri(1) - t13) * &half;
    g[0][3] = (ri(1) - t14) * &half;
    g[1][2] = (ri(1) - t23) * &half;
    g[1][3] = (ri(1) - t24) * &half;
    let sbh = g[0][2].clone() + &g[0][3] + &g[1][2] + &g[1][3];
    g[2][3] = (h.clone() - s) * &half - ri(1) + sbh;
    for i in 0..4 {
        let gi = |a: usize, b: usize| -> Rational {
            let (x, y) = if a <= b { (a, b) } else { (b, a) };
            g[x][y].clone()
        };
        let v = gi(i, 0) + gi(i, 1) - gi(i, 2) - gi(i, 3);
        g[i][4] = v;
    }
    for i in 0..5 {
        for j in 0..i {
            g[i][j] = g[j][i].clone();
        }
    }
    g
}
fn det4q(m: &[Vec<Rational>]) -> Rational {
    // exact Laplace expansion of the leading 4x4 block
    let det3 = |r: [usize; 3], c: [usize; 3]| -> Rational {
        let a = |i: usize, j: usize| m[r[i]][c[j]].clone();
        a(0, 0) * (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)) - a(0, 1) * (a(1, 0) * a(2, 2) - a(1, 2) * a(2, 0))
            + a(0, 2) * (a(1, 0) * a(2, 1) - a(1, 1) * a(2, 0))
    };
    let mut d = rz();
    for j in 0..4 {
        let cols: Vec<usize> = (0..4).filter(|&c| c != j).collect();
        let t = m[0][j].clone() * det3([1, 2, 3], [cols[0], cols[1], cols[2]]);
        d = if j % 2 == 0 { d + t } else { d - t };
    }
    d
}

/// native chart in mt units: p1 = (E,0,0,E), p2 = (E,0,0,-E), p3 x>0 y=0, sign(y4) = -orientation; Numerica Float 256 bit
fn chart(nat: &[Rational; 6], g: &[Vec<Rational>], orientation: i32) -> Result<[[f64; 4]; 5], String> {
    let p = 256u32;
    let fq = |q: &Rational| Float::from_rational_round(q, p, RoundingDirection::Nearest);
    let one = fq(&ri(1));
    let two = fq(&ri(2));
    let zero = fq(&rz());
    let s = fq(&nat[1]);
    let e = s.sqrt() / &two;
    let two_e = e.clone() * &two;
    let ej = |j: usize| -> (Float, Float) {
        let a = fq(&g[0][j]);
        let b = fq(&g[1][j]);
        ((a.clone() + &b) / &two_e, (b - &a) / &two_e)
    };
    let (e3, z3) = ej(2);
    let (e4, z4) = ej(3);
    let x3sq = e3.clone() * &e3 - z3.clone() * &z3 - one.clone();
    if !(x3sq > zero) {
        return Err("unphysical event: x3^2 <= 0".into());
    }
    let x3 = x3sq.sqrt();
    let x4 = (e3.clone() * &e4 - z3.clone() * &z4 - fq(&g[2][3])) / &x3;
    let y4sq = e4.clone() * &e4 - x4.clone() * &x4 - z4.clone() * &z4 - one.clone();
    if !(y4sq > zero) {
        return Err("unphysical or planar event: y4^2 <= 0".into());
    }
    let y4abs = y4sq.sqrt();
    let y4 = if orientation == 1 { -y4abs } else { y4abs };
    let f = |x: &Float| x.to_rational().to_f64();
    // every chart component must be finite in binary64 (huge but valid rationals would otherwise overflow)
    for x in [&e, &e3, &x3, &z3, &e4, &x4, &y4, &z4] {
        if !f(x).is_finite() {
            return Err("momentum chart not finite in binary64".into());
        }
    }
    let p1 = [f(&e), 0.0, 0.0, f(&e)];
    let p2 = [f(&e), 0.0, 0.0, -f(&e)];
    let p3 = [f(&e3), f(&x3), 0.0, f(&z3)];
    let p4 = [f(&e4), f(&x4), f(&y4), f(&z4)];
    let p5 = [f(&(two_e.clone() - &e3 - &e4)), f(&(-(x3.clone() + &x4))), f(&(-y4.clone())), f(&(-(z3.clone() + &z4)))];
    Ok([p1, p2, p3, p4, p5])
}

/// exact physical checks and momentum chart
fn build_event(ev: &NlEvent) -> Result<(Event, Value), String> {
    let nat = &ev.native;
    let (h, s) = (&nat[0], &nat[1]);
    // threshold s > (2 + sqrt h)^2  <=>  x = s - 4 - h > 0 and x^2 > 16 h
    let x = s.clone() - ri(4) - h;
    if !(x > rz()) || !(x.clone() * &x > ri(16) * h) {
        return Err("below threshold: s <= (2 + sqrt h)^2".into());
    }
    let g = gram5(nat);
    let gd = det4q(&g);
    if !(gd < rz()) {
        return Err("Gram determinant of (p1,p2,p3,p4) not negative: no real non-planar momenta".into());
    }
    let mom = chart(nat, &g, ev.orientation)?;
    let mut worst = 0.0f64;
    for i in 0..5 {
        for j in 0..5 {
            let d = mdot(&mom[i], &mom[j]);
            let ex = g[i][j].to_f64();
            if !ex.is_finite() {
                return Err("exact Gram entry not representable in binary64".into());
            }
            // NaN-propagating (sr27-checked-BB): a NaN residual must fail the check below, not be dropped by f64::max
            worst = nmax(worst, (d - ex).abs() / 16.0f64.max(ex.abs()));
        }
    }
    if mom.iter().flatten().any(|x| !x.is_finite()) {
        return Err("momentum chart not finite in binary64".into());
    }
    if !(worst <= 1e-13) {
        return Err(format!("momentum chart inconsistent with exact Gram ({worst:e})"));
    }
    if mom.iter().any(|p| !(p[0] > 0.0)) {
        return Err("non-positive energy in chart".into());
    }
    let info = json!({"native_mt2": nat.iter().map(canon_rat).collect::<Vec<_>>(), "orientation": ev.orientation,
        "gram_det_sign": -1, "chart_vs_exact_gram_max_rel": worst, "chart": "native frame, Numerica Float 256 bit -> binary64, mt units"});
    Ok((Event { gram: g, mom, label: "NL1v1".into() }, info))
}
