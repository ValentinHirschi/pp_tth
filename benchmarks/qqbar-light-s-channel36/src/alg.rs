//! Exact algebra: rational polynomials / rational functions in eps over Symbolica's Rational,
//! linear Gamma arguments n + a eps, nested-bubble master evaluator, exact symbolic Laurent
//! series via Symbolica Atom::series, and an independent numeric complex Gamma (Stirling).
use std::collections::BTreeMap;
use std::str::FromStr;
use symbolica::prelude::*;

pub fn q(n: i64) -> Rational {
    Rational::from(n)
}
pub fn qq(n: i64, d: i64) -> Rational {
    Rational::new(Integer::from(n), Integer::from(d))
}

/// exact parse of "a", "a/b", decimals "x.yyyEzz"
pub fn parse_q(s: &str) -> Result<Rational, String> {
    let s = s.trim();
    if let Some((n, d)) = s.split_once('/') {
        let n = Integer::from_str(n.trim()).map_err(|_| format!("bad rational {s}"))?;
        let d = Integer::from_str(d.trim()).map_err(|_| format!("bad rational {s}"))?;
        if d.is_zero() {
            return Err(format!("zero denominator {s}"));
        }
        return Ok(Rational::new(n, d));
    }
    let (mant, exp) = match s.find(|c| c == 'e' || c == 'E') {
        Some(i) => (&s[..i], s[i + 1..].parse::<i64>().map_err(|_| format!("bad exponent {s}"))?),
        None => (s, 0),
    };
    let neg = mant.starts_with('-');
    let m = mant.trim_start_matches(['-', '+']);
    let (ip, fp) = match m.split_once('.') {
        Some((a, b)) => (a, b),
        None => (m, ""),
    };
    if ip.is_empty() && fp.is_empty() {
        return Err(format!("bad number {s}"));
    }
    if !ip.chars().chain(fp.chars()).all(|c| c.is_ascii_digit()) {
        return Err(format!("bad number {s}"));
    }
    let digits = format!("{}{}", ip, fp);
    let num = Integer::from_str(if digits.is_empty() { "0" } else { &digits }).map_err(|_| format!("bad {s}"))?;
    let e10 = exp - fp.len() as i64;
    let mut r = Rational::new(num, Integer::from(1));
    let ten = q(10);
    if e10 >= 0 {
        r = r * &ten.pow(e10 as u64);
    } else {
        r = r / &ten.pow((-e10) as u64);
    }
    Ok(if neg { -r } else { r })
}

// ------------------------------------------------------------------ polynomials in eps
#[derive(Clone, Debug)]
pub struct Poly(pub Vec<Rational>); // low degree first

impl Poly {
    pub fn c(x: Rational) -> Poly {
        Poly(vec![x])
    }
    pub fn lin(c0: Rational, c1: Rational) -> Poly {
        Poly(vec![c0, c1])
    }
    pub fn is_zero(&self) -> bool {
        self.0.iter().all(|x| x.is_zero())
    }
    pub fn add(&self, o: &Poly) -> Poly {
        let n = self.0.len().max(o.0.len());
        Poly((0..n)
            .map(|i| {
                let a = self.0.get(i).cloned().unwrap_or_else(Rational::zero);
                let b = o.0.get(i).cloned().unwrap_or_else(Rational::zero);
                a + &b
            })
            .collect())
    }
    pub fn mul(&self, o: &Poly) -> Poly {
        if self.0.is_empty() || o.0.is_empty() {
            return Poly(vec![]);
        }
        let mut out = vec![Rational::zero(); self.0.len() + o.0.len() - 1];
        for (i, a) in self.0.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in o.0.iter().enumerate() {
                out[i + j] = out[i + j].clone() + &(a * b);
            }
        }
        Poly(out)
    }
    pub fn scale(&self, x: &Rational) -> Poly {
        Poly(self.0.iter().map(|a| a * x).collect())
    }
    /// substitute D = 4 - 2 eps into a polynomial given in D
    pub fn from_d(pd: &[Rational]) -> Poly {
        let mut res = Poly(vec![Rational::zero()]);
        let dl = Poly::lin(q(4), q(-2));
        for c in pd.iter().rev() {
            res = res.mul(&dl);
            res.0[0] = res.0[0].clone() + c;
        }
        res
    }
    pub fn eval_q(&self, x: &Rational) -> Rational {
        let mut r = Rational::zero();
        for c in self.0.iter().rev() {
            r = r * x + c;
        }
        r
    }
    pub fn eval_c(&self, x: &Complex<Float>, prec: u32) -> Complex<Float> {
        let z = Float::with_val(prec, 0);
        let mut r = Complex::new(z.clone(), z.clone());
        for c in self.0.iter().rev() {
            r = r * x + Complex::new(z.from_rational(c), z.clone());
        }
        r
    }
    pub fn to_atom(&self, eps: &Atom) -> Atom {
        let mut a = Atom::num(0);
        for (i, c) in self.0.iter().enumerate() {
            if !c.is_zero() {
                a = a + &(Atom::num(c.clone()) * &eps.pow(Atom::num(i as i64)));
            }
        }
        a
    }
}

#[derive(Clone, Debug)]
pub struct RatFn {
    pub num: Poly,
    pub den: Poly,
}

impl RatFn {
    pub fn one() -> RatFn {
        RatFn { num: Poly::c(q(1)), den: Poly::c(q(1)) }
    }
    pub fn c(x: Rational) -> RatFn {
        RatFn { num: Poly::c(x), den: Poly::c(q(1)) }
    }
    pub fn new(num: Poly, den: Poly) -> RatFn {
        assert!(!den.is_zero(), "zero denominator");
        RatFn { num, den }
    }
    pub fn mul(&self, o: &RatFn) -> RatFn {
        RatFn { num: self.num.mul(&o.num), den: self.den.mul(&o.den) }
    }
    pub fn add(&self, o: &RatFn) -> RatFn {
        RatFn { num: self.num.mul(&o.den).add(&o.num.mul(&self.den)), den: self.den.mul(&o.den) }
    }
    pub fn scale(&self, x: &Rational) -> RatFn {
        RatFn { num: self.num.scale(x), den: self.den.clone() }
    }
    pub fn powi(&self, e: i32) -> RatFn {
        let (b, n) = if e >= 0 { (self.clone(), e) } else { (RatFn { num: self.den.clone(), den: self.num.clone() }, -e) };
        let mut r = RatFn::one();
        for _ in 0..n {
            r = r.mul(&b);
        }
        r
    }
    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }
    pub fn eval_q(&self, x: &Rational) -> Rational {
        self.num.eval_q(x) / &self.den.eval_q(x)
    }
    pub fn eval_c(&self, x: &Complex<Float>, prec: u32) -> Complex<Float> {
        self.num.eval_c(x, prec) / self.den.eval_c(x, prec)
    }
    pub fn to_atom(&self, eps: &Atom) -> Atom {
        self.num.to_atom(eps) / &self.den.to_atom(eps)
    }
}

// ------------------------------------------------------------------ Gamma arguments
/// linear form n + a eps
#[derive(Clone, Debug)]
pub struct Lf {
    pub n: Rational,
    pub a: Rational,
}
impl Lf {
    pub fn new(n: Rational, a: Rational) -> Lf {
        Lf { n, a }
    }
    pub fn int(n: i64) -> Lf {
        Lf { n: q(n), a: q(0) }
    }
    pub fn add(&self, o: &Lf) -> Lf {
        Lf { n: self.n.clone() + &o.n, a: self.a.clone() + &o.a }
    }
    pub fn sub(&self, o: &Lf) -> Lf {
        Lf { n: self.n.clone() - &o.n, a: self.a.clone() - &o.a }
    }
    pub fn neg(&self) -> Lf {
        Lf { n: -self.n.clone(), a: -self.a.clone() }
    }
    pub fn is_zero(&self) -> bool {
        self.n.is_zero() && self.a.is_zero()
    }
}
pub fn d_lf() -> Lf {
    Lf::new(q(4), q(-2))
}
pub fn h_lf() -> Lf {
    Lf::new(q(2), q(-1))
}

/// rational(eps) * prod Gamma(lf)^e  (one term of a coefficient function times a closed master)
#[derive(Clone, Debug)]
pub struct Term {
    pub coef: RatFn,
    pub gammas: Vec<(Lf, i32)>,
}

impl Term {
    pub fn mul(&self, o: &Term) -> Term {
        let mut g = self.gammas.clone();
        g.extend(o.gammas.iter().cloned());
        Term { coef: self.coef.mul(&o.coef), gammas: g }
    }
    pub fn with_coef(&self, c: &RatFn) -> Term {
        Term { coef: self.coef.mul(c), gammas: self.gammas.clone() }
    }
    /// reduce every Gamma(n + a eps) to Gamma(1 + a eps) x Pochhammer rational factors.
    /// Returns None if the term vanishes identically (1/Gamma(non-positive integer)).
    pub fn canonical(&self) -> Option<(RatFn, BTreeMap<String, (Rational, i32)>)> {
        let mut c = self.coef.clone();
        let mut sig: BTreeMap<String, (Rational, i32)> = BTreeMap::new();
        for (lf, e) in &self.gammas {
            assert!(lf.n.is_integer(), "non-integer Gamma argument");
            let n = lf.n.numerator().to_i64().unwrap();
            if lf.a.is_zero() {
                if n >= 1 {
                    let f = Rational::new(Integer::factorial((n - 1) as u32), Integer::from(1));
                    c = c.mul(&RatFn::c(f).powi(*e));
                } else if *e < 0 {
                    return None;
                } else {
                    panic!("Gamma pole at non-positive integer in numerator");
                }
                continue;
            }
            let mut p = RatFn::one();
            if n >= 1 {
                for j in 1..n {
                    p = p.mul(&RatFn::new(Poly::lin(q(j), lf.a.clone()), Poly::c(q(1))));
                }
            } else {
                for j in n..=0 {
                    p = p.mul(&RatFn::new(Poly::c(q(1)), Poly::lin(q(j), lf.a.clone())));
                }
            }
            c = c.mul(&p.powi(*e));
            let k = format!("{}", lf.a);
            let ent = sig.entry(k).or_insert((lf.a.clone(), 0));
            ent.1 += e;
        }
        sig.retain(|_, v| v.1 != 0);
        Some((c, sig))
    }
    /// independent numeric evaluation at complex eps (direct Gamma via Stirling)
    pub fn eval_c(&self, eps: &Complex<Float>, prec: u32, bern: &[Rational]) -> Complex<Float> {
        let mut v = self.coef.eval_c(eps, prec);
        let z = Float::with_val(prec, 0);
        for (lf, e) in &self.gammas {
            let arg = Complex::new(z.from_rational(&lf.n), z.clone()) + eps.clone() * Complex::new(z.from_rational(&lf.a), z.clone());
            if lf.a.is_zero() && lf.n <= Rational::zero() {
                if *e < 0 {
                    return Complex::new(z.clone(), z.clone());
                }
                panic!("Gamma pole");
            }
            let g = cgamma(&arg, prec, bern);
            for _ in 0..e.abs() {
                if *e > 0 {
                    v = v * &g;
                } else {
                    v = v / g.clone();
                }
            }
        }
        v
    }
}

fn gp(num: Vec<Lf>, den: Vec<Lf>) -> Term {
    let mut g: Vec<(Lf, i32)> = num.into_iter().map(|l| (l, 1)).collect();
    g.extend(den.into_iter().map(|l| (l, -1)));
    Term { coef: RatFn::one(), gammas: g }
}
pub fn zero_term() -> Term {
    Term { coef: RatFn::c(q(0)), gammas: vec![] }
}

/// massless Euclidean bubble with powers a, b at p^2 = 1
pub fn g2(a: &Lf, b: &Lf) -> Term {
    let h = h_lf();
    let d = d_lf();
    gp(vec![a.add(b).sub(&h), h.sub(a), h.sub(b)], vec![a.clone(), b.clone(), d.sub(&a.add(b))])
}
/// massless one-loop triangle with two light-like legs, powers a1, a3 adjacent to the massive leg
/// and a2 between the light-like legs (Euclidean, Q^2 = 1)
pub fn tri(a1: &Lf, a2: &Lf, a3: &Lf) -> Term {
    let h = h_lf();
    let d = d_lf();
    let a = a1.add(a2).add(a3);
    gp(vec![a.sub(&h), h.sub(&a).add(a1), h.sub(&a).add(a3)], vec![a1.clone(), a3.clone(), d.sub(&a)])
}

// ------------------------------------------------------------------ nested-bubble masters
/// momentum vectors over basis (k1, k2, p1, p2); p1^2 = p2^2 = 0, 2 p1.p2 = 1 (Euclidean scale)
pub type V4 = [i64; 4];
fn vsq_ext(v: &V4) -> i64 {
    assert!(v[0] == 0 && v[1] == 0);
    v[2] * v[3]
}
fn vnorm(v: &V4, l: usize) -> V4 {
    let c = v[l];
    [v[0] * c, v[1] * c, v[2] * c, v[3] * c]
}
const LOOP_BASES: [[[i64; 2]; 2]; 5] = [[[1, 0], [0, 1]], [[1, 1], [0, 1]], [[1, -1], [0, 1]], [[1, 0], [1, 1]], [[1, 0], [-1, 1]]];

pub fn master(props: &[V4], nu: &[i64]) -> Result<Term, String> {
    let pr: Vec<(V4, Lf)> = (0..props.len()).filter(|&j| nu[j] > 0).map(|j| (props[j], Lf::int(nu[j]))).collect();
    for m in LOOP_BASES.iter() {
        let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        assert!(det.abs() == 1);
        let inv = [[m[1][1] * det, -m[0][1] * det], [-m[1][0] * det, m[0][0] * det]];
        let newp: Vec<(V4, Lf)> = pr
            .iter()
            .map(|(qv, a)| {
                let mut r = *qv;
                r[0] = qv[0] * inv[0][0] + qv[1] * inv[1][0];
                r[1] = qv[0] * inv[0][1] + qv[1] * inv[1][1];
                (r, a.clone())
            })
            .collect();
        if newp.iter().any(|(v, _)| v[0].abs() > 1 || v[1].abs() > 1) {
            continue;
        }
        for (inner, outer) in [(0usize, 1usize), (1, 0)] {
            if let Some(v) = nested(&newp, inner, outer)? {
                return Ok(v);
            }
        }
    }
    Err(format!("no bubble subloop for nu={:?}", nu))
}

fn nested(props: &[(V4, Lf)], inner: usize, outer: usize) -> Result<Option<Term>, String> {
    let dep: Vec<&(V4, Lf)> = props.iter().filter(|(v, _)| v[inner] != 0).collect();
    let rest: Vec<(V4, Lf)> = props.iter().filter(|(v, _)| v[inner] == 0).cloned().collect();
    if dep.len() <= 1 {
        return Ok(Some(zero_term()));
    }
    if dep.len() > 2 {
        return Ok(None);
    }
    let (qa, a) = (vnorm(&dep[0].0, inner), dep[0].1.clone());
    let (qb, b) = (vnorm(&dep[1].0, inner), dep[1].1.clone());
    let qd: V4 = [qb[0] - qa[0], qb[1] - qa[1], qb[2] - qa[2], qb[3] - qa[3]];
    let fac = g2(&a, &b);
    let x = h_lf().sub(&a).sub(&b);
    if qd[0] == 0 && qd[1] == 0 {
        let s2 = vsq_ext(&qd);
        if s2 == 0 {
            return Ok(Some(zero_term()));
        }
        if s2.abs() != 1 {
            return Err("unexpected external scale".into());
        }
        return Ok(Some(fac.mul(&one_loop(&rest, outer)?)));
    }
    let mut merged = false;
    let mut newp = vec![];
    for (v, p) in rest {
        let same = v == qd;
        let opp = v == [-qd[0], -qd[1], -qd[2], -qd[3]];
        if same || opp {
            newp.push((v, p.sub(&x)));
            merged = true;
        } else {
            newp.push((v, p));
        }
    }
    if !merged {
        newp.push((qd, x.neg()));
    }
    Ok(Some(fac.mul(&one_loop(&newp, outer)?)))
}

fn one_loop(props: &[(V4, Lf)], l: usize) -> Result<Term, String> {
    let pr: Vec<(V4, Lf)> = props.iter().filter(|(_, a)| !a.is_zero()).map(|(v, a)| (vnorm(v, l), a.clone())).collect();
    if pr.iter().any(|(v, _)| v[l] == 0) {
        return Err("propagator independent of the outer loop".into());
    }
    if pr.len() <= 1 {
        return Ok(zero_term());
    }
    let ext: Vec<V4> = pr.iter().map(|(v, _)| [0, 0, v[2], v[3]]).collect();
    let pw: Vec<Lf> = pr.iter().map(|(_, a)| a.clone()).collect();
    let dif = |i: usize, j: usize| -> V4 { [0, 0, ext[j][2] - ext[i][2], ext[j][3] - ext[i][3]] };
    if pr.len() == 2 {
        let s2 = vsq_ext(&dif(0, 1));
        if s2 == 0 {
            return Ok(zero_term());
        }
        if s2.abs() != 1 {
            return Err("scale".into());
        }
        return Ok(g2(&pw[0], &pw[1]));
    }
    if pr.len() == 3 {
        for (i, j, k) in [(0, 1, 2), (0, 2, 1), (1, 2, 0)] {
            if vsq_ext(&dif(i, j)) != 0 && vsq_ext(&dif(i, k)) == 0 && vsq_ext(&dif(j, k)) == 0 {
                return Ok(tri(&pw[i], &pw[k], &pw[j]));
            }
        }
        return Err("one-loop triangle kinematics".into());
    }
    Err("one-loop with >3 propagators".into())
}

// ------------------------------------------------------------------ exact symbolic series
pub struct Syms {
    pub eps: Symbol,
    pub ge: Symbol,
    pub z: Vec<Symbol>, // z[k] = zeta(k), k = 2..=KMAX
}
pub const KMAX: usize = 9;
pub const LO: i32 = -4;
pub const HI: i32 = 2;

impl Syms {
    pub fn new() -> Syms {
        let z = (0..=KMAX).map(|k| symbol!(&format!("q36z{}", k))).collect();
        Syms { eps: symbol!("q36eps"), ge: symbol!("q36gE"), z }
    }
    /// sum_j e_j ln Gamma(1 + a_j eps) = -gE p1 eps + sum_{k>=2} (-1)^k zeta_k p_k eps^k / k
    pub fn lngamma_sum(&self, sig: &BTreeMap<String, (Rational, i32)>) -> Atom {
        let e = Atom::var(self.eps);
        let mut out = Atom::num(0);
        for k in 1..=KMAX {
            let mut pk = Rational::zero();
            for (a, m) in sig.values() {
                pk = pk + &(a.pow(k as u64) * &q(*m as i64));
            }
            if pk.is_zero() {
                continue;
            }
            let c = if k == 1 { -pk } else { pk * &qq(if k % 2 == 0 { 1 } else { -1 }, k as i64) };
            let sym = if k == 1 { Atom::var(self.ge) } else { Atom::var(self.z[k]) };
            out = out + &(Atom::num(c) * &sym * &e.pow(Atom::num(k as i64)));
        }
        out
    }
}

/// exact Laurent coefficients LO..=HI of sum_sig R_sig(eps) exp(E_sig(eps));
/// returns coefficients and the number of signatures kept / pruned.
pub fn exact_series(sy: &Syms, groups: &BTreeMap<String, (BTreeMap<String, (Rational, i32)>, RatFn)>) -> Result<(Vec<Atom>, usize, usize), String> {
    let e = Atom::var(sy.eps);
    let mut coeffs: Vec<Atom> = (LO..=HI).map(|_| Atom::num(0)).collect();
    let (mut kept, mut pruned) = (0, 0);
    for (_k, (sig, r)) in groups {
        if r.is_zero() {
            pruned += 1;
            continue;
        }
        kept += 1;
        let ex = sy.lngamma_sum(sig).exp();
        let full = r.to_atom(&e) * &ex;
        let ser = full.series(sy.eps, 0, HI as i64).map_err(|x| format!("series: {x:?}"))?;
        for (i, o) in (LO..=HI).enumerate() {
            if let Some(c) = ser.coefficient(q(o as i64)) {
                coeffs[i] = coeffs[i].clone() + &c;
            }
        }
        // orders below LO must vanish
        for o in (LO - 6)..LO {
            if let Some(c) = ser.coefficient(q(o as i64)) {
                if !c.expand().is_zero() {
                    return Err(format!("pole deeper than eps^{LO}"));
                }
            }
        }
    }
    Ok((coeffs.into_iter().map(|c| c.expand()).collect(), kept, pruned))
}

/// group a list of terms by Gamma signature (one grouped reduction): sum of rational coefficients
pub fn reduce_terms(terms: &[Term]) -> BTreeMap<String, (BTreeMap<String, (Rational, i32)>, RatFn)> {
    let mut out: BTreeMap<String, (BTreeMap<String, (Rational, i32)>, RatFn)> = BTreeMap::new();
    for t in terms {
        if t.coef.is_zero() {
            continue;
        }
        if let Some((c, sig)) = t.canonical() {
            let key = sig.iter().map(|(k, v)| format!("{}:{}", k, v.1)).collect::<Vec<_>>().join(",");
            match out.get_mut(&key) {
                Some(ent) => ent.1 = ent.1.add(&c),
                None => {
                    out.insert(key, (sig, c));
                }
            }
        }
    }
    out
}

// ------------------------------------------------------------------ numeric constants
pub fn bernoulli(n: usize) -> Vec<Rational> {
    let mut b = vec![q(1)];
    for m in 1..=n {
        let mut s = Rational::zero();
        let mut binom = Integer::from(1); // C(m+1, k)
        for k in 0..m {
            if k > 0 {
                binom = binom * Integer::from((m + 2 - k) as i64) / Integer::from(k as i64);
            }
            s = s + &(Rational::new(binom.clone(), Integer::from(1)) * &b[k]);
        }
        b.push(-(s / &q((m + 1) as i64)));
    }
    b
}

/// complex Gamma by upward recurrence + Stirling series (independent of the zeta expansion)
pub fn cgamma(z: &Complex<Float>, prec: u32, bern: &[Rational]) -> Complex<Float> {
    let zf = Float::with_val(prec, 0);
    let shift = {
        let re = z.re.to_f64();
        let need = 80.0 - re.floor();
        if need > 0.0 { need as i64 } else { 0 }
    };
    let mut w = z.clone();
    let mut den = Complex::new(zf.one(), zf.clone());
    for _ in 0..shift {
        den = den * &w;
        w = w + Complex::new(zf.one(), zf.clone());
    }
    let half = Complex::new(zf.from_rational(&qq(1, 2)), zf.clone());
    let lw = w.log();
    let two_pi = zf.pi() * zf.from_i64(2);
    let mut lg = (w.clone() - half) * &lw - w.clone() + Complex::new(two_pi.log() / zf.from_i64(2), zf.clone());
    let winv = Complex::new(zf.one(), zf.clone()) / w.clone();
    let w2inv = winv.clone() * &winv;
    let mut pw = winv.clone();
    let kmax = bern.len() / 2 - 1;
    for k in 1..=kmax {
        let b = &bern[2 * k];
        let c = b.clone() / &q(((2 * k) * (2 * k - 1)) as i64);
        lg = lg + pw.clone() * Complex::new(zf.from_rational(&c), zf.clone());
        pw = pw * &w2inv;
    }
    lg.exp() / den
}

/// zeta(s), integer s >= 2, Borwein's algorithm with exact rational partial sums
pub fn zeta_int(s: u32, prec: u32) -> Float {
    let zf = Float::with_val(prec, 0);
    let n = ((prec as f64) * 0.3933 + 10.0) as i64;
    // d_k = n sum_{i=0}^k (n+i-1)! 4^i / ((n-i)! (2i)!)
    let mut d: Vec<Rational> = vec![];
    let mut acc = Rational::zero();
    for i in 0..=n {
        let t = Rational::new(
            Integer::factorial((n + i - 1) as u32) * Integer::from(4).pow(i as u64),
            Integer::factorial((n - i) as u32) * Integer::factorial((2 * i) as u32),
        );
        acc = acc + &t;
        d.push(acc.clone() * &q(n));
    }
    let dn = d[n as usize].clone();
    let mut sum = Rational::zero();
    for k in 0..n {
        let term = (d[k as usize].clone() - &dn) / &Rational::new(Integer::from(k + 1).pow(s as u64), Integer::from(1));
        sum = if k % 2 == 0 { sum + &term } else { sum - &term };
    }
    let fac = q(1) - &Rational::new(Integer::from(1), Integer::from(2).pow((s - 1) as u64));
    let r = -(sum / &(dn * &fac));
    zf.from_rational(&r)
}

pub struct Consts {
    pub prec: u32,
    pub map: std::collections::HashMap<Atom, Float>,
    pub pi: Float,
    pub ge: Float,
}
pub fn consts(sy: &Syms, prec: u32) -> Consts {
    let zf = Float::with_val(prec, 0);
    let pi = zf.pi();
    let ge = zf.euler();
    let mut map = std::collections::HashMap::new();
    map.insert(Atom::var(sy.ge), ge.clone());
    for k in 2..=KMAX {
        let v = if k % 2 == 0 {
            // zeta(2m) = (-1)^{m+1} B_{2m} (2 pi)^{2m} / (2 (2m)!)
            let b = bernoulli(k);
            let m = k / 2;
            let sgn = if (m + 1) % 2 == 0 { q(1) } else { q(-1) };
            let c = sgn * &b[k] / &Rational::new(Integer::factorial(k as u32) * Integer::from(2), Integer::from(1));
            let tp = pi.clone() * zf.from_i64(2);
            zf.from_rational(&c) * tp.pow(k as u64)
        } else {
            zeta_int(k as u32, prec)
        };
        map.insert(Atom::var(sy.z[k]), v);
    }
    Consts { prec, map, pi, ge }
}

pub fn eval_atom(a: &Atom, c: &Consts) -> Result<Float, String> {
    if a.is_zero() {
        return Ok(Float::with_val(c.prec, 0));
    }
    a.evaluate_with_prec(&c.map, c.prec).map_err(|e| format!("evaluate: {e:?}"))
}
