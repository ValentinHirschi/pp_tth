//! Events from external momenta: exact parsing, validation, invariants, and the two Born
//! overlaps <B|B_k> by (A) an analytic Dirac-trace polynomial in the dot products (exact Q) and
//! (B) explicit Weyl-basis Dirac matrices in Complex<Float> (independent numerical route).
use crate::q36::alg::q;
use std::collections::HashMap;
use symbolica::prelude::*;

#[derive(Clone, Debug)]
pub struct Event {
    pub name: String,
    pub mt: Rational,  // top mass used everywhere (momenta: file value; chart: declared exact unit)
    pub mh: Rational,  // file Higgs mass (provenance; momenta route uses it for the threshold)
    pub mh2: Rational, // m_H^2 entering the on-shell/threshold checks
    pub p: Option<Vec<[Rational; 4]>>, // momenta p1 q, p2 qbar (in), p3 t, p4 tbar, p5 H
    pub d: [[Rational; 5]; 5],         // dot products
    pub route: String,
    pub scales: Vec<(String, String, Rational)>, // (label, rule, mu^2 GeV^2), explicit only
}

pub fn qf(x: &Rational) -> f64 {
    x.to_f64()
}

pub fn det4(m: &[[Rational; 4]; 4]) -> Rational {
    // Laplace expansion (exact)
    let mut tot = Rational::zero();
    let perms = permutations4();
    for (p, sg) in perms {
        let mut t = q(sg);
        for i in 0..4 {
            t = t * &m[i][p[i]];
        }
        tot = tot + &t;
    }
    tot
}
fn permutations4() -> Vec<([usize; 4], i64)> {
    let mut out = vec![];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let p = [a, b, c, d];
                    let mut seen = [false; 4];
                    let mut ok = true;
                    for &x in &p {
                        if seen[x] {
                            ok = false;
                        }
                        seen[x] = true;
                    }
                    if !ok {
                        continue;
                    }
                    let mut inv = 0;
                    for i in 0..4 {
                        for j in i + 1..4 {
                            if p[i] > p[j] {
                                inv += 1;
                            }
                        }
                    }
                    out.push((p, if inv % 2 == 0 { 1 } else { -1 }));
                }
            }
        }
    }
    out
}

pub fn s_of(ev: &Event) -> Rational {
    ev.d[0][0].clone() + &ev.d[1][1] + &(ev.d[0][1].clone() * &q(2))
}

// ------------------------------------------------------------------ (A) analytic Dirac traces
type Mono = [u8; 16]; // exponents of d_ij (15, i<=j) and m
pub type TPoly = HashMap<Mono, Rational>;
fn didx(i: usize, j: usize) -> usize {
    let (a, b) = if i <= j { (i, j) } else { (j, i) };
    // index in upper triangle of 5x5
    let mut k = 0;
    for x in 0..5 {
        for y in x..5 {
            if x == a && y == b {
                return k;
            }
            k += 1;
        }
    }
    unreachable!()
}
fn padd(a: &mut TPoly, b: &TPoly, c: &Rational) {
    for (m, v) in b {
        let e = a.entry(*m).or_insert_with(Rational::zero);
        *e = e.clone() + &(v.clone() * c);
    }
    a.retain(|_, v| !v.is_zero());
}
fn pmul(a: &TPoly, b: &TPoly) -> TPoly {
    let mut out: TPoly = HashMap::new();
    for (m1, v1) in a {
        for (m2, v2) in b {
            let mut m = [0u8; 16];
            for i in 0..16 {
                m[i] = m1[i] + m2[i];
            }
            let e = out.entry(m).or_insert_with(Rational::zero);
            *e = e.clone() + &(v1.clone() * v2);
        }
    }
    out.retain(|_, v| !v.is_zero());
    out
}
fn pconst(c: Rational) -> TPoly {
    let mut p = HashMap::new();
    if !c.is_zero() {
        p.insert([0u8; 16], c);
    }
    p
}
type Vc = [Rational; 5];
fn dot(u: &Vc, v: &Vc) -> TPoly {
    let mut p: TPoly = HashMap::new();
    for i in 0..5 {
        for j in 0..5 {
            if u[i].is_zero() || v[j].is_zero() {
                continue;
            }
            let mut m = [0u8; 16];
            m[didx(i, j)] = 1;
            let e = p.entry(m).or_insert_with(Rational::zero);
            *e = e.clone() + &(u[i].clone() * &v[j]);
        }
    }
    p.retain(|_, v| !v.is_zero());
    p
}
#[derive(Clone)]
enum It {
    V(Vc),
    Mu,
}
fn trace_vecs(seq: &[Vc]) -> TPoly {
    if seq.is_empty() {
        return pconst(q(4));
    }
    if seq.len() % 2 == 1 {
        return HashMap::new();
    }
    let mut out: TPoly = HashMap::new();
    for j in 1..seq.len() {
        let sgn = if j % 2 == 1 { q(1) } else { q(-1) };
        let mut rest: Vec<Vc> = vec![];
        for (k, v) in seq.iter().enumerate() {
            if k != 0 && k != j {
                rest.push(v.clone());
            }
        }
        let t = pmul(&dot(&seq[0], &seq[j]), &trace_vecs(&rest));
        padd(&mut out, &t, &sgn);
    }
    out
}
fn trace_items(seq: &[It]) -> TPoly {
    let mus: Vec<usize> = seq.iter().enumerate().filter(|(_, x)| matches!(x, It::Mu)).map(|(i, _)| i).collect();
    if mus.is_empty() {
        let v: Vec<Vc> = seq.iter().map(|x| if let It::V(a) = x { a.clone() } else { unreachable!() }).collect();
        return trace_vecs(&v);
    }
    assert!(mus.len() == 2, "exactly one contracted pair");
    let i0 = mus[0];
    let rot: Vec<It> = seq[i0..].iter().chain(seq[..i0].iter()).cloned().collect();
    let j = mus[1] - i0;
    let x: Vec<Vc> = rot[1..j].iter().map(|x| if let It::V(a) = x { a.clone() } else { unreachable!() }).collect();
    let y: Vec<Vc> = rot[j + 1..].iter().map(|x| if let It::V(a) = x { a.clone() } else { unreachable!() }).collect();
    // gamma^mu X gamma_mu in four dimensions
    match x.len() {
        0 => {
            let mut t = trace_vecs(&y);
            for v in t.values_mut() {
                *v = v.clone() * &q(4);
            }
            t
        }
        1 => {
            let mut s = vec![x[0].clone()];
            s.extend(y);
            let mut t = trace_vecs(&s);
            for v in t.values_mut() {
                *v = v.clone() * &q(-2);
            }
            t
        }
        2 => {
            let mut t = pmul(&dot(&x[0], &x[1]), &trace_vecs(&y));
            for v in t.values_mut() {
                *v = v.clone() * &q(4);
            }
            t
        }
        3 => {
            let mut s = vec![x[2].clone(), x[1].clone(), x[0].clone()];
            s.extend(y);
            let mut t = trace_vecs(&s);
            for v in t.values_mut() {
                *v = v.clone() * &q(-2);
            }
            t
        }
        _ => panic!("contraction length"),
    }
}
/// factor = sum of (coef, mass power, optional slashed item)
type Factor = Vec<(Rational, u8, Option<It>)>;
fn slash_plus_m(v: Vc, msign: i64) -> Factor {
    vec![(q(1), 0, Some(It::V(v))), (q(msign), 1, None)]
}
fn single(it: It) -> Factor {
    vec![(q(1), 0, Some(it))]
}
fn trace_factors(fs: &[Factor]) -> TPoly {
    // expand
    let mut terms: Vec<(Rational, u8, Vec<It>)> = vec![(q(1), 0, vec![])];
    for f in fs {
        let mut nt = vec![];
        for (c, mp, seq) in &terms {
            for (c2, mp2, it) in f {
                let mut s2 = seq.clone();
                if let Some(x) = it {
                    s2.push(x.clone());
                }
                nt.push((c.clone() * c2, mp + mp2, s2));
            }
        }
        terms = nt;
    }
    let mut out: TPoly = HashMap::new();
    for (c, mp, seq) in terms {
        let mut t = trace_items(&seq);
        if mp > 0 {
            let mut mm = HashMap::new();
            let mut m = [0u8; 16];
            m[15] = mp;
            mm.insert(m, q(1));
            t = pmul(&t, &mm);
        }
        padd(&mut out, &t, &c);
    }
    out
}
fn e(i: usize) -> Vc {
    let mut v: Vc = Default::default();
    for k in 0..5 {
        v[k] = q(if k == i { 1 } else { 0 });
    }
    v
}
fn vlin(c: &[(usize, i64)]) -> Vc {
    let mut v: Vc = Default::default();
    for k in 0..5 {
        v[k] = q(0);
    }
    for (i, x) in c {
        v[*i] = v[*i].clone() + &q(*x);
    }
    v
}

pub struct BornPolys {
    pub lh: [[TPoly; 2]; 2], // L_{mu nu} H^{mu nu}(k, kk), numerators only
    pub terms: usize,
    pub atom_sha256: String,
}

/// Derive the analytic spin-summed interference polynomials (k = 0: H next to t, 1: next to tbar).
pub fn born_polys() -> BornPolys {
    let p0 = vlin(&[(2, 1), (4, 1)]); // P0 = p3 + p5
    let p1 = vlin(&[(3, -1), (4, -1)]); // P1 = -(p4 + p5)
    let nk = |k: usize, a: It| -> Vec<Factor> {
        if k == 0 { vec![slash_plus_m(p0.clone(), 1), single(a)] } else { vec![single(a), slash_plus_m(p1.clone(), 1)] }
    };
    let nbar = |k: usize, b: It| -> Vec<Factor> {
        if k == 0 { vec![single(b), slash_plus_m(p0.clone(), 1)] } else { vec![slash_plus_m(p1.clone(), 1), single(b)] }
    };
    let h = |k: usize, kk: usize, a: It, b: It| -> TPoly {
        let mut fs = vec![slash_plus_m(e(2), 1)];
        fs.extend(nk(k, a));
        fs.push(slash_plus_m(e(3), -1));
        fs.extend(nbar(kk, b));
        trace_factors(&fs)
    };
    let mut lh: [[TPoly; 2]; 2] = Default::default();
    let mut terms = 0;
    for k in 0..2 {
        for kk in 0..2 {
            let mut t: TPoly = HashMap::new();
            padd(&mut t, &h(k, kk, It::V(e(1)), It::V(e(0))), &q(4));
            padd(&mut t, &h(k, kk, It::V(e(0)), It::V(e(1))), &q(4));
            let hmm = h(k, kk, It::Mu, It::Mu);
            padd(&mut t, &pmul(&dot(&e(0), &e(1)), &hmm), &q(-4));
            terms += t.len();
            lh[k][kk] = t;
        }
    }
    // Symbolica atom of the formula (hash of its canonical printed form)
    let names: Vec<String> = {
        let mut v = vec![];
        for x in 0..5 {
            for y in x..5 {
                v.push(format!("q36d{}{}", x + 1, y + 1));
            }
        }
        v.push("q36mt".into());
        v
    };
    let vars: Vec<Atom> = names.iter().map(|n| Atom::var(symbol!(n))).collect();
    let mut txt = String::new();
    for k in 0..2 {
        for kk in 0..2 {
            let mut a = Atom::num(0);
            for (m, c) in &lh[k][kk] {
                let mut t = Atom::num(c.clone());
                for i in 0..16 {
                    if m[i] > 0 {
                        t = t * &vars[i].pow(Atom::num(m[i] as i64));
                    }
                }
                a = a + &t;
            }
            txt.push_str(&format!("LH[{k}][{kk}]={};", a.expand()));
        }
    }
    use sha2::{Digest, Sha256};
    let h = Sha256::digest(txt.as_bytes());
    BornPolys { lh, terms, atom_sha256: h.iter().map(|b| format!("{b:02x}")).collect() }
}

pub fn eval_tpoly(p: &TPoly, ev: &Event) -> Rational {
    let mut vals = vec![];
    for x in 0..5 {
        for y in x..5 {
            vals.push(ev.d[x][y].clone());
        }
    }
    vals.push(ev.mt.clone());
    let mut tot = Rational::zero();
    for (m, c) in p {
        let mut t = c.clone();
        for i in 0..16 {
            if m[i] > 0 {
                t = t * &vals[i].pow(m[i] as u64);
            }
        }
        tot = tot + &t;
    }
    tot
}

/// exact Born overlaps <B|B_k> (spin and colour summed, GeV^-2) from the analytic traces
pub fn born_exact(bp: &BornPolys, ev: &Event) -> [Rational; 2] {
    let m2 = ev.mt.clone() * &ev.mt;
    let dk = [
        ev.d[2][2].clone() + &(ev.d[2][4].clone() * &q(2)) + &ev.d[4][4] - &m2,
        ev.d[3][3].clone() + &(ev.d[3][4].clone() * &q(2)) + &ev.d[4][4] - &m2,
    ];
    let s = s_of(ev);
    let mut out = [Rational::zero(), Rational::zero()];
    for k in 0..2 {
        let mut t = Rational::zero();
        for kk in 0..2 {
            t = t + &(eval_tpoly(&bp.lh[k][kk], ev) / &(dk[k].clone() * &dk[kk]));
        }
        out[k] = t * &q(2) / &(s.clone() * &s);
    }
    out
}

// ------------------------------------------------------------------ (B) Weyl-basis matrices
type C = Complex<Float>;
type M4 = Vec<Vec<C>>;
fn czero(p: u32) -> C {
    Complex::new(Float::with_val(p, 0), Float::with_val(p, 0))
}
fn mzero(p: u32) -> M4 {
    (0..4).map(|_| (0..4).map(|_| czero(p)).collect()).collect()
}
fn mmul(a: &M4, b: &M4, p: u32) -> M4 {
    let mut c = mzero(p);
    for i in 0..4 {
        for j in 0..4 {
            let mut s = czero(p);
            for k in 0..4 {
                s = s + a[i][k].clone() * &b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}
fn madd(a: &M4, b: &M4, cb: &C) -> M4 {
    (0..4).map(|i| (0..4).map(|j| a[i][j].clone() + b[i][j].clone() * cb).collect()).collect()
}
fn mtrace(a: &M4, p: u32) -> C {
    let mut s = czero(p);
    for i in 0..4 {
        s = s + a[i][i].clone();
    }
    s
}
fn weyl_gammas(p: u32) -> Vec<M4> {
    let z = Float::with_val(p, 0);
    let c = |re: i64, im: i64| Complex::new(z.from_i64(re), z.from_i64(im));
    // gamma^0 = [[0,1],[1,0]], gamma^i = [[0, sigma_i],[-sigma_i, 0]]
    let sig: [[[(i64, i64); 2]; 2]; 3] = [[[(0, 0), (1, 0)], [(1, 0), (0, 0)]], [[(0, 0), (0, -1)], [(0, 1), (0, 0)]], [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]];
    let mut g = vec![];
    let mut g0 = mzero(p);
    for i in 0..2 {
        g0[i][i + 2] = c(1, 0);
        g0[i + 2][i] = c(1, 0);
    }
    g.push(g0);
    for s in sig.iter() {
        let mut gi = mzero(p);
        for i in 0..2 {
            for j in 0..2 {
                gi[i][j + 2] = c(s[i][j].0, s[i][j].1);
                gi[i + 2][j] = c(-s[i][j].0, -s[i][j].1);
            }
        }
        g.push(gi);
    }
    g
}

/// numerical Born overlaps with explicit Weyl-basis matrices (needs momenta)
pub fn born_matrix(ev: &Event, prec: u32) -> Option<[C; 2]> {
    let p = ev.p.as_ref()?;
    let z = Float::with_val(prec, 0);
    let g = weyl_gammas(prec);
    let met = [1i64, -1, -1, -1];
    let mom: Vec<[Float; 4]> = p.iter().map(|v| [z.from_rational(&v[0]), z.from_rational(&v[1]), z.from_rational(&v[2]), z.from_rational(&v[3])]).collect();
    let slash = |v: &[Float; 4]| -> M4 {
        let mut m = mzero(prec);
        for mu in 0..4 {
            let cf = Complex::new(v[mu].clone() * z.from_i64(met[mu]), z.clone());
            m = madd(&m, &g[mu], &cf);
        }
        m
    };
    let mut id = mzero(prec);
    for i in 0..4 {
        id[i][i] = Complex::new(z.one(), z.clone());
    }
    let mt = z.from_rational(&ev.mt);
    let cm = Complex::new(mt.clone(), z.clone());
    let cmm = Complex::new(-mt.clone(), z.clone());
    let add4 = |a: &[Float; 4], b: &[Float; 4], sa: i64, sb: i64| -> [Float; 4] {
        [a[0].clone() * z.from_i64(sa) + b[0].clone() * z.from_i64(sb), a[1].clone() * z.from_i64(sa) + b[1].clone() * z.from_i64(sb), a[2].clone() * z.from_i64(sa) + b[2].clone() * z.from_i64(sb), a[3].clone() * z.from_i64(sa) + b[3].clone() * z.from_i64(sb)]
    };
    let mdotf = |a: &[Float; 4], b: &[Float; 4]| a[0].clone() * &b[0] - a[1].clone() * &b[1] - a[2].clone() * &b[2] - a[3].clone() * &b[3];
    let pp = [add4(&mom[2], &mom[4], 1, 1), add4(&mom[3], &mom[4], -1, -1)];
    let dd = [mdotf(&pp[0], &pp[0]) - mt.clone() * &mt, mdotf(&pp[1], &pp[1]) - mt.clone() * &mt];
    let sp: Vec<M4> = pp.iter().map(|x| madd(&slash(x), &id, &cm)).collect();
    let n = |k: usize, mu: usize| -> M4 { if k == 0 { mmul(&sp[0], &g[mu], prec) } else { mmul(&g[mu], &sp[1], prec) } };
    // bar(N) = gamma^0 N^dagger gamma^0
    let bar = |m: &M4| -> M4 {
        let mut dag = mzero(prec);
        for i in 0..4 {
            for j in 0..4 {
                dag[i][j] = m[j][i].conj();
            }
        }
        mmul(&mmul(&g[0], &dag, prec), &g[0], prec)
    };
    let s1 = slash(&mom[0]);
    let s2 = slash(&mom[1]);
    let s3m = madd(&slash(&mom[2]), &id, &cm);
    let s4m = madd(&slash(&mom[3]), &id, &cmm);
    let mut l = vec![vec![czero(prec); 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            l[a][b] = mtrace(&mmul(&mmul(&mmul(&s2, &g[a], prec), &s1, prec), &g[b], prec), prec);
        }
    }
    let s = mdotf(&add4(&mom[0], &mom[1], 1, 1), &add4(&mom[0], &mom[1], 1, 1));
    let mut out = [czero(prec), czero(prec)];
    for k in 0..2 {
        let mut tot = czero(prec);
        for kk in 0..2 {
            for a in 0..4 {
                let nka = n(k, a);
                for b in 0..4 {
                    let nb = bar(&n(kk, b));
                    let hm = mmul(&mmul(&mmul(&s3m, &nka, prec), &s4m, prec), &nb, prec);
                    let hv = mtrace(&hm, prec) / Complex::new(dd[k].clone() * &dd[kk], z.clone());
                    let w = z.from_i64(met[a] * met[b]);
                    tot = tot + l[a][b].conj() * &hv * Complex::new(w, z.clone());
                }
            }
        }
        out[k] = tot * Complex::new(z.from_i64(2), z.clone()) / Complex::new(s.clone() * &s, z.clone());
    }
    Some(out)
}
