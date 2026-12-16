//! Event-independent grouped form factors: exact sum over masters of R_nu(eps) grouped onto the three canonical
//! master series, F_core(c,P,reim) = sum_s Rgrp_s(eps) E_s(eps) exact in Q[pi, zeta_odd]; numeric
//! F = exp(+-2 pi i eps) exp(-g gamma_E eps) (F_core^re + i F_core^im).
use crate::exact::*;
use crate::masters::{Bank, MSer};
use crate::num::*;
use serde_json::Value;
use std::collections::BTreeMap;
use symbolica::domains::float::Float;
use symbolica::domains::rational::Rational;

pub const SERIES: [&str; 3] = ["S1", "S2", "S3"];

#[derive(Clone, Default)]
pub struct Tamper {
    pub sheet_minus: bool,       // T2
    pub basis_s3_to_s1: bool,    // T3: first S3 master of the route-a list mapped to S1
    pub order_shift_s2: bool,    // T4: S2 multiplied by eps
    pub flip_d_side: Option<String>, // T5a
    pub flip_side: Option<String>,   // X1: sign of the whole side
}

pub struct Side {
    pub name: String,
    pub props: Vec<[i64; 4]>,
    /// exact form factors: (c, P, reim) -> XSer (core, without phase and gamma factor)
    pub core: BTreeMap<(String, String, String), XSer>,
    /// grouped rational functions of D: (c, P, reim, series) -> (P, Q), for Furry
    pub ratfun: BTreeMap<(String, String, String, usize), (Vec<Rational>, Vec<Rational>)>,
}

pub struct FFBank {
    pub sides: BTreeMap<String, Side>,
    pub series: Vec<MSer>, // canonical S1..S3
    pub g: i32,
    pub hi: i32,
    pub min_r_lo: i32,
    pub masters_checked: usize,
    pub masters_distinct: usize,
    pub master_series_of: BTreeMap<String, usize>,
    pub map97_exact: (usize, usize), // (entries, exactly equal to their series)
    pub depth_k: i32,
    pub basis_used_equals_exact: bool,
}

fn props_of(v: &Value) -> Vec<[i64; 4]> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|d| {
            let g = |k: &str| d.get(k).and_then(|x| x.as_i64()).unwrap_or(0);
            [g("k1"), g("k2"), g("p1"), g("p2")]
        })
        .collect()
}
fn master_props(fp: &[[i64; 4]], nu: &[i64]) -> Vec<([i64; 4], (i64, i64))> {
    let mut out = vec![];
    for (j, &a) in nu.iter().enumerate() {
        if a == 0 {
            continue;
        }
        assert!(a > 0 && j < fp.len(), "master exponent outside family props");
        out.push((fp[j], (a, 0)));
    }
    out
}
fn qlist(v: &Value) -> Vec<Rational> {
    v.as_array().unwrap().iter().map(|x| qparse(x.as_str().unwrap())).collect()
}

/// Build the bank: canonical series from masters.json representatives, every route-a master mapped exactly.
pub fn build(red: &Value, mtab: &Value, hi_ff: i32, tamper: &Tamper) -> Result<FFBank, String> {
    let sides_v = red["sides"].as_object().unwrap();
    // 1) rational series of every coefficient to know the pole order (induced poles)
    let rhi = hi_ff + 2; // masters start at eps^-2
    let mut rs: BTreeMap<(String, String, String, String, String), (RSer, (Vec<Rational>, Vec<Rational>))> = BTreeMap::new();
    let mut min_lo = 0;
    for (name, side) in sides_v {
        for (key, d) in side["coeffs"].as_object().unwrap() {
            let parts: Vec<&str> = key.split('|').collect();
            for (nu, nd) in d.as_object().unwrap() {
                let num = qlist(&nd[0]);
                let den = qlist(&nd[1]);
                let r = ratfun_series(&num, &den, rhi);
                min_lo = min_lo.min(r.lo); // structural: -(order of the zero of Q(D) at D = 4)
                rs.insert((name.clone(), parts[0].into(), parts[1].into(), parts[2].into(), nu.clone()), (r, (num, den)));
            }
        }
    }
    // 2) masters to the depth required by the induced poles
    let need_e = hi_ff - min_lo;
    let mut depth = need_e + 6;
    let (mut bank, series) = loop {
        let mut bank = Bank::new(depth);
        let mut ser = vec![];
        for sid in SERIES {
            let rep: Vec<Vec<i64>> = serde_json::from_value(mtab["series"][sid]["representative_propagators"].clone())
                .map_err(|e| e.to_string())?;
            let props: Vec<([i64; 4], (i64, i64))> = rep.iter().map(|r| ([r[0], r[1], r[2], r[3]], (r[4], 0))).collect();
            ser.push(bank.two_loop(&props)?.ok_or("scaleless representative")?);
        }
        if ser.iter().all(|m| m.s.hi >= need_e) {
            break (bank, ser);
        }
        depth += 2;
        if depth > 40 {
            return Err("master depth".into());
        }
    };
    let g = series[0].g;
    if series.iter().any(|m| m.g != g) {
        return Err("gamma_E exponent differs between series".into());
    }
    let mut series = series;
    if tamper.order_shift_s2 {
        series[1] = MSer { s: series[1].s.shift(1), g };
    }
    // 3) map every master used by route a exactly onto a series
    let mut sof: BTreeMap<String, usize> = BTreeMap::new();
    let mut checked = 0;
    let mut distinct = std::collections::BTreeSet::new();
    let mut s3_tampered = false;
    for (name, side) in sides_v {
        let fp = props_of(&side["family_props"]);
        for (_, d) in side["coeffs"].as_object().unwrap() {
            for nu in d.as_object().unwrap().keys() {
                let nuv: Vec<i64> = nu.split(',').map(|x| x.parse().unwrap()).collect();
                let mp = master_props(&fp, &nuv);
                let mut key = mp.clone();
                key.sort();
                let kstr = format!("{name}|{nu}");
                if sof.contains_key(&kstr) {
                    continue;
                }
                let m = bank.two_loop(&mp)?.ok_or_else(|| format!("scaleless master {kstr}"))?;
                checked += 1;
                distinct.insert(format!("{key:?}"));
                let hits: Vec<usize> = (0..3).filter(|&i| m.exact_eq(&series[i]) || (tamper.order_shift_s2 && i == 1 && m.exact_eq(&MSer { s: series[1].s.shift(-1), g }))).collect();
                if hits.len() != 1 {
                    return Err(format!("master {kstr} is not exactly one canonical series (hits {hits:?})"));
                }
                let mut sidx = hits[0];
                if tamper.basis_s3_to_s1 && sidx == 2 && !s3_tampered {
                    sidx = 0;
                    s3_tampered = true;
                }
                sof.insert(kstr, sidx);
            }
        }
    }
    // the 97-entry map of masters.json (routes a and b): exact equality with the named series
    let mut map_ok = 0;
    let map = mtab["map"].as_array().unwrap();
    for e in map {
        let props: Vec<([i64; 4], (i64, i64))> = e["propagators"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| {
                let qv: Vec<i64> = x[0].as_array().unwrap().iter().map(|y| y.as_i64().unwrap()).collect();
                ([qv[0], qv[1], qv[2], qv[3]], (x[1].as_i64().unwrap(), 0))
            })
            .collect();
        let m = bank.two_loop(&props)?.ok_or("scaleless map master")?;
        let sid = SERIES.iter().position(|s| *s == e["series"].as_str().unwrap()).unwrap();
        let reference = if tamper.order_shift_s2 && sid == 1 { MSer { s: series[1].s.shift(-1), g } } else { series[sid].clone() };
        if m.exact_eq(&reference) {
            map_ok += 1;
        }
    }
    // 4) grouped exact form factors
    let mut sides = BTreeMap::new();
    for (name, side) in sides_v {
        let fp = props_of(&side["family_props"]);
        let mut grp: BTreeMap<(String, String, String), [Option<RSer>; 3]> = BTreeMap::new();
        let mut rf: BTreeMap<(String, String, String, usize), (Vec<Rational>, Vec<Rational>)> = BTreeMap::new();
        for ((n, c, p, reim, nu), (r, (num, den))) in rs.range((name.clone(), String::new(), String::new(), String::new(), String::new())..) {
            if n != name {
                break;
            }
            let sidx = sof[&format!("{name}|{nu}")];
            let mut r = r.clone();
            let mut num = num.clone();
            if tamper.flip_side.as_deref() == Some(name.as_str()) {
                r = r.neg();
                num = num.into_iter().map(|x| -x).collect();
            }
            if tamper.flip_d_side.as_deref() == Some(name.as_str()) && c == "d" {
                r = r.neg();
                num = num.into_iter().map(|x| -x).collect();
            }
            let e = grp.entry((c.clone(), p.clone(), reim.clone())).or_insert([None, None, None]);
            e[sidx] = Some(match &e[sidx] {
                None => r,
                Some(x) => x.add(&r),
            });
            let k = (c.clone(), p.clone(), reim.clone(), sidx);
            let cur = rf.remove(&k).unwrap_or((vec![q(0, 1)], vec![q(1, 1)]));
            rf.insert(k, (padd(&pmul(&cur.0, &den), &pmul(&num, &cur.1)), pmul(&cur.1, &den)));
        }
        let mut core = BTreeMap::new();
        for (k, arr) in grp {
            let mut tot: Option<XSer> = None;
            for (i, r) in arr.iter().enumerate() {
                if let Some(r) = r {
                    if r.is_zero() {
                        continue;
                    }
                    let t = r.times_x(&series[i].s);
                    tot = Some(match tot {
                        None => t,
                        Some(x) => x.add(&t),
                    });
                }
            }
            let mut x = tot.unwrap_or_else(|| XSer::new(0, BIG));
            if x.hi > hi_ff {
                x.hi = hi_ff;
                x.c.retain(|k, _| *k <= hi_ff);
            }
            if x.hi < hi_ff {
                return Err(format!("form factor {name} {k:?} truncated at eps^{}", x.hi));
            }
            core.insert(k, x);
        }
        let _ = fp;
        sides.insert(name.clone(), Side { name: name.clone(), props: props_of(&side["family_props"]), core, ratfun: rf });
    }
    Ok(FFBank {
        sides,
        series,
        g,
        hi: hi_ff,
        min_r_lo: min_lo,
        masters_checked: checked,
        masters_distinct: distinct.len(),
        master_series_of: sof,
        map97_exact: (map.len(), map_ok),
        depth_k: depth,
        basis_used_equals_exact: !s3_tampered,
    })
}

// ---------------------------------------------------------------- numeric series
#[derive(Clone, Debug)]
pub struct NSer {
    pub lo: i32,
    pub hi: i32,
    pub c: Vec<C>, // index k - lo
}
impl NSer {
    pub fn zero(lo: i32, hi: i32) -> NSer {
        NSer { lo, hi, c: (lo..=hi).map(|_| C::zero()).collect() }
    }
    pub fn get(&self, k: i32) -> C {
        if k < self.lo || k > self.hi { C::zero() } else { self.c[(k - self.lo) as usize].clone() }
    }
    pub fn add(&self, o: &NSer) -> NSer {
        let lo = self.lo.min(o.lo);
        let hi = self.hi.min(o.hi);
        NSer { lo, hi, c: (lo..=hi).map(|k| self.get(k).add(&o.get(k))).collect() }
    }
    pub fn mul(&self, o: &NSer) -> NSer {
        let lo = self.lo + o.lo;
        let hi = (self.lo + o.hi).min(self.hi + o.lo);
        let mut c: Vec<C> = (lo..=hi).map(|_| C::zero()).collect();
        for (i, a) in self.c.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in o.c.iter().enumerate() {
                let k = self.lo + i as i32 + o.lo + j as i32;
                if k > hi {
                    break;
                }
                if b.is_zero() {
                    continue;
                }
                c[(k - lo) as usize] = c[(k - lo) as usize].add(&a.mul(b));
            }
        }
        NSer { lo, hi, c }
    }
    pub fn scale(&self, s: &C) -> NSer {
        NSer { lo: self.lo, hi: self.hi, c: self.c.iter().map(|x| x.mul(s)).collect() }
    }
}
/// exp(a eps) for complex a, orders 0..=hi
pub fn ser_exp(a: &C, hi: i32) -> NSer {
    let mut c = vec![C::one()];
    for k in 1..=hi {
        let prev: C = c[(k - 1) as usize].clone();
        c.push(prev.mul(a).scale(&(fi(1) / &fi(k as i64))));
    }
    NSer { lo: 0, hi, c }
}

pub struct Consts {
    pub vals: Vec<Float>, // pi, zeta3, zeta5, ...
    pub euler: Float,
}
impl Consts {
    pub fn new() -> Consts {
        let mut vals = vec![pi()];
        for k in 1..NV {
            vals.push(zeta_num((2 * k + 1) as u32));
        }
        Consts { vals, euler: euler() }
    }
}

pub fn eval_x(x: &XSer, cs: &Consts, lo: i32, hi: i32) -> NSer {
    NSer { lo, hi, c: (lo..=hi).map(|k| if k < x.lo { C::zero() } else { C::real(x.get(k).eval(&cs.vals)) }).collect() }
}

/// numerical form factor of (c,P): phase x gamma factor x (re + i im)
pub fn ff_num(side: &Side, c: &str, p: &str, bank: &FFBank, cs: &Consts, sheet: i64) -> Option<NSer> {
    let lo = -4;
    let re = side.core.get(&(c.into(), p.into(), "re".into()));
    let im = side.core.get(&(c.into(), p.into(), "im".into()));
    if re.is_none() && im.is_none() {
        return None;
    }
    let mut tot = NSer::zero(lo, bank.hi);
    if let Some(x) = re {
        tot = tot.add(&eval_x(x, cs, lo, bank.hi));
    }
    if let Some(x) = im {
        tot = tot.add(&eval_x(x, cs, lo, bank.hi).scale(&C::i()));
    }
    let ph = ser_exp(&C::new(fzero(), pi() * &fi(2 * sheet)), bank.hi - lo);
    let gf = ser_exp(&C::real(-(cs.euler.clone() * &fi(bank.g as i64))), bank.hi - lo);
    let t = tot.mul(&ph).mul(&gf);
    Some(NSer { lo, hi: bank.hi, c: (lo..=bank.hi).map(|k| t.get(k)).collect() })
}

/// lowest order at which (c,P) has an exactly non-zero core coefficient (re or im)
pub fn exact_lowest(side: &Side, c: &str, p: &str) -> Option<i32> {
    let mut lo: Option<i32> = None;
    for reim in ["re", "im"] {
        if let Some(x) = side.core.get(&(c.into(), p.into(), reim.into())) {
            if let Some(k) = x.lowest_nonzero() {
                lo = Some(lo.map_or(k, |l: i32| l.min(k)));
            }
        }
    }
    lo
}
