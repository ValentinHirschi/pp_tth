//! Colour tensor C^{a1 a2 a3} of each gg side from the route record (one trace per closed light-quark loop with
//! generators in the order met against the fermion flow, f^{xyz} per three-gluon vertex in edge order), evaluated
//! numerically in SU(3) with explicit Gell-Mann generators; projections onto f^{abc} and d^{abc}.
use crate::kin::{gellmann, m3mul, m3tr};
use crate::num::*;
use serde_json::Value;
use std::collections::BTreeMap;
use symbolica::domains::float::Float;

pub struct ColRes {
    pub norm: Float,     // sum |C|^2
    pub cf: C,
    pub cd: C,
    pub rest: Float,     // |C|^2 - |cf|^2 ff - |cd|^2 dd
}

const TOPV: [&str; 2] = ["V_137", "V_141"];

pub struct Su3 {
    t: Vec<[[C; 3]; 3]>,
    pub f: Vec<C>, // f[a*64+b*8+c]
    pub d: Vec<C>,
}
impl Su3 {
    pub fn new() -> Su3 {
        let t = gellmann();
        let mut f = vec![];
        let mut d = vec![];
        for a in 0..8 {
            for b in 0..8 {
                let ab = m3mul(&t[a], &t[b]);
                let ba = m3mul(&t[b], &t[a]);
                for c in 0..8 {
                    let x = m3tr(&m3mul(&ab, &t[c]));
                    let y = m3tr(&m3mul(&ba, &t[c]));
                    // f = -2i Tr([Ta,Tb]Tc), d = 2 Tr({Ta,Tb}Tc)
                    f.push(x.sub(&y).mul(&C::ri(0, -2)));
                    d.push(x.add(&y).scale(&fi(2)));
                }
            }
        }
        Su3 { t, f, d }
    }
    fn trace(&self, w: &[usize]) -> C {
        if w.is_empty() {
            return C::real(fi(3));
        }
        let mut m = self.t[w[0]].clone();
        for &x in &w[1..] {
            m = m3mul(&m, &self.t[x]);
        }
        m3tr(&m)
    }
}

/// colour words of a route: (closed-loop traces in fermion-flow-reversed order, f^{xyz} triples); free labels a1 a2 a3.
/// None for a route with a four-gluon vertex.
pub fn route_words(route: &Value) -> Option<(Vec<Vec<String>>, Vec<Vec<String>>)> {
    let ev: Vec<i64> = route["external_vertices"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
    let names: BTreeMap<i64, String> =
        route["vertices"].as_object().unwrap().iter().map(|(k, v)| (k.parse().unwrap(), v.as_str().unwrap().to_string())).collect();
    if names.values().any(|n| n == "V_37") {
        return None;
    }
    let top: Vec<i64> = names.iter().filter(|(_, n)| TOPV.contains(&n.as_str())).map(|(v, _)| *v).collect();
    let edges = route["edges"].as_array().unwrap();
    let gl: Vec<&Value> = edges.iter().filter(|e| e["pdg"].as_i64() == Some(21)).collect();
    let mut label: BTreeMap<i64, String> = BTreeMap::new();
    for e in &gl {
        let (s, t) = (e["source"].as_i64().unwrap(), e["target"].as_i64().unwrap());
        let touches_top = top.contains(&s) || top.contains(&t);
        let leaves_top = !(top.contains(&s) && top.contains(&t));
        label.insert(e["edge"].as_i64().unwrap(), if touches_top && leaves_top { "a3".into() } else { format!("g{}", e["edge"]) });
    }
    let gluons_at = |v: i64| -> Vec<String> {
        let mut out = vec![];
        if v == ev[0] {
            out.push("a1".to_string());
        }
        if v == ev[1] {
            out.push("a2".to_string());
        }
        for e in &gl {
            if e["source"].as_i64() == Some(v) || e["target"].as_i64() == Some(v) {
                out.push(label[&e["edge"].as_i64().unwrap()].clone());
            }
        }
        out
    };
    let mut traces: Vec<Vec<String>> = vec![];
    for fl in route["fermions"].as_array().unwrap() {
        if !fl["external"].as_array().unwrap().is_empty() {
            continue;
        }
        let fe: Vec<i64> = fl["edges"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
        let mut flow: BTreeMap<i64, i64> = BTreeMap::new();
        for e in edges.iter().filter(|e| fe.contains(&e["edge"].as_i64().unwrap())) {
            let (s, t) = (e["source"].as_i64().unwrap(), e["target"].as_i64().unwrap());
            if e["pdg"].as_i64().unwrap() > 0 { flow.insert(s, t) } else { flow.insert(t, s) };
        }
        let start = *flow.keys().next().unwrap();
        let mut order = vec![];
        let mut v = start;
        loop {
            order.push(v);
            v = flow[&v];
            if v == start {
                break;
            }
        }
        assert_eq!(order.len(), fe.len());
        let mut word = vec![];
        for v in order.iter().rev() {
            assert_eq!(names[v], "V_74");
            let g = gluons_at(*v);
            assert_eq!(g.len(), 1);
            word.push(g[0].clone());
        }
        traces.push(word);
    }
    let mut fs: Vec<Vec<String>> = vec![];
    for (v, n) in &names {
        if n == "V_36" {
            let g = gluons_at(*v);
            assert_eq!(g.len(), 3);
            fs.push(g);
        }
    }
    Some((traces, fs))
}

/// numeric SU(3) colour tensor; None for a route with a four-gluon vertex
pub fn route_colour(route: &Value, su: &Su3) -> Option<ColRes> {
    let (traces, fs) = route_words(route)?;
    // labels: free a1 a2 a3, internal the rest
    let mut internal: Vec<String> = vec![];
    for w in traces.iter().chain(fs.iter()) {
        for x in w {
            if !["a1", "a2", "a3"].contains(&x.as_str()) && !internal.contains(x) {
                internal.push(x.clone());
            }
        }
    }
    let nlab = 3 + internal.len();
    let idx = |x: &str| -> usize {
        match x {
            "a1" => 0,
            "a2" => 1,
            "a3" => 2,
            _ => 3 + internal.iter().position(|y| y == x).unwrap(),
        }
    };
    let tw: Vec<Vec<usize>> = traces.iter().map(|w| w.iter().map(|x| idx(x)).collect()).collect();
    let fw: Vec<Vec<usize>> = fs.iter().map(|w| w.iter().map(|x| idx(x)).collect()).collect();
    let mut cten: Vec<C> = (0..512).map(|_| C::zero()).collect();
    let total = 8usize.pow(nlab as u32);
    let mut asg = vec![0usize; nlab];
    for code in 0..total {
        let mut x = code;
        for a in asg.iter_mut() {
            *a = x % 8;
            x /= 8;
        }
        let mut val = C::one();
        for w in &fw {
            let fv = &su.f[asg[w[0]] * 64 + asg[w[1]] * 8 + asg[w[2]]];
            if fv.is_zero() {
                val = C::zero();
                break;
            }
            val = val.mul(fv);
        }
        if val.is_zero() {
            continue;
        }
        for w in &tw {
            let word: Vec<usize> = w.iter().map(|&i| asg[i]).collect();
            val = val.mul(&su.trace(&word));
        }
        let k = asg[0] * 64 + asg[1] * 8 + asg[2];
        cten[k] = cten[k].add(&val);
    }
    let mut norm = fzero();
    let (mut pf, mut pd, mut ff, mut dd) = (C::zero(), C::zero(), fzero(), fzero());
    for k in 0..512 {
        norm = norm + &(cten[k].abs() * &cten[k].abs());
        pf = pf.add(&su.f[k].conj().mul(&cten[k]));
        pd = pd.add(&su.d[k].conj().mul(&cten[k]));
        ff = ff + &(su.f[k].abs() * &su.f[k].abs());
        dd = dd + &(su.d[k].abs() * &su.d[k].abs());
    }
    let cf = pf.scale(&(fi(1) / &ff));
    let cd = pd.scale(&(fi(1) / &dd));
    let rest = norm.clone() - &(cf.abs() * &cf.abs() * &ff) - &(cd.abs() * &cd.abs() * &dd);
    Some(ColRes { norm, cf, cd, rest })
}
