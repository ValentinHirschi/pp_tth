//! Exact numerators of the 26 dressed graphs without repeated work. Formulas and functions are those of crate::dressed::{numer, top, engine}, in 256-bit floats.
//! Not repeated: the light trace (the same for all twelve two-gluon graphs), the metric numerator (the same for both choices of the dressed gluon),
//! the table of sub-traces and the momentum family. Left out: the longitudinal numerator before the Ward identities where these apply.
//! They only serve the exact test of the identities, which is part of the path with requested digits.
use crate::dressed_float::{numer::*, reduce::Family, top::*, tr::Tr};
use crate::real::R as Q;
use std::collections::HashMap;
pub struct P { pub colour: Q, pub metric: (Poly, Poly), pub ward: (Poly, Poly), pub s0: u8, pub s_long: u8, pub sign: i64 }
fn unit(i: usize) -> V5 { let mut v = v5(0, [0; 4]); v[i] = q(1); v }
fn scaled(t: &mut Tens, o: &Tens, c: &Q) { t.g.add(&o.g.scale(c)); for i in 0..5 { for j in 0..5 { t.t[i][j].add(&o.t[i][j].scale(c)); } } }
fn empty() -> Tens { Tens { g: Poly::default(), t: vec![vec![Poly::default(); 5]; 5] } }
pub type Two = (Poly, Poly);
pub struct Make<'a> { exact: &'a crate::dressed::numer::Kin, kin: &'a Kin, gi: Vec<Vec<Q>>, light: Option<Vec<Tens>>, top: HashMap<String, (Vec<Tens>, Two)>, tr: Tr<'a>, side: HashMap<String, Two> }
impl<'a> Make<'a> {
    pub fn new(exact: &'a crate::dressed::numer::Kin, kin: &'a Kin) -> Self { Make { exact, kin, gi: gram_inv(kin), light: None, top: HashMap::new(), tr: Tr::new(kin), side: HashMap::new() } }
    fn two_gluon(&mut self, name: &str, g: &Graph) -> (Two, Two) {
        let kin = self.kin; if self.light.is_none() { self.light = Some((0..4).map(|i| trace(kin, &g.light, &unit(i + 1))).collect()); } let light = self.light.as_ref().unwrap();
        // D107 and D110 (direct), D108 and D109 (crossed), H3a and H3b, .. differ only in the dressed gluon
        let key = match name { "D107" | "D110" => "D", "D108" | "D109" => "C", n => &n[..2] }.to_string(); let gi = &self.gi;
        let (tt, metric) = self.top.entry(key).or_insert_with(|| {
            let tj: Vec<Tens> = (0..4).map(|j| { let mut t = empty(); for (c, f) in &g.top { scaled(&mut t, &trace(kin, f, &unit(j + 1)), c); } t }).collect();
            let tt: Vec<Tens> = (0..4).map(|i| { let mut t = empty(); for j in 0..4 { scaled(&mut t, &tj[j], &gi[i][j]); } t }).collect(); let mut m = Two::default();
            for i in 0..4 { let c = contract(kin, &light[i], &tt[i], &Proj::Metric, &Proj::Metric); m.0.add(&c.0); m.1.add(&c.1); } (tt, m) });
        let mut lo = Two::default();
        if g.has_ward {
            let wj: Vec<Vec<Poly>> = (0..4).map(|j| { let mut v = vec![Poly::default(); 5]; for (c, f) in &g.ward_top { for (x, t) in trace1(kin, f, &unit(j + 1)).iter().enumerate() { v[x].add(&t.scale(c)); } } v }).collect();
            for i in 0..4 { let lw = trace1(kin, &g.ward_light, &unit(i + 1)); let mut tw = vec![Poly::default(); 5]; for j in 0..4 { for x in 0..5 { tw[x].add(&wj[j][x].scale(&gi[i][j])); } }
                for x in 0..5 { for y in 0..5 { if !lw[x].is_zero() && !tw[y].is_zero() { lo.0.add(&lw[x].mul(&tw[y]).mul(&dot5(kin, &unit(x), &unit(y)))); } } } }
        } else { for i in 0..4 { let ql = Proj::Long(g.q_dressed.clone()); let c = if g.dressed_is_mu { contract(kin, &light[i], &tt[i], &ql, &Proj::Metric) } else { contract(kin, &light[i], &tt[i], &Proj::Metric, &ql) }; lo.0.add(&c.0); lo.1.add(&c.1); } }
        (metric.clone(), lo)
    }
    /// numerators of one graph in the variables of its family; `fam` is made by the first graph
    pub fn graph(&mut self, name: &str, fam: &mut Option<(Family, crate::dressed::reduce::Family, Vec<Line>, usize)>) -> P {
        let kin = self.kin; let (colour, m, l, absent, cancelled, lines, dressed);
        if TOPSIDE.contains(&name) || TOPLINE.contains(&name) {
            let g = top_graph(kin, name); let w = kin.inv[0].inv(); let sc = |x: &Two| (x.0.scale(&w), x.1.scale(&w));
            let key = if name.starts_with("TS") { name[..4].to_string() } else { name.to_string() }; if !self.side.contains_key(&key) { let x = close(kin, &g.outer, &|nu| terms(kin, g.name, nu, false), &mut self.tr); self.side.insert(key.clone(), x); }
            let x = close(kin, &g.outer, &|nu| terms(kin, g.name, nu, true), &mut self.tr); m = sc(&self.side[&key]); l = sc(&x); colour = g.colour.clone(); absent = g.absent.clone(); cancelled = vec![]; lines = g.lines; dressed = g.dressed;
        } else { let g = graph(kin, name); let x = self.two_gluon(name, &g); m = x.0; l = x.1; colour = Q::from(g.colour); absent = g.absent.clone(); cancelled = if g.has_ward { g.ward.clone() } else { vec![] }; lines = g.lines; dressed = g.dressed; }
        let (fam, _, l0, d0) = fam.get_or_insert_with(|| { let l: Vec<crate::dressed::numer::Line> = lines.iter().map(|x| crate::dressed::numer::Line { r: x.r, m2: x.m2 }).collect(); let e = crate::dressed::reduce::Family::new(self.exact, &l, dressed); (crate::dressed_float::family(&e), e, lines.clone(), dressed) }); assert!(*d0 == dressed && l0.len() == lines.len() && l0.iter().zip(&lines).all(|(a, b)| a.r == b.r && a.m2 == b.m2), "graphs of one family must have the same lines"); let (mut s0, mut s_long) = (0u8, 0u8);
        for (i, x) in fam.lines.iter().enumerate() { if !absent.contains(x) { s0 |= 1 << i; if !cancelled.contains(x) { s_long |= 1 << i; } } }
        P { colour, metric: (fam.to_q(kin, &m.0), fam.to_q(kin, &m.1)), ward: (fam.to_q(kin, &l.0), fam.to_q(kin, &l.1)), s0, s_long, sign: if (s0.count_ones() + 1) % 2 == 1 { -1 } else { 1 } }
    }
}
pub fn at_d(p: &Two, d: &Q) -> Poly { let mut r = p.0.clone(); r.add(&p.1.scale(d)); r }
