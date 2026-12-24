//! One-loop graphs of q qbar -> t tbar H projected on the Born amplitude: exact numerators in the inverse propagators.
//! Every term is the integrand of 2<B|X> per loop factor a, colour and all external propagators included.
use crate::lower_float::clif::*;
use crate::lower_float::event::Ev;
use crate::lower_float::exact::*;
use crate::lower_float::red::*;

pub struct Term { pub name: String, pub class: char, pub fam: usize, pub top: u8, pub num: Poly, pub ds: Poly }
/// numerator split: weight 1 and weight D_s - 5 = -1 - 2 eps
#[derive(Clone, Default)]
pub struct Nu { pub a: Rp, pub b: Rp }
pub struct Gen { pub cl: Cl, pub ev: Ev, pub pl: Vec<Mv>, pub ph: Vec<Mv>, pub fams: Vec<Fam>, pub k0: Vec<Mv>, pub s35: Mv, pub s45: Mv, pub mutate: u32, lt: std::cell::OnceCell<Vec<Rp>> }

impl Gen {
    pub fn new(ev: &Ev) -> Gen {
        let sq6: [Q; 6] = std::array::from_fn(|i| if i < 4 { ev.sq[i].clone() } else { qi(-1) }); let cl = Cl { sq: sq6 };
        let [p1, p2, p3, p4, p5] = ev.p.clone(); let z: V = std::array::from_fn(|_| Q::zero());
        let qq = vlin(&p1, 1, &p2, 1); let p35 = vlin(&p3, 1, &p5, 1); let p45 = vlin(&p4, 1, &p5, 1);
        let one = qi(1); let m = Mv::s(one.clone());
        let s35 = slash(&p35, 0).add(&m).scale(&(&one / &(&ev.s35 - &one))); let s45 = slash(&p45, 0).scale(&qi(-1)).add(&m).scale(&(&one / &(&ev.s45 - &one)));
        let pl = (0..4).map(|a| cl.prod(&[&slash(&p1, 0), &Mv::e(a), &slash(&p2, 0)])).collect();
        let ph = (0..4).map(|a| { let kb = cl.mul(&Mv::e(a), &s35).add(&cl.mul(&s45, &Mv::e(a))); cl.prod(&[&slash(&p4, 0).add(&m.scale(&qi(-1))), &kb, &slash(&p3, 0).add(&m)]) }).collect();
        let k0 = (0..4).map(|a| cl.mul(&s35, &Mv::e(a)).add(&cl.mul(&Mv::e(a), &s45))).collect();
        let ln = |n: char, r: &V, m: i64| Ln { name: n, r: r.clone(), m2: qi(m) }; let neg = |v: &V| vlin(v, -1, &z, 0);
        let (g, q1, s) = (ln('G', &z, 0), ln('Q', &p1, 0), ln('S', &qq, 0)); let (a, b) = (ln('A', &p3, 1), ln('B', &p35, 1)); let (c, d) = (ln('C', &neg(&p4), 1), ln('D', &neg(&p45), 1));
        let fams = vec![
            Fam::new(&ev.sq, vec![g.clone(), q1.clone(), s.clone(), a.clone(), b.clone()]),
            Fam::new(&ev.sq, vec![g.clone(), q1.clone(), s.clone(), ln('C', &p4, 1), ln('E', &p45, 1)]),
            Fam::new(&ev.sq, vec![g.clone(), a.clone(), b.clone(), c.clone(), q1.clone()]),
            Fam::new(&ev.sq, vec![g.clone(), a.clone(), d.clone(), c.clone(), q1.clone()]),
            Fam::new(&ev.sq, vec![g.clone(), q1.clone(), ln('R', &neg(&p2), 0), a.clone(), c.clone()]),
            Fam::new(&ev.sq, vec![ln('K', &z, 1), ln('L', &qq, 1), ln('P', &p5, 1), q1.clone(), a.clone()]),
        ];
        Gen { cl, ev: ev.clone(), pl, ph, fams, k0, s35, s45, mutate: 0, lt: Default::default() }
    }
    fn w(&self, a: usize) -> Q { self.cl.sq[a].inv() }
    /// 2 * colour * extra / s (from the conjugated Born) and conversion to inverse propagators
    fn fin(&self, name: &str, class: char, fam: usize, lines: &str, n: Nu, colour: Q, extra: Q) -> Term {
        let k = &(&(&colour * &extra) * &qi(2)) / &self.ev.s; let f = &self.fams[fam]; let mut num = Poly::default(); let mut ds = Poly::default(); // ds: part proportional to D_s
        for (m, c) in &f.to_d(&n.a).0 { num.add_term(*m, &Es::cst(c * &k)); }
        for (m, c) in &f.to_d(&n.b).0 { let x = c * &k; let mut e = Es::cst(&x * &qi(-1)); e.0[1] = &x * &qi(-2); num.add_term(*m, &e); ds.add_term(*m, &Es::cst(x)); }
        Term { name: name.into(), class, fam, top: f.mask(lines), num, ds }
    }
    /// sum over the Born index of (light trace with X) (heavy trace with Y)
    pub fn lh(&self, x: &Mv, y: &Mv) -> Rp { let mut r = Rp::default(); for m in 0..4 { let l = self.cl.tr2(&self.pl[m], x); if l.0.is_empty() { continue; } r = r.add(&l.mul(&self.cl.tr2(&self.ph[m], y)).scale(&self.w(m))); } r }

    /// Born: 2<B|B> and 2<B|m d/dm B> in units of m_t^-2 (colour 2)
    pub fn born(&self) -> (Q, Q) {
        let c = &(&qi(4) / &self.ev.s) / &self.ev.s; let (mut b, mut d) = (Rp::default(), Rp::default());
        for n in 0..4 { let l = Mv::e(n); let w = self.w(n); b = b.add(&self.lh(&l, &self.k0[n]).scale(&w)); d = d.add(&self.lh(&l, &self.kd(n)).scale(&w)); }
        let g = |r: &Rp| r.0.get(&[0; NV]).cloned().unwrap_or(Q::zero()); (&g(&b) * &c, &g(&d) * &c)
    }
    fn kd(&self, n: usize) -> Mv { let e = Mv::e(n); self.cl.prod(&[&self.s35, &self.s35, &e]).add(&self.cl.prod(&[&e, &self.s45, &self.s45])) }

    /// two gluons on both lines; heavy = pre g_1 mid g_2 post, light = v g_b (p1-k) g_a u; direct: a first on the heavy line
    fn exchange(&self, pre: &Mv, mid: &Mv, post: &Mv, direct: bool) -> Nu {
        let cl = &self.cl; let ql = slash(&self.ev.p[0], -1); let mut n = Nu::default();
        // the light traces are the same for all six exchange graphs: computed once
        let lts = self.lt.get_or_init(|| { let mut v = vec![]; for m in 0..4 { for a in 0..6 { for b in 0..6 { v.push(cl.tr2(&cl.prod(&[&Mv::e(a), &self.pl[m], &Mv::e(b)]), &ql)); } } } v });
        for m in 0..4 { let ph = cl.prod(&[post, &self.ph[m], pre]);
            for a in 0..6 { for b in 0..6 {
                let (ea, eb) = (Mv::e(a), Mv::e(b)); let lt = &lts[m * 36 + a * 6 + b]; if lt.0.is_empty() { continue; }
                let (f, l) = if direct { (&ea, &eb) } else { (&eb, &ea) }; let ht = cl.tr2(&cl.prod(&[l, &ph, f]), mid); if ht.0.is_empty() { continue; }
                let t = lt.mul(&ht).scale(&(&(&self.w(m) * &self.w(a)) * &self.w(b))); assert!((a == 5) == (b == 5), "mixed transverse index");
                if a == 5 { n.b = std::mem::take(&mut n.b).add(&t); } else { n.a = std::mem::take(&mut n.a).add(&t); }
            } } }
        n
    }
    /// sum_a g_a X g_a on one line, X in the middle of pre..post, contracted with a fixed structure on the other line through index nu
    fn sandwich(&self, f: impl Fn(&Mv) -> Rp) -> Nu { let mut n = Nu::default(); for a in 0..6 { let t = f(&Mv::e(a)).scale(&self.w(a)); if a == 5 { n.b = std::mem::take(&mut n.b).add(&t); } else { n.a = std::mem::take(&mut n.a).add(&t); } } n }

    pub fn all(&self) -> Vec<Term> {
        let cl = &self.cl; let ev = &self.ev; let [p1, p2, p3, p4, p5] = ev.p.clone(); let one = Mv::s(qi(1)); let qq = vlin(&p1, 1, &p2, 1); let p35 = vlin(&p3, 1, &p5, 1); let p45 = vlin(&p4, 1, &p5, 1);
        let z: V = std::array::from_fn(|_| Q::zero()); let neg = |v: &V| vlin(v, -1, &z, 0);
        let top = |v: &V, c: i64| slash(v, c).add(&one);
        let (ta, tb, tc, td) = (top(&p3, -1), top(&p35, -1), top(&neg(&p4), -1), top(&neg(&p45), -1)); // p3-k, p35-k, -p4-k, -p45-k
        let (xc, xe) = (top(&neg(&p4), 1), top(&neg(&p45), 1)); // -p4+k, -p45+k
        let is = ev.s.inv(); let (cd, cx) = (q(7, 3), q(-2, 3)); let (cf, cv, ca2) = (q(8, 3), q(-1, 3), qi(3)); // times the Born colour 2: C_F, C_F-C_A/2, C_A/2
        let mut o: Vec<Term> = vec![]; let u = qi(1);
        // (a)
        o.push(self.fin("a1 direct H between", 'a', 0, "GQSAB", self.exchange(&one, &cl.mul(&ta, &tb), &one, true), cd.clone(), u.clone()));
        o.push(self.fin("a2 direct H at t", 'a', 0, "GQSB", self.exchange(&self.s35, &tb, &one, true), cd.clone(), u.clone()));
        o.push(self.fin("a3 direct H at tbar", 'a', 0, "GQSA", self.exchange(&one, &ta, &self.s45, true), cd.clone(), u.clone()));
        o.push(self.fin("a4 crossed H between", 'a', 1, "GQSCE", self.exchange(&one, &cl.mul(&xe, &xc), &one, false), cx.clone(), u.clone()));
        o.push(self.fin("a5 crossed H at t", 'a', 1, "GQSC", self.exchange(&self.s35, &xc, &one, false), cx.clone(), u.clone()));
        o.push(self.fin("a6 crossed H at tbar", 'a', 1, "GQSE", self.exchange(&one, &xe, &self.s45, false), cx.clone(), u.clone()));
        // (b) light vertex, tree by tree
        let kt: [Vec<Mv>; 2] = [(0..4).map(|a| cl.mul(&self.s35, &Mv::e(a))).collect(), (0..4).map(|a| cl.mul(&Mv::e(a), &self.s45)).collect()];
        let ql = slash(&p1, -1); let qr = slash(&neg(&p2), -1);
        let kv = |t: usize, v: &V, c: i64| -> Mv { // K.(v + c k), four-dimensional index
            let mut r = Mv::default(); for a in 0..4 { let mut p = Rp::cst(&v[a] * &self.cl.sq[a]); if c != 0 { p = p.add(&Rp::var(a).scale(&(&self.cl.sq[a] * &qi(c)))); } let x = Mv(kt[t][a].0.iter().map(|(b, y)| (*b, y.mul(&p).scale(&self.w(a)))).filter(|x| !x.1 .0.is_empty()).collect()); r = r.add(&x); } r };
        for t in 0..2 {
            let tag = ["H at t", "H at tbar"][t];
            let n = self.sandwich(|e| { let mut r = Rp::default(); for v in 0..4 { r = r.add(&self.lh(&cl.prod(&[e, &qr, &Mv::e(v), &ql, e]), &kt[t][v]).scale(&self.w(v))); } r });
            o.push(self.fin(&format!("b abelian light vertex {}", tag), 'b', 4, "GQR", n, cv.clone(), is.clone()));
            // V = g_ab (2k-q)_r + g_br (2q-k)_a - g_ra (q+k)_b, chain g_b (p1-k) g_a
            let kq = kv(t, &neg(&qq), 2); let mut n = self.sandwich(|e| self.lh(&cl.prod(&[e, &ql, e]), &kq));
            let s1 = cl.mul(&ql, &slash(&vlin(&qq, 2, &z, 0), -1)); let s2 = cl.mul(&slash(&qq, 1), &ql);
            for v in 0..4 { let e = Mv::e(v); let x = cl.mul(&e, &s1).add(&cl.mul(&s2, &e).scale(&qi(-1))); n.a = n.a.add(&self.lh(&x, &kt[t][v]).scale(&self.w(v))); }
            o.push(self.fin(&format!("b triple-gluon light vertex {}", tag), 'b', 0, "GQS", n, ca2.clone(), is.clone()));
        }
        // (c) one gluon on the heavy line
        let heavy = |pre: &Mv, inner: &dyn Fn(&Mv) -> Mv, post: &dyn Fn(&Mv) -> Mv| -> Nu { // pre g_a inner(nu) g_a post(nu)
            let xs: Vec<Mv> = (0..4).map(|v| inner(&Mv::e(v))).collect(); let ps: Vec<Mv> = (0..4).map(|v| post(&Mv::e(v))).collect();
            self.sandwich(|e| { let mut r = Rp::default(); for v in 0..4 { r = r.add(&self.lh(&Mv::e(v), &cl.prod(&[pre, e, &xs[v], e, &ps[v]])).scale(&self.w(v))); } r }) };
        let id = |_: &Mv| one.clone(); let (s35, s45) = (&self.s35, &self.s45);
        let mut c = |nm: &str, f: usize, l: &str, n: Nu, col: &Q| o.push(self.fin(nm, 'c', f, l, n, col.clone(), is.clone()));
        c("c1 t: gluon over H and g", 2, "GABC", heavy(&one, &|e| cl.prod(&[&ta, &tb, e, &tc]), &id), &cv);
        c("c2 t: H vertex", 2, "GAB", heavy(&one, &|_| cl.mul(&ta, &tb), &|e| cl.mul(s35, e)), &cf);
        c("c3 t: g vertex", 2, "GBC", heavy(s35, &|e| cl.prod(&[&tb, e, &tc]), &id), &cv);
        c("c4 t: self energy", 2, "GB", heavy(s35, &|_| tb.clone(), &|e| cl.mul(s35, e)), &cf);
        c("c5 tbar: gluon over g and H", 3, "GADC", heavy(&one, &|e| cl.prod(&[&ta, e, &td, &tc]), &id), &cv);
        c("c6 tbar: g vertex", 3, "GAD", heavy(&one, &|e| cl.prod(&[&ta, e, &td]), &|_| s45.clone()), &cv);
        { let mk = |mid: &Mv, post: &Mv| self.sandwich(|e| { let mut r = Rp::default(); for v in 0..4 { let f = Mv::e(v); r = r.add(&self.lh(&f, &cl.prod(&[&f, s45, e, mid, e, post])).scale(&self.w(v))); } r });
          c("c7 tbar: H vertex", 3, "GDC", mk(&cl.mul(&td, &tc), &one), &cf); c("c8 tbar: self energy", 3, "GD", mk(&td, s45), &cf); }
        // (d) triple-gluon vertex on the heavy line, V = g_ab (q-2k)_r + g_br (k-2q)_a + g_ra (q+k)_b, colour -C_A/2
        for (nm, l, pre, mid, post) in [("d1 H between", "GSAB", &one, cl.mul(&ta, &tb), &one), ("d2 H at t", "GSB", s35, tb.clone(), &one), ("d3 H at tbar", "GSA", &one, ta.clone(), s45)] {
            let j = slash(&qq, -2); let mut n = self.sandwich(|e| self.lh(&j, &cl.prod(&[pre, e, &mid, e, post])));
            let (u1, u2) = (slash(&vlin(&qq, -2, &z, 0), 1), slash(&qq, 1));
            for v in 0..4 { let e = Mv::e(v); let x = cl.prod(&[pre, &u1, &mid, &e, post]).add(&cl.prod(&[pre, &e, &mid, &u2, post])); n.a = n.a.add(&self.lh(&e, &x).scale(&self.w(v))); }
            o.push(self.fin(nm, 'd', 0, l, n, &ca2 * &qi(-1), is.clone()));
        }
        // (e) gluon self energy; contraction of two triple-gluon tensors, index trace D_s
        let is2 = &is * &is; let sqk = |a: &V, c: i64| { let m = slash(a, c); let mut r = Rp::default(); for (b, p) in &m.0 { r = r.add(&p.mul(p).scale(&self.cl.sq[b.trailing_zeros() as usize])); } r };
        for t in 0..2 {
            let tag = ["H at t", "H at tbar"][t];
            let (w1, w2, w3) = ((qq.clone(), -2i64), (vlin(&qq, -2, &z, 0), 1i64), (qq.clone(), 1i64));
            let jk = |x: &(V, i64), y: &(V, i64)| self.lh(&four(&slash(&x.0, x.1)), &kv(t, &y.0, y.1));
            let mut n = Nu::default(); let d = jk(&w1, &w1); // D_s = 5 + (D_s-5)
            n.b = d.clone(); n.a = d.scale(&qi(5));
            for (x, y) in [(&w1, &w2), (&w1, &w3), (&w2, &w1), (&w3, &w1), (&w3, &w2), (&w2, &w3)] { n.a = n.a.add(&jk(x, y)); }
            let g = sqk(&w2.0, w2.1).add(&sqk(&w3.0, w3.1)); let mut m0 = Rp::default(); for v in 0..4 { m0 = m0.add(&self.lh(&Mv::e(v), &kt[t][v]).scale(&self.w(v))); }
            n.a = n.a.add(&m0.mul(&g));
            o.push(self.fin(&format!("e gluon loop {}", tag), 'e', 0, "GS", n, ca2.clone(), is2.clone()));
            let n = Nu { a: self.lh(&four(&slash(&z, 1)), &kv(t, &neg(&qq), 1)), b: Rp::default() };
            o.push(self.fin(&format!("e ghost loop {}", tag), 'e', 0, "GS", n, qi(-6), is2.clone()));
            // quark loops -T_F Tr[g_mu (k+m) g_nu (k-q+m)]
            for (cls, m, f, l) in [('H', &one, 5usize, "KL"), ('L', &Mv::default(), 0usize, "GS")] {
                let (x, y) = (slash(&z, 1).add(m), slash(&neg(&qq), 1).add(m)); let mut n = Nu::default();
                for a in 0..4 { let e = Mv::e(a); let l1 = cl.mul(&e, &x); for b in 0..4 { let tr = cl.tr2(&l1, &cl.mul(&Mv::e(b), &y)); if tr.0.is_empty() { continue; } n.a = n.a.add(&tr.mul(&self.lh(&e, &kt[t][b])).scale(&(&self.w(a) * &self.w(b)))); } }
                o.push(self.fin(&format!("{} quark bubble {}", cls, tag), cls, f, l, n, qi(-1), is2.clone()));
            }
        }
        // (H) top triangle, both orientations are equal (charge conjugation)
        { let (x, y, w) = (slash(&z, 1).add(&one), slash(&neg(&p5), 1).add(&one), slash(&neg(&qq), 1).add(&one)); let mut n = Nu::default(); let xe = cl.mul(&y, &x);
          for a in 0..4 { for b in 0..4 { let tr = cl.tr(&cl.prod(&[&w, &Mv::e(b), &xe, &Mv::e(a)])); if tr.0.is_empty() { continue; } n.a = n.a.add(&tr.mul(&self.lh(&Mv::e(a), &Mv::e(b))).scale(&(&self.w(a) * &self.w(b)))); } }
          o.push(self.fin("H top triangle, two orientations", 'H', 5, "KLP", n, qi(-2), &is / &ev.s34)); }
        o
    }
}
/// four-dimensional part of a slashed vector
pub fn four(m: &Mv) -> Mv { Mv(m.0.iter().filter(|(b, _)| **b != 16).map(|(b, p)| (*b, p.clone())).collect()) }
