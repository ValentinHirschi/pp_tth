//! Independent mixed8 route: analytic Dirac traces on scalar products, contraction with the
//! Born-side tensor BEFORE loop integration, Feynman-parameter shift with HV d-dim l-pair
//! identities, direct 2D Feynman-parameter integration (deformed contour, GL product rule).
use crate::num::*;


pub type V4 = [F; 4];
pub fn v(p: u32, x: [f64; 4]) -> V4 {
    [f(p, x[0]), f(p, x[1]), f(p, x[2]), f(p, x[3])]
}
pub fn dot(a: &V4, b: &V4) -> F {
    sub(&sub(&sub(&mul(&a[0], &b[0]), &mul(&a[1], &b[1])), &mul(&a[2], &b[2])), &mul(&a[3], &b[3]))
}
pub fn vadd(a: &V4, b: &V4) -> V4 {
    [add(&a[0], &b[0]), add(&a[1], &b[1]), add(&a[2], &b[2]), add(&a[3], &b[3])]
}
pub fn vsub(a: &V4, b: &V4) -> V4 {
    [sub(&a[0], &b[0]), sub(&a[1], &b[1]), sub(&a[2], &b[2]), sub(&a[3], &b[3])]
}
pub fn vscale(a: &V4, x: &F) -> V4 {
    [mul(&a[0], x), mul(&a[1], x), mul(&a[2], x), mul(&a[3], x)]
}
pub fn eta(m: usize) -> f64 {
    if m == 0 { 1.0 } else { -1.0 }
}
/// vector whose slash is gamma^a (upper index a)
pub fn e_up(p: u32, a: usize) -> V4 {
    let mut x = [0.0; 4];
    x[a] = eta(a);
    v(p, x)
}

/// Tr[a1-slash ... an-slash] in 4 dims (Tr 1 = 4), by pairing recursion
pub fn tr(items: &[&V4], p: u32) -> F {
    let n = items.len();
    if n % 2 == 1 {
        return f(p, 0.0);
    }
    if n == 0 {
        return f(p, 4.0);
    }
    let mut acc = f(p, 0.0);
    for k in 1..n {
        let d = dot(items[0], items[k]);
        let rest: Vec<&V4> = items[1..n].iter().enumerate().filter(|(i, _)| *i + 1 != k).map(|(_, x)| *x).collect();
        let t = mul(&d, &tr(&rest, p));
        if k % 2 == 1 { acc = add(&acc, &t) } else { acc = sub(&acc, &t) }
    }
    acc
}

/// a Dirac factor = sum of terms coef * (vector-slash or identity)
#[derive(Clone)]
pub struct DTerm {
    pub coef: F,
    pub vec: Option<V4>,
}
pub type DFac = Vec<DTerm>;
pub fn dvec(a: &V4, p: u32) -> DFac {
    vec![DTerm { coef: f(p, 1.0), vec: Some(a.clone()) }]
}
/// (a-slash + m)
pub fn dprop(a: &V4, m: &F, sgn: f64, p: u32) -> DFac {
    vec![DTerm { coef: f(p, sgn), vec: Some(a.clone()) }, DTerm { coef: m.clone(), vec: None }]
}
/// trace of a product of Dirac factors (multilinear expansion)
pub fn trf(facs: &[DFac], p: u32) -> F {
    fn rec(facs: &[DFac], i: usize, coef: F, items: &mut Vec<V4>, p: u32, acc: &mut F) {
        if i == facs.len() {
            let refs: Vec<&V4> = items.iter().collect();
            *acc = add(acc, &mul(&coef, &tr(&refs, p)));
            return;
        }
        for t in &facs[i] {
            let c = mul(&coef, &t.coef);
            match &t.vec {
                Some(x) => {
                    items.push(x.clone());
                    rec(facs, i + 1, c, items, p, acc);
                    items.pop();
                }
                None => rec(facs, i + 1, c, items, p, acc),
            }
        }
    }
    let mut acc = f(p, 0.0);
    rec(facs, 0, f(p, 1.0), &mut Vec::new(), p, &mut acc);
    acc
}

pub struct Event {
    pub p: [V4; 5],
    pub m: F,
    pub prec: u32,
}
pub struct Born {
    pub wbb: F,
    /// Wu^{mu nu} upper indices: sum_rho eta_rho L^{rho mu} Tt^{rho nu}
    pub wu: Vec<Vec<F>>,
    pub s: F,
    pub u: F,
    pub q1: V4,
    pub q2: V4,
    pub onshell_resid: F,
}
/// Born-side objects. p5_mode: 0 = given p5, 1 = p5 := q1 - q2 in the Born
pub fn born(ev: &Event, p5_mode: u8) -> Born {
    let p = ev.prec;
    let [p1, p2, p3, p4, p5g] = &ev.p;
    let q1 = vadd(p1, p2);
    let q2 = vadd(p3, p4);
    let p5 = if p5_mode == 0 { p5g.clone() } else { vsub(&q1, &q2) };
    let m = &ev.m;
    let m2 = mul(m, m);
    let p35 = vadd(p3, &p5);
    let p45 = vadd(p4, &p5);
    let da = sub(&dot(&p35, &p35), &m2);
    let db = sub(&dot(&p45, &p45), &m2);
    let ida = div(&f(p, 1.0), &da);
    let idb = div(&f(p, 1.0), &db);
    let e: Vec<V4> = (0..4).map(|a| e_up(p, a)).collect();
    // B^r = (p35+m) g^r /da + g^r (-p45+m)/db ; Bbar^r = g^r (p35+m)/da + (-p45+m) g^r /db
    let scale_fac = |fac: &DFac, x: &F| -> DFac { fac.iter().map(|t| DTerm { coef: mul(&t.coef, x), vec: t.vec.clone() }).collect() };
    let p4m = dprop(p4, m, 1.0, p); // will negate mass below
    let p4m: DFac = vec![p4m[0].clone(), DTerm { coef: neg(m), vec: None }];
    let p3m = dprop(p3, m, 1.0, p);
    let s35 = dprop(&p35, m, 1.0, p);
    let s45 = dprop(&p45, m, -1.0, p);
    let mut l = vec![vec![f(p, 0.0); 4]; 4];
    let mut tt = vec![vec![f(p, 0.0); 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            l[a][b] = trf(&[dvec(p1, p), dvec(&e[a], p), dvec(p2, p), dvec(&e[b], p)], p);
            // Tt^{a b} = Tr[(p4-m) Bbar^a (p3+m) g^b]
            let t1 = trf(&[p4m.clone(), dvec(&e[a], p), scale_fac(&s35, &ida), p3m.clone(), dvec(&e[b], p)], p);
            let t2 = trf(&[p4m.clone(), scale_fac(&s45, &idb), dvec(&e[a], p), p3m.clone(), dvec(&e[b], p)], p);
            tt[a][b] = add(&t1, &t2);
        }
    }
    let mut wbb = f(p, 0.0);
    for a in 0..4 {
        for b in 0..4 {
            // Tb^{ab} = Tr[(p4-m) Bbar^a (p3+m) B^b]
            let mut tb = f(p, 0.0);
            for (x, y) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                let left: Vec<DFac> = if x == 0 { vec![dvec(&e[a], p), scale_fac(&s35, &ida)] } else { vec![scale_fac(&s45, &idb), dvec(&e[a], p)] };
                let right: Vec<DFac> = if y == 0 { vec![scale_fac(&s35, &ida), dvec(&e[b], p)] } else { vec![dvec(&e[b], p), scale_fac(&s45, &idb)] };
                let mut fl = vec![p4m.clone()];
                fl.extend(left);
                fl.push(p3m.clone());
                fl.extend(right);
                tb = add(&tb, &trf(&fl, p));
            }
            wbb = add(&wbb, &mul(&mul(&l[a][b], &tb), &f(p, eta(a) * eta(b))));
        }
    }
    let mut wu = vec![vec![f(p, 0.0); 4]; 4];
    for mu in 0..4 {
        for nu in 0..4 {
            let mut acc = f(p, 0.0);
            for r in 0..4 {
                acc = add(&acc, &mul(&mul(&l[r][mu], &tt[r][nu]), &f(p, eta(r))));
            }
            wu[mu][nu] = acc;
        }
    }
    let r3 = sub(&dot(p3, p3), &m2);
    let r4 = sub(&dot(p4, p4), &m2);
    let os = add(&r3.fabs(), &r4.fabs());
    Born { wbb, wu, s: dot(&q1, &q1), u: dot(&q2, &q2), q1, q2, onshell_resid: os }
}

/// polynomial in (x1,x2), degree <= 3: index (i,j) -> i*4+j
#[derive(Clone)]
pub struct Poly(pub Vec<F>);
impl Poly {
    pub fn zero(p: u32) -> Poly {
        Poly(vec![f(p, 0.0); 16])
    }
    /// swap the roles of x1 and x2 (exact relabelling)
    pub fn transpose(&self) -> Poly {
        let mut o = self.0.clone();
        for i in 0..4 {
            for j in 0..4 {
                o[j * 4 + i] = self.0[i * 4 + j].clone();
            }
        }
        Poly(o)
    }
    pub fn eval(&self, x1: &C, x2: &C, p: u32) -> C {
        let mut pw1 = vec![C::r(f(p, 1.0))];
        let mut pw2 = vec![C::r(f(p, 1.0))];
        for k in 1..4 {
            pw1.push(pw1[k - 1].mul(x1));
            pw2.push(pw2[k - 1].mul(x2));
        }
        let mut acc = C::zero(p);
        for i in 0..4 {
            for j in 0..4 {
                if i + j > 3 {
                    continue;
                }
                let c = &self.0[i * 4 + j];
                if c.is_zero_f() {
                    continue;
                }
                acc = acc.add(&pw1[i].mul(&pw2[j]).scale(c));
            }
        }
        acc
    }
}
trait IsZ {
    fn is_zero_f(&self) -> bool;
}
impl IsZ for F {
    fn is_zero_f(&self) -> bool {
        *self == f(self.prec(), 0.0)
    }
}

/// loop slot item: fixed vector (external index basis) or propagator slot j (l + a_j + m)
#[derive(Clone, Copy)]
pub enum Item {
    E(usize),
    Sl(usize),
}
/// numerator polynomials for one orientation, contracted with Wu:
/// n0 (l^0 part), c0 + eps c1 (l^2 part after HV d-dim contraction, incl. the (d/2)/d factors -> 1/2)
pub struct Numer {
    pub n0: Poly,
    pub c0: Poly,
    pub c1: Poly,
}
/// expansion of l-independent slot part: a_j + m, a_j = r_j - x1 r1 - x2 r2
fn slot_terms(j: usize, r: &[V4; 3], m: &F, p: u32) -> Vec<((usize, usize), F, Option<V4>)> {
    let mut t = vec![((0, 0), m.clone(), None)];
    if j != 0 {
        t.push(((0, 0), f(p, 1.0), Some(r[j].clone())));
    }
    t.push(((1, 0), f(p, -1.0), Some(r[1].clone())));
    t.push(((0, 1), f(p, -1.0), Some(r[2].clone())));
    t
}
/// gamma_alpha Y gamma^alpha in d = 4 - 2 eps: list of (c0, c1, new items)
fn alpha_contract(y: &[V4], p: u32) -> Vec<(F, F, Vec<V4>)> {
    match y.len() {
        0 => vec![(f(p, 4.0), f(p, -2.0), vec![])],
        1 => vec![(f(p, -2.0), f(p, 2.0), vec![y[0].clone()])],
        2 => vec![(mul(&f(p, 4.0), &dot(&y[0], &y[1])), f(p, 0.0), vec![]), (f(p, 0.0), f(p, -2.0), vec![y[0].clone(), y[1].clone()])],
        3 => vec![
            (f(p, -2.0), f(p, 0.0), vec![y[2].clone(), y[1].clone(), y[0].clone()]),
            (f(p, 0.0), f(p, 2.0), vec![y[0].clone(), y[1].clone(), y[2].clone()]),
        ],
        _ => panic!("alpha contraction with >3 items"),
    }
}

pub fn numerator(order: &[Item], r: &[V4; 3], m: &F, wu: &[Vec<F>], p: u32) -> Numer {
    let mut out = Numer { n0: Poly::zero(p), c0: Poly::zero(p), c1: Poly::zero(p) };
    let e: Vec<V4> = (0..4).map(|a| e_up(p, a)).collect();
    let slots: Vec<usize> = order.iter().enumerate().filter_map(|(i, it)| if let Item::Sl(_) = it { Some(i) } else { None }).collect();
    assert_eq!(slots.len(), 3);
    for mu in 0..4 {
        for nu in 0..4 {
            let w = mul(&wu[mu][nu], &f(p, eta(mu) * eta(nu)));
            if w.is_zero_f() {
                continue;
            }
            // E(0) = mu (incoming gluon index), E(1) = nu
            let ev = |k: usize| -> V4 { if k == 0 { e[mu].clone() } else { e[nu].clone() } };
            // pairs: None = l^0 ; Some((i,j)) = l at positions i<j
            let mut pairs: Vec<Option<(usize, usize)>> = vec![None];
            for a in 0..3 {
                for b in (a + 1)..3 {
                    pairs.push(Some((slots[a], slots[b])));
                }
            }
            for pr in pairs {
                // enumerate expansions of the slots that keep their l-independent part
                let keep: Vec<usize> = slots.iter().cloned().filter(|s| pr.map_or(true, |(i, j)| *s != i && *s != j)).collect();
                let opts: Vec<Vec<((usize, usize), F, Option<V4>)>> = keep
                    .iter()
                    .map(|&pos| if let Item::Sl(j) = order[pos] { slot_terms(j, r, m, p) } else { unreachable!() })
                    .collect();
                let mut idx = vec![0usize; keep.len()];
                loop {
                    let mut mono = (0usize, 0usize);
                    let mut coef = w.clone();
                    let mut chosen: Vec<Option<V4>> = vec![None; order.len()];
                    for (k, &pos) in keep.iter().enumerate() {
                        let (mo, c, vv) = &opts[k][idx[k]];
                        mono = (mono.0 + mo.0, mono.1 + mo.1);
                        coef = mul(&coef, c);
                        chosen[pos] = vv.clone();
                    }
                    let item_vec = |pos: usize| -> Option<V4> {
                        match order[pos] {
                            Item::E(k) => Some(ev(k)),
                            Item::Sl(_) => chosen[pos].clone(),
                        }
                    };
                    match pr {
                        None => {
                            let items: Vec<V4> = (0..order.len()).filter_map(item_vec).collect();
                            let refs: Vec<&V4> = items.iter().collect();
                            let t = mul(&coef, &tr(&refs, p));
                            let k = mono.0 * 4 + mono.1;
                            out.n0.0[k] = add(&out.n0.0[k], &t);
                        }
                        Some((i, j)) => {
                            let pre: Vec<V4> = (0..i).filter_map(item_vec).collect();
                            let mid: Vec<V4> = ((i + 1)..j).filter_map(item_vec).collect();
                            let post: Vec<V4> = ((j + 1)..order.len()).filter_map(item_vec).collect();
                            for (a0, a1, newy) in alpha_contract(&mid, p) {
                                let mut items = pre.clone();
                                items.extend(newy);
                                items.extend(post.iter().cloned());
                                let refs: Vec<&V4> = items.iter().collect();
                                let t = mul(&coef, &tr(&refs, p));
                                let k = mono.0 * 4 + mono.1;
                                // l^mu l^nu -> l^2 g/d ; times (d/2) Gamma(eps) from the integral => factor 1/2
                                let half = f(p, 0.5);
                                out.c0.0[k] = add(&out.c0.0[k], &mul(&mul(&t, &a0), &half));
                                out.c1.0[k] = add(&out.c1.0[k], &mul(&mul(&t, &a1), &half));
                            }
                        }
                    }
                    // next index
                    let mut d = 0;
                    loop {
                        if d == keep.len() {
                            break;
                        }
                        idx[d] += 1;
                        if idx[d] < opts[d].len() {
                            break;
                        }
                        idx[d] = 0;
                        d += 1;
                    }
                    if d == keep.len() {
                        break;
                    }
                }
            }
        }
    }
    out
}

pub struct TriInt {
    /// J0[n] = int N0/Delta L^n ; Jc0[n], Jc1[n] = int c L^n ; L = log(Delta - i0) (mu^2 = 1)
    pub j0: Vec<C>,
    pub jc0: Vec<C>,
    pub jc1: Vec<C>,
    pub violations: usize,
    pub max_im_over_abs: F,
    pub nodes: usize,
}
pub const KL: usize = 5;
/// 2D Feynman-parameter integral on the simplex via x1 = u, x2 = (1-u) v with deformation
pub fn tri_integrate(r: &[V4; 3], m: &F, nm: &Numer, gl: &[(F, F)], lam0: &F, p: u32) -> TriInt {
    let a = dot(&r[1], &r[1]);
    let b = dot(&r[2], &r[2]);
    let c = dot(&r[1], &r[2]);
    let m2 = mul(m, m);
    let one = f(p, 1.0);
    let two = f(p, 2.0);
    let scale = add(&add(&a.fabs(), &b.fabs()), &add(&c.fabs(), &m2));
    let lam = div(lam0, &scale);
    let mut j0 = vec![C::zero(p); KL];
    let mut jc0 = vec![C::zero(p); KL];
    let mut jc1 = vec![C::zero(p); KL];
    let mut viol = 0usize;
    let mut maxr = f(p, 0.0);
    // Delta(x) = m2 - x1 a - x2 b + x1^2 a + 2 x1 x2 c + x2^2 b
    let delta_c = |x1: &C, x2: &C| -> C {
        let t = C::r(m2.clone())
            .sub(&x1.scale(&a))
            .sub(&x2.scale(&b))
            .add(&x1.mul(x1).scale(&a))
            .add(&x1.mul(x2).scale(&mul(&two, &c)))
            .add(&x2.mul(x2).scale(&b));
        t
    };
    for (u, wu_) in gl {
        for (vv, wv) in gl {
            let x1 = u.clone();
            let x2 = mul(&sub(&one, u), vv);
            let d1 = add(&add(&neg(&a), &mul(&mul(&two, &x1), &a)), &mul(&mul(&two, &x2), &c));
            let d2 = add(&add(&neg(&b), &mul(&mul(&two, &x1), &c)), &mul(&mul(&two, &x2), &b));
            let (d11, d12, d22) = (mul(&two, &a), mul(&two, &c), mul(&two, &b));
            let fu = sub(&d1, &mul(vv, &d2));
            let fv = mul(&sub(&one, u), &d2);
            let fuu = add(&sub(&d11, &mul(&mul(&two, vv), &d12)), &mul(&mul(vv, vv), &d22));
            let fuv = sub(&sub(&mul(&sub(&one, u), &d12), &d2), &mul(&mul(vv, &sub(&one, u)), &d22));
            let fvv = mul(&mul(&sub(&one, u), &sub(&one, u)), &d22);
            let gu = mul(u, &sub(&one, u)); // u(1-u)
            let gv = mul(vv, &sub(&one, vv));
            let gu1 = sub(&one, &mul(&two, u));
            let gv1 = sub(&one, &mul(&two, vv));
            // z_u = u - i lam gu fu ; z_v = v - i lam gv fv
            let zu = C::new(u.clone(), neg(&mul(&lam, &mul(&gu, &fu))));
            let zv = C::new(vv.clone(), neg(&mul(&lam, &mul(&gv, &fv))));
            // Jacobian matrix
            let juu = C::new(one.clone(), neg(&mul(&lam, &add(&mul(&gu1, &fu), &mul(&gu, &fuu)))));
            let juv = C::new(f(p, 0.0), neg(&mul(&lam, &mul(&gu, &fuv))));
            let jvu = C::new(f(p, 0.0), neg(&mul(&lam, &mul(&gv, &fuv))));
            let jvv = C::new(one.clone(), neg(&mul(&lam, &add(&mul(&gv1, &fv), &mul(&gv, &fvv)))));
            let det = juu.mul(&jvv).sub(&juv.mul(&jvu));
            let cx1 = zu.clone();
            let cx2 = C::r(one.clone()).sub(&zu).mul(&zv);
            let jac = det.mul(&C::r(one.clone()).sub(&zu)).scale(&mul(wu_, wv));
            let dl = delta_c(&cx1, &cx2);
            let (l, bad) = dl.log_lower();
            if bad {
                viol += 1;
            }
            if dl.im > f(p, 0.0) {
                let rr = div(&dl.im, &dl.abs());
                if rr > maxr {
                    maxr = rr;
                }
            }
            let n0 = nm.n0.eval(&cx1, &cx2, p).div(&dl).mul(&jac);
            let c0 = nm.c0.eval(&cx1, &cx2, p).mul(&jac);
            let c1 = nm.c1.eval(&cx1, &cx2, p).mul(&jac);
            let mut lp = C::r(one.clone());
            for n in 0..KL {
                j0[n] = j0[n].add(&n0.mul(&lp));
                jc0[n] = jc0[n].add(&c0.mul(&lp));
                jc1[n] = jc1[n].add(&c1.mul(&lp));
                lp = lp.mul(&l);
            }
        }
    }
    TriInt { j0, jc0, jc1, violations: viol, max_im_over_abs: maxr, nodes: gl.len() * gl.len() }
}

/// heavy bubble Feynman integral H[n] = int_0^1 t(1-t) L^n, L = log(m2 - t(1-t) x - i0)
pub fn heavy_integrate(x: &F, m: &F, gl: &[(F, F)], lam0: &F, p: u32) -> (Vec<C>, usize) {
    let one = f(p, 1.0);
    let m2 = mul(m, m);
    let lam = lam0.clone();
    let mut h = vec![C::zero(p); KL];
    let mut viol = 0;
    for (t, w) in gl {
        let g = mul(&mul(t, &sub(&one, t)), &sub(&one, &mul(&f(p, 2.0), t))); // t(1-t)(1-2t)
        let y = mul(&lam, &g);
        let z = C::new(t.clone(), y.clone());
        let dz = C::new(one.clone(), mul(&lam, &add(&sub(&one, &mul(&f(p, 6.0), t)), &mul(&f(p, 6.0), &mul(t, t)))));
        let zz = z.mul(&C::r(one.clone()).sub(&z)); // z(1-z)
        let dl = C::r(m2.clone()).sub(&zz.scale(x));
        let (l, bad) = dl.log_lower();
        if bad {
            viol += 1;
        }
        let integrand = zz.mul(&dz).scale(w);
        let mut lp = C::r(one.clone());
        for n in 0..KL {
            h[n] = h[n].add(&integrand.mul(&lp));
            lp = lp.mul(&l);
        }
    }
    (h, viol)
}
