//! FastKernel: m8hpc Kernel::eval physics and assembly verbatim (private parts re-implemented), with the
//! two deformed 2-D Gauss-Legendre triangle integrations replaced by ONE shared real shear chart
//! (orientation B mapped by the exact Feynman-parameter permutation x0 <-> x1) and the deformed heavy
//! contour replaced by a real-axis tanh-sinh with exact -i0 logs. Levels J and J-1 come from one pass and
//! are propagated through the full assembly (two Outputs) for the resolution error.
use crate::chart::{heavy, moments, Moments, Tables, Wt, P2};
use c0p1::c0::Mode;
use c0p1::quad::Rule;
use m8hpc::num::*;
use m8hpc::phys::*;
use m8hpc::{Ctl, EventInput, InputKind, Output, CHARTS};
use numerica::domains::float::{Float, Real, RealLike, SingleFloat};
use std::time::Instant;

pub const NMAX: usize = 2;

#[derive(Clone, Debug)]
pub struct FastCfg {
    pub prec: u32,
    pub jmax: u32,
    pub root: usize,
    /// sheet sign of the infinitesimal imaginary part (-1 physical; +1 causal-conjugation control only)
    pub sigma: i32,
    /// mutation controls (validation only; must be detected)
    pub mutate: Mutation,
    /// compute orientation B by its own direct chart instead of the permutation map (swap control)
    pub direct_b: bool,
    /// chart in transposed variables (x1 <-> x2) for both orientations (swap control)
    pub transposed: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mutation {
    None,
    DropC1,
    FlipN0,
    WrongPerm,
    TransposeA,
}
impl FastCfg {
    pub fn production(prec: u32, jmax: u32) -> FastCfg {
        FastCfg { prec, jmax, root: 0, sigma: -1, mutate: Mutation::None, direct_b: false, transposed: false }
    }
    pub fn desc(&self) -> String {
        format!(
            "fast prec={} J={} root={} sigma={}{}{}{}",
            self.prec,
            self.jmax,
            self.root,
            self.sigma,
            if self.mutate != Mutation::None { format!(" MUTATION={:?}", self.mutate) } else { String::new() },
            if self.direct_b { " DIRECT-B" } else { "" },
            if self.transposed { " TRANSPOSED" } else { "" }
        )
    }
}

pub struct FastKernel {
    pub cfg: FastCfg,
    p: u32,
    rule: Rule,
    tables: Tables,
    g: S,
    gb: S,
    rat: S,
    pi: F,
    euler: F,
    pub zeta_dev: (F, F),
    pub setup_s: f64,
}

/// One-pass result: Outputs at level J and J-1 plus raw integrals for validation.
pub struct FastOut {
    pub out: Output,
    pub out_lo: Output,
    /// per orientation: (j0, jc0, jc1) each n = 0..=NMAX, GeV units, at level J and J-1
    pub tri: [[Vec<C>; 3]; 2],
    pub tri_lo: [[Vec<C>; 3]; 2],
    /// heavy H[n], n <= NMAX, at J and J-1
    pub hvy: [Vec<C>; 2],
    pub chart_nodes: usize,
    pub series_nodes: usize,
    pub nsub: usize,
    pub linres: F,
    pub born_s: f64,
    pub numer_s: f64,
    pub chart_s: f64,
    pub heavy_s: f64,
    pub assembly_s: f64,
}

fn finite(x: &F) -> bool {
    SingleFloat::is_finite(x) && x == x
}
fn fmt(x: &F) -> String {
    format!("{:e}", x)
}
fn cx(z: &c0p1::num::Cx) -> C {
    C::new(z.re.clone(), z.im.clone())
}

impl FastKernel {
    pub fn new(cfg: FastCfg) -> FastKernel {
        let t = Instant::now();
        let p = cfg.prec;
        // constants: verbatim from m8hpc Kernel::new
        let one = f(p, 1.0);
        let pi = one.pi();
        let euler = one.euler();
        let z: Vec<F> = (2..=8).map(|k| zeta(k, p)).collect();
        let zc2 = sub(&z[0], &div(&mul(&pi, &pi), &f(p, 6.0))).fabs();
        let pi4 = mul(&mul(&pi, &pi), &mul(&pi, &pi));
        let zc4 = sub(&z[2], &div(&pi4, &f(p, 90.0))).fabs();
        let mut lg = S::zero(p);
        for k in 2..=6i32 {
            let sg = if k % 2 == 0 { 1.0 } else { -1.0 };
            lg.set(k, C::r(mul(&div(&z[(k - 2) as usize], &fi(p, k as i64)), &f(p, sg))));
        }
        let g = lg.exp0();
        let mut lb = S::zero(p);
        for k in 2..=6i32 {
            lb.set(k, C::r(mul(&div(&z[(k - 2) as usize], &fi(p, k as i64)), &fi(p, 2 - (1i64 << k)))));
        }
        let gb = lb.exp0();
        let rat = {
            let num = lin(p, 1.0, -1.0).mul(&lin(p, 1.0, -1.0));
            let den = lin(p, 3.0, -2.0).mul(&lin(p, 2.0, -2.0)).mul(&lin(p, 1.0, -2.0));
            num.mul(&den.inv0())
        };
        let rule = Rule::new(p, cfg.jmax);
        let tables = Tables::new(p);
        FastKernel { p, rule, tables, g, gb, rat, pi, euler, zeta_dev: (zc2, zc4), setup_s: t.elapsed().as_secs_f64(), cfg }
    }

    pub fn rule_nodes(&self) -> usize {
        self.rule.nodes.len()
    }

    fn to_float(&self, w: u64, hs: Option<&String>) -> Result<F, String> {
        // verbatim m8hpc Kernel::to_float
        let p = self.p;
        match hs {
            Some(s) => {
                let mut x = if let Some((a, b)) = s.split_once('/') {
                    div(&Float::parse(a, Some(p + 64)).map_err(|e| format!("{:?}", e))?, &Float::parse(b, Some(p + 64)).map_err(|e| format!("{:?}", e))?)
                } else {
                    Float::parse(s, Some(p + 64)).map_err(|e| format!("{:?}", e))?
                };
                x.set_prec(p);
                if !finite(&x) {
                    return Err("non-finite high input".into());
                }
                if !f64::from_bits(w).is_finite() {
                    return Err("non-finite input word".into());
                }
                // the m8hpc word rule (nearest rounding of the high value) holds for the 320-bit parse; at other
                // working precisions the word is re-checked against the 320-bit value
                let mut x320 = if let Some((a, b)) = s.split_once('/') {
                    div(&Float::parse(a, Some(384)).map_err(|e| format!("{:?}", e))?, &Float::parse(b, Some(384)).map_err(|e| format!("{:?}", e))?)
                } else {
                    Float::parse(s, Some(384)).map_err(|e| format!("{:?}", e))?
                };
                x320.set_prec(320);
                if x320.to_f64().to_bits() != w && !(x320.to_f64() == 0.0 && f64::from_bits(w) == 0.0) {
                    return Err(format!("word 0x{:016x} is not the nearest rounding of its high value", w));
                }
                Ok(x)
            }
            None => {
                let d = f64::from_bits(w);
                if !d.is_finite() {
                    return Err("non-finite input word".into());
                }
                Ok(Float::with_val(p, d))
            }
        }
    }

    pub fn event(&self, inp: &EventInput) -> Result<(Event, F), String> {
        let hi = inp.kind == InputKind::High;
        if hi && (inp.high_mom.is_none() || inp.high_mt.is_none() || inp.high_mh.is_none()) {
            return Err("kind high without high strings".into());
        }
        let mt = self.to_float(inp.mt_word, if hi { inp.high_mt.as_ref() } else { None })?;
        let mh = self.to_float(inp.mh_word, if hi { inp.high_mh.as_ref() } else { None })?;
        let mut mom: Vec<V4> = vec![];
        for i in 0..5 {
            let mut v: Vec<F> = vec![];
            for k in 0..4 {
                let hs = if hi { Some(&inp.high_mom.as_ref().unwrap()[i][k]) } else { None };
                v.push(self.to_float(inp.words[i][k], hs)?);
            }
            mom.push([v[0].clone(), v[1].clone(), v[2].clone(), v[3].clone()]);
        }
        Ok((Event { p: [mom[0].clone(), mom[1].clone(), mom[2].clone(), mom[3].clone(), mom[4].clone()], m: mt, prec: self.p }, mh))
    }

    fn input_guards(&self, ev: &Event, mh: &F) -> Vec<String> {
        // verbatim m8hpc Kernel::input_guards
        let p = self.p;
        let mut r = vec![];
        let zero = f(p, 0.0);
        let emax = ev.p.iter().map(|x| x[0].clone()).fold(zero.clone(), |a, b| if b > a { b } else { a });
        for (i, x) in ev.p.iter().enumerate() {
            if !(x[0] > zero) {
                r.push(format!("energy of leg {} not positive", i + 1));
            }
        }
        if !(ev.m > zero) || !(*mh > zero) {
            r.push("non-positive mass".into());
        }
        let m2 = mul(&ev.m, &ev.m);
        let e2 = mul(&emax, &emax);
        let tol = f(p, 1e-9);
        for (i, msq) in [(0usize, zero.clone()), (1, zero.clone()), (2, m2.clone()), (3, m2.clone()), (4, mul(mh, mh))] {
            let res = div(&sub(&dot(&ev.p[i], &ev.p[i]), &msq).fabs(), &e2);
            if res > tol {
                r.push(format!("shell residual leg {} {} > 1e-9 relative", i + 1, fmt(&res)));
            }
        }
        for k in 0..4 {
            let c = sub(&add(&ev.p[0][k], &ev.p[1][k]), &add(&add(&ev.p[2][k], &ev.p[3][k]), &ev.p[4][k]));
            let c = div(&c.fabs(), &emax);
            if c > tol {
                r.push(format!("conservation component {} {} > 1e-9 relative", k, fmt(&c)));
            }
        }
        r
    }

    fn orientations(&self, q1: &V4, q2: &V4) -> [(Vec<Item>, [V4; 3]); 2] {
        // verbatim m8hpc Kernel::orientations
        let p = self.p;
        let zero4: V4 = [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)];
        let p5h = vsub(q1, q2);
        [
            (vec![Item::E(1), Item::Sl(2), Item::Sl(1), Item::E(0), Item::Sl(0)], [zero4.clone(), q1.clone(), q2.clone()]),
            (vec![Item::Sl(2), Item::E(1), Item::Sl(1), Item::E(0), Item::Sl(0)], [zero4, q1.clone(), p5h]),
        ]
    }

    /// m8hpc Kernel::tri_series with KL = NMAX + 1 and honest completeness (hi)
    fn tri_series(&self, j0: &[C], jc0: &[C], jc1: &[C]) -> S {
        let p = self.p;
        let kl = NMAX + 1;
        let mut s1 = S::zero(p);
        let mut s2 = S::zero(p);
        let mut fact = f(p, 1.0);
        for n in 0..kl {
            if n > 0 {
                fact = mul(&fact, &fi(p, n as i64));
            }
            let sg = div(&f(p, if n % 2 == 0 { 1.0 } else { -1.0 }), &fact);
            s1.set(n as i32, j0[n].scale(&sg));
            let cur = s2.get(n as i32);
            s2.set(n as i32, cur.add(&jc0[n].scale(&sg)));
            let cur = s2.get(n as i32 + 1);
            s2.set(n as i32 + 1, cur.add(&jc1[n].scale(&sg)));
        }
        s1.hi = kl as i32 - 1;
        s2.hi = kl as i32 - 1;
        let t1 = self.g.mul(&s1).scale(&C::r(f(p, -1.0)));
        let t2 = self.g.mul(&s2).shift(-1);
        t1.add(&t2)
    }

    /// triangle integrals for both orientations from one shared chart. Returns per level [J, J-1]
    /// arrays [orientation][j0, jc0, jc1][n] in GeV units, plus Moments meta.
    pub fn triangles(&self, ev: &Event, wu: &[Vec<F>], q1: &V4, q2: &V4) -> Result<([[[Vec<C>; 3]; 2]; 2], Moments, f64), String> {
        let p = self.p;
        let tn = Instant::now();
        let ors = self.orientations(q1, q2);
        let m = &ev.m;
        let m2 = mul(m, m);
        let mut nums = vec![];
        for (ord, r) in ors.iter() {
            nums.push(numerator(ord, r, m, wu, p));
        }
        let numer_s = tn.elapsed().as_secs_f64();
        // A geometry invariants (mt^2 units) from the orientation-A r vectors, as tri_integrate
        let ra = &ors[0].1;
        let a = div(&dot(&ra[1], &ra[1]), &m2);
        let b = div(&dot(&ra[2], &ra[2]), &m2);
        let c = div(&dot(&ra[1], &ra[2]), &m2);
        let e = sub(&add(&a, &b), &mul(&f(p, 2.0), &c));
        let to2 = |pl: &Poly| P2::from_m8(pl, p);
        let zero = f(p, 0.0);
        let one = f(p, 1.0);
        let mone = f(p, -1.0);
        // permutation x0 <-> x1: P_B(x1, x2) -> P_B(1 - x1 - x2, x2)
        let perm_l1 = [one.clone(), mone.clone(), mone.clone()];
        let perm_l2 = [zero.clone(), zero.clone(), one.clone()];
        // wrong permutation (mutation control): x0 <-> x2: P(x1, 1 - x1 - x2)
        let wrong_l1 = [zero.clone(), one.clone(), zero.clone()];
        let wrong_l2 = [one.clone(), mone.clone(), mone.clone()];
        let mut polys: Vec<(P2, Wt)> = vec![];
        let mode = Mode { sigma: self.cfg.sigma, eta: None, perturb: None };
        let nmax = NMAX;
        let mut prep = |o: usize, pl: &Poly| -> P2 {
            let mut q = to2(pl);
            if o == 0 && self.cfg.mutate == Mutation::TransposeA {
                q = q.transpose();
            }
            if o == 1 && !self.cfg.direct_b {
                q = if self.cfg.mutate == Mutation::WrongPerm { q.compose(&wrong_l1, &wrong_l2, p) } else { q.compose(&perm_l1, &perm_l2, p) };
            }
            if self.cfg.transposed {
                q = q.transpose();
            }
            q
        };
        for (o, nm) in nums.iter().enumerate() {
            let mut n0 = prep(o, &nm.n0);
            if self.cfg.mutate == Mutation::FlipN0 {
                n0 = P2(std::array::from_fn(|i| std::array::from_fn(|j| neg(&n0.0[i][j]))));
            }
            let c0 = prep(o, &nm.c0);
            let c1 = if self.cfg.mutate == Mutation::DropC1 { P2::zero(p) } else { prep(o, &nm.c1) };
            polys.push((n0, Wt::Inv));
            polys.push((c0, Wt::One));
            polys.push((c1, Wt::One));
        }
        let (ga, gb_, ge) = if self.cfg.transposed { (b.clone(), a.clone(), e.clone()) } else { (a.clone(), b.clone(), e.clone()) };
        let mo = if self.cfg.direct_b {
            // A polys on the A chart, B polys on the B chart (B geometry: a = s, b = (q1-q2)^2, e = u)
            let rb = &ors[1].1;
            let bb = div(&dot(&rb[2], &rb[2]), &m2);
            let cb = div(&dot(&rb[1], &rb[2]), &m2);
            let eb = sub(&add(&a, &bb), &mul(&f(p, 2.0), &cb));
            let (xa, xb, xe) = if self.cfg.transposed { (bb.clone(), a.clone(), eb.clone()) } else { (a.clone(), bb.clone(), eb.clone()) };
            let ma = moments(&ga, &gb_, &ge, self.cfg.root, &mode, &self.rule, &self.tables, &polys[0..3], nmax)?;
            let mb = moments(&xa, &xb, &xe, self.cfg.root, &mode, &self.rule, &self.tables, &polys[3..6], nmax)?;
            let lev = ma.lev.iter().zip(mb.lev.iter()).map(|(x, y)| x.iter().chain(y.iter()).cloned().collect()).collect();
            Moments { lev, nodes: ma.nodes + mb.nodes, series_nodes: ma.series_nodes + mb.series_nodes, nsub: ma.nsub + mb.nsub, linres: if ma.linres > mb.linres { ma.linres } else { mb.linres }, alpha: ma.alpha }
        } else {
            moments(&ga, &gb_, &ge, self.cfg.root, &mode, &self.rule, &self.tables, &polys, nmax)?
        };
        // GeV conversion: L = ln m^2 + l ; 1/Delta = 1/(m^2 D)
        let lm2 = m2.clone().log();
        let mut res: [[[Vec<C>; 3]; 2]; 2] = Default::default();
        let jl = mo.lev.len() - 1;
        for (li, j) in [jl, jl - 1].iter().enumerate() {
            let lv = &mo.lev[*j];
            for o in 0..2 {
                for kind in 0..3 {
                    let raw: Vec<C> = lv[o * 3 + kind].iter().map(cx).collect();
                    let mut conv = vec![];
                    for n in 0..=nmax {
                        let mut acc = C::zero(p);
                        let mut lpow = f(p, 1.0);
                        // sum_r C(n,r) lm2^(n-r) raw[r]
                        for r in (0..=n).rev() {
                            let bin = fi(p, binom(n, r));
                            acc = acc.add(&raw[r].scale(&mul(&bin, &lpow)));
                            lpow = mul(&lpow, &lm2);
                        }
                        if kind == 0 {
                            acc = acc.scale(&div(&f(p, 1.0), &m2));
                        }
                        conv.push(acc);
                    }
                    res[li][o][kind] = conv;
                }
            }
        }
        Ok((res, mo, numer_s))
    }

    /// Main callable: same contract as m8hpc Kernel::eval, plus the level J-1 Output and raw integrals.
    pub fn eval(&self, inp: &EventInput) -> Result<FastOut, Vec<String>> {
        let t0 = Instant::now();
        let p = self.p;
        let (ev, mh) = self.event(inp).map_err(|e| vec![e])?;
        let refuse0 = self.input_guards(&ev, &mh);
        if !refuse0.is_empty() {
            return Err(refuse0);
        }
        let mt = ev.m.clone();
        let tb = Instant::now();
        let bn = born(&ev, inp.p5_mode);
        let born_s = tb.elapsed().as_secs_f64();
        let tt = Instant::now();
        let (tri, mo, numer_s) = self.triangles(&ev, &bn.wu, &bn.q1, &bn.q2).map_err(|e| vec![format!("triangle chart refused: {e}")])?;
        let chart_s = tt.elapsed().as_secs_f64() - numer_s;
        let th = Instant::now();
        let m2 = mul(&mt, &mt);
        let mode = Mode { sigma: self.cfg.sigma, eta: None, perturb: None };
        let hd = heavy(&div(&bn.s, &m2), &mode, &self.rule, NMAX).map_err(|e| vec![format!("heavy refused: {e}")])?;
        let lm2 = m2.clone().log();
        let jl = hd.len() - 1;
        let hv: Vec<Vec<C>> = [jl, jl - 1]
            .iter()
            .map(|j| {
                (0..=NMAX)
                    .map(|n| {
                        let mut acc = C::zero(p);
                        let mut lpow = f(p, 1.0);
                        for r in (0..=n).rev() {
                            acc = acc.add(&cx(&hd[*j][r]).scale(&mul(&fi(p, binom(n, r)), &lpow)));
                            lpow = mul(&lpow, &lm2);
                        }
                        acc
                    })
                    .collect()
            })
            .collect();
        let heavy_s = th.elapsed().as_secs_f64();
        let ta = Instant::now();
        let out = self.assemble(inp, &ev, &mh, &bn, &tri[0], &hv[0], &mo, [born_s, numer_s, chart_s, heavy_s], t0)?;
        let out_lo = self.assemble(inp, &ev, &mh, &bn, &tri[1], &hv[1], &mo, [born_s, numer_s, chart_s, heavy_s], t0)?;
        let assembly_s = ta.elapsed().as_secs_f64();
        Ok(FastOut {
            out,
            out_lo,
            tri: tri[0].clone(),
            tri_lo: tri[1].clone(),
            hvy: [hv[0].clone(), hv[1].clone()],
            chart_nodes: mo.nodes,
            series_nodes: mo.series_nodes,
            nsub: mo.nsub,
            linres: mo.linres.clone(),
            born_s,
            numer_s,
            chart_s,
            heavy_s,
            assembly_s,
        })
    }

    /// assembly verbatim from m8hpc Kernel::eval (series, rows, charts, controls, refusals)
    #[allow(clippy::too_many_arguments)]
    fn assemble(&self, inp: &EventInput, ev: &Event, mh: &F, bn: &Born, tri3: &[[Vec<C>; 3]; 2], hn: &[C], mo: &Moments, st: [f64; 4], t0: Instant) -> Result<Output, Vec<String>> {
        let p = self.p;
        let mut refuse: Vec<String> = vec![];
        let mt = ev.m.clone();
        let pi = &self.pi;
        let tf = f(p, 0.5);
        let loopn = div(&f(p, 1.0), &mul(&f(p, 16.0), &mul(pi, pi)));
        let ipi = if self.cfg.sigma > 0 { C::new(f(p, 0.0), neg(pi)) } else { C::new(f(p, 0.0), pi.clone()) };
        let s = bn.s.clone();
        let u = bn.u.clone();
        let born2 = mul(&div(&f(p, 2.0), &mul(&s, &s)), &bn.wbb);
        let pref = C::r(neg(&mul(&mul(&f(p, 8.0), &tf), &loopn)));
        let pil = |x: &F| -> S {
            let lx = C::r(x.clone().log()).sub(&ipi);
            let e = eexp(&C::zero(p).sub(&lx));
            self.g.mul(&self.gb).mul(&self.rat).mul(&e).shift(-1).scale(&pref)
        };
        let pil_s = pil(&s);
        let pil_u = pil(&u);
        let mut hs = S::zero(p);
        let mut fact = f(p, 1.0);
        for n in 0..=NMAX {
            if n > 0 {
                fact = mul(&fact, &fi(p, n as i64));
            }
            let sg = if n % 2 == 0 { 1.0 } else { -1.0 };
            hs.set(n as i32, hn[n].scale(&div(&f(p, sg), &fact)));
        }
        hs.hi = NMAX as i32;
        let pih_s = self.g.mul(&hs).shift(-1).scale(&pref);
        let beta = sub(&f(p, 1.0), &div(&mul(&f(p, 4.0), &mul(&mt, &mt)), &s)).sqrt();
        let im_h1_exact = neg(&mul(pi, &sub(&div(&beta, &f(p, 4.0)), &div(&mul(&beta, &mul(&beta, &beta)), &f(p, 12.0)))));
        let im_h1_dev = sub(&hn[1].im, &if self.cfg.sigma > 0 { neg(&im_h1_exact) } else { im_h1_exact.clone() }).fabs();
        let h0_dev = sub(&hn[0].re, &div(&f(p, 1.0), &f(p, 6.0))).fabs();
        let mut tri = vec![];
        let mut maxposim = vec![];
        for o in 0..2 {
            tri.push(self.tri_series(&tri3[o][0], &tri3[o][1], &tri3[o][2]));
            maxposim.push(f(p, 0.0));
        }
        let gpref = C::r(mul(&neg(&mul(&tf, &loopn)), &div(&f(p, 2.0), &mul(&mul(&s, &s), &u))));
        let bto: Vec<S> = tri.iter().map(|t| t.scale(&gpref)).collect();
        let born_tri = bto[0].add(&bto[1]);
        let vp = pil_s.mul(&pih_s).scale(&C::r(mul(&f(p, 4.0), &born2)));
        let two = C::r(f(p, 2.0));
        let tri_in = pil_s.mul(&born_tri).scale(&two);
        let tri_out = pil_u.mul(&born_tri).scale(&two);
        let pisu = pil_s.add(&pil_u);
        let tri_a = pisu.mul(&bto[0]).scale(&two);
        let tri_b = pisu.mul(&bto[1]).scale(&two);
        let total = vp.add(&tri_a).add(&tri_b);
        let mut charts = vec![];
        for c in CHARTS.iter() {
            let mu2 = if c.starts_with("mu2=1GeV2") { f(p, 1.0) } else { mul(&mt, &mt) };
            let sc = eexp(&C::r(mul(&f(p, 2.0), &mu2.log())));
            let mf = if c.ends_with("|exp") { S::cst(C::r(f(p, 1.0)), p) } else { eexp(&C::r(mul(&f(p, -2.0), &self.euler))) };
            let fac = sc.mul(&mf);
            let mut rows = vec![];
            for x in [&total, &vp, &tri_in, &tri_out, &tri_a, &tri_b] {
                let y = x.mul(&fac);
                if y.hi < 0 {
                    refuse.push(format!("series incomplete through 0 (hi={})", y.hi));
                }
                rows.push((-4..=0).map(|k| y.get(k)).collect::<Vec<C>>());
            }
            charts.push(rows);
        }
        let ana = div(&mul(&mul(&f(p, 4.0), &born2), &mul(&pref.re, &pref.re)), &f(p, 36.0));
        let mut lead_re = f(p, 0.0);
        let mut lead_im = f(p, 0.0);
        let mut szero = true;
        for ch in &charts {
            let t = &ch[0];
            for k in 0..2 {
                if !t[k].re.is_zero() || !t[k].im.is_zero() {
                    szero = false;
                }
            }
            let dr = div(&sub(&t[2].re, &ana).fabs(), &ana.fabs());
            let di = div(&t[2].im.fabs(), &ana.fabs());
            if dr > lead_re {
                lead_re = dr;
            }
            if di > lead_im {
                lead_im = di;
            }
        }
        let mut tri_uv = vec![];
        for t in &tri {
            let mut mx = f(p, 0.0);
            for k in -1..=0 {
                let a = t.get(k).abs();
                if a > mx {
                    mx = a;
                }
            }
            tri_uv.push(if mx.is_zero() { f(p, 0.0) } else { div(&t.get(-1).abs(), &mx) });
        }
        for ch in &charts {
            for row in ch {
                for z in row {
                    if !finite(&z.re) || !finite(&z.im) {
                        refuse.push("non-finite chart value".into());
                    }
                }
            }
        }
        // chart linearity (replaces the contour-violation count of the deformed rule)
        let lin_bound = c0p1::num::pow2(-((p / 2) as i64), p);
        let viol = if mo.linres > lin_bound { 1 } else { 0 };
        if viol > 0 {
            refuse.push(format!("shear chart linearity residual {} above 2^-(p/2)", fmt(&mo.linres)));
        }
        let mut gram = [[f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)], [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)], [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)], [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)]];
        for i in 0..4 {
            for j in 0..4 {
                gram[i][j] = ev.p[i][j].clone();
            }
        }
        let detm = m8hpc::det4(&gram);
        let e_prod = mul(&mul(&ev.p[0][0], &ev.p[1][0]), &mul(&ev.p[2][0], &ev.p[3][0]));
        let orient_margin = div(&detm, &e_prod);
        if detm.is_zero() {
            refuse.push("planar event (det[p1..p4] = 0)".into());
        }
        let da = sub(&dot(&vadd(&ev.p[2], &ev.p[4]), &vadd(&ev.p[2], &ev.p[4])), &mul(&mt, &mt));
        let db = sub(&dot(&vadd(&ev.p[3], &ev.p[4]), &vadd(&ev.p[3], &ev.p[4])), &mul(&mt, &mt));
        let ctl = Ctl {
            lead_pole_rel_re: lead_re.clone(),
            lead_pole_rel_im: lead_im.clone(),
            struct_zero_ok: szero,
            tri_uv_rel: [tri_uv[0].clone(), tri_uv[1].clone()],
            heavy_h0_dev: h0_dev.clone(),
            heavy_imh1_dev: im_h1_dev.clone(),
            viol,
            tri_maxposim: [maxposim[0].clone(), maxposim[1].clone()],
        };
        if !szero {
            refuse.push("orders -4/-3 not exactly zero".into());
        }
        let controls = vec![
            ("zeta2_abs_dev".into(), fmt(&self.zeta_dev.0)),
            ("zeta4_abs_dev".into(), fmt(&self.zeta_dev.1)),
            ("leading_pole_analytic_re".into(), fmt(&ana)),
            ("leading_pole_rel_dev_re_max4charts".into(), fmt(&lead_re)),
            ("leading_pole_rel_im_max4charts".into(), fmt(&lead_im)),
            ("structural_zero_m4_m3".into(), format!("{}", szero)),
            ("tri_uv_pole_rel_A".into(), fmt(&tri_uv[0])),
            ("tri_uv_pole_rel_B".into(), fmt(&tri_uv[1])),
            ("heavy_H0_minus_1/6".into(), fmt(&h0_dev)),
            ("heavy_ImH1_minus_analytic".into(), fmt(&im_h1_dev)),
            ("shear_chart_linearity_residual".into(), fmt(&mo.linres)),
            ("shear_alpha".into(), fmt(&mo.alpha)),
            ("chart_nodes".into(), format!("{}", mo.nodes)),
            ("chart_series_nodes".into(), format!("{}", mo.series_nodes)),
            ("chart_subintervals".into(), format!("{}", mo.nsub)),
            ("det_p1p2p3p4_over_E1E2E3E4".into(), fmt(&orient_margin)),
            ("born_den_t_H_over_mt2".into(), fmt(&div(&da, &mul(&mt, &mt)))),
            ("born_den_tbar_H_over_mt2".into(), fmt(&div(&db, &mul(&mt, &mt)))),
            ("s_over_4mt2".into(), fmt(&div(&s, &mul(&f(p, 4.0), &mul(&mt, &mt))))),
            ("u_over_4mt2".into(), fmt(&div(&u, &mul(&f(p, 4.0), &mul(&mt, &mt))))),
            ("t_tbar_shell_resid_GeV2".into(), fmt(&bn.onshell_resid)),
            ("H_shell_resid_GeV2".into(), fmt(&sub(&dot(&ev.p[4], &ev.p[4]), &mul(mh, mh)))),
        ];
        if !refuse.is_empty() {
            return Err(refuse);
        }
        Ok(Output {
            label: inp.label.clone(),
            kind: inp.kind,
            cfg: self.cfg.desc(),
            prec: p,
            charts,
            born2,
            s,
            u,
            mt,
            controls,
            ctl,
            timing: vec![("born".into(), st[0]), ("numerators".into(), st[1]), ("triangle_chart".into(), st[2]), ("heavy".into(), st[3]), ("eval_total".into(), t0.elapsed().as_secs_f64())],
        })
    }

    /// Ward check with the fast triangle (m8hpc Kernel::ward analogue): q1-contracted triangle series orders
    /// -1..1 over max |p3-contracted control| per orientation (orders through 1 are complete with NMAX = 2).
    pub fn ward(&self, inp: &EventInput) -> Result<[[F; 3]; 2], String> {
        let p = self.p;
        let (ev, _) = self.event(inp)?;
        let bn = born(&ev, inp.p5_mode);
        let mut wg = vec![vec![f(p, 0.0); 4]; 4];
        let mut wc = vec![vec![f(p, 0.0); 4]; 4];
        for mu in 0..4 {
            for nu in 0..4 {
                wg[mu][nu] = mul(&bn.q1[mu], &bn.wu[1][nu]);
                wc[mu][nu] = mul(&ev.p[2][mu], &bn.wu[1][nu]);
            }
        }
        let (tg, _, _) = self.triangles(&ev, &wg, &bn.q1, &bn.q2)?;
        let (tc, _, _) = self.triangles(&ev, &wc, &bn.q1, &bn.q2)?;
        let mut ratio: [[F; 3]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| f(p, 0.0)));
        for o in 0..2 {
            let sg = self.tri_series(&tg[0][o][0], &tg[0][o][1], &tg[0][o][2]);
            let sc = self.tri_series(&tc[0][o][0], &tc[0][o][1], &tc[0][o][2]);
            let mut den = f(p, 0.0);
            for k in -1..=1 {
                let a = sc.get(k).abs();
                if a > den {
                    den = a;
                }
            }
            if den.is_zero() {
                return Err("ward control denominator zero".into());
            }
            for (j, k) in (-1..=1).enumerate() {
                ratio[o][j] = div(&sg.get(k).abs(), &den);
            }
        }
        Ok(ratio)
    }
}

pub fn binom(n: usize, k: usize) -> i64 {
    let mut r: i64 = 1;
    for i in 0..k {
        r = r * (n - i) as i64 / (i + 1) as i64;
    }
    r
}
