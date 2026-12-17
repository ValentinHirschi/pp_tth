#![allow(unused_imports)]
//! m8hpc: callable high-precision mixed8 kernel (D140,D141,D142,D149,D150,D152,D154,D159 as ONE group).
//! Physics route: HV, Feynman gauge, contracted analytic traces, deformed Gauss-Legendre Feynman-parameter
//! integration in numerica Float. In-process API on immutable inputs (u64 words / optional high-precision
//! strings), input kinds high|nearest|legacy, guards with refusal, four charts, disjoint subtotals incl.
//! both orientations, analytic controls, Ward check, an alternative simplex parametrization and component
//! error estimates from refinements. DIAGNOSTIC: not independently admitted (see the nl1q44 README).
pub mod num;
pub mod phys;
pub mod util;
use num::*;
use numerica::domains::float::{Float, Real, RealLike, SingleFloat};
use phys::*;
use std::time::Instant;

/// Frozen group binding (assignment ids.mixed8).
pub const GROUP_IDS: [(&str, &str); 8] = [
    ("D140", "5c5cf82fff8e676fde9e154856b113de"),
    ("D141", "58cd703ee5963c2a78dc91d51f7e2c13"),
    ("D142", "165db975aae4cf30bb8f40d6230f45cd"),
    ("D149", "3a3114020883ab2f9ff442804166c096"),
    ("D150", "98ccdd2bed2d6cea41e5b120cbad816b"),
    ("D152", "32b602c59352dd5af8a11f52c41c39bb"),
    ("D154", "3bcdbdfb9b1d1d7f9355e9015b22bfca"),
    ("D159", "2571979f0e57c63f1ec563b27e617542"),
];
/// Refuses unless `ids` is exactly the frozen 8-ID set (order free, no duplicates, hashes equal).
pub fn bind_group(ids: &[(String, String)]) -> Result<(), String> {
    if ids.len() != 8 {
        return Err(format!("group must have 8 ids, got {}", ids.len()));
    }
    let mut seen = std::collections::BTreeSet::new();
    for (id, h) in ids {
        match GROUP_IDS.iter().find(|(a, _)| a == id) {
            None => return Err(format!("foreign id {}", id)),
            Some((_, hh)) if hh != h => return Err(format!("id {} digest mismatch", id)),
            _ => {}
        }
        if !seen.insert(id.clone()) {
            return Err(format!("duplicate id {}", id));
        }
    }
    Ok(())
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum InputKind {
    High,
    Nearest,
    Legacy,
}
impl InputKind {
    pub fn name(&self) -> &'static str {
        match self {
            InputKind::High => "high",
            InputKind::Nearest => "nearest",
            InputKind::Legacy => "legacy",
        }
    }
}
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Param {
    U,
    V,
}

/// Immutable event: binary64 words for mt, mh and the 20 momentum components (q, qbar, t, tbar, H; E,x,y,z; GeV),
/// plus for kind High the exact/high-precision decimal strings used instead of the words.
#[derive(Clone, Debug)]
pub struct EventInput {
    pub label: String,
    pub kind: InputKind,
    pub mt_word: u64,
    pub mh_word: u64,
    pub words: [[u64; 4]; 5],
    pub high_mt: Option<String>,
    pub high_mh: Option<String>,
    pub high_mom: Option<Vec<[String; 4]>>,
    /// 0 = given p5 in the Born; 1 = p5 := q1 - q2 in the Born (diagnostic only)
    pub p5_mode: u8,
}

#[derive(Clone, Debug)]
pub struct Config {
    pub prec: u32,
    pub n_tri: usize,
    pub n_heavy: usize,
    pub lam_tri: String,
    pub lam_heavy: String,
    pub param: Param,
    /// negative control only
    pub branch_plus: bool,
    /// negative control only
    pub drop_orientation_b: bool,
}
impl Config {
    pub fn base() -> Config {
        Config { prec: 320, n_tri: 384, n_heavy: 512, lam_tri: "4".into(), lam_heavy: "0.5".into(), param: Param::U, branch_plus: false, drop_orientation_b: false }
    }
    pub fn desc(&self) -> String {
        format!(
            "prec={} n_tri={} n_heavy={} lam_tri={} lam_heavy={} param={:?}{}{}",
            self.prec,
            self.n_tri,
            self.n_heavy,
            self.lam_tri,
            self.lam_heavy,
            self.param,
            if self.branch_plus { " BRANCH+i0(NEGATIVE-CONTROL)" } else { "" },
            if self.drop_orientation_b { " DROP-B(NEGATIVE-CONTROL)" } else { "" }
        )
    }
}

pub struct Kernel {
    pub cfg: Config,
    p: u32,
    gl_tri: Vec<(F, F)>,
    gl_h: Vec<(F, F)>,
    g: S,
    gb: S,
    rat: S,
    pi: F,
    euler: F,
    lam_t: F,
    lam_h: F,
    pub zeta_dev: (F, F),
    pub setup_s: f64,
}

pub const CHARTS: [&str; 4] = ["mu2=1GeV2|HV|exp", "mu2=1GeV2|HV|raw_CE2", "mu2=mt2|HV|exp", "mu2=mt2|HV|raw_CE2"];
pub const ROWS: [&str; 6] = ["total", "VP", "TRI_in", "TRI_out", "TRI_A", "TRI_B"];

pub struct Output {
    pub label: String,
    pub kind: InputKind,
    pub cfg: String,
    pub prec: u32,
    /// charts[c][r][order+4] for c in CHARTS, r in ROWS, orders -4..0
    pub charts: Vec<Vec<Vec<C>>>,
    pub born2: F,
    pub s: F,
    pub u: F,
    pub mt: F,
    pub controls: Vec<(String, String)>,
    pub ctl: Ctl,
    pub timing: Vec<(String, f64)>,
}
/// numerical control values used by the gate
pub struct Ctl {
    pub lead_pole_rel_re: F,
    pub lead_pole_rel_im: F,
    pub struct_zero_ok: bool,
    pub tri_uv_rel: [F; 2],
    pub heavy_h0_dev: F,
    pub heavy_imh1_dev: F,
    pub viol: usize,
    pub tri_maxposim: [F; 2],
}

pub struct Ward {
    /// per orientation, orders -1..2: |W_k| / max_k' |control_k'|
    pub ratio: [[F; 4]; 2],
    pub den_nonzero: bool,
    pub viol: usize,
}

fn fmt(x: &F) -> String {
    format!("{:e}", x)
}
fn finite(x: &F) -> bool {
    SingleFloat::is_finite(x) && x == x
}

impl Kernel {
    pub fn new(cfg: Config) -> Kernel {
        let t = Instant::now();
        let p = cfg.prec;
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
        let gl_tri = gauss_legendre(cfg.n_tri, p);
        let gl_h = gauss_legendre(cfg.n_heavy, p);
        let mut lam_t = Float::parse(&cfg.lam_tri, Some(p)).unwrap();
        let mut lam_h = Float::parse(&cfg.lam_heavy, Some(p)).unwrap();
        lam_t.set_prec(p);
        lam_h.set_prec(p);
        if cfg.branch_plus {
            lam_t = neg(&lam_t);
            lam_h = neg(&lam_h);
        }
        Kernel { p, gl_tri, gl_h, g, gb, rat, pi, euler, lam_t, lam_h, zeta_dev: (zc2, zc4), setup_s: t.elapsed().as_secs_f64(), cfg }
    }

    fn to_float(&self, w: u64, hs: Option<&String>) -> Result<F, String> {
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
                // the bound binary64 word must be finite and the nearest rounding of the high value
                if !f64::from_bits(w).is_finite() {
                    return Err("non-finite input word".into());
                }
                if x.to_f64().to_bits() != w && !(x.to_f64() == 0.0 && f64::from_bits(w) == 0.0) {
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

    /// Build the working-precision event, with input guards.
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

    fn tri(&self, ord: &[Item], r: &[V4; 3], m: &F, w: &[Vec<F>]) -> TriInt {
        let p = self.p;
        let nm = numerator(ord, r, m, w, p);
        match self.cfg.param {
            Param::U => tri_integrate(r, m, &nm, &self.gl_tri, &self.lam_t, p),
            Param::V => {
                let rs = [r[0].clone(), r[2].clone(), r[1].clone()];
                let nt = Numer { n0: nm.n0.transpose(), c0: nm.c0.transpose(), c1: nm.c1.transpose() };
                tri_integrate(&rs, m, &nt, &self.gl_tri, &self.lam_t, p)
            }
        }
    }

    fn tri_series(&self, ti: &TriInt) -> S {
        let p = self.p;
        let mut s1 = S::zero(p);
        let mut s2 = S::zero(p);
        let mut fact = f(p, 1.0);
        for n in 0..KL {
            if n > 0 {
                fact = mul(&fact, &fi(p, n as i64));
            }
            let sg = div(&f(p, if n % 2 == 0 { 1.0 } else { -1.0 }), &fact);
            s1.set(n as i32, ti.j0[n].scale(&sg));
            let cur = s2.get(n as i32);
            s2.set(n as i32, cur.add(&ti.jc0[n].scale(&sg)));
            let cur = s2.get(n as i32 + 1);
            s2.set(n as i32 + 1, cur.add(&ti.jc1[n].scale(&sg)));
        }
        s1.hi = KL as i32 - 1;
        s2.hi = KL as i32 - 1;
        let t1 = self.g.mul(&s1).scale(&C::r(f(p, -1.0)));
        let t2 = self.g.mul(&s2).shift(-1);
        t1.add(&t2)
    }

    fn orientations(&self, ev: &Event, q1: &V4, q2: &V4) -> [(Vec<Item>, [V4; 3]); 2] {
        let p = self.p;
        let zero4: V4 = [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)];
        let p5h = vsub(q1, q2);
        let _ = ev;
        [
            (vec![Item::E(1), Item::Sl(2), Item::Sl(1), Item::E(0), Item::Sl(0)], [zero4.clone(), q1.clone(), q2.clone()]),
            (vec![Item::Sl(2), Item::E(1), Item::Sl(1), Item::E(0), Item::Sl(0)], [zero4, q1.clone(), p5h]),
        ]
    }

    /// Main callable: one signed 8-ID HV group aggregate, orders -4..0, four charts, subtotals, controls.
    pub fn eval(&self, inp: &EventInput) -> Result<Output, Vec<String>> {
        let t0 = Instant::now();
        let p = self.p;
        let (ev, mh) = self.event(inp).map_err(|e| vec![e])?;
        let mut refuse = self.input_guards(&ev, &mh);
        if !refuse.is_empty() {
            return Err(refuse);
        }
        let mt = ev.m.clone();
        let pi = &self.pi;
        let tf = f(p, 0.5);
        let loopn = div(&f(p, 1.0), &mul(&f(p, 16.0), &mul(pi, pi)));
        let ipi = if self.cfg.branch_plus { C::new(f(p, 0.0), neg(pi)) } else { C::new(f(p, 0.0), pi.clone()) };
        let tb = Instant::now();
        let bn = born(&ev, inp.p5_mode);
        let s = bn.s.clone();
        let u = bn.u.clone();
        let born2 = mul(&div(&f(p, 2.0), &mul(&s, &s)), &bn.wbb);
        let t_born = tb.elapsed().as_secs_f64();
        let pref = C::r(neg(&mul(&mul(&f(p, 8.0), &tf), &loopn)));
        let pil = |x: &F| -> S {
            let lx = C::r(x.clone().log()).sub(&ipi);
            let e = eexp(&C::zero(p).sub(&lx));
            self.g.mul(&self.gb).mul(&self.rat).mul(&e).shift(-1).scale(&pref)
        };
        let pil_s = pil(&s);
        let pil_u = pil(&u);
        let th = Instant::now();
        let (hn, hviol) = heavy_integrate(&s, &mt, &self.gl_h, &self.lam_h, p);
        let mut hs = S::zero(p);
        let mut fact = f(p, 1.0);
        for n in 0..KL {
            if n > 0 {
                fact = mul(&fact, &fi(p, n as i64));
            }
            let sg = if n % 2 == 0 { 1.0 } else { -1.0 };
            hs.set(n as i32, hn[n].scale(&div(&f(p, sg), &fact)));
        }
        hs.hi = KL as i32 - 1;
        let pih_s = self.g.mul(&hs).shift(-1).scale(&pref);
        let beta = sub(&f(p, 1.0), &div(&mul(&f(p, 4.0), &mul(&mt, &mt)), &s)).sqrt();
        let im_h1_exact = neg(&mul(pi, &sub(&div(&beta, &f(p, 4.0)), &div(&mul(&beta, &mul(&beta, &beta)), &f(p, 12.0)))));
        let im_h1_dev = sub(&hn[1].im, &if self.cfg.branch_plus { neg(&im_h1_exact) } else { im_h1_exact.clone() }).fabs();
        let h0_dev = sub(&hn[0].re, &div(&f(p, 1.0), &f(p, 6.0))).fabs();
        let t_heavy = th.elapsed().as_secs_f64();
        let tt = Instant::now();
        let ors = self.orientations(&ev, &bn.q1, &bn.q2);
        let mut tri = vec![];
        let mut viol = hviol;
        let mut maxposim = vec![];
        for (ord, r) in ors.iter() {
            let ti = self.tri(ord, r, &mt, &bn.wu);
            viol += ti.violations;
            maxposim.push(ti.max_im_over_abs.clone());
            tri.push(self.tri_series(&ti));
        }
        if self.cfg.drop_orientation_b {
            tri[1] = S::zero(p);
        }
        let t_tri = tt.elapsed().as_secs_f64();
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
        // charts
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
        // controls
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
        // finiteness of every chart value
        for ch in &charts {
            for row in ch {
                for z in row {
                    if !finite(&z.re) || !finite(&z.im) {
                        refuse.push("non-finite chart value".into());
                    }
                }
            }
        }
        if viol > 0 {
            refuse.push(format!("contour violation count {}", viol));
        }
        let mut gram = [[f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)], [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)], [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)], [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)]];
        for i in 0..4 {
            for j in 0..4 {
                gram[i][j] = ev.p[i][j].clone();
            }
        }
        let detm = det4(&gram);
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
            ("contour_violations_exact_count_all_nodes".into(), format!("{}", viol)),
            ("tri_max_posIm_over_abs_A".into(), fmt(&maxposim[0])),
            ("tri_max_posIm_over_abs_B".into(), fmt(&maxposim[1])),
            ("det_p1p2p3p4_over_E1E2E3E4".into(), fmt(&orient_margin)),
            ("born_den_t_H_over_mt2".into(), fmt(&div(&da, &mul(&mt, &mt)))),
            ("born_den_tbar_H_over_mt2".into(), fmt(&div(&db, &mul(&mt, &mt)))),
            ("s_over_4mt2".into(), fmt(&div(&s, &mul(&f(p, 4.0), &mul(&mt, &mt))))),
            ("u_over_4mt2".into(), fmt(&div(&u, &mul(&f(p, 4.0), &mul(&mt, &mt))))),
            ("t_tbar_shell_resid_GeV2".into(), fmt(&bn.onshell_resid)),
            ("H_shell_resid_GeV2".into(), fmt(&sub(&dot(&ev.p[4], &ev.p[4]), &mul(&mh, &mh)))),
            (
                "conservation_resid_GeV".into(),
                (0..4).map(|k| fmt(&sub(&add(&ev.p[0][k], &ev.p[1][k]), &add(&add(&ev.p[2][k], &ev.p[3][k]), &ev.p[4][k])))).collect::<Vec<_>>().join(" "),
            ),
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
            timing: vec![("born".into(), t_born), ("heavy".into(), t_heavy), ("triangle".into(), t_tri), ("eval_total".into(), t0.elapsed().as_secs_f64())],
        })
    }

    /// Integrated Ward check (validation, timed separately): q1-contracted triangle per order -1..2 over
    /// max over orders of a p3-contracted control, per orientation.
    pub fn ward(&self, inp: &EventInput) -> Result<Ward, String> {
        let p = self.p;
        let (ev, _) = self.event(inp)?;
        let bn = born(&ev, inp.p5_mode);
        let ors = self.orientations(&ev, &bn.q1, &bn.q2);
        let mut wg = vec![vec![f(p, 0.0); 4]; 4];
        let mut wc = vec![vec![f(p, 0.0); 4]; 4];
        for mu in 0..4 {
            for nu in 0..4 {
                wg[mu][nu] = mul(&bn.q1[mu], &bn.wu[1][nu]);
                wc[mu][nu] = mul(&ev.p[2][mu], &bn.wu[1][nu]);
            }
        }
        let mut ratio = [[f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)], [f(p, 0.0), f(p, 0.0), f(p, 0.0), f(p, 0.0)]];
        let mut den_ok = true;
        let mut viol = 0;
        for (i, (ord, r)) in ors.iter().enumerate() {
            let tg = self.tri(ord, r, &ev.m, &wg);
            let tc = self.tri(ord, r, &ev.m, &wc);
            viol += tg.violations + tc.violations;
            let sg = self.tri_series(&tg);
            let sc = self.tri_series(&tc);
            let mut den = f(p, 0.0);
            for k in -1..=2 {
                let a = sc.get(k).abs();
                if a > den {
                    den = a;
                }
            }
            if den.is_zero() || !finite(&den) {
                den_ok = false;
                continue;
            }
            for (j, k) in (-1..=2).enumerate() {
                ratio[i][j] = div(&sg.get(k).abs(), &den);
            }
        }
        Ok(Ward { ratio, den_nonzero: den_ok, viol })
    }
}

/// 4x4 determinant (Laplace), rows = vectors
pub fn det4(m: &[[F; 4]; 4]) -> F {
    fn det3(a: [[&F; 3]; 3]) -> F {
        let t1 = mul(a[0][0], &sub(&mul(a[1][1], a[2][2]), &mul(a[1][2], a[2][1])));
        let t2 = mul(a[0][1], &sub(&mul(a[1][0], a[2][2]), &mul(a[1][2], a[2][0])));
        let t3 = mul(a[0][2], &sub(&mul(a[1][0], a[2][1]), &mul(a[1][1], a[2][0])));
        add(&sub(&t1, &t2), &t3)
    }
    let mut acc = f(m[0][0].prec(), 0.0);
    for c in 0..4 {
        let cols: Vec<usize> = (0..4).filter(|&x| x != c).collect();
        let minor = [
            [&m[1][cols[0]], &m[1][cols[1]], &m[1][cols[2]]],
            [&m[2][cols[0]], &m[2][cols[1]], &m[2][cols[2]]],
            [&m[3][cols[0]], &m[3][cols[1]], &m[3][cols[2]]],
        ];
        let t = mul(&m[0][c], &det3(minor));
        acc = if c % 2 == 0 { add(&acc, &t) } else { sub(&acc, &t) };
    }
    acc
}

/// Component error estimate for the aggregate: max over refinements of |dRe|, |dIm| per chart/order, plus a
/// rounding floor 2^-(prec-20) * (|VP|+|TRI_A|+|TRI_B|). Estimate only, not a rigorous bound.
pub fn component_errors(base: &Output, alts: &[&Output]) -> Vec<Vec<(F, F)>> {
    let p = base.prec;
    let floor_fac = {
        let mut x = f(p, 1.0);
        for _ in 0..(p - 20) {
            x = div(&x, &f(p, 2.0));
        }
        x
    };
    let mut out = vec![];
    for c in 0..4 {
        let mut row = vec![];
        for k in 0..5 {
            let b = &base.charts[c][0][k];
            let abssum = add(&add(&base.charts[c][1][k].abs(), &base.charts[c][4][k].abs()), &base.charts[c][5][k].abs());
            let fl = mul(&abssum, &floor_fac);
            let mut er = fl.clone();
            let mut ei = fl.clone();
            for a in alts {
                let z = &a.charts[c][0][k];
                let dr = sub(&z.re, &b.re).fabs();
                let di = sub(&z.im, &b.im).fabs();
                let dr = add(&dr, &fl);
                let di = add(&di, &fl);
                if dr > er {
                    er = dr;
                }
                if di > ei {
                    ei = di;
                }
            }
            row.push((er, ei));
        }
        out.push(row);
    }
    out
}

pub fn fmtf(x: &F) -> String {
    fmt(x)
}

/// Scalar building blocks for external cross-checks (mu^2 = 1 GeV^2).
pub struct Scalars {
    pub s: F,
    pub u: F,
    pub mh2: F,
    pub mt2: F,
    /// C0(s,u,mh^2; mt,mt,mt) Laurent orders 0,1 in the e^{gamma eps}Gamma(1+eps) measure (finite integral)
    pub c0: [C; 2],
    /// B0(s; mt,mt) finite and O(eps) in OneLOop 1/r_Gamma normalisation from the deformed heavy contour
    pub b0h: [C; 2],
    pub viol: usize,
}
impl Kernel {
    pub fn scalars(&self, inp: &EventInput) -> Result<Scalars, String> {
        let p = self.p;
        let (ev, mh) = self.event(inp)?;
        let bn = born(&ev, 0);
        let mt = ev.m.clone();
        let ors = self.orientations(&ev, &bn.q1, &bn.q2);
        let mut one_poly = Poly::zero(p);
        one_poly.0[0] = f(p, 1.0);
        let nm = Numer { n0: one_poly, c0: Poly::zero(p), c1: Poly::zero(p) };
        let ti = match self.cfg.param {
            Param::U => tri_integrate(&ors[0].1, &mt, &nm, &self.gl_tri, &self.lam_t, p),
            Param::V => {
                let r = &ors[0].1;
                let rs = [r[0].clone(), r[2].clone(), r[1].clone()];
                tri_integrate(&rs, &mt, &nm, &self.gl_tri, &self.lam_t, p)
            }
        };
        // C0 = -G sum (-1)^n/n! J0_n eps^n
        let mut c0s = S::zero(p);
        let mut fct = f(p, 1.0);
        for n in 0..KL {
            if n > 0 {
                fct = mul(&fct, &fi(p, n as i64));
            }
            let sg = div(&f(p, if n % 2 == 0 { -1.0 } else { 1.0 }), &fct);
            c0s.set(n as i32, ti.j0[n].scale(&sg));
        }
        c0s.hi = KL as i32 - 1;
        let c0s = self.g.mul(&c0s);
        // weight-1 heavy bubble K[n] = int_0^1 L^n, same deformation as the vacuum-polarisation integrand
        let one = f(p, 1.0);
        let m2 = mul(&mt, &mt);
        let mut k = vec![C::zero(p); 3];
        let mut viol = ti.violations;
        for (t, w) in &self.gl_h {
            let g = mul(&mul(t, &sub(&one, t)), &sub(&one, &mul(&f(p, 2.0), t)));
            let z = C::new(t.clone(), mul(&self.lam_h, &g));
            let dz = C::new(one.clone(), mul(&self.lam_h, &add(&sub(&one, &mul(&f(p, 6.0), t)), &mul(&f(p, 6.0), &mul(t, t)))));
            let zz = z.mul(&C::r(one.clone()).sub(&z));
            let dl = C::r(m2.clone()).sub(&zz.scale(&bn.s));
            let (l, bad) = dl.log_lower();
            if bad {
                viol += 1;
            }
            let wt = dz.scale(w);
            k[0] = k[0].add(&wt);
            k[1] = k[1].add(&wt.mul(&l));
            k[2] = k[2].add(&wt.mul(&l).mul(&l));
        }
        let pi2_6 = div(&mul(&self.pi, &self.pi), &f(p, 6.0));
        let b0f = C::zero(p).sub(&k[1]);
        let b0e = k[2].scale(&f(p, 0.5)).add(&C::r(pi2_6));
        Ok(Scalars { s: bn.s.clone(), u: bn.u.clone(), mh2: dot(&ev.p[4], &ev.p[4]), mt2: m2, c0: [c0s.get(0), c0s.get(1)], b0h: [b0f, b0e], viol: viol + if mh.is_zero() { 1 } else { 0 } })
    }
}
