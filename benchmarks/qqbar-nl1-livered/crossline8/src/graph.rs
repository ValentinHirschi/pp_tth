//! Census route -> dressed one-loop box integrand. Adapted from the earlier route-A kernel (port of the reference
//! amplitude scripts); exact momenta are integer combinations of p1..p4 evaluated through the exact Gram matrix.
//! Peskin-Schroeder signs, g_s = |g_Htt| = 1 (Yukawa vertex -i), colour stripped (colour applied by the caller).
//! Returned quantity: 2 sum_spins A_B^* A_G = pref * int d^Dk/(i pi^{D/2}) N(k) / prod D_i^{nu_i}, D_i = -(k+q_i)^2 + m_i^2 - i0.
use crate::cx::*;
use crate::dirac::*;
use crate::exact::*;
use crate::json::J;

#[derive(Clone, Debug)]
pub struct Edge {
    pub edge: i64,
    pub source: i64,
    pub target: i64,
    pub pdg: i64,
    pub coeff: [i64; 6],
}
#[derive(Clone, Debug)]
pub struct Route {
    pub name: String,
    pub id: String,
    pub edges: Vec<Edge>,
    pub ext: [i64; 5],
    pub closed: Vec<i64>,
}

fn ji(j: &J) -> Result<i64, String> {
    match j {
        J::Num(t) => t.parse::<i64>().map_err(|e| format!("int {t}: {e}")),
        _ => Err("int expected".into()),
    }
}

pub fn parse_route(r: &J) -> Result<Route, String> {
    let g = |k: &str| r.get(k).ok_or(format!("route.{k}"));
    let mut edges = vec![];
    for e in g("edges")?.arr().ok_or("edges")? {
        let c = e.get("coeff").and_then(|x| x.arr()).ok_or("coeff")?;
        if c.len() != 6 {
            return Err("coeff len".into());
        }
        let mut cf = [0i64; 6];
        for (i, x) in c.iter().enumerate() {
            cf[i] = ji(x)?;
        }
        edges.push(Edge { edge: ji(e.get("edge").ok_or("edge")?)?, source: ji(e.get("source").ok_or("src")?)?, target: ji(e.get("target").ok_or("tgt")?)?, pdg: ji(e.get("pdg").ok_or("pdg")?)?, coeff: cf });
    }
    let ev = g("external_vertices")?.arr().ok_or("ext")?;
    if ev.len() != 5 {
        return Err("external_vertices len".into());
    }
    let mut ext = [0i64; 5];
    for (i, x) in ev.iter().enumerate() {
        ext[i] = ji(x)?;
    }
    let mut closed = None;
    for f in g("fermions")?.arr().ok_or("fermions")? {
        if f.get("external").and_then(|x| x.arr()).map(|a| a.is_empty()).unwrap_or(false) {
            if closed.is_some() {
                return Err("two closed fermion loops".into());
            }
            closed = Some(f.get("edges").and_then(|x| x.arr()).ok_or("closed edges")?.iter().map(ji).collect::<Result<Vec<_>, _>>()?);
        }
    }
    Ok(Route { name: g("name")?.s().unwrap_or("").into(), id: g("id")?.s().ok_or("id")?.into(), edges, ext, closed: closed.ok_or("no closed loop")? })
}

#[derive(Clone, Debug)]
pub struct Prop {
    pub label: &'static str,
    pub q: [f64; 4],
    pub m: f64,
    pub nu: (i32, i32),
    pub qx: XV,
    pub m2x: Rational,
}

#[derive(Clone, Debug)]
pub enum Item {
    V(&'static str),
    P { a: i32, c: [f64; 4], mass: f64, label: &'static str, cx: XV, m2x: Rational },
}

pub struct Kin {
    pub p: [[f64; 4]; 5],
    pub m: f64,
    pub gram: Gram,
    pub m2: Rational,
}
impl Kin {
    pub fn m2x(&self) -> Rational {
        self.m2.clone()
    }
    pub fn dot(&self, a: &XV, b: &XV) -> Rational {
        self.gram.dot(a, b)
    }
    /// binary64 realisation of an exact combination
    pub fn f4(&self, a: &XV) -> [f64; 4] {
        let mut o = [0.0; 4];
        for i in 0..4 {
            if a[i] != 0 {
                for mu in 0..4 {
                    o[mu] += a[i] as f64 * self.p[i][mu];
                }
            }
        }
        o
    }
}
/// exact invariant x, rounded once
pub fn r1(x: &Rational) -> f64 {
    round1(x)
}

pub struct Built {
    pub props: Vec<Prop>,
    pub s1: Vec<Slot>,
    pub s2: Vec<Slot>,
    pub pref: C,
    pub light: Vec<Item>,
    pub top: Vec<Item>,
    pub a_c: i32,
    pub c_c: [f64; 4],
    pub c_cx: XV,
    pub s: f64,
}

fn add(a: &[f64; 4], b: &[f64; 4]) -> [f64; 4] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn sub(a: &[f64; 4], b: &[f64; 4]) -> [f64; 4] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}
fn scl(a: &[f64; 4], s: f64) -> [f64; 4] {
    [a[0] * s, a[1] * s, a[2] * s, a[3] * s]
}

/// conjugated Born top string Gamma-bar^beta (upper beta)
pub fn born_bar(k: &Kin) -> [Mat; 4] {
    let (p3, p4, ph) = (k.p[2], k.p[3], k.p[4]);
    let m = k.m;
    let qa = add(&p3, &ph);
    let qb = scl(&add(&p4, &ph), -1.0);
    let qax = xadd(&xunit(2), &P5);
    let qbx = xscl(&xadd(&xunit(3), &P5), -1);
    let da = r1(&(k.dot(&qax, &qax) - &k.m2x()));
    let db = r1(&(k.dot(&qbx, &qbx) - &k.m2x()));
    let g = gam();
    let mut sa = slash(&qa);
    let mut sb = slash(&qb);
    for i in 0..4 {
        sa[i][i] += cr(m);
        sb[i][i] += cr(m);
    }
    [0, 1, 2, 3].map(|b| madd(&mscale(&mmul(&g[b], &sa), cr(1.0 / da)), &mscale(&mmul(&sb, &g[b]), cr(1.0 / db))))
}

fn mass_mat(c: &[f64; 4], m: f64) -> Mat {
    let mut s = slash(c);
    for i in 0..4 {
        s[i][i] += cr(m);
    }
    s
}

pub fn build(route: &Route, k: &Kin, part: &str, swap_light: bool) -> Result<Built, String> {
    let ext = [k.p[0], k.p[1], k.p[2], k.p[3]];
    let m = k.m;
    let [q, qb, t, tb, h] = route.ext;
    let ce: Vec<i64> = route.closed.clone();
    let ed = |x: i64| route.edges.iter().find(|e| e.edge == x).ok_or(format!("edge {x}"));
    let mut bubv = vec![];
    for x in &ce {
        let e = ed(*x)?;
        bubv.push(e.source);
        bubv.push(e.target);
    }
    let gl: Vec<&Edge> = route.edges.iter().filter(|e| e.pdg == 21).collect();
    let dressed: Vec<&Edge> = gl.iter().filter(|e| bubv.contains(&e.source) || bubv.contains(&e.target)).cloned().collect();
    let und: Vec<&Edge> = gl.iter().filter(|e| !(bubv.contains(&e.source) || bubv.contains(&e.target))).cloned().collect();
    if und.len() != 1 {
        return Err(format!("{}: undressed gluon count {}", route.name, und.len()));
    }
    let und = und[0];
    let li = if und.coeff[0] != 0 { 0 } else { 1 };
    let momx = |e: &Edge, sign: i64| -> Result<(i32, XV), String> {
        let a = sign * e.coeff[li];
        if e.coeff[1 - li] != 0 {
            return Err("box edge depends on the bubble momentum".into());
        }
        let c: XV = [sign * e.coeff[2], sign * e.coeff[3], sign * e.coeff[4], sign * e.coeff[5]];
        Ok((a as i32, c))
    };
    let _ = &ext;
    let mom = |e: &Edge, sign: i64| -> Result<(i32, [f64; 4], XV), String> {
        let (a, cx) = momx(e, sign)?;
        Ok((a, k.f4(&cx), cx))
    };
    let m2x = k.m2x();
    let mut props: Vec<Prop> = vec![];
    let (a_a, c_a, cx_a) = mom(und, 1)?;
    props.push(Prop { label: "A_gluon", q: scl(&c_a, a_a as f64), m: 0.0, nu: (1, 0), qx: xscl(&cx_a, a_a as i64), m2x: rz() });
    let d_e = dressed.iter().find(|e| !bubv.contains(&e.source) || !bubv.contains(&e.target)).ok_or("dressed edge")?;
    let (a_c, c_c, cx_c) = mom(d_e, 1)?;
    let nu_c = match part {
        "metric" => (1, 1),
        "long" => (2, 1),
        "int" => (1, 0),
        _ => return Err("part".into()),
    };
    let walk = |start: i64, end: i64, pdgs: &[i64]| -> Result<(Vec<i64>, Vec<Edge>), String> {
        let mut path = vec![start];
        let mut used: Vec<i64> = vec![];
        let mut uedges = vec![];
        while *path.last().unwrap() != end {
            let v = *path.last().unwrap();
            let nx: Vec<&Edge> = route.edges.iter().filter(|e| (e.source == v || e.target == v) && pdgs.contains(&e.pdg.abs()) && !ce.contains(&e.edge) && !used.contains(&e.edge)).collect();
            if nx.len() != 1 {
                return Err(format!("{}: walk ambiguity at vertex {v}", route.name));
            }
            used.push(nx[0].edge);
            uedges.push(nx[0].clone());
            path.push(if nx[0].source == v { nx[0].target } else { nx[0].source });
        }
        Ok((path, uedges))
    };
    let vertex_tags = |v: i64| -> Vec<&'static str> {
        let mut o = vec![];
        if v == h {
            o.push("H");
        }
        if v == und.source || v == und.target {
            o.push("mu");
        }
        if dressed.iter().any(|e| e.source == v || e.target == v) && !bubv.contains(&v) {
            o.push("nu");
        }
        o
    };
    let (mut lpath, mut ledges) = walk(qb, q, &[1, 2, 3, 4, 5])?;
    let (tpath, tedges) = walk(t, tb, &[6])?;
    if swap_light {
        lpath.reverse();
        ledges.reverse();
    }
    let mut light = vec![];
    let mut top = vec![];
    for (kk, v) in lpath.iter().enumerate() {
        for tg in vertex_tags(*v) {
            light.push(Item::V(tg));
        }
        if kk < ledges.len() {
            let e = &ledges[kk];
            let sgn = if e.pdg > 0 { 1 } else { -1 };
            let src = if e.pdg > 0 { e.source } else { e.target };
            if !swap_light && src != lpath[kk + 1] {
                return Err("light fermion flow orientation".into());
            }
            let (a, c, cx) = mom(e, sgn)?;
            light.push(Item::P { a, c, mass: 0.0, label: if a != 0 { "B_quark" } else { "tree" }, cx, m2x: rz() });
        }
    }
    for (kk, v) in tpath.iter().enumerate() {
        for tg in vertex_tags(*v) {
            top.push(Item::V(tg));
        }
        if kk < tedges.len() {
            let e = &tedges[kk];
            let sgn = if e.pdg > 0 { 1 } else { -1 };
            let src = if e.pdg > 0 { e.source } else { e.target };
            if src != tpath[kk + 1] {
                return Err("top fermion flow orientation".into());
            }
            let (a, c, cx) = mom(e, sgn)?;
            top.push(Item::P { a, c, mass: m, label: if a != 0 { "T_top" } else { "tree" }, cx, m2x: m2x.clone() });
        }
    }
    for it in &light {
        if let Item::P { a, c, cx, .. } = it {
            if *a != 0 {
                props.push(Prop { label: "B_quark", q: scl(c, *a as f64), m: 0.0, nu: (1, 0), qx: xscl(cx, *a as i64), m2x: rz() });
            }
        }
    }
    props.push(Prop { label: "C_dressed", q: scl(&c_c, a_c as f64), m: 0.0, nu: nu_c, qx: xscl(&cx_c, a_c as i64), m2x: rz() });
    for it in &top {
        if let Item::P { a, c, cx, .. } = it {
            if *a != 0 {
                props.push(Prop { label: "T_top", q: scl(c, *a as f64), m, nu: (1, 0), qx: xscl(cx, *a as i64), m2x: m2x.clone() });
            }
        }
    }
    let qs: Vec<[f64; 4]> = props.iter().map(|p| p.q).collect();
    let mut consts = ONE;
    let mut to_slots = |items: &[Item], consts: &mut C| -> Vec<Slot> {
        let mut sl = vec![];
        for it in items {
            match it {
                Item::V(tag) => match *tag {
                    "H" => {
                        *consts = cmul(*consts, c(0.0, -1.0));
                        sl.push(s_m(mid()));
                    }
                    "mu" => {
                        *consts = cmul(*consts, I);
                        sl.push(s_idx("mu"));
                    }
                    "nu" => {
                        *consts = cmul(*consts, I);
                        if part == "long" {
                            sl.push(loopslot(a_c, &c_c, &qs, 0.0));
                        } else {
                            sl.push(s_idx("nu"));
                        }
                    }
                    _ => unreachable!(),
                },
                Item::P { a, c: cv, mass, cx, m2x, .. } => {
                    if *a != 0 {
                        *consts = cmul(*consts, c(0.0, -1.0));
                        sl.push(loopslot(*a, cv, &qs, *mass));
                    } else {
                        *consts = cmul(*consts, c(0.0, 1.0 / r1(&(k.dot(cx, cx) - m2x))));
                        sl.push(s_m(mass_mat(cv, *mass)));
                    }
                }
            }
        }
        sl
    };
    let mut s1 = to_slots(&light, &mut consts);
    let mut s2 = to_slots(&top, &mut consts);
    s1.push(s_m(slash(&k.p[0])));
    s1.push(s_lab("b", gam()));
    s1.push(s_m(slash(&k.p[1])));
    s2.push(s_m(mass_mat(&k.p[3], -m)));
    s2.push(s_lab("b", born_bar(k)));
    s2.push(s_m(mass_mat(&k.p[2], m)));
    consts = cmul(consts, cmul(I, I));
    let pinx = xadd(&xunit(0), &xunit(1));
    let s = r1(&k.dot(&pinx, &pinx));
    let pref = cmul(cmul(cr(2.0), c(0.0, -1.0 / s)), cmul(consts, c(0.0, 1.0 / (16.0 * std::f64::consts::PI * std::f64::consts::PI))));
    Ok(Built { props, s1, s2, pref, light, top, a_c, c_c, c_cx: cx_c, s })
}

/// exact identity of two momenta a1 k + c1 and a2 k + c2 up to an overall sign
fn same(a1: i32, c1: &XV, a2: i32, c2: &XV) -> i32 {
    for sg in [1, -1] {
        if a1 == sg * a2 && *c1 == xscl(c2, sg as i64) {
            return sg;
        }
    }
    0
}

pub struct Piece {
    pub term: &'static str,
    pub props: Vec<Prop>,
    pub s1: Vec<Slot>,
    pub s2: Vec<Slot>,
    pub pref: C,
}

pub struct LongW {
    pub pieces: Vec<Piece>,
    pub sigma_light: i32,
    pub sigma_top: i32,
    pub top_case: &'static str,
}

fn tags(items: &[Item]) -> Vec<&'static str> {
    items.iter().map(|x| if let Item::V(t) = x { *t } else { "P" }).collect()
}

/// Ward-reduced longitudinal part: middle (amp.build_longW), end/start (amp8.build_longW8)
pub fn build_long(route: &Route, k: &Kin) -> Result<LongW, String> {
    let b = build(route, k, "long", false)?;
    let m = k.m;
    let (p1, p2, p3, p4) = (k.p[0], k.p[1], k.p[2], k.p[3]);
    let lt = tags(&b.light);
    let (a_b, c_b) = match &b.light[1] {
        Item::P { a, cx, .. } => (*a, *cx),
        _ => return Err("light pattern".into()),
    };
    let (e1, e2, e3, e4) = (xunit(0), xunit(1), xunit(2), xunit(3));
    let sig_l = if lt == ["nu", "P", "mu"] {
        same(b.a_c, &b.c_cx, a_b, &xadd(&c_b, &e2))
    } else if lt == ["mu", "P", "nu"] {
        same(b.a_c, &b.c_cx, a_b, &xsub(&c_b, &e1))
    } else {
        return Err(format!("light line pattern {lt:?}"));
    };
    if sig_l == 0 {
        return Err("light Ward momentum mismatch".into());
    }
    let tt = tags(&b.top);
    let j = tt.iter().position(|x| *x == "nu").ok_or("no nu on top")?;
    let pa = b.props.iter().find(|p| p.label == "A_gluon").unwrap().clone();
    let pc = b.props.iter().find(|p| p.label == "C_dressed").unwrap().clone();
    let pt = b.props.iter().find(|p| p.label == "T_top").unwrap().clone();
    let pinx = xadd(&e1, &e2);
    let s = r1(&k.dot(&pinx, &pinx));
    let ipi = 1.0 / (16.0 * std::f64::consts::PI * std::f64::consts::PI);
    let closing = |s2: &mut Vec<Slot>| {
        s2.push(s_m(mass_mat(&p4, -m)));
        s2.push(s_lab("b", born_bar(k)));
        s2.push(s_m(mass_mat(&p3, m)));
    };
    let s1 = || vec![s_idx("mu"), s_m(slash(&p1)), s_lab("b", gam()), s_m(slash(&p2))];
    if j > 0 && j + 1 < b.top.len() && tt[j - 1] == "P" && tt[j + 1] == "P" {
        let (P1, P2) = (&b.top[j - 1], &b.top[j + 1]);
        let (a1, c1, a2, c2) = match (P1, P2) {
            (Item::P { a: a1, cx: c1, .. }, Item::P { a: a2, cx: c2, .. }) => (*a1, *c1, *a2, *c2),
            _ => unreachable!(),
        };
        let sig_t = same(b.a_c, &b.c_cx, a1 - a2, &xsub(&c1, &c2));
        if sig_t == 0 {
            return Err("top Ward momentum mismatch".into());
        }
        let fi = |it: &Item| -> (C, Option<f64>) {
            if let Item::P { a, cx, m2x, .. } = it {
                if *a != 0 {
                    return (c(0.0, -1.0), None);
                }
                let d = r1(&(k.dot(cx, cx) - m2x));
                (c(0.0, 1.0 / d), Some(d))
            } else {
                unreachable!()
            }
        };
        let (f1, d1) = fi(P1);
        let (f2, d2) = fi(P2);
        let mut pieces = vec![];
        for (name, keep, other_d, sgn) in [("a", P2, d1, 1.0), ("b", P1, d2, -1.0)] {
            let coef = cmul(cmul(cr(sig_t as f64), cmul(f1, f2)), cr(sgn * other_d.map(|x| x).unwrap_or(-1.0)));
            let (ka, kc, km) = if let Item::P { a, c: cv, mass, .. } = keep { (*a, *cv, *mass) } else { unreachable!() };
            let mut props = vec![pa.clone(), pc.clone()];
            if ka != 0 {
                props.push(pt.clone());
            }
            let qs: Vec<[f64; 4]> = props.iter().map(|p| p.q).collect();
            let kslot = if ka != 0 { loopslot(ka, &kc, &qs, km) } else { s_m(mass_mat(&kc, km)) };
            let mut s2 = vec![];
            for (k2, it) in b.top.iter().enumerate() {
                if k2 + 1 == j || k2 == j || k2 == j + 1 {
                    if k2 == j {
                        s2.push(kslot.clone());
                    }
                    continue;
                }
                match it {
                    Item::V("H") => s2.push(s_m(mid())),
                    Item::V("mu") => s2.push(s_idx("mu")),
                    _ => return Err("unexpected top item (middle)".into()),
                }
            }
            closing(&mut s2);
            let consts = cmul(cmul(cmul(c(0.0, -1.0), cmul(I, I)), c(0.0, sig_l as f64)), coef);
            let pref = cmul(cmul(cr(2.0), c(0.0, -1.0 / s)), cmul(consts, c(0.0, ipi)));
            pieces.push(Piece { term: name, props, s1: s1(), s2, pref });
        }
        return Ok(LongW { pieces, sigma_light: sig_l, sigma_top: sig_t, top_case: "middle" });
    }
    let (sig_t, top_fac, drop, case) = if j == b.top.len() - 1 && j > 0 && tt[j - 1] == "P" {
        let (at, ct) = if let Item::P { a, cx, label, .. } = &b.top[j - 1] {
            if *a == 0 || *label != "T_top" {
                return Err("end: not a loop top".into());
            }
            (*a, *cx)
        } else {
            unreachable!()
        };
        let sg = same(b.a_c, &b.c_cx, at, &xadd(&ct, &e4));
        (sg, c(0.0, sg as f64), (j - 1, j), "end")
    } else if j == 0 && tt.len() > 1 && tt[1] == "P" {
        let (at, ct) = if let Item::P { a, cx, label, .. } = &b.top[1] {
            if *a == 0 || *label != "T_top" {
                return Err("start: not a loop top".into());
            }
            (*a, *cx)
        } else {
            unreachable!()
        };
        let sg = same(b.a_c, &b.c_cx, -at, &xsub(&e3, &ct));
        (sg, c(0.0, -(sg as f64)), (0, 1), "start")
    } else {
        return Err(format!("top line pattern {tt:?}"));
    };
    if sig_t == 0 {
        return Err("top Ward momentum mismatch".into());
    }
    let props = vec![pa, pc];
    let mut consts = ONE;
    let mut s2 = vec![];
    for (k2, it) in b.top.iter().enumerate() {
        if k2 == drop.0 || k2 == drop.1 {
            continue;
        }
        match it {
            Item::V("H") => {
                consts = cmul(consts, c(0.0, -1.0));
                s2.push(s_m(mid()));
            }
            Item::V("mu") => s2.push(s_idx("mu")),
            Item::P { a: 0, c: cv, mass, cx, m2x, .. } => {
                consts = cmul(consts, c(0.0, 1.0 / r1(&(k.dot(cx, cx) - m2x))));
                s2.push(s_m(mass_mat(cv, *mass)));
            }
            _ => return Err("unexpected top item (end/start)".into()),
        }
    }
    closing(&mut s2);
    consts = cmul(cmul(cmul(consts, cmul(I, I)), c(0.0, sig_l as f64)), top_fac);
    let pref = cmul(cmul(cr(2.0), c(0.0, -1.0 / s)), cmul(consts, c(0.0, ipi)));
    Ok(LongW { pieces: vec![Piece { term: "bubble", props, s1: s1(), s2, pref }], sigma_light: sig_l, sigma_top: sig_t, top_case: case })
}

// ---------------------------------------------------------------- colour (explicit SU(3))

fn gellmann() -> Vec<[[C; 3]; 3]> {
    let z = ZERO;
    let o = ONE;
    let i = I;
    let s3 = 1.0 / 3f64.sqrt();
    let l: Vec<[[C; 3]; 3]> = vec![
        [[z, o, z], [o, z, z], [z, z, z]],
        [[z, -i, z], [i, z, z], [z, z, z]],
        [[o, z, z], [z, -o, z], [z, z, z]],
        [[z, z, o], [z, z, z], [o, z, z]],
        [[z, z, -i], [z, z, z], [i, z, z]],
        [[z, z, z], [z, z, o], [z, o, z]],
        [[z, z, z], [z, z, -i], [z, i, z]],
        [[cr(s3), z, z], [z, cr(s3), z], [z, z, cr(-2.0 * s3)]],
    ];
    l.into_iter().map(|m| m.map(|r| r.map(|x| x * 0.5))).collect()
}
fn m3(a: &[[C; 3]; 3], b: &[[C; 3]; 3]) -> [[C; 3]; 3] {
    let mut o = [[ZERO; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                o[i][j] += cmul(a[i][k], b[k][j]);
            }
        }
    }
    o
}
fn tr3(a: &[[C; 3]; 3]) -> C {
    a[0][0] + a[1][1] + a[2][2]
}

/// sum_colours C_Born^* C_graph = T_F sum Tr(T^c M_light) Tr(T^c M_top), lines read along the spinor strings
/// (vbar(p2)..u(p1) and ubar(p3)..v(p4)); returns (value, exact rational string if it matches -1/3 or 7/6)
pub fn colour(b: &Built, swap_classes: bool) -> Result<(f64, &'static str), String> {
    let t = gellmann();
    let lt: Vec<&str> = b.light.iter().filter_map(|x| if let Item::V(t) = x { if *t != "H" { Some(*t) } else { None } } else { None }).collect();
    let tt: Vec<&str> = b.top.iter().filter_map(|x| if let Item::V(t) = x { if *t != "H" { Some(*t) } else { None } } else { None }).collect();
    let mut tot = ZERO;
    for a in 0..8 {
        for bb in 0..8 {
            let g = |tag: &str| if tag == "mu" { a } else { bb };
            let mut ml = [[ZERO; 3]; 3];
            for i in 0..3 {
                ml[i][i] = ONE;
            }
            let mut mt = ml;
            for x in &lt {
                ml = m3(&ml, &t[g(x)]);
            }
            for x in &tt {
                mt = m3(&mt, &t[g(x)]);
            }
            for cc in 0..8 {
                tot += cmul(tr3(&m3(&t[cc], &ml)), tr3(&m3(&t[cc], &mt)));
            }
        }
    }
    let v = tot.re * 0.5; // T_F
    if tot.im.abs() > 1e-12 {
        return Err("complex colour".into());
    }
    let (v, _) = if swap_classes { (if (v + 1.0 / 3.0).abs() < 1e-12 { 7.0 / 6.0 } else { -1.0 / 3.0 }, ()) } else { (v, ()) };
    if (v + 1.0 / 3.0).abs() < 1e-12 {
        Ok((-1.0 / 3.0, "-1/3"))
    } else if (v - 7.0 / 6.0).abs() < 1e-12 {
        Ok((7.0 / 6.0, "7/6"))
    } else {
        Err(format!("unexpected colour {v}"))
    }
}

// ---------------------------------------------------------------- colour (independent exact Fierz)

/// sum over adjoint labels of a product of traces of generator words (exact, SU(N), T_F = 1/2):
/// Tr(A t B t) = 1/2 (Tr A Tr B - Tr(AB)/N);  Tr(A t) Tr(B t) = 1/2 (Tr(AB) - Tr A Tr B / N);  Tr() = N
fn fierz(words: Vec<Vec<u8>>, n: i64) -> Rational {
    // find a label occurring twice
    let mut pos: Option<(usize, usize, usize, usize)> = None;
    'o: for (wi, w) in words.iter().enumerate() {
        for (i, l) in w.iter().enumerate() {
            for (wj, w2) in words.iter().enumerate() {
                for (j, l2) in w2.iter().enumerate() {
                    if (wj, j) != (wi, i) && l == l2 && (wj > wi || (wj == wi && j > i)) {
                        pos = Some((wi, i, wj, j));
                        break 'o;
                    }
                }
            }
        }
    }
    let half = qq(1, 2);
    let inv_n = qq(1, n);
    match pos {
        None => {
            let mut r = q(1);
            for w in &words {
                if !w.is_empty() {
                    panic!("open colour label");
                }
                r = r * &q(n);
            }
            r
        }
        Some((wi, i, wj, j)) if wi == wj => {
            let w = &words[wi];
            let a: Vec<u8> = w[..i].to_vec();
            let bmid: Vec<u8> = w[i + 1..j].to_vec();
            let tail: Vec<u8> = w[j + 1..].to_vec();
            // cyclic: Tr(a t bmid t tail) = Tr((tail a) t bmid t)
            let mut aa = tail.clone();
            aa.extend(a);
            let mut rest: Vec<Vec<u8>> = words.iter().enumerate().filter(|(k, _)| *k != wi).map(|(_, x)| x.clone()).collect();
            let mut t1 = rest.clone();
            t1.push(aa.clone());
            t1.push(bmid.clone());
            let mut ab = aa;
            ab.extend(bmid);
            rest.push(ab);
            half.clone() * &(fierz(t1, n) - &(inv_n * &fierz(rest, n)))
        }
        Some((wi, i, wj, j)) => {
            let rot = |w: &Vec<u8>, k: usize| -> Vec<u8> {
                let mut r: Vec<u8> = w[k + 1..].to_vec();
                r.extend_from_slice(&w[..k]);
                r
            };
            let a = rot(&words[wi], i);
            let b = rot(&words[wj], j);
            let mut rest: Vec<Vec<u8>> = words.iter().enumerate().filter(|(k, _)| *k != wi && *k != wj).map(|(_, x)| x.clone()).collect();
            let mut t2 = rest.clone();
            t2.push(a.clone());
            t2.push(b.clone());
            let mut ab = a;
            ab.extend(b);
            rest.push(ab);
            half.clone() * &(fierz(rest, n) - &(inv_n * &fierz(t2, n)))
        }
    }
}

/// exact colour of a graph by Fierz: (1/2) sum_c Tr(T^c M_light) Tr(T^c M_top), same reading as colour()
pub fn colour_fierz(b: &Built) -> Rational {
    let lab = |t: &str| -> u8 { if t == "mu" { 1 } else { 2 } };
    let mut wl: Vec<u8> = vec![0];
    for x in &b.light {
        if let Item::V(t) = x {
            if *t != "H" {
                wl.push(lab(t));
            }
        }
    }
    let mut wt: Vec<u8> = vec![0];
    for x in &b.top {
        if let Item::V(t) = x {
            if *t != "H" {
                wt.push(lab(t));
            }
        }
    }
    qq(1, 2) * &fierz(vec![wl, wt], 3)
}
