//! gg → tt̄H light-bubble hosts from the native routes.
//!
//! Feynman rules (Peskin–Schroeder signs, g_s = |g_Htt| = 1, colour stripped
//! into explicit SU(3) factors): quark–gluon vertex iγ^μ T^a, Htt vertex −i,
//! three-gluon vertex f^{abc}[g^{μν}(k−p)^ρ + g^{νρ}(p−q)^μ + g^{ρμ}(q−k)^ν]
//! (all momenta incoming), fermion propagator i(p̸+m)/(p²−m²) = −i(p̸+m)/D,
//! gluon propagator −ig/p² = ig/D, and the dressed gluon (one light flavour,
//! raw measure) i b'(ε)[g/D^{1+ε} + kk/D^{2+ε}] with b' = c(D)G(ε)/(16π²),
//! c = −2(D−2)/(D−1), G = Γ(ε)Γ(1−ε)²/Γ(2−2ε), T_F in the colour factor.
//! Loop measure dᴰk/(2π)ᴰ → (i/16π²) dᴰk/(iπ^{D/2}).
//!
//! The observable is 2 Σ_{h,c} B* M_G: the Born B = Σ_k c_k B_k with
//! c_AB = (T^{a1}T^{a2})_{ij}, c_BA = (T^{a2}T^{a1})_{ij} is folded into one
//! 4×4 matrix per gluon-helicity pair, R = Σ_k g_k Σ_{h_t,h_t̄}
//! conj(B_k) v ⊗ ū with g_k = Σ_colours conj(c_k) C_G, so that the graph
//! numerator is Tr[Γ_G(ε1, ε2) R]. Polarisations are the HEPKit vectors
//! (transverse to both beams: the opposite-beam reference).

use super::cx::{C, I, Series, gamma};
use super::engine::{self, Mat, Term, V4, branch, ident, madd, mmul, mscale, rv, slash, zero};
use super::secdec::{Prop, mdot};
use crate::amplitude::{ExternalStates, colour_generator};
use crate::families::Channel;
use crate::kinematics::PhaseSpacePoint;
use serde_json::Value;
use std::collections::BTreeMap;

pub const T_F: f64 = 0.5;
pub const C_A: f64 = 3.0;

#[derive(Clone, Debug)]
pub struct Event {
    pub name: String,
    /// p1, p2, pt, ptbar, pH (GeV), p1 + p2 = pt + ptbar + pH.
    pub p: [[f64; 4]; 5],
    pub mt: f64,
    pub mh: f64,
}

impl Event {
    pub fn from_json(name: &str, text: &str) -> Result<Self, String> {
        let v: Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
        let mom = v["momenta_GeV"].as_array().ok_or("momenta_GeV")?;
        let mut p = [[0.0; 4]; 5];
        for (i, row) in mom.iter().enumerate() {
            for (k, x) in row.as_array().ok_or("row")?.iter().enumerate() {
                p[i][k] = x.as_f64().ok_or("number")?;
            }
        }
        Ok(Event {
            name: name.to_string(),
            p,
            mt: v["mt_GeV"].as_f64().ok_or("mt")?,
            mh: v["mh_GeV"].as_f64().ok_or("mh")?,
        })
    }
    pub fn ext(&self) -> [[f64; 4]; 4] {
        [self.p[0], self.p[1], self.p[2], self.p[3]]
    }
    pub fn s(&self) -> f64 {
        let q: [f64; 4] = std::array::from_fn(|i| self.p[0][i] + self.p[1][i]);
        mdot(&q, &q)
    }
}

#[derive(Clone, Debug)]
pub struct Edge {
    pub edge: usize,
    pub coeff: [i32; 6],
    pub massive: bool,
    pub pdg: i64,
    pub source: usize,
    pub target: usize,
}

#[derive(Clone, Debug)]
pub struct Route {
    pub id: String,
    pub name: String,
    pub edges: Vec<Edge>,
    /// Vertices of p1, p2, pt, ptbar, pH.
    pub ext_vertices: [usize; 5],
    pub weight: String,
    pub closed_fermions: Vec<(i64, Vec<usize>)>,
    pub open_fermion_edges: Vec<usize>,
    pub ghost_edges: Vec<usize>,
}

impl Route {
    pub fn from_value(r: &Value) -> Result<Self, String> {
        let mut edges = vec![];
        for e in r["edges"].as_array().ok_or("edges")? {
            let co = e["coeff"].as_array().ok_or("coeff")?;
            let mut coeff = [0i32; 6];
            for (i, x) in co.iter().enumerate() {
                coeff[i] = x.as_i64().ok_or("coeff int")? as i32;
            }
            edges.push(Edge {
                edge: e["edge"].as_u64().ok_or("edge")? as usize,
                coeff,
                massive: e["mass"].as_str() == Some("top"),
                pdg: e["pdg"].as_i64().ok_or("pdg")?,
                source: e["source"].as_u64().ok_or("source")? as usize,
                target: e["target"].as_u64().ok_or("target")? as usize,
            });
        }
        let ev = r["external_vertices"].as_array().ok_or("external_vertices")?;
        let mut ext_vertices = [0usize; 5];
        for (i, x) in ev.iter().enumerate() {
            ext_vertices[i] = x.as_u64().ok_or("ext vertex")? as usize;
        }
        let mut closed_fermions = vec![];
        let mut open_fermion_edges = vec![];
        for f in r["fermions"].as_array().ok_or("fermions")? {
            let es: Vec<usize> = f["edges"].as_array().ok_or("f edges")?.iter().map(|x| x.as_u64().unwrap() as usize).collect();
            if f["external"].as_array().map(|a| a.is_empty()).unwrap_or(true) {
                closed_fermions.push((f["pdg"].as_i64().unwrap_or(0), es));
            } else {
                open_fermion_edges.extend(es);
            }
        }
        let mut ghost_edges = vec![];
        if let Some(gs) = r["ghosts"].as_array() {
            for g in gs {
                if let Some(es) = g["edges"].as_array() {
                    ghost_edges.extend(es.iter().map(|x| x.as_u64().unwrap() as usize));
                }
            }
        }
        Ok(Route {
            id: r["id"].as_str().unwrap_or("").to_string(),
            name: r["name"].as_str().unwrap_or("").to_string(),
            edges,
            ext_vertices,
            weight: r["weight"].as_str().unwrap_or("").to_string(),
            closed_fermions,
            open_fermion_edges,
            ghost_edges,
        })
    }
    fn edge(&self, e: usize) -> &Edge {
        self.edges.iter().find(|x| x.edge == e).expect("edge id")
    }
}

/// a k + c with k the host loop momentum.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lin {
    pub a: f64,
    pub c: [f64; 4],
}

impl Lin {
    pub fn neg(self) -> Lin {
        Lin { a: -self.a, c: self.c.map(|x| -x) }
    }
    pub fn sub(self, o: Lin) -> Lin {
        Lin { a: self.a - o.a, c: std::array::from_fn(|i| self.c[i] - o.c[i]) }
    }
    pub fn add(self, o: Lin) -> Lin {
        Lin { a: self.a + o.a, c: std::array::from_fn(|i| self.c[i] + o.c[i]) }
    }
    pub fn ext(p: [f64; 4]) -> Lin {
        Lin { a: 0.0, c: p }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum LineKind {
    Top,
    Gluon,
    Dressed,
}

/// A host loop propagator.
#[derive(Clone, Debug)]
pub struct LoopLine {
    pub kind: LineKind,
    pub edges: Vec<usize>,
    pub mom: Lin,
    pub m2: f64,
}

/// A gluon line: internal (two vertex ends), dressed, or external beam.
#[derive(Clone, Debug, PartialEq)]
pub enum GLine {
    Internal(usize),
    Dressed,
    Beam(usize),
}

#[derive(Clone, Debug)]
pub enum TopElem {
    /// Gluon attachment at a top-line vertex.
    Gluon { vertex: usize, line: GLine, inflow: Lin },
    Higgs,
    Prop { mom: Lin, massive: bool, loop_index: Option<usize> },
}

#[derive(Clone, Debug)]
pub struct ThreeGluon {
    pub vertex: usize,
    /// (line, momentum incoming to the vertex)
    pub legs: Vec<(GLine, Lin)>,
}

#[derive(Clone, Debug)]
pub struct Host {
    pub route: Route,
    pub host_loop: usize,
    pub bubble_edges: Vec<usize>,
    pub bubble: String,
    pub lines: Vec<LoopLine>,
    pub dressed: usize,
    pub top: Vec<TopElem>,
    pub g3: Vec<ThreeGluon>,
    /// Internal gluon edges with no loop momentum (tree gluons).
    pub tree_gluons: Vec<usize>,
    pub ext: [[f64; 4]; 4],
}

fn lin_of(e: &Edge, li: usize, ext: &[[f64; 4]; 4]) -> Result<Lin, String> {
    if e.coeff[1 - li] != 0 {
        return Err(format!("edge {} depends on the bubble loop momentum", e.edge));
    }
    let c = std::array::from_fn(|m| (0..4).map(|i| e.coeff[2 + i] as f64 * ext[i][m]).sum());
    Ok(Lin { a: e.coeff[li] as f64, c })
}

impl Host {
    /// Identify the light-quark bubble, the dressed line and the host loop.
    pub fn analyse(route: &Route, ev: &Event) -> Result<Host, String> {
        let ext = ev.ext();
        let light: Vec<&(i64, Vec<usize>)> =
            route.closed_fermions.iter().filter(|(p, _)| (1..=5).contains(&p.abs())).collect();
        let (bubble_edges, bubble) = if light.len() == 1 && light[0].1.len() == 2 {
            (light[0].1.clone(), "light-quark loop".to_string())
        } else {
            return Err("host analysis needs one light-quark bubble (n_l^1 graph)".into());
        };
        let bverts: Vec<usize> = bubble_edges
            .iter()
            .flat_map(|&e| [route.edge(e).source, route.edge(e).target])
            .collect();
        let dressed_edges: Vec<&Edge> = route
            .edges
            .iter()
            .filter(|e| e.pdg == 21 && !bubble_edges.contains(&e.edge) && (bverts.contains(&e.source) || bverts.contains(&e.target)))
            .collect();
        if dressed_edges.len() != 2 {
            return Err("dressed line must consist of two gluon edges".into());
        }
        // host loop momentum: the loop momentum of the dressed edges
        let li = if dressed_edges[0].coeff[0] != 0 { 0 } else { 1 };
        let mut lines = vec![];
        let mut by_edge: BTreeMap<usize, usize> = BTreeMap::new();
        for e in &route.edges {
            if bubble_edges.contains(&e.edge) || dressed_edges.iter().any(|d| d.edge == e.edge) {
                continue;
            }
            if e.coeff[0] == 0 && e.coeff[1] == 0 {
                continue;
            }
            let l = lin_of(e, li, &ext)?;
            let kind = if e.pdg.abs() == 6 { LineKind::Top } else if e.pdg == 21 { LineKind::Gluon } else {
                return Err(format!("unsupported host line pdg {}", e.pdg));
            };
            by_edge.insert(e.edge, lines.len());
            lines.push(LoopLine { kind, edges: vec![e.edge], mom: l, m2: if e.massive { ev.mt * ev.mt } else { 0.0 } });
        }
        let dl = lin_of(dressed_edges[0], li, &ext)?;
        let dl2 = lin_of(dressed_edges[1], li, &ext)?;
        if !(dl == dl2 || dl == dl2.neg()) {
            return Err("dressed edges carry different momenta".into());
        }
        let dressed = lines.len();
        lines.push(LoopLine { kind: LineKind::Dressed, edges: dressed_edges.iter().map(|e| e.edge).collect(), mom: dl, m2: 0.0 });
        // outer ends of the dressed line
        let outer = |e: &Edge| if bverts.contains(&e.source) { e.target } else { e.source };
        let dressed_ends = [outer(dressed_edges[0]), outer(dressed_edges[1])];
        // incoming momentum of a gluon line at a vertex
        let incoming = |line: &GLine, v: usize| -> Result<Lin, String> {
            match line {
                GLine::Beam(i) => Ok(Lin::ext(ext[*i])),
                GLine::Internal(e) => {
                    let ed = route.edge(*e);
                    let l = if ed.coeff[0] == 0 && ed.coeff[1] == 0 {
                        Lin { a: 0.0, c: std::array::from_fn(|m| (0..4).map(|i| ed.coeff[2 + i] as f64 * ext[i][m]).sum()) }
                    } else {
                        lin_of(ed, li, &ext)?
                    };
                    Ok(if ed.target == v { l } else { l.neg() })
                }
                GLine::Dressed => {
                    let ed = if outer(dressed_edges[0]) == v { dressed_edges[0] } else { dressed_edges[1] };
                    let l = lin_of(ed, li, &ext)?;
                    Ok(if ed.target == v { l } else { l.neg() })
                }
            }
        };
        // gluon lines at each vertex
        let gluon_lines_at = |v: usize| -> Vec<GLine> {
            let mut out = vec![];
            for (i, &ve) in route.ext_vertices[..2].iter().enumerate() {
                if ve == v {
                    out.push(GLine::Beam(i));
                }
            }
            for e in &route.edges {
                if e.pdg != 21 || bubble_edges.contains(&e.edge) {
                    continue;
                }
                if dressed_edges.iter().any(|d| d.edge == e.edge) {
                    if dressed_ends.contains(&v) && (e.source == v || e.target == v) {
                        out.push(GLine::Dressed);
                    }
                    continue;
                }
                if e.source == v || e.target == v {
                    out.push(GLine::Internal(e.edge));
                }
            }
            out
        };
        // top line from the pt vertex to the ptbar vertex
        let tops: Vec<&Edge> = route.edges.iter().filter(|e| e.pdg.abs() == 6).collect();
        let (vt, vtb) = (route.ext_vertices[2], route.ext_vertices[3]);
        let mut path = vec![vt];
        let mut used: Vec<usize> = vec![];
        let mut top = vec![];
        loop {
            let v = *path.last().unwrap();
            // attachments at v
            if route.ext_vertices[4] == v {
                top.push(TopElem::Higgs);
            }
            for gl in gluon_lines_at(v) {
                let inflow = incoming(&gl, v)?;
                top.push(TopElem::Gluon { vertex: v, line: gl, inflow });
            }
            if v == vtb && path.len() > 1 || (v == vtb && tops.is_empty()) {
                break;
            }
            let nx: Vec<&&Edge> = tops.iter().filter(|e| !used.contains(&e.edge) && (e.source == v || e.target == v)).collect();
            if nx.len() != 1 {
                if v == vtb {
                    break;
                }
                return Err(format!("top line walk ambiguous at vertex {v}"));
            }
            let e = nx[0];
            used.push(e.edge);
            let w = if e.source == v { e.target } else { e.source };
            // fermion flow from w (ptbar side) to v (pt side)
            let flow_src = if e.pdg > 0 { e.source } else { e.target };
            if flow_src != w {
                return Err("top fermion flow orientation".into());
            }
            let m = if e.coeff[0] == 0 && e.coeff[1] == 0 {
                Lin { a: 0.0, c: std::array::from_fn(|mm| (0..4).map(|i| e.coeff[2 + i] as f64 * ext[i][mm]).sum()) }
            } else {
                lin_of(e, li, &ext)?
            };
            let mom = if e.source == w { m } else { m.neg() };
            top.push(TopElem::Prop { mom, massive: true, loop_index: by_edge.get(&e.edge).copied() });
            path.push(w);
            if w == vtb {
                // attachments at the last vertex
                if route.ext_vertices[4] == w {
                    top.push(TopElem::Higgs);
                }
                for gl in gluon_lines_at(w) {
                    let inflow = incoming(&gl, w)?;
                    top.push(TopElem::Gluon { vertex: w, line: gl, inflow });
                }
                break;
            }
        }
        let top_vertices: Vec<usize> = path.clone();
        // three-gluon vertices: all vertices with three gluon lines not on the top line
        let mut verts: Vec<usize> = route.edges.iter().flat_map(|e| [e.source, e.target]).collect();
        verts.extend(route.ext_vertices.iter());
        verts.sort();
        verts.dedup();
        let mut g3 = vec![];
        for v in verts {
            if top_vertices.contains(&v) || bverts.contains(&v) {
                continue;
            }
            let gls = gluon_lines_at(v);
            if gls.len() == 3 {
                let legs = gls.iter().map(|g| Ok((g.clone(), incoming(g, v)?))).collect::<Result<Vec<_>, String>>()?;
                g3.push(ThreeGluon { vertex: v, legs });
            } else if !gls.is_empty() {
                return Err(format!("vertex {v} with {} gluon lines is not supported", gls.len()));
            }
        }
        let tree_gluons = route
            .edges
            .iter()
            .filter(|e| e.pdg == 21 && e.coeff[0] == 0 && e.coeff[1] == 0)
            .map(|e| e.edge)
            .collect();
        Ok(Host { route: route.clone(), host_loop: li, bubble_edges, bubble, lines, dressed, top, g3, tree_gluons, ext })
    }

    pub fn props(&self, dressed_nu: (i32, f64)) -> Vec<Prop> {
        self.lines
            .iter()
            .enumerate()
            .map(|(i, l)| {
                // D = −(a k + c)² + m² = −(k + a c)² + m²
                let q = l.mom.c.map(|x| x * l.mom.a);
                Prop {
                    q,
                    m2: l.m2,
                    nu: if i == self.dressed { dressed_nu } else { (1, 0.0) },
                    label: format!("{:?}{:?}", l.kind, l.edges),
                }
            })
            .collect()
    }
}

// ---------------------------------------------------------------- colour

fn tgen(a: usize) -> [[C; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| {
        let z = colour_generator(a, i, j);
        C::new(z.re, z.im)
    }))
}

fn m3mul(a: &[[C; 3]; 3], b: &[[C; 3]; 3]) -> [[C; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

/// f^{abc} = −2i Tr([T^a, T^b] T^c).
pub fn fabc() -> Vec<f64> {
    let t: Vec<[[C; 3]; 3]> = (0..8).map(tgen).collect();
    let mut f = vec![0.0; 512];
    for a in 0..8 {
        for b in 0..8 {
            let ab = m3mul(&t[a], &t[b]);
            let ba = m3mul(&t[b], &t[a]);
            for c in 0..8 {
                let mut tr = C::new(0.0, 0.0);
                for i in 0..3 {
                    for k in 0..3 {
                        tr += (ab[i][k] - ba[i][k]) * t[c][k][i];
                    }
                }
                f[(a * 8 + b) * 8 + c] = (C::new(0.0, -2.0) * tr).re;
            }
        }
    }
    f
}

/// Colour weights g_AB, g_BA = Σ conj(c_k) C_G of the host graph (T_F of the
/// light bubble included).
pub fn colour_weights(h: &Host) -> [C; 2] {
    let t: Vec<[[C; 3]; 3]> = (0..8).map(tgen).collect();
    let f = fabc();
    // gluon lines carrying a colour label
    let mut lines: Vec<GLine> = vec![GLine::Beam(0), GLine::Beam(1), GLine::Dressed];
    for e in h.top.iter().filter_map(|x| if let TopElem::Gluon { line: GLine::Internal(e), .. } = x { Some(*e) } else { None }) {
        if !lines.contains(&GLine::Internal(e)) {
            lines.push(GLine::Internal(e));
        }
    }
    for g in &h.g3 {
        for (l, _) in &g.legs {
            if !lines.contains(l) {
                lines.push(l.clone());
            }
        }
    }
    let nint = lines.len() - 2;
    let mut out = [C::new(0.0, 0.0); 2];
    let mut lab = vec![0usize; lines.len()];
    let idx = |l: &GLine, lines: &[GLine]| lines.iter().position(|x| x == l).unwrap();
    for a1 in 0..8 {
        for a2 in 0..8 {
            lab[0] = a1;
            lab[1] = a2;
            let cab = m3mul(&t[a1], &t[a2]);
            let cba = m3mul(&t[a2], &t[a1]);
            let mut cg = [[C::new(0.0, 0.0); 3]; 3];
            for rest in 0..8usize.pow(nint as u32) {
                let mut r = rest;
                for k in 0..nint {
                    lab[2 + k] = r % 8;
                    r /= 8;
                }
                let mut w = C::new(1.0, 0.0);
                for g in &h.g3 {
                    let ls: Vec<usize> = g.legs.iter().map(|(l, _)| lab[idx(l, &lines)]).collect();
                    w *= f[(ls[0] * 8 + ls[1]) * 8 + ls[2]];
                    if w == C::new(0.0, 0.0) {
                        break;
                    }
                }
                if w == C::new(0.0, 0.0) {
                    continue;
                }
                let mut m = [[C::new(0.0, 0.0); 3]; 3];
                for i in 0..3 {
                    m[i][i] = C::new(1.0, 0.0);
                }
                for x in &h.top {
                    if let TopElem::Gluon { line, .. } = x {
                        m = m3mul(&m, &t[lab[idx(line, &lines)]]);
                    }
                }
                for i in 0..3 {
                    for j in 0..3 {
                        cg[i][j] += w * m[i][j];
                    }
                }
            }
            for i in 0..3 {
                for j in 0..3 {
                    out[0] += cab[i][j].conj() * cg[i][j] * T_F;
                    out[1] += cba[i][j].conj() * cg[i][j] * T_F;
                }
            }
        }
    }
    out
}

// ---------------------------------------------------------------- externals and Born

pub struct Externals {
    /// ε(p1), ε(p2), helicities (−, +), contravariant.
    pub eps1: [V4; 2],
    pub eps2: [V4; 2],
    /// ū(pt) rows, v(pt̄) columns.
    pub ubar: [V4; 2],
    pub v: [V4; 2],
}

impl Externals {
    pub fn new(ev: &Event) -> Result<Self, String> {
        let pt = PhaseSpacePoint::new(ev.p, ev.mt, ev.mh).map_err(|e| e.to_string())?;
        let st = ExternalStates::from_point(Channel::Gg, &pt)?;
        let cv = |x: &[crate::amplitude::C64; 4]| -> V4 { std::array::from_fn(|i| C::new(x[i].re, x[i].im)) };
        Ok(Externals {
            eps1: [cv(&st.beam1[0]), cv(&st.beam1[1])],
            eps2: [cv(&st.beam2[0]), cv(&st.beam2[1])],
            ubar: [cv(&st.top_bar[0]), cv(&st.top_bar[1])],
            v: [cv(&st.antitop[0]), cv(&st.antitop[1])],
        })
    }
}

fn prop_mat(p: &[f64; 4], m: f64) -> Mat {
    // i(p̸ + m)/(p² − m²)
    let num = madd(&slash(&rv(p)), &mscale(&ident(), C::new(m, 0.0)));
    mscale(&num, I / (mdot(p, p) - m * m))
}

/// Open Born matrices Γ_{B,k}(ε1, ε2), k = AB, BA (Feynman rules above).
/// `s_sign` multiplies the three-gluon vertex (negative control: −1).
pub fn born_matrices(ev: &Event, e1: &V4, e2: &V4, s_sign: f64) -> [Mat; 2] {
    let [p1, p2, pt, _, ph] = ev.p;
    let m = ev.mt;
    let mut out = [zero(), zero()];
    let ins: [[f64; 4]; 3] = [p1, p2, ph.map(|x| -x)];
    let vtx = |i: usize| -> Mat {
        match i {
            0 => mscale(&slash(e1), I),
            1 => mscale(&slash(e2), I),
            _ => mscale(&ident(), -I),
        }
    };
    for perm in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
        let q1: [f64; 4] = std::array::from_fn(|k| pt[k] - ins[perm[0]][k]);
        let q2: [f64; 4] = std::array::from_fn(|k| q1[k] - ins[perm[1]][k]);
        let g = mmul(&mmul(&mmul(&vtx(perm[0]), &prop_mat(&q1, m)), &mmul(&vtx(perm[1]), &prop_mat(&q2, m))), &vtx(perm[2]));
        let pos1 = perm.iter().position(|&x| x == 0).unwrap();
        let pos2 = perm.iter().position(|&x| x == 1).unwrap();
        let k = if pos1 < pos2 { 0 } else { 1 };
        out[k] = madd(&out[k], &g);
    }
    // s channel: J^ρ = (ε1·ε2)(p1 − p2)^ρ + 2 ε2^ρ (ε1·p2) − 2 ε1^ρ (ε2·p1)
    let e12 = engine::dot(e1, e2);
    let e1p2 = engine::dot(e1, &rv(&p2));
    let e2p1 = engine::dot(e2, &rv(&p1));
    let j: V4 = std::array::from_fn(|r| e12 * (p1[r] - p2[r]) + 2.0 * e2[r] * e1p2 - 2.0 * e1[r] * e2p1);
    let s = 2.0 * mdot(&p1, &p2);
    // gluon propagator −i/s, top vertex iγ: (−i)(i) = 1 → J̸/s
    let cur = mscale(&slash(&j), C::new(s_sign / s, 0.0));
    let pp: [f64; 4] = std::array::from_fn(|k| p1[k] + p2[k]);
    let qa: [f64; 4] = std::array::from_fn(|k| pt[k] - pp[k]);
    let qb: [f64; 4] = std::array::from_fn(|k| pt[k] + ph[k]);
    let h = mscale(&ident(), -I);
    let sc = madd(&mmul(&mmul(&cur, &prop_mat(&qa, m)), &h), &mmul(&mmul(&h, &prop_mat(&qb, m)), &cur));
    // colour f^{a1 a2 c} T^c = −i (c_AB − c_BA)
    out[0] = madd(&out[0], &mscale(&sc, -I));
    out[1] = madd(&out[1], &mscale(&sc, I));
    out
}

pub fn sandwich(u: &V4, m: &Mat, v: &V4) -> C {
    let mut s = C::new(0.0, 0.0);
    for i in 0..4 {
        for j in 0..4 {
            s += u[i] * m[i][j] * v[j];
        }
    }
    s
}

/// R(h1, h2) = Σ_k g_k Σ_{h3,h4} conj(B_k) v ⊗ ū.
pub fn r_matrices(ev: &Event, ex: &Externals, g: [C; 2]) -> [[Mat; 2]; 2] {
    let mut out = [[zero(); 2]; 2];
    for h1 in 0..2 {
        for h2 in 0..2 {
            let bm = born_matrices(ev, &ex.eps1[h1], &ex.eps2[h2], 1.0);
            let mut r = zero();
            for h3 in 0..2 {
                for h4 in 0..2 {
                    for k in 0..2 {
                        let b = sandwich(&ex.ubar[h3], &bm[k], &ex.v[h4]);
                        let w = g[k] * b.conj();
                        for i in 0..4 {
                            for j in 0..4 {
                                r[i][j] += w * ex.v[h4][i] * ex.ubar[h3][j];
                            }
                        }
                    }
                }
            }
            out[h1][h2] = r;
        }
    }
    out
}

// ---------------------------------------------------------------- terms

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Part {
    /// g^{μν} part, dressed power 1 + ε.
    Metric,
    /// k^μ k^ν part, dressed power 2 + ε, unreduced.
    LongDirect,
    /// Integer-power control: dressed line an ordinary gluon (power 1).
    Int,
}

/// One integral: propagators and numerator terms.
#[derive(Clone)]
pub struct Piece {
    pub note: String,
    pub props: Vec<Prop>,
    pub terms: Vec<Term>,
}

fn label(line: &GLine, vertex: usize, long: bool, h: &Host) -> String {
    match line {
        GLine::Beam(i) => format!("e{i}"),
        GLine::Internal(e) => format!("g{e}"),
        GLine::Dressed => {
            if long {
                let first_end = h.top.iter().find_map(|x| match x {
                    TopElem::Gluon { vertex, line: GLine::Dressed, .. } => Some(*vertex),
                    _ => None,
                });
                let a = first_end.unwrap_or_else(|| h.g3.iter().find(|g| g.legs.iter().any(|(l, _)| *l == GLine::Dressed)).unwrap().vertex);
                if vertex == a { "dA".into() } else { "dB".into() }
            } else {
                "d".into()
            }
        }
    }
}

/// Top-line elements, possibly modified by the Ward reduction.
#[derive(Clone, Debug)]
enum El {
    Vtx { lab: String },
    /// k̸-type insertion already resolved into a constant slash or a Mom slash
    VtxSlash { mom: Lin, coef: C },
    Higgs,
    Prop { mom: Lin, massive: bool, loop_index: Option<usize> },
}

fn top_terms(els: &[El], mt: f64, rmat: &Mat) -> Vec<Term> {
    let mut terms = vec![Term::default()];
    let mut fresh = 0;
    for el in els {
        match el {
            El::Vtx { lab } => {
                for t in terms.iter_mut() {
                    t.coef *= I;
                    t.gamma(lab);
                }
            }
            El::VtxSlash { mom, coef } => {
                fresh += 1;
                let l = format!("w{fresh}");
                for t in terms.iter_mut() {
                    t.coef *= I * coef;
                    t.slash_mom(&l, mom.a, mom.c);
                }
            }
            El::Higgs => {
                for t in terms.iter_mut() {
                    t.coef *= -I;
                }
            }
            El::Prop { mom, massive, loop_index } => {
                let m = if *massive { mt } else { 0.0 };
                if loop_index.is_some() {
                    fresh += 1;
                    let l = format!("p{fresh}");
                    let mm = mom.clone();
                    let a1 = move |t: &mut Term| {
                        t.coef *= -I;
                        t.slash_mom(&l, mm.a, mm.c);
                    };
                    let a2 = move |t: &mut Term| {
                        t.coef *= -I;
                        t.mat(mscale(&ident(), C::new(m, 0.0)));
                    };
                    terms = if m != 0.0 { branch(terms, &[&a1, &a2]) } else { branch(terms, &[&a1]) };
                } else {
                    let pm = prop_mat(&mom.c, m);
                    for t in terms.iter_mut() {
                        t.mat(pm);
                    }
                }
            }
        }
    }
    for t in terms.iter_mut() {
        t.mat(*rmat);
    }
    terms
}

fn base_elements(h: &Host, long: bool) -> Vec<El> {
    h.top
        .iter()
        .map(|x| match x {
            TopElem::Gluon { vertex, line, .. } => El::Vtx { lab: label(line, *vertex, long, h) },
            TopElem::Higgs => El::Higgs,
            TopElem::Prop { mom, massive, loop_index } => El::Prop { mom: *mom, massive: *massive, loop_index: *loop_index },
        })
        .collect()
}

/// Ports and factors of the gluon lines and three-gluon vertices.
fn gluon_side(
    terms: Vec<Term>,
    h: &Host,
    part: Part,
    eps1: &V4,
    eps2: &V4,
    g3_sign: f64,
) -> Vec<Term> {
    let long = part == Part::LongDirect;
    let mut terms = terms;
    let dmom = h.lines[h.dressed].mom;
    for t in terms.iter_mut() {
        t.fixed("e0", *eps1);
        t.fixed("e1", *eps2);
        // dressed line i (b' outside); undressed loop gluons i; tree gluons −i/p²
        t.coef *= I;
        for l in &h.lines {
            if l.kind == LineKind::Gluon {
                t.coef *= I;
            }
        }
        for &e in &h.tree_gluons {
            let ed = h.route.edge(e);
            let p: [f64; 4] = std::array::from_fn(|m| (0..4).map(|i| ed.coeff[2 + i] as f64 * h.ext[i][m]).sum());
            t.coef *= -I / mdot(&p, &p);
        }
        if long {
            t.mom("dA", dmom.a, dmom.c);
            t.mom("dB", dmom.a, dmom.c);
        }
    }
    for g in &h.g3 {
        let labs: Vec<String> = g.legs.iter().map(|(l, _)| label(l, g.vertex, long, h)).collect();
        let k: Vec<Lin> = g.legs.iter().map(|(_, m)| *m).collect();
        let (l0, l1, l2) = (labs[0].clone(), labs[1].clone(), labs[2].clone());
        let (k0, k1, k2) = (k[0], k[1], k[2]);
        let s = g3_sign;
        let t1 = |t: &mut Term| {
            t.coef *= s;
            t.metric(&l0, &l1);
            let m = k0.sub(k1);
            t.mom(&l2, m.a, m.c);
        };
        let t2 = |t: &mut Term| {
            t.coef *= s;
            t.metric(&l1, &l2);
            let m = k1.sub(k2);
            t.mom(&l0, m.a, m.c);
        };
        let t3 = |t: &mut Term| {
            t.coef *= s;
            t.metric(&l2, &l0);
            let m = k2.sub(k0);
            t.mom(&l1, m.a, m.c);
        };
        terms = branch(terms, &[&t1, &t2, &t3]);
    }
    terms
}

/// Unreduced host numerator for one gluon-helicity pair.
pub fn host_terms(h: &Host, part: Part, mt: f64, eps1: &V4, eps2: &V4, rmat: &Mat, g3_sign: f64) -> Vec<Term> {
    let els = base_elements(h, part == Part::LongDirect);
    let terms = top_terms(&els, mt, rmat);
    gluon_side(terms, h, part, eps1, eps2, g3_sign)
}

/// All helicity pairs summed: one piece.
pub fn host_piece(h: &Host, ev: &Event, part: Part, rm: &[[Mat; 2]; 2], ex: &Externals, g3_sign: f64) -> Piece {
    let nu = match part {
        Part::Metric => (1, 1.0),
        Part::LongDirect => (2, 1.0),
        Part::Int => (1, 0.0),
    };
    let mut terms = vec![];
    for h1 in 0..2 {
        for h2 in 0..2 {
            terms.extend(host_terms(h, part, ev.mt, &ex.eps1[h1], &ex.eps2[h2], &rm[h1][h2], g3_sign));
        }
    }
    Piece { note: format!("{part:?}"), props: h.props(nu), terms }
}

// ---------------------------------------------------------------- Ward reduction

/// Apply the abelian Ward identity at element `j` (a VtxSlash with momentum
/// −k_in, i.e. coefficient −1 times the inflow): S(a) k̸_in S(b) = i[S(b) − S(a)],
/// ū(pt) k̸_in S(b) = −i ū S(b), S(a) k̸_in v(pt̄) = i S(a) v. Returns
/// (coefficient, elements) pieces.
fn lin_close(a: Lin, b: Lin) -> bool {
    let sc = 1.0 + a.c.iter().chain(b.c.iter()).fold(0.0f64, |m, x| m.max(x.abs()));
    (a.a - b.a).abs() < 1e-12 && a.c.iter().zip(&b.c).all(|(x, y)| (x - y).abs() < 1e-9 * sc)
}

/// Apply the abelian Ward identity at element `j` (a VtxSlash coef·k̸_in, k_in
/// the gluon momentum flowing into the top line): S(a) k̸_in S(b) =
/// i[S(b) − S(a)] if a − b = k_in, ū(pt) k̸_in S(b) = −i ū S(b) if b + k_in = pt,
/// S(a) k̸_in v(pt̄) = i S(a)… v if a − k_in = −pt̄ (momenta along the fermion
/// flow). Returns None when the neighbours do not satisfy these relations
/// (after an earlier pinch); the insertion is then kept as it is.
fn ward_at(els: &[El], j: usize, pt: [f64; 4], ptb: [f64; 4]) -> Option<Vec<(C, Vec<El>)>> {
    let El::VtxSlash { coef, mom: kin } = &els[j] else { panic!("ward_at needs a slash insertion") };
    let c = I * coef;
    let pmom = |i: usize| -> Option<Lin> { if let El::Prop { mom, .. } = &els[i] { Some(*mom) } else { None } };
    let left = if j > 0 { pmom(j - 1) } else { None };
    let right = if j + 1 < els.len() { pmom(j + 1) } else { None };
    let without = |drop: &[usize]| -> Vec<El> {
        els.iter().enumerate().filter(|(i, _)| !drop.contains(i)).map(|(_, e)| e.clone()).collect()
    };
    match (left, right) {
        (Some(a), Some(b)) if lin_close(a.sub(b), *kin) => Some(vec![(c * I, without(&[j - 1, j])), (c * -I, without(&[j, j + 1]))]),
        (None, Some(b)) if j == 0 && lin_close(b.add(*kin), Lin::ext(pt)) => Some(vec![(c * -I, without(&[j, j + 1]))]),
        (Some(a), None) if j + 1 == els.len() && lin_close(a.sub(*kin), Lin::ext(ptb).neg()) => Some(vec![(c * I, without(&[j - 1, j]))]),
        _ => None,
    }
}

/// Non-abelian Ward-reduced longitudinal part (dressed line between a
/// top-line vertex V_t and a three-gluon vertex V_g whose other legs are an
/// undressed loop gluon u ending on the top line at V_u and an external beam
/// gluon e): k_d^μ V_{μνρ}(k_d, k_u, p_e) ε^ρ = D_u ε_ν + k_{uν}(k_u·ε).
/// The first term cancels the undressed propagator; the second is the
/// ghost-like remainder (k_u·ε)/D_u with k̸_u on the top line. Both top-line
/// insertions are then reduced by the abelian identity.
/// `drop_remainder` is a negative control.
pub fn long_reduced_pieces(h: &Host, ev: &Event, rm: &[[Mat; 2]; 2], ex: &Externals, drop_remainder: bool) -> Result<Vec<Piece>, String> {
    if h.g3.len() != 1 {
        return Err("reduction implemented for one three-gluon vertex".into());
    }
    let g = &h.g3[0];
    let jd = g.legs.iter().position(|(l, _)| *l == GLine::Dressed).ok_or("dressed leg not at the three-gluon vertex")?;
    // order (d, u, e) by a cyclic rotation or a transposition (V f invariant)
    let others: Vec<usize> = (0..3).filter(|&i| i != jd).collect();
    let (ju, je) = if matches!(g.legs[others[0]].0, GLine::Internal(_)) { (others[0], others[1]) } else { (others[1], others[0]) };
    let GLine::Internal(ue) = g.legs[ju].0 else { return Err("undressed leg is not an internal gluon".into()) };
    let GLine::Beam(be) = g.legs[je].0 else { return Err("third leg is not a beam gluon".into()) };
    // colour weights use f in the stored leg order; V(stored) = sign × V(d, u, e)
    let perm_sign = if [[0, 1, 2], [1, 2, 0], [2, 0, 1]].contains(&[jd, ju, je]) { 1.0 } else { -1.0 };
    let k_d = g.legs[jd].1;
    let k_u = g.legs[ju].1;
    let ui = h.lines.iter().position(|l| l.edges == vec![ue]).ok_or("undressed line")?;
    let base = base_elements(h, false);
    // positions of V_t (dressed on the top line) and V_u
    let pos_t = h.top.iter().position(|x| matches!(x, TopElem::Gluon { line: GLine::Dressed, .. })).ok_or("dressed end on the top line")?;
    let pos_u = h.top.iter().position(|x| matches!(x, TopElem::Gluon { line: GLine::Internal(e), .. } if *e == ue)).ok_or("undressed end on the top line")?;
    let inflow_t = match &h.top[pos_t] { TopElem::Gluon { inflow, .. } => *inflow, _ => unreachable!() };
    let inflow_u = match &h.top[pos_u] { TopElem::Gluon { inflow, .. } => *inflow, _ => unreachable!() };
    // k_d enters V_g, so the top line receives −k_d: k̸_d = −k̸_in (check)
    if inflow_t.add(k_d).a.abs() > 0.0 || inflow_t.add(k_d).c.iter().any(|x| x.abs() > 1e-9) {
        return Err("dressed momentum orientation".into());
    }
    if inflow_u.add(k_u).a.abs() > 0.0 || inflow_u.add(k_u).c.iter().any(|x| x.abs() > 1e-9) {
        return Err("undressed momentum orientation".into());
    }
    let mut pieces = vec![];
    // common factors: dressed i, three-gluon 1, undressed propagator i (kept or
    // cancelled: D_u × i/D_u = i), tree gluons
    let mut extra = I * I * perm_sign;
    for &e in &h.tree_gluons {
        let ed = h.route.edge(e);
        let p: [f64; 4] = std::array::from_fn(|m| (0..4).map(|i| ed.coeff[2 + i] as f64 * h.ext[i][m]).sum());
        extra *= -I / mdot(&p, &p);
    }
    let all_props = h.props((2, 1.0));
    for h1 in 0..2 {
        for h2 in 0..2 {
            let eps = [ex.eps1[h1], ex.eps2[h2]];
            let eb = eps[be];
            let rmat = &rm[h1][h2];
            // (1) D_u ε_ν: undressed line removed, ε̸ at V_u, k̸_d at V_t
            // (2) k_{uν}(k_u·ε)/D_u: k̸_u at V_u, k̸_d at V_t
            for which in 0..2 {
                if which == 1 && drop_remainder {
                    continue;
                }
                let mut els = base.clone();
                els[pos_t] = El::VtxSlash { mom: inflow_t, coef: C::new(-1.0, 0.0) };
                if which == 0 {
                    els[pos_u] = El::Vtx { lab: "eps".into() };
                } else {
                    els[pos_u] = El::VtxSlash { mom: inflow_u, coef: C::new(-1.0, 0.0) };
                }
                // reduce V_t, then (which = 1) V_u
                let mut stage: Vec<(C, Vec<El>)> = vec![];
                let (pt, ptb) = (ev.p[2], ev.p[3]);
                let first = ward_at(&els, pos_t, pt, ptb).ok_or("Ward identity at the dressed top-line vertex does not apply")?;
                for (c1, e1) in first {
                    if which == 1 {
                        let ju2 = e1.iter().position(|x| matches!(x, El::VtxSlash { .. })).unwrap();
                        match ward_at(&e1, ju2, pt, ptb) {
                            Some(v) => {
                                for (c2, e2) in v {
                                    stage.push((c1 * c2, e2));
                                }
                            }
                            None => stage.push((c1, e1)),
                        }
                    } else {
                        stage.push((c1, e1));
                    }
                }
                for (cf, e2) in stage {
                    // propagators still present
                    let kept: Vec<usize> = e2.iter().filter_map(|x: &El| match x { El::Prop { loop_index, .. } => loop_index.clone(), _ => None }).collect();
                    let mut keep: Vec<usize> = kept.clone();
                    keep.push(h.dressed);
                    if which == 1 {
                        keep.push(ui);
                    }
                    for (i, l) in h.lines.iter().enumerate() {
                        if l.kind == LineKind::Gluon && i != ui {
                            keep.push(i);
                        }
                    }
                    keep.sort();
                    keep.dedup();
                    // re-index loop propagators to the kept list
                    let remap: BTreeMap<usize, usize> = keep.iter().enumerate().map(|(n, &o)| (o, n)).collect();
                    let e3: Vec<El> = e2
                        .iter()
                        .map(|x| match x {
                            El::Prop { mom, massive, loop_index: Some(i) } => El::Prop { mom: mom.clone(), massive: massive.clone(), loop_index: Some(remap[&i.clone()]) },
                            o => o.clone(),
                        })
                        .collect();
                    let mut terms = top_terms(&e3, ev.mt, rmat);
                    for t in terms.iter_mut() {
                        t.coef *= cf * extra;
                        if which == 0 {
                            t.fixed("eps", eb);
                        } else {
                            // (k_u·ε)
                            t.mom("ku", k_u.a, k_u.c);
                            t.fixed("ku", eb);
                        }
                    }
                    // the other beam polarisation is on the top line (label e_other)
                    let other = 1 - be;
                    for t in terms.iter_mut() {
                        t.fixed(&format!("e{other}"), eps[other]);
                    }
                    let props: Vec<Prop> = keep.iter().map(|&i| all_props[i].clone()).collect();
                    pieces.push(Piece { note: format!("ward{which}"), props, terms });
                }
            }
        }
    }
    // merge pieces with the same propagator set
    let mut merged: Vec<Piece> = vec![];
    for p in pieces {
        let key: Vec<String> = p.props.iter().map(|x| x.label.clone()).collect();
        if let Some(m) = merged.iter_mut().find(|m| m.props.iter().map(|x| x.label.clone()).collect::<Vec<_>>() == key) {
            m.terms.extend(p.terms);
        } else {
            merged.push(p);
        }
    }
    Ok(merged)
}

// ---------------------------------------------------------------- bubble factors

/// b'(ε) = c(D) G(ε)/(16π²).
pub fn bubble_factor(e: C) -> C {
    let d = 4.0 - 2.0 * e;
    let cd = -2.0 * (d - 2.0) / (d - 1.0);
    cd * gamma(e) * gamma(1.0 - e) * gamma(1.0 - e) / gamma(2.0 - 2.0 * e) / (16.0 * std::f64::consts::PI.powi(2))
}

/// (cg_X/c, cL_X/c) × C_A/T_F for X = gluon loop, ghost loop (bubble.py).
pub fn relation(x: &str, e: C) -> (C, C) {
    let d = 4.0 - 2.0 * e;
    let c = -2.0 * (d - 2.0) / (d - 1.0);
    let (cg, cl) = match x {
        "gluon loop" => ((6.0 * d - 5.0) / (4.0 * (d - 1.0)), (7.0 * d - 6.0) / (4.0 * (d - 1.0))),
        "ghost loop" => (1.0 / (4.0 * (d - 1.0)), -(d - 2.0) / (4.0 * (d - 1.0))),
        _ => (c, c),
    };
    (cg / c * (C_A / T_F), cl / c * (C_A / T_F))
}

pub fn series_of(f: impl Fn(C) -> C, lo: i32, hi: i32) -> Series {
    Series::from_fn(f, lo, hi, 64, 0.5)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::amplitude::GgBorn;

    fn archived() -> Event {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/benchmarks/qqbar-bridge-partners/fixtures/archived-point.json");
        Event::from_json("archived", &std::fs::read_to_string(path).unwrap()).unwrap()
    }

    #[test]
    fn born_is_minus_i_times_ggborn_and_gauge_invariant() {
        let ev = archived();
        let ex = Externals::new(&ev).unwrap();
        let gb = GgBorn::at(ev.p, ev.mt, ev.mh).unwrap();
        let mut scale = 0.0f64;
        for (idx, h) in gb.helicities.iter().enumerate() {
            let (a, b, c, d) = (idx >> 3, (idx >> 2) & 1, (idx >> 1) & 1, idx & 1);
            let bm = born_matrices(&ev, &ex.eps1[a], &ex.eps2[b], 1.0);
            for k in 0..2 {
                let mine = sandwich(&ex.ubar[c], &bm[k], &ex.v[d]);
                let theirs = C::new(h.amplitudes[k].re, h.amplitudes[k].im);
                scale = scale.max(mine.norm());
                assert!((mine + I * theirs).norm() < 1e-12 * (1.0 + mine.norm()), "helicity {idx} k {k}");
            }
        }
        // Ward identity ε1 → p1 with the three-gluon vertex, broken by its sign
        let p1 = engine::rv(&ev.p[0]);
        for (sgn, ok) in [(1.0, true), (-1.0, false)] {
            let mut m = 0.0f64;
            for h in 0..2 {
                let bm = born_matrices(&ev, &p1, &ex.eps2[h], sgn);
                for k in 0..2 {
                    for c in 0..2 {
                        for d in 0..2 {
                            m = m.max(sandwich(&ex.ubar[c], &bm[k], &ex.v[d]).norm());
                        }
                    }
                }
            }
            assert_eq!(m < 1e-12 * scale, ok, "Ward with three-gluon sign {sgn}: {m}");
        }
    }

    #[test]
    fn structure_constants() {
        let f = fabc();
        // f^{123} = 1, f^{458} = √3/2 (0-based 0,1,2 and 3,4,7), antisymmetry
        assert!((f[(0 * 8 + 1) * 8 + 2] - 1.0).abs() < 1e-14);
        assert!((f[(3 * 8 + 4) * 8 + 7] - 3f64.sqrt() / 2.0).abs() < 1e-14);
        assert!((f[(1 * 8 + 0) * 8 + 2] + 1.0).abs() < 1e-14);
    }
}
