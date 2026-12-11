//! HV numerator engine: one Dirac trace with D-dimensional index wiring.
//!
//! A `Term` is a product of a Dirac string (constant 4×4 matrices and γ's with
//! a Lorentz port) and Lorentz ports wired by labels:
//!   Gamma      γ^μ in the string (D-dimensional index),
//!   Fixed(v)   a four-dimensional vector v_μ (polarisation, momenta),
//!   Mom(a, c)  the loop-dependent vector (a k + c)_μ,
//!   Metric     one end of g^{μν} (the partner port is the other end).
//! Every label occurs exactly twice; equal labels are contracted. This covers
//! the quark-gluon vertex, the three-gluon vertex g^{μν}(k−p)^ρ + ..., gluon
//! propagators, polarisation vectors, and scalar factors such as (k_a − k_b)·ε.
//!
//! After the Feynman shift k = l − Σ_t w_t q_t every Mom port is expanded into
//! l (D-dimensional), q_t (coefficient −a, monomial w_t) and c. The loop ports
//! are summed over all pairings (l^{μ1}…l^{μ2r} → Σ_pairings g…g; the
//! (−1/2)^r Γ weights belong to the integrator). Wired chains reduce to
//! γ–γ index pairs (D-dimensional), γ–v slashes, v·u dots and closed metric
//! cycles (D). The trace over γ–γ pairs is exact in D: every pair is split
//! into a hat part (four values summed) and a tilde part; tilde γ's are moved
//! to the right end (a 4×4 object to the right of an odd number of them is
//! conjugated with γ5, a hat γ changes sign), and
//!   Tr[X̃] = Tr₄[X̂] Σ_pairings sign Π g̃,   closed tilde cycles = (D − 4).
//! Output: {r: {w-monomial: polynomial in D}}, as `secdec::Table`.

use super::cx::C;
use super::secdec::Table;
use std::collections::{BTreeMap, HashMap};

pub type Mat = [[C; 4]; 4];
pub type V4 = [C; 4];

pub fn zero() -> Mat {
    [[C::new(0.0, 0.0); 4]; 4]
}
pub fn ident() -> Mat {
    let mut m = zero();
    for (i, row) in m.iter_mut().enumerate() {
        row[i] = C::new(1.0, 0.0);
    }
    m
}
pub fn mmul(a: &Mat, b: &Mat) -> Mat {
    let mut m = zero();
    for i in 0..4 {
        for k in 0..4 {
            let aik = a[i][k];
            if aik == C::new(0.0, 0.0) {
                continue;
            }
            for j in 0..4 {
                m[i][j] += aik * b[k][j];
            }
        }
    }
    m
}
pub fn madd(a: &Mat, b: &Mat) -> Mat {
    let mut m = *a;
    for i in 0..4 {
        for j in 0..4 {
            m[i][j] += b[i][j];
        }
    }
    m
}
pub fn mscale(a: &Mat, s: C) -> Mat {
    let mut m = *a;
    for row in m.iter_mut() {
        for x in row.iter_mut() {
            *x *= s;
        }
    }
    m
}
pub fn trace(a: &Mat) -> C {
    a[0][0] + a[1][1] + a[2][2] + a[3][3]
}

/// Contravariant chiral-basis γ^μ, identical to `amplitude::born::gamma`
/// (the basis of the HEPKit spinors).
pub fn gammas() -> [Mat; 4] {
    let i = C::new(0.0, 1.0);
    let o = C::new(1.0, 0.0);
    let z = C::new(0.0, 0.0);
    // γ^μ x as listed in born.rs: row r of the result = Σ_c M[r][c] x[c]
    [
        [[z, z, o, z], [z, z, z, o], [o, z, z, z], [z, o, z, z]],
        [[z, z, z, o], [z, z, o, z], [z, -o, z, z], [-o, z, z, z]],
        [[z, z, z, -i], [z, z, i, z], [z, i, z, z], [-i, z, z, z]],
        [[z, z, o, z], [z, z, z, -o], [-o, z, z, z], [z, o, z, z]],
    ]
}

pub fn gamma5() -> Mat {
    let g = gammas();
    mscale(&mmul(&mmul(&g[0], &g[1]), &mmul(&g[2], &g[3])), C::new(0.0, 1.0))
}

pub const METRIC: [f64; 4] = [1.0, -1.0, -1.0, -1.0];

/// v̸ = γ^μ v_μ for contravariant v.
pub fn slash(v: &V4) -> Mat {
    let g = gammas();
    let mut m = zero();
    for mu in 0..4 {
        m = madd(&m, &mscale(&g[mu], v[mu] * METRIC[mu]));
    }
    m
}

pub fn dot(a: &V4, b: &V4) -> C {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

pub fn rv(v: &[f64; 4]) -> V4 {
    v.map(|x| C::new(x, 0.0))
}

#[derive(Clone, Debug)]
pub enum Port {
    Gamma,
    Fixed(V4),
    /// (a k + c)_μ.
    Mom { a: f64, c: [f64; 4] },
    /// End of a metric tensor; the value is the partner port.
    Metric(usize),
}

#[derive(Clone, Debug)]
pub enum SAtom {
    M(Mat),
    G(usize),
}

#[derive(Clone, Debug)]
pub struct Term {
    pub coef: C,
    pub string: Vec<SAtom>,
    pub ports: Vec<(String, Port)>,
}

impl Default for Term {
    fn default() -> Self {
        Term { coef: C::new(1.0, 0.0), string: vec![], ports: vec![] }
    }
}

impl Term {
    pub fn mat(&mut self, m: Mat) {
        self.string.push(SAtom::M(m));
    }
    pub fn gamma(&mut self, label: &str) {
        self.ports.push((label.to_string(), Port::Gamma));
        self.string.push(SAtom::G(self.ports.len() - 1));
    }
    pub fn fixed(&mut self, label: &str, v: V4) {
        self.ports.push((label.to_string(), Port::Fixed(v)));
    }
    pub fn mom(&mut self, label: &str, a: f64, c: [f64; 4]) {
        self.ports.push((label.to_string(), Port::Mom { a, c }));
    }
    pub fn metric(&mut self, l1: &str, l2: &str) {
        let n = self.ports.len();
        self.ports.push((l1.to_string(), Port::Metric(n + 1)));
        self.ports.push((l2.to_string(), Port::Metric(n)));
    }
    /// (a k + c)̸ in the string.
    pub fn slash_mom(&mut self, label: &str, a: f64, c: [f64; 4]) {
        self.gamma(label);
        self.mom(label, a, c);
    }
}

/// Multiply every term by each alternative and collect.
pub fn branch(terms: Vec<Term>, alts: &[&dyn Fn(&mut Term)]) -> Vec<Term> {
    let mut out = Vec::with_capacity(terms.len() * alts.len());
    for t in &terms {
        for a in alts {
            let mut t2 = t.clone();
            a(&mut t2);
            out.push(t2);
        }
    }
    out
}

fn poly_mul(a: &[C], b: &[C]) -> Vec<C> {
    let mut out = vec![C::new(0.0, 0.0); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

fn poly_add_into(acc: &mut Vec<C>, b: &[C], s: C) {
    if acc.len() < b.len() {
        acc.resize(b.len(), C::new(0.0, 0.0));
    }
    for (i, y) in b.iter().enumerate() {
        acc[i] += y * s;
    }
}

/// Perfect matchings of the positions with the trace sign convention.
fn signed_pairings(pos: &[usize]) -> Vec<(i32, Vec<(usize, usize)>)> {
    if pos.is_empty() {
        return vec![(1, vec![])];
    }
    let a = pos[0];
    let mut out = vec![];
    for k in 1..pos.len() {
        let rest: Vec<usize> = pos[1..k].iter().chain(&pos[k + 1..]).copied().collect();
        let s = if (k - 1) % 2 == 0 { 1 } else { -1 };
        for (s2, mut p) in signed_pairings(&rest) {
            p.insert(0, (a, pos[k]));
            out.push((s * s2, p));
        }
    }
    out
}

fn count_cycles(n: usize, edges: &[(usize, usize)]) -> usize {
    let mut par: Vec<usize> = (0..n).collect();
    fn f(par: &mut [usize], x: usize) -> usize {
        let mut x = x;
        while par[x] != x {
            par[x] = par[par[x]];
            x = par[x];
        }
        x
    }
    for &(a, b) in edges {
        let ra = f(&mut par, a);
        let rb = f(&mut par, b);
        par[ra] = rb;
    }
    (0..n).filter(|&x| f(&mut par, x) == x).count()
}

#[derive(Clone, Debug)]
enum Pos {
    Fixed(Mat),
    Idx(usize),
}

/// Exact-in-D trace of a string with D-dimensional index pairs.
fn trace_pairs(pos: &[Pos], npairs: usize, forced_tilde: &[bool]) -> Vec<C> {
    let g = gammas();
    let g5 = gamma5();
    let glo: [Mat; 4] = std::array::from_fn(|mu| mscale(&g[mu], C::new(METRIC[mu], 0.0)));
    let mut out = vec![C::new(0.0, 0.0)];
    for mask in 0..(1usize << npairs) {
        let tilde = |p: usize| mask >> p & 1 == 1;
        if (0..npairs).any(|p| forced_tilde[p] && !tilde(p)) {
            continue;
        }
        // positions of tilde γ's in order, with their pair ids
        let til: Vec<usize> = pos
            .iter()
            .filter_map(|x| match x {
                Pos::Idx(p) if tilde(*p) => Some(*p),
                _ => None,
            })
            .collect();
        // tilde factor
        let tf: Vec<C> = if til.is_empty() {
            vec![C::new(1.0, 0.0)]
        } else {
            let m = til.len();
            let mut ident = vec![];
            for a in 0..m {
                for b in a + 1..m {
                    if til[a] == til[b] {
                        ident.push((a, b));
                    }
                }
            }
            let mut acc: Vec<C> = vec![C::new(0.0, 0.0)];
            let idx: Vec<usize> = (0..m).collect();
            for (sg, p) in signed_pairings(&idx) {
                let mut e = p.clone();
                e.extend(&ident);
                let cyc = count_cycles(m, &e);
                // (D - 4)^cyc
                let mut poly = vec![C::new(1.0, 0.0)];
                for _ in 0..cyc {
                    poly = poly_mul(&poly, &[C::new(-4.0, 0.0), C::new(1.0, 0.0)]);
                }
                poly_add_into(&mut acc, &poly, C::new(sg as f64, 0.0));
            }
            acc
        };
        if tf.iter().all(|x| x.norm() == 0.0) {
            continue;
        }
        // hat chain
        enum H {
            M(Mat),
            G(usize, bool, f64),
        }
        let mut chain: Vec<H> = vec![];
        let mut ntil = 0usize;
        let mut seen = vec![false; npairs];
        for x in pos {
            match x {
                Pos::Fixed(m) => {
                    let mm = if ntil % 2 == 1 { mmul(&mmul(&g5, m), &g5) } else { *m };
                    if let Some(H::M(prev)) = chain.last_mut() {
                        *prev = mmul(prev, &mm);
                    } else {
                        chain.push(H::M(mm));
                    }
                }
                Pos::Idx(p) => {
                    if tilde(*p) {
                        ntil += 1;
                    } else {
                        let first = !seen[*p];
                        seen[*p] = true;
                        chain.push(H::G(*p, first, if ntil % 2 == 1 { -1.0 } else { 1.0 }));
                    }
                }
            }
        }
        // sum over hat index values with shared prefixes
        let mut assign = vec![0usize; npairs];
        fn rec(
            chain: &[H],
            k: usize,
            cur: Mat,
            assign: &mut Vec<usize>,
            g: &[Mat; 4],
            glo: &[Mat; 4],
        ) -> C {
            if k == chain.len() {
                return trace(&cur);
            }
            match &chain[k] {
                H::M(m) => rec(chain, k + 1, mmul(&cur, m), assign, g, glo),
                H::G(p, first, s) => {
                    if *first {
                        let mut tot = C::new(0.0, 0.0);
                        for mu in 0..4 {
                            assign[*p] = mu;
                            tot += rec(chain, k + 1, mscale(&mmul(&cur, &g[mu]), C::new(*s, 0.0)), assign, g, glo);
                        }
                        tot
                    } else {
                        let mu = assign[*p];
                        rec(chain, k + 1, mscale(&mmul(&cur, &glo[mu]), C::new(*s, 0.0)), assign, g, glo)
                    }
                }
            }
        }
        let t4 = rec(&chain, 0, ident(), &mut assign, &g, &glo);
        if t4.norm() == 0.0 {
            continue;
        }
        poly_add_into(&mut out, &tf, t4);
    }
    out
}

/// One term with every Mom port already resolved: value as polynomial in D.
fn resolved_value(term: &Term, kinds: &[Port], loop_pairs: &[(usize, usize)]) -> Vec<C> {
    resolved_value_t(term, kinds, loop_pairs, &[])
}

/// As `resolved_value`, with extra port pairs joined by the (D − 4)-dimensional
/// metric g̃ (tilde components of the loop momentum, averaged): a chain through
/// g̃ ending on a four-dimensional vector vanishes, a γ–γ pair through g̃ is
/// tilde-only, and a closed cycle through g̃ gives D − 4.
fn resolved_value_t(term: &Term, kinds: &[Port], loop_pairs: &[(usize, usize)], tilde_pairs: &[(usize, usize)]) -> Vec<C> {
    let n = kinds.len();
    // label partner
    let mut by_label: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, (l, _)) in term.ports.iter().enumerate() {
        by_label.entry(l.as_str()).or_default().push(i);
    }
    let mut lab = vec![usize::MAX; n];
    for v in by_label.values() {
        assert_eq!(v.len(), 2, "every Lorentz label must occur exactly twice");
        lab[v[0]] = v[1];
        lab[v[1]] = v[0];
    }
    let mut inner = vec![usize::MAX; n];
    for (i, k) in kinds.iter().enumerate() {
        if let Port::Metric(p) = k {
            inner[i] = *p;
        }
    }
    for &(a, b) in loop_pairs {
        inner[a] = b;
        inner[b] = a;
    }
    let mut til_edge = vec![false; n];
    for &(a, b) in tilde_pairs {
        inner[a] = b;
        inner[b] = a;
        til_edge[a] = true;
        til_edge[b] = true;
    }
    let mut pair_tilde: Vec<bool> = vec![];
    let is_end = |i: usize| matches!(kinds[i], Port::Gamma | Port::Fixed(_));
    let mut visited = vec![false; n];
    let mut scalar = C::new(1.0, 0.0);
    let mut slashed: HashMap<usize, V4> = HashMap::new();
    let mut pair_of: HashMap<usize, usize> = HashMap::new();
    let mut npairs = 0;
    for s in 0..n {
        if visited[s] || !is_end(s) {
            continue;
        }
        // walk: label edge, then inner edges
        visited[s] = true;
        let mut cur = lab[s];
        let mut tl = false;
        loop {
            visited[cur] = true;
            if is_end(cur) {
                break;
            }
            tl |= til_edge[cur];
            let nx = inner[cur];
            visited[nx] = true;
            cur = lab[nx];
        }
        let e = cur;
        if tl && !matches!((&kinds[s], &kinds[e]), (Port::Gamma, Port::Gamma)) {
            return vec![C::new(0.0, 0.0)];
        }
        match (&kinds[s], &kinds[e]) {
            (Port::Gamma, Port::Gamma) => {
                pair_of.insert(s, npairs);
                pair_of.insert(e, npairs);
                pair_tilde.push(tl);
                npairs += 1;
            }
            (Port::Gamma, Port::Fixed(v)) => {
                slashed.insert(s, *v);
            }
            (Port::Fixed(v), Port::Gamma) => {
                slashed.insert(e, *v);
            }
            (Port::Fixed(a), Port::Fixed(b)) => {
                scalar *= dot(a, b);
            }
            _ => unreachable!(),
        }
    }
    // closed cycles (D, or D − 4 through g̃)
    let mut cycles = 0;
    let mut tcycles = 0;
    for s in 0..n {
        if visited[s] {
            continue;
        }
        let mut cur = s;
        let mut tl = false;
        loop {
            visited[cur] = true;
            tl |= til_edge[cur];
            let nx = inner[cur];
            visited[nx] = true;
            cur = lab[nx];
            if cur == s {
                break;
            }
        }
        if tl {
            tcycles += 1;
        } else {
            cycles += 1;
        }
    }
    if scalar == C::new(0.0, 0.0) {
        return vec![C::new(0.0, 0.0)];
    }
    let pos: Vec<Pos> = term
        .string
        .iter()
        .map(|a| match a {
            SAtom::M(m) => Pos::Fixed(*m),
            SAtom::G(p) => {
                if let Some(v) = slashed.get(p) {
                    Pos::Fixed(slash(v))
                } else {
                    Pos::Idx(pair_of[p])
                }
            }
        })
        .collect();
    let mut val = trace_pairs(&pos, npairs, &pair_tilde);
    for _ in 0..cycles {
        val = poly_mul(&val, &[C::new(0.0, 0.0), C::new(1.0, 0.0)]);
    }
    for _ in 0..tcycles {
        val = poly_mul(&val, &[C::new(-4.0, 0.0), C::new(1.0, 0.0)]);
    }
    val.iter().map(|x| x * scalar * term.coef).collect()
}

fn loop_pairings(pos: &[usize]) -> Vec<Vec<(usize, usize)>> {
    signed_pairings(pos).into_iter().map(|(_, p)| p).collect()
}

/// Feynman-parameter numerator table of a sum of terms; `qs` are the shift
/// vectors q_t of the propagators D_t = −(k + q_t)² + m_t².
pub fn table(terms: &[Term], qs: &[[f64; 4]]) -> Table {
    let nq = qs.len();
    let mut acc: BTreeMap<(usize, Vec<u8>), Vec<C>> = BTreeMap::new();
    for term in terms {
        let moms: Vec<usize> = term
            .ports
            .iter()
            .enumerate()
            .filter(|(_, (_, p))| matches!(p, Port::Mom { .. }))
            .map(|(i, _)| i)
            .collect();
        // alternatives per Mom port: (coef, mono index or none, resolved kind, is_loop)
        let alts: Vec<Vec<(f64, Option<usize>, Option<V4>)>> = moms
            .iter()
            .map(|&i| {
                let Port::Mom { a, c } = term.ports[i].1 else { unreachable!() };
                let mut v = vec![];
                if a != 0.0 {
                    v.push((a, None, None));
                    for (t, q) in qs.iter().enumerate() {
                        if q.iter().any(|x| *x != 0.0) {
                            v.push((-a, Some(t), Some(rv(q))));
                        }
                    }
                }
                if c.iter().any(|x| *x != 0.0) {
                    v.push((1.0, None, Some(rv(&c))));
                }
                v
            })
            .collect();
        if alts.iter().any(|a| a.is_empty()) {
            continue;
        }
        let mut choice = vec![0usize; moms.len()];
        loop {
            let mut coef = 1.0;
            let mut mono = vec![0u8; nq];
            let mut kinds: Vec<Port> = term.ports.iter().map(|(_, p)| p.clone()).collect();
            let mut loops = vec![];
            for (m, &i) in moms.iter().enumerate() {
                let (cf, mt, v) = &alts[m][choice[m]];
                coef *= cf;
                if let Some(t) = mt {
                    mono[*t] += 1;
                }
                match v {
                    Some(v) => kinds[i] = Port::Fixed(*v),
                    None => {
                        kinds[i] = Port::Metric(usize::MAX);
                        loops.push(i);
                    }
                }
            }
            if loops.len() % 2 == 0 {
                let r = loops.len() / 2;
                for pr in loop_pairings(&loops) {
                    let val = resolved_value(term, &kinds, &pr);
                    let e = acc.entry((r, mono.clone())).or_insert_with(|| vec![C::new(0.0, 0.0)]);
                    poly_add_into(e, &val, C::new(coef, 0.0));
                }
            }
            // next choice
            let mut k = 0;
            loop {
                if k == moms.len() {
                    break;
                }
                choice[k] += 1;
                if choice[k] < alts[k].len() {
                    break;
                }
                choice[k] = 0;
                k += 1;
            }
            if k == moms.len() {
                break;
            }
        }
    }
    let mut out = Table::new();
    for ((r, mono), mut poly) in acc {
        let big = poly.iter().map(|x| x.norm()).fold(0.0, f64::max);
        if big == 0.0 {
            continue;
        }
        while poly.len() > 1 && poly.last().unwrap().norm() == 0.0 {
            poly.pop();
        }
        out.entry(r).or_default().push((mono, poly));
    }
    out
}

/// Direct evaluation of the terms at a four-dimensional loop momentum k
/// (no D-dimensional parts), for integrand-level identities at D = 4.
pub fn eval_at_k(terms: &[Term], k: &[f64; 4]) -> C {
    let mut tot = C::new(0.0, 0.0);
    for term in terms {
        let kinds: Vec<Port> = term
            .ports
            .iter()
            .map(|(_, p)| match p {
                Port::Mom { a, c } => Port::Fixed(std::array::from_fn(|m| C::new(a * k[m] + c[m], 0.0))),
                other => other.clone(),
            })
            .collect();
        let v = resolved_value(term, &kinds, &[]);
        // D = 4
        let mut d = C::new(1.0, 0.0);
        for x in v {
            tot += x * d;
            d *= 4.0;
        }
    }
    tot
}

/// Loop-momentum polynomial of a sum of terms in the form used by one-loop
/// tensor libraries: k = k̂ + k̃ with k̂ four-dimensional (contravariant
/// components k^0..k^3) and k̃ (D − 4)-dimensional, averaged over its
/// directions, ⟨k̃^{μ1}…k̃^{μ2j}⟩ = (k̃²)^j Σ_pairings Π g̃ / Π_{i<j}(D − 4 + 2i).
/// Key: (exponents of k^0..k^3, j); value: polynomial in D (coefficient of
/// Π (k^m)^{n_m} (k̃²)^j). The division by Π(D − 4 + 2i) is exact; its
/// remainder relative to the coefficients is returned as the second value.
pub fn kpoly(terms: &[Term]) -> (BTreeMap<([u8; 4], usize), Vec<C>>, f64) {
    let mut acc: BTreeMap<([u8; 4], usize), Vec<C>> = BTreeMap::new();
    let unit = |m: usize| -> V4 { std::array::from_fn(|i| C::new(if i == m { 1.0 } else { 0.0 }, 0.0)) };
    for term in terms {
        let moms: Vec<usize> = term.ports.iter().enumerate().filter(|(_, (_, p))| matches!(p, Port::Mom { .. })).map(|(i, _)| i).collect();
        // alternatives: (coef, component of k̂ or 4 for k̃ or 5 for the constant, vector)
        let alts: Vec<Vec<(f64, usize, V4)>> = moms
            .iter()
            .map(|&i| {
                let Port::Mom { a, c } = term.ports[i].1 else { unreachable!() };
                let mut v = vec![];
                if c.iter().any(|x| *x != 0.0) {
                    v.push((1.0, 5, rv(&c)));
                }
                if a != 0.0 {
                    for m in 0..4 {
                        v.push((a, m, unit(m)));
                    }
                    v.push((a, 4, unit(0)));
                }
                v
            })
            .collect();
        if alts.iter().any(|a| a.is_empty()) {
            continue;
        }
        let mut choice = vec![0usize; moms.len()];
        loop {
            let mut coef = 1.0;
            let mut ex = [0u8; 4];
            let mut kinds: Vec<Port> = term.ports.iter().map(|(_, p)| p.clone()).collect();
            let mut til = vec![];
            for (m, &i) in moms.iter().enumerate() {
                let (cf, comp, v) = &alts[m][choice[m]];
                coef *= cf;
                match comp {
                    4 => {
                        kinds[i] = Port::Metric(usize::MAX);
                        til.push(i);
                    }
                    5 => kinds[i] = Port::Fixed(*v),
                    c => {
                        ex[*c] += 1;
                        kinds[i] = Port::Fixed(*v);
                    }
                }
            }
            if til.len() % 2 == 0 {
                let j = til.len() / 2;
                for pr in loop_pairings(&til) {
                    let val = resolved_value_t(term, &kinds, &[], &pr);
                    let e = acc.entry((ex, j)).or_insert_with(|| vec![C::new(0.0, 0.0)]);
                    poly_add_into(e, &val, C::new(coef, 0.0));
                }
            }
            let mut k = 0;
            loop {
                if k == moms.len() {
                    break;
                }
                choice[k] += 1;
                if choice[k] < alts[k].len() {
                    break;
                }
                choice[k] = 0;
                k += 1;
            }
            if k == moms.len() {
                break;
            }
        }
    }
    // exact division by Π_{i<j} (D − 4 + 2i)
    let mut worst = 0.0f64;
    let mut out = BTreeMap::new();
    for ((ex, j), mut p) in acc {
        let big = p.iter().map(|x| x.norm()).fold(0.0, f64::max);
        if big == 0.0 {
            continue;
        }
        for i in 0..j {
            let r = 4.0 - 2.0 * i as f64; // root of D − r
            // synthetic division of p (ascending powers) by (D − r)
            let n = p.len();
            if n < 2 {
                worst = worst.max(1.0);
                break;
            }
            let mut q = vec![C::new(0.0, 0.0); n - 1];
            let mut carry = C::new(0.0, 0.0);
            for d in (1..n).rev() {
                carry = p[d] + carry * r;
                q[d - 1] = carry;
            }
            let rem = p[0] + carry * r;
            worst = worst.max(rem.norm() / big);
            p = q;
        }
        while p.len() > 1 && p.last().unwrap().norm() <= 1e-300 {
            p.pop();
        }
        out.insert((ex, j), p);
    }
    (out, worst)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn poly_at(p: &[C], d: f64) -> C {
        p.iter().rev().fold(C::new(0.0, 0.0), |a, x| a * d + x)
    }

    /// kpoly against hand results: k² = k̂² + k̃², Tr[k̸k̸] = 4k², Tr[γ^μ k̸ γ_μ k̸] = 4(2 − D)k²,
    /// (k·k)² = (k̂²)² + 2k̂²k̃² + (k̃²)², (k·v)(k·k) with a four-dimensional v.
    #[test]
    fn loop_momentum_polynomial() {
        let z = [0.0; 4];
        let khat2 = |p: &BTreeMap<([u8; 4], usize), Vec<C>>, j: usize, want: &[f64]| {
            // coefficients of (k^m)^2 must be want[...] * METRIC[m], no cross terms
            for m in 0..4 {
                let mut e = [0u8; 4];
                e[m] = 2;
                let got = p.get(&(e, j)).cloned().unwrap_or_default();
                for (d, w) in want.iter().enumerate() {
                    let g = got.get(d).copied().unwrap_or(C::new(0.0, 0.0));
                    assert!((g - C::new(w * METRIC[m], 0.0)).norm() < 1e-12, "m {m} j {j} D^{d}: {g} vs {}", w * METRIC[m]);
                }
            }
        };
        let tilde = |p: &BTreeMap<([u8; 4], usize), Vec<C>>, e: [u8; 4], j: usize, want: &[f64]| {
            let got = p.get(&(e, j)).cloned().unwrap_or_default();
            for (d, w) in want.iter().enumerate() {
                let g = got.get(d).copied().unwrap_or(C::new(0.0, 0.0));
                assert!((g - C::new(*w, 0.0)).norm() < 1e-12, "e {e:?} j {j} D^{d}: {g} vs {w}");
            }
        };
        // k·k
        let mut t = Term::default();
        t.mom("a", 1.0, z);
        t.mom("a", 1.0, z);
        let (p, rem) = kpoly(&[t]);
        assert!(rem < 1e-12);
        // a term without Dirac string is Tr[1] = 4 times its scalar
        khat2(&p, 0, &[4.0]);
        tilde(&p, [0; 4], 1, &[4.0]);
        // Tr[k̸ k̸]
        let mut t = Term::default();
        t.slash_mom("a", 1.0, z);
        t.slash_mom("b", 1.0, z);
        let (p, rem) = kpoly(&[t]);
        assert!(rem < 1e-12);
        khat2(&p, 0, &[4.0]);
        tilde(&p, [0; 4], 1, &[4.0]);
        // Tr[γ^μ k̸ γ_μ k̸] = 4(2 − D) k²
        let mut t = Term::default();
        t.gamma("m");
        t.slash_mom("a", 1.0, z);
        t.gamma("m");
        t.slash_mom("b", 1.0, z);
        let (p, rem) = kpoly(&[t]);
        assert!(rem < 1e-12);
        khat2(&p, 0, &[8.0, -4.0]);
        tilde(&p, [0; 4], 1, &[8.0, -4.0]);
        // (k·k)²
        let mut t = Term::default();
        t.mom("a", 1.0, z);
        t.mom("a", 1.0, z);
        t.mom("b", 1.0, z);
        t.mom("b", 1.0, z);
        let (p, rem) = kpoly(&[t]);
        assert!(rem < 1e-12);
        tilde(&p, [0; 4], 2, &[4.0]);
        khat2(&p, 1, &[8.0]);
        tilde(&p, [4, 0, 0, 0], 0, &[4.0]);
        tilde(&p, [2, 2, 0, 0], 0, &[-8.0]);
        // (k·v)(k·k), v = (1, 2, 3, 4): k·v = k^0 − 2k^1 − 3k^2 − 4k^3
        let v = [C::new(1.0, 0.0), C::new(2.0, 0.0), C::new(3.0, 0.0), C::new(4.0, 0.0)];
        let mut t = Term::default();
        t.mom("a", 1.0, z);
        t.fixed("a", v);
        t.mom("b", 1.0, z);
        t.mom("b", 1.0, z);
        let (p, rem) = kpoly(&[t]);
        assert!(rem < 1e-12);
        tilde(&p, [1, 0, 0, 0], 1, &[4.0]);
        tilde(&p, [0, 0, 0, 1], 1, &[-16.0]);
        tilde(&p, [0, 1, 0, 0], 0, &[0.0]);
        tilde(&p, [1, 2, 0, 0], 0, &[-4.0]);
        tilde(&p, [0, 0, 3, 0], 0, &[12.0]);
    }

    #[test]
    fn d_dimensional_trace_identities() {
        // Tr[γ^μ γ_μ] = 4D
        let mut t = Term::default();
        t.gamma("a");
        t.gamma("a");
        let tab = table(&[t], &[]);
        let p = &tab[&0][0].1;
        assert!((poly_at(p, 7.0) - C::new(28.0, 0.0)).norm() < 1e-12);
        // Tr[γ^μ γ^ν γ_μ γ_ν] = 4 D (2 − D)
        let mut t = Term::default();
        for l in ["a", "b", "a", "b"] {
            t.gamma(l);
        }
        let tab = table(&[t], &[]);
        let p = &tab[&0][0].1;
        for d in [4.0, 5.5, 9.0] {
            assert!((poly_at(p, d) - C::new(4.0 * d * (2.0 - d), 0.0)).norm() < 1e-10);
        }
        // Tr[γ^μ p̸ γ_μ q̸] = −4(D − 2) p·q with four-dimensional p, q
        let pv = [C::new(1.3, 0.0), C::new(0.2, 0.0), C::new(-0.7, 0.0), C::new(0.4, 0.0)];
        let qv = [C::new(0.9, 0.0), C::new(-0.3, 0.0), C::new(0.5, 0.0), C::new(0.8, 0.0)];
        let mut t = Term::default();
        t.gamma("a");
        t.mat(slash(&pv));
        t.gamma("a");
        t.mat(slash(&qv));
        let tab = table(&[t], &[]);
        let p = &tab[&0][0].1;
        for d in [4.0, 6.0, 8.5] {
            let want = -4.0 * (d - 2.0) * dot(&pv, &qv);
            assert!((poly_at(p, d) - want).norm() < 1e-10);
        }
        // loop pairing: Tr[l̸ l̸] → l^2 pairing → Tr[γ^μ γ_μ] = 4D at rank 1
        let mut t = Term::default();
        t.slash_mom("x", 1.0, [0.0; 4]);
        t.slash_mom("y", 1.0, [0.0; 4]);
        let tab = table(&[t], &[]);
        let p = &tab[&1][0].1;
        assert!((poly_at(p, 6.0) - C::new(24.0, 0.0)).norm() < 1e-12);
        // (l·v)(l·u) → v·u; metric cycle l^2 g → D
        let mut t = Term::default();
        t.mat(ident());
        t.mom("x", 1.0, [0.0; 4]);
        t.fixed("x", pv);
        t.mom("y", 1.0, [0.0; 4]);
        t.fixed("y", qv);
        let tab = table(&[t], &[]);
        let p = &tab[&1][0].1;
        assert!((poly_at(p, 6.0) - 4.0 * dot(&pv, &qv)).norm() < 1e-12);
        let mut t = Term::default();
        t.mat(ident());
        t.mom("x", 1.0, [0.0; 4]);
        t.mom("x", 1.0, [0.0; 4]);
        let tab = table(&[t], &[]);
        let p = &tab[&1][0].1;
        assert!((poly_at(p, 6.5) - C::new(26.0, 0.0)).norm() < 1e-12);
    }

    #[test]
    fn eight_gamma_trace_in_d() {
        // Tr[γ^a γ^b γ^c γ_a γ_b γ_c] = 4 D (D−2)(... ) cross-check with the
        // recursion γ^a X γ_a: γ^a γ^b γ^c γ_a = 4 g^{bc} − (4 − D) γ^b γ^c
        // ⇒ Tr = 4 g^{bc} Tr[γ_b γ_c] − (4 − D) Tr[γ^b γ^c γ_b γ_c]
        //      = 16 D − (4 − D) 4 D (2 − D)
        let mut t = Term::default();
        for l in ["a", "b", "c", "a", "b", "c"] {
            t.gamma(l);
        }
        let tab = table(&[t], &[]);
        let p = &tab[&0][0].1;
        for d in [4.0, 5.0, 7.3] {
            let want = 16.0 * d - (4.0 - d) * 4.0 * d * (2.0 - d);
            assert!((poly_at(p, d) - C::new(want, 0.0)).norm() < 1e-9, "{d}");
        }
    }
}
