//! Adapted verbatim from the project's earlier route-A dressed-box kernel.
//! HV numerator engine for a product of two Dirac traces joined by D-dimensional indices (port of the pinned
//! reference numerator script; exact in D). Hat (4-dim) indices are summed explicitly, tilde ((D-4)-dim) gammas are moved
//! to the right end (objects to the right of an odd number of tilde gammas are conjugated by gamma5) and closed
//! into (D-4)^cycles. Output: {r: {w-monomial: polynomial in D (coefficient of D^k at index k)}}.
use crate::cx::*;
use std::collections::BTreeMap;

pub type Mat = [[C; 4]; 4];
pub const METRIC: [f64; 4] = [1.0, -1.0, -1.0, -1.0];

pub fn mzero() -> Mat {
    [[ZERO; 4]; 4]
}
pub fn mid() -> Mat {
    let mut m = mzero();
    for i in 0..4 {
        m[i][i] = ONE;
    }
    m
}
pub fn mmul(a: &Mat, b: &Mat) -> Mat {
    let mut o = mzero();
    for i in 0..4 {
        for k in 0..4 {
            let aik = a[i][k];
            if aik.re == 0.0 && aik.im == 0.0 {
                continue;
            }
            for j in 0..4 {
                o[i][j] += cmul(aik, b[k][j]);
            }
        }
    }
    o
}
pub fn madd(a: &Mat, b: &Mat) -> Mat {
    let mut o = *a;
    for i in 0..4 {
        for j in 0..4 {
            o[i][j] += b[i][j];
        }
    }
    o
}
pub fn mscale(a: &Mat, s: C) -> Mat {
    let mut o = *a;
    for r in o.iter_mut() {
        for x in r.iter_mut() {
            *x = cmul(*x, s);
        }
    }
    o
}
pub fn mtrace(a: &Mat) -> C {
    a[0][0] + a[1][1] + a[2][2] + a[3][3]
}

/// gamma^mu (upper), Dirac representation (as numer.GAM)
pub fn gam() -> [Mat; 4] {
    let z = ZERO;
    let o = ONE;
    let i = I;
    let g0 = [[o, z, z, z], [z, o, z, z], [z, z, -o, z], [z, z, z, -o]];
    let sig = [[[z, o], [o, z]], [[z, -i], [i, z]], [[o, z], [z, -o]]];
    let mut g = [g0, mzero(), mzero(), mzero()];
    for k in 0..3 {
        let s = sig[k];
        let mut m = mzero();
        for a in 0..2 {
            for b in 0..2 {
                m[a][2 + b] = s[a][b];
                m[2 + a][b] = -s[a][b];
            }
        }
        g[k + 1] = m;
    }
    g
}
pub fn g5() -> Mat {
    let g = gam();
    mscale(&mmul(&mmul(&mmul(&g[0], &g[1]), &g[2]), &g[3]), I)
}
pub fn slash(p: &[f64; 4]) -> Mat {
    let g = gam();
    let mut o = mzero();
    for mu in 0..4 {
        o = madd(&o, &mscale(&g[mu], cr(METRIC[mu] * p[mu])));
    }
    o
}
pub fn mdot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

#[derive(Clone)]
pub enum Atom {
    M(Mat),
    A(String, [Mat; 4]),
    I(String),
    L,
}
pub type Alt = (C, Option<Vec<i32>>, Atom);
pub type Slot = Vec<Alt>;

pub fn s_m(m: Mat) -> Slot {
    vec![(ONE, None, Atom::M(m))]
}
pub fn s_idx(n: &str) -> Slot {
    vec![(ONE, None, Atom::I(n.to_string()))]
}
pub fn s_lab(l: &str, arr: [Mat; 4]) -> Slot {
    vec![(ONE, None, Atom::A(l.to_string(), arr))]
}
/// (a k + c)slash + mass, k = l - sum_t w_t q_t
pub fn loopslot(a: i32, cv: &[f64; 4], qs: &[[f64; 4]], mass: f64) -> Slot {
    let n = qs.len();
    let mut alts: Slot = vec![(cr(a as f64), None, Atom::L)];
    for (t, q) in qs.iter().enumerate() {
        if q.iter().any(|x| *x != 0.0) {
            let mut e = vec![0; n];
            e[t] = 1;
            alts.push((cr(-(a as f64)), Some(e), Atom::M(slash(q))));
        }
    }
    let mut m = slash(cv);
    for i in 0..4 {
        m[i][i] += cr(mass);
    }
    alts.push((ONE, None, Atom::M(m)));
    alts
}

/// (sign, pairs) over ordered positions, trace sign convention
fn pairings<T: Clone>(pos: &[T]) -> Vec<(i32, Vec<(T, T)>)> {
    if pos.is_empty() {
        return vec![(1, vec![])];
    }
    let mut out = vec![];
    let a = pos[0].clone();
    for k in 1..pos.len() {
        let mut rest: Vec<T> = pos[1..k].to_vec();
        rest.extend_from_slice(&pos[k + 1..]);
        let s = if (k - 1) % 2 == 0 { 1 } else { -1 };
        for (s2, p) in pairings(&rest) {
            let mut v = vec![(a.clone(), pos[k].clone())];
            v.extend(p);
            out.push((s * s2, v));
        }
    }
    out
}

fn cycles(edges: &[((usize, usize), (usize, usize))], nodes: &[(usize, usize)]) -> usize {
    let idx = |x: &(usize, usize)| nodes.iter().position(|y| y == x).unwrap();
    let mut par: Vec<usize> = (0..nodes.len()).collect();
    fn f(par: &mut Vec<usize>, mut x: usize) -> usize {
        while par[x] != x {
            par[x] = par[par[x]];
            x = par[x];
        }
        x
    }
    for (a, b) in edges {
        let (ia, ib) = (idx(a), idx(b));
        let ra = f(&mut par, ia);
        let rb = f(&mut par, ib);
        par[ra] = rb;
    }
    let mut roots: Vec<usize> = (0..nodes.len()).map(|i| f(&mut par, i)).collect();
    roots.sort();
    roots.dedup();
    roots.len()
}

/// trace item: constant matrix, or labelled 4-vector of matrices (label id) with sign
enum It {
    M(Mat),
    G(usize, [Mat; 4], f64),
}

/// sum over hat indices of Tr[s1] Tr[s2] (each label appears exactly twice overall, contracted with the metric)
fn contract(tr: &[Vec<It>; 2], nlab: usize) -> C {
    // per trace: tensor over labels occurring in it; labels occurring twice in one trace are summed inside
    let mut occ = vec![[0usize; 2]; nlab];
    for (s, items) in tr.iter().enumerate() {
        for it in items {
            if let It::G(l, _, _) = it {
                occ[*l][s] += 1;
            }
        }
    }
    let shared: Vec<usize> = (0..nlab).filter(|l| occ[*l][0] == 1 && occ[*l][1] == 1).collect();
    let mut tens: Vec<BTreeMap<Vec<usize>, C>> = vec![];
    for (s, items) in tr.iter().enumerate() {
        let mut acc: BTreeMap<Vec<usize>, C> = BTreeMap::new();
        let mut asg = vec![usize::MAX; nlab];
        dfs(items, 0, &mid(), &mut asg, &shared, &mut acc, 1.0, s, &occ);
        tens.push(acc);
    }
    let mut tot = ZERO;
    for (k, v1) in &tens[0] {
        if let Some(v2) = tens[1].get(k) {
            let mut w = 1.0;
            for x in k {
                w *= METRIC[*x];
            }
            tot += cmul(*v1, *v2) * w;
        }
    }
    tot
}

#[allow(clippy::too_many_arguments)]
fn dfs(items: &[It], pos: usize, pre: &Mat, asg: &mut Vec<usize>, shared: &[usize], acc: &mut BTreeMap<Vec<usize>, C>, w: f64, s: usize, occ: &[[usize; 2]]) {
    if pos == items.len() {
        let key: Vec<usize> = shared.iter().map(|l| asg[*l]).collect();
        *acc.entry(key).or_insert(ZERO) += mtrace(pre) * w;
        return;
    }
    match &items[pos] {
        It::M(m) => dfs(items, pos + 1, &mmul(pre, m), asg, shared, acc, w, s, occ),
        It::G(l, arr, sg) => {
            if asg[*l] != usize::MAX {
                // second occurrence inside the same trace: metric weight
                let mu = asg[*l];
                let m = mscale(&arr[mu], cr(*sg));
                dfs(items, pos + 1, &mmul(pre, &m), asg, shared, acc, w * METRIC[mu], s, occ);
            } else {
                for mu in 0..4 {
                    asg[*l] = mu;
                    let m = mscale(&arr[mu], cr(*sg));
                    dfs(items, pos + 1, &mmul(pre, &m), asg, shared, acc, w, s, occ);
                }
                asg[*l] = usize::MAX;
            }
        }
    }
}

pub type Table = BTreeMap<usize, BTreeMap<Vec<i32>, Vec<C>>>;

pub fn two_trace_table(s1: &[Slot], s2: &[Slot], nmono: usize) -> Table {
    let dmax = 6usize;
    let gm = gam();
    let g5m = g5();
    let mut out: Table = BTreeMap::new();
    let slots: Vec<&Slot> = s1.iter().chain(s2.iter()).collect();
    let n1 = s1.len();
    let nsl = slots.len();
    let mut choice = vec![0usize; nsl];
    loop {
        // one choice of alternatives
        let mut coef = ONE;
        let mut mono = vec![0i32; nmono];
        let mut atoms: [Vec<Atom>; 2] = [vec![], vec![]];
        for (si, sl) in slots.iter().enumerate() {
            let (cf, wm, at) = &sl[choice[si]];
            coef = cmul(coef, *cf);
            if let Some(wm) = wm {
                for (a, b) in mono.iter_mut().zip(wm) {
                    *a += *b;
                }
            }
            atoms[if si < n1 { 0 } else { 1 }].push(at.clone());
        }
        if !(coef.re == 0.0 && coef.im == 0.0) {
            let lpos: Vec<(usize, usize)> = (0..2).flat_map(|s| atoms[s].iter().enumerate().filter(|(_, a)| matches!(a, Atom::L)).map(move |(k, _)| (s, k))).collect();
            if lpos.len() % 2 == 0 {
                let r = lpos.len() / 2;
                for (_sg, pr) in pairings(&lpos) {
                    let mut at = atoms.clone();
                    for (n, (p, q)) in pr.iter().enumerate() {
                        at[p.0][p.1] = Atom::I(format!("l{n}"));
                        at[q.0][q.1] = Atom::I(format!("l{n}"));
                    }
                    let mut dnames: Vec<String> = at.iter().flat_map(|s| s.iter().filter_map(|a| if let Atom::I(n) = a { Some(n.clone()) } else { None })).collect();
                    dnames.sort();
                    dnames.dedup();
                    // label ids: I names first, then A labels
                    let mut labs: Vec<String> = dnames.clone();
                    for s in &at {
                        for a in s {
                            if let Atom::A(l, _) = a {
                                if !labs.contains(l) {
                                    labs.push(l.clone());
                                }
                            }
                        }
                    }
                    let mut dpoly = vec![ZERO; dmax + 1];
                    for hmask in 0..(1usize << dnames.len()) {
                        // python product((True, False)) order is irrelevant for the sum
                        let ishat = |n: &str| -> bool {
                            let i = dnames.iter().position(|x| x == n).unwrap();
                            hmask >> i & 1 == 0
                        };
                        let mut items: [Vec<It>; 2] = [vec![], vec![]];
                        let mut tl: [Vec<(usize, usize, String)>; 2] = [vec![], vec![]];
                        for (si, s) in at.iter().enumerate() {
                            let mut ntil = 0usize;
                            for a in s {
                                let odd = ntil % 2 == 1;
                                match a {
                                    Atom::M(m) => items[si].push(It::M(if odd { mmul(&mmul(&g5m, m), &g5m) } else { *m })),
                                    Atom::A(l, arr) => {
                                        let id = labs.iter().position(|x| x == l).unwrap();
                                        let a2 = if odd { [0, 1, 2, 3].map(|mu| mmul(&mmul(&g5m, &arr[mu]), &g5m)) } else { *arr };
                                        items[si].push(It::G(id, a2, 1.0));
                                    }
                                    Atom::I(n) => {
                                        if ishat(n) {
                                            let id = labs.iter().position(|x| x == n).unwrap();
                                            items[si].push(It::G(id, gm, if odd { -1.0 } else { 1.0 }));
                                        } else {
                                            let k = tl[si].len();
                                            tl[si].push((si, k, n.clone()));
                                            ntil += 1;
                                        }
                                    }
                                    Atom::L => unreachable!(),
                                }
                            }
                        }
                        if tl[0].len() % 2 == 1 || tl[1].len() % 2 == 1 {
                            continue;
                        }
                        let mut tf: BTreeMap<usize, i64> = BTreeMap::new();
                        if !tl[0].is_empty() || !tl[1].is_empty() {
                            let nodes: Vec<(usize, usize)> = tl[0].iter().chain(tl[1].iter()).map(|x| (x.0, x.1)).collect();
                            let mut name_pos: BTreeMap<String, Vec<(usize, usize)>> = BTreeMap::new();
                            for x in tl[0].iter().chain(tl[1].iter()) {
                                name_pos.entry(x.2.clone()).or_default().push((x.0, x.1));
                            }
                            let ident: Vec<((usize, usize), (usize, usize))> = name_pos.values().map(|v| (v[0], v[1])).collect();
                            let p0: Vec<(usize, usize)> = (0..tl[0].len()).map(|k| (0, k)).collect();
                            let p1: Vec<(usize, usize)> = (0..tl[1].len()).map(|k| (1, k)).collect();
                            for (s1s, pp1) in pairings(&p0) {
                                for (s2s, pp2) in pairings(&p1) {
                                    let mut e: Vec<((usize, usize), (usize, usize))> = pp1.clone();
                                    e.extend(pp2.iter().cloned());
                                    e.extend(ident.iter().cloned());
                                    let cyc = cycles(&e, &nodes);
                                    *tf.entry(cyc).or_insert(0) += (s1s * s2s) as i64;
                                }
                            }
                        } else {
                            tf.insert(0, 1);
                        }
                        if tf.values().all(|v| *v == 0) {
                            continue;
                        }
                        let val = contract(&items, labs.len());
                        if val.re == 0.0 && val.im == 0.0 {
                            continue;
                        }
                        for (cyc, mult) in tf {
                            if mult == 0 {
                                continue;
                            }
                            let mut poly = vec![ONE];
                            for _ in 0..cyc {
                                let mut np = vec![ZERO; poly.len() + 1];
                                for (i, pc) in poly.iter().enumerate() {
                                    np[i] += *pc * -4.0;
                                    np[i + 1] += *pc;
                                }
                                poly = np;
                            }
                            for (i, pc) in poly.iter().enumerate() {
                                dpoly[i] += cmul(*pc, val) * (mult as f64);
                            }
                        }
                    }
                    let tab = out.entry(r).or_default();
                    let e = tab.entry(mono.clone()).or_insert_with(|| vec![ZERO; dmax + 1]);
                    for (i, d) in dpoly.iter().enumerate() {
                        e[i] += cmul(coef, *d);
                    }
                }
            }
        }
        // next choice (odometer)
        let mut i = 0;
        loop {
            if i == nsl {
                // trim
                for t in out.values_mut() {
                    for a in t.values_mut() {
                        while a.len() > 1 && a.last().map(|x| x.re == 0.0 && x.im == 0.0).unwrap_or(false) {
                            a.pop();
                        }
                    }
                }
                return out;
            }
            choice[i] += 1;
            if choice[i] < slots[i].len() {
                break;
            }
            choice[i] = 0;
            i += 1;
        }
    }
}

pub fn eval_tab(tab_r: &BTreeMap<Vec<i32>, Vec<C>>, w: &[f64], d: C) -> C {
    let mut out = ZERO;
    for (mono, arr) in tab_r {
        let mut cf = ZERO;
        let mut dp = ONE;
        for a in arr {
            cf += cmul(*a, dp);
            dp = cmul(dp, d);
        }
        let mut t = cf;
        for (wt, e) in w.iter().zip(mono) {
            if *e != 0 {
                t = t * wt.powi(*e);
            }
        }
        out += t;
    }
    out
}
