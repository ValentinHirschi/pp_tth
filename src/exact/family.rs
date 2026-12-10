//! Native graphs on the planar T1 penta-box family of arXiv:2312.08131
//! (rho1…rho11, eight lines and three irreducible scalar products) and the
//! exact scalar-request table of their Born-projected numerators.
//!
//! The numerator of each graph is sampled directly as a function of the
//! eleven T1 inverse propagators: a grid point ρ fixes the eleven scalar
//! products S = M⁻¹(ρ − c), these fix the four-dimensional components of the
//! T1 loop momenta through the inverse Gram matrix of (p1,p2,pt,ptbar) and
//! their transverse products μij, and the native loops follow from the
//! integer chart map. The numerator is a polynomial in ρ on a lower set,
//! interpolated exactly. A word w (powers of ρ) of a graph with line powers
//! n gives the scalar request with indices a = n − w.
//!
//! Normalisation: the exact coefficients C_a are the spin- and colour-summed
//! Born interference in top-mass units (Born and numerator both with
//! m_t = 1). The stage-1/stage-2 binary64 `out/requests` coefficients of the
//! grouped T1 reduction are C_a / binary64(m_t/GeV), i.e. C_a / 173.3; a
//! word-by-word swap of exact tables into stage 2 must divide by that factor
//! (see [`FAMILY_FILE_CONVENTION`]).
//!
//! Charts: `Bank` is the published T1 with pt ↔ ptbar only. It is not the
//! published Z symmetry (which also swaps the beams): the bank integrals are
//! T1 evaluated at (t13 ↔ t14, t23 ↔ t24).
//!
//! Sector embedding: a graph with fewer than eight distinct lines is placed
//! in T1 by the first embedding [`embed_subset`] finds. That embedding need
//! not be the one the stage-2 membership chose for the same sector: D002 and
//! D006 (q q̄, n_l^0) are embedded differently, and the independent review
//! counted 47 of their 132 exact words absent from the stage-2 request files.
//! A word-by-word comparison or swap must use one embedding for both sides
//! (or flag the uncovered words).
//!
//! Threads: [`graph_table`] (through `parallel_map`) silently uses at most
//! eight threads, whatever larger count is passed.
use crate::{
    contraction::{
        ExactBinding, ExactGraph, ExactPointData, NodeTable, SPIN_DIMENSIONS, TwoLoopGraphInfo,
        epsilon_coefficients, interpolate_lower_set,
    },
    exact::{
        field::Ring,
        point::{ExactPoint, minkowski},
    },
    families::Mass,
    two_loop::{
        published_families::{MappedEdge, PaperFamily, graph_propagators},
        routing::{Coeff, Propagator, Transform, embed_subset},
    },
};
use rug::Rational;
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

/// Number of physical T1 lines; rho9…rho11 are irreducible scalar products.
pub const T1_LINES: usize = 8;

/// Convention string written into every exact family file.
pub const FAMILY_FILE_CONVENTION: &str = "integrand sum_a C_a(eps) prod_j rho_j^(-a_j); C_a listed as [eps^0, eps^1, eps^2]; D_s = D = 4 - 2 eps; C_a is the Born interference in top-mass units (Born and numerator with m_t = 1); the stage-1/stage-2 out/requests coefficients equal C_a / binary64(m_t/GeV), i.e. C_a / 173.3";

/// The published T1 lines (`Direct`) or the same lines with pt ↔ ptbar
/// (`Bank`, the orientation of the master bank). `Bank` swaps pt ↔ ptbar
/// only and is not the published Z symmetry: the bank integrals are T1 at
/// (t13 ↔ t14, t23 ↔ t24).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub enum Chart {
    Direct,
    Bank,
}

impl Chart {
    pub const ALL: [Self; 2] = [Self::Direct, Self::Bank];

    pub fn name(self) -> &'static str {
        match self {
            Self::Direct => "direct",
            Self::Bank => "bank",
        }
    }

    pub fn lines(self) -> [Propagator; 11] {
        let base = PaperFamily::PentaBox.propagators();
        match self {
            Self::Direct => base,
            Self::Bank => base.map(|p| {
                let [a, b, p1, p2, t, u] = p.coeff;
                Propagator {
                    mass: p.mass,
                    coeff: [a, b, p1, p2, u, t],
                }
            }),
        }
    }
}

#[derive(Debug, Serialize)]
pub struct GraphMap {
    pub chart: Chart,
    /// Native denominator powers on rho1…rho11 (zero beyond the eighth).
    pub powers: [usize; 11],
    /// Rows: native k and l as signed combinations of (kT,lT,p1,p2,pt,ptbar).
    pub native_in_t1: Transform,
    pub edges: Vec<MappedEdge>,
}

fn match_lines(chart: Chart, edges: &[(usize, Propagator)]) -> Option<GraphMap> {
    let mut groups: BTreeMap<Propagator, Vec<(usize, i16)>> = BTreeMap::new();
    for &(edge, p) in edges {
        let direction = p.coeff[..2].iter().copied().find(|&x| x != 0)?.signum();
        groups
            .entry(Propagator {
                mass: p.mass,
                coeff: p.coeff.map(|v| direction * v),
            })
            .or_default()
            .push((edge, direction));
    }
    let required = groups.keys().copied().collect::<Vec<_>>();
    if required.len() > T1_LINES || required.len() < 2 {
        return None;
    }
    let lines = chart.lines();
    let mapping = embed_subset(&required, &lines[..T1_LINES])?;
    let mut powers = [0; 11];
    let mut mapped = Vec::new();
    for (i, group) in groups.values().enumerate() {
        let slot = mapping.slots[i];
        powers[slot] = group.len();
        for &(edge, sign) in group {
            mapped.push(MappedEdge {
                edge,
                rho: slot + 1,
                sign: sign * mapping.signs[i],
            });
        }
    }
    mapped.sort_by_key(|e| e.edge);
    Some(GraphMap {
        chart,
        powers,
        native_in_t1: mapping.available_to_required,
        edges: mapped,
    })
}

/// The first chart in which every loop line of the graph is a T1 line.
///
/// Within the chart the lines are placed by the first embedding found; for
/// graphs with fewer than eight lines this can differ from the stage-2
/// membership's embedding of the same sector (D002, D006; see module docs).
pub fn map_graph(info: &TwoLoopGraphInfo) -> Result<Option<GraphMap>, String> {
    let edges = graph_propagators(info)?;
    Ok(Chart::ALL.into_iter().find_map(|c| match_lines(c, &edges)))
}

/// The graph in one given chart, if it embeds there.
pub fn map_graph_in(info: &TwoLoopGraphInfo, chart: Chart) -> Result<Option<GraphMap>, String> {
    Ok(match_lines(chart, &graph_propagators(info)?))
}

/// Exact inverse of a square rational matrix.
fn invert(m: Vec<Vec<Rational>>) -> Result<Vec<Vec<Rational>>, String> {
    let n = m.len();
    let mut a: Vec<Vec<Rational>> = m
        .into_iter()
        .enumerate()
        .map(|(i, mut row)| {
            row.extend((0..n).map(|j| Rational::from(u32::from(i == j))));
            row
        })
        .collect();
    for c in 0..n {
        let p = (c..n).find(|&r| a[r][c] != 0).ok_or("singular matrix")?;
        a.swap(c, p);
        let inv = Rational::from(1) / a[c][c].clone();
        for v in a[c].iter_mut() {
            *v *= &inv;
        }
        for r in 0..n {
            if r != c && a[r][c] != 0 {
                let f = a[r][c].clone();
                for j in 0..2 * n {
                    let t = Rational::from(&f * &a[c][j]);
                    a[r][j] -= t;
                }
            }
        }
    }
    Ok(a.into_iter().map(|row| row[n..].to_vec()).collect())
}

/// Ring images of one chart at one point.
pub struct ChartData<E> {
    pub chart: Chart,
    pub lines: [Propagator; 11],
    minv: Vec<Vec<E>>,
    constants: Vec<E>,
    ginv: Vec<Vec<E>>,
    momenta: [[E; 4]; 5],
    /// 0: only kT, 1: only lT, 2: both.
    pub groups: [u8; 11],
}

fn shift_vector<R: Ring>(r: &R, p: &[[R::E; 4]; 5], c: &Coeff) -> [R::E; 4] {
    std::array::from_fn(|mu| {
        (0..4).fold(r.zero(), |acc, j| {
            if c[2 + j] == 0 {
                acc
            } else {
                r.add(&acc, &r.scale_i64(&p[j][mu], i64::from(c[2 + j])))
            }
        })
    })
}

fn mass_squared<R: Ring>(r: &R, m: Mass, mh2: &R::E) -> R::E {
    match m {
        Mass::Zero => r.zero(),
        Mass::Top => r.one(),
        Mass::Higgs => mh2.clone(),
    }
}

impl<E: Clone> ChartData<E> {
    pub fn new<R: Ring<E = E>>(
        r: &R,
        chart: Chart,
        point: &ExactPoint,
        data: &ExactPointData<R>,
    ) -> Result<Self, String> {
        let lines = chart.lines();
        let m = lines
            .iter()
            .map(|p| p.loop_coefficients().iter().map(|&v| Rational::from(v)).collect())
            .collect();
        let minv = invert(m)?
            .iter()
            .map(|row| row.iter().map(|q| r.rational(q)).collect::<Result<Vec<_>, _>>())
            .collect::<Result<Vec<_>, _>>()?;
        let constants = lines
            .iter()
            .map(|p| {
                let q = shift_vector(r, &data.momenta, &p.coeff);
                r.sub(&minkowski(r, &q, &q), &mass_squared(r, p.mass, &data.mh2))
            })
            .collect();
        let gram = point.gram().map(|row| row.to_vec()).to_vec();
        let ginv = invert(gram)?
            .iter()
            .map(|row| row.iter().map(|q| r.rational(q)).collect::<Result<Vec<_>, _>>())
            .collect::<Result<Vec<_>, _>>()?;
        let groups = lines.map(|p| match (p.coeff[0] != 0, p.coeff[1] != 0) {
            (true, false) => 0,
            (false, true) => 1,
            _ => 2,
        });
        Ok(Self {
            chart,
            lines,
            minv,
            constants,
            ginv,
            momenta: data.momenta.clone(),
            groups,
        })
    }

    /// k², 2k·l, l², 2k·p_j, 2l·p_j of the T1 loops at inverse propagators ρ.
    pub fn scalars<R: Ring<E = E>>(&self, r: &R, rho: &[E; 11]) -> [E; 11] {
        let shifted: Vec<E> = rho.iter().zip(&self.constants).map(|(a, c)| r.sub(a, c)).collect();
        std::array::from_fn(|i| {
            self.minv[i]
                .iter()
                .zip(&shifted)
                .fold(r.zero(), |acc, (m, x)| r.mul_add(&acc, m, x))
        })
    }

    /// D-dimensional T1 loop momenta (kT, lT) with the inverse propagators ρ.
    pub fn t1_momenta<R: Ring<E = E>>(
        &self,
        r: &R,
        rho: &[E; 11],
        d: usize,
    ) -> Result<(Vec<E>, Vec<E>), String> {
        let s = self.scalars(r, rho);
        let half = r.rational(&Rational::from((1, 2)))?;
        let four = |offset: usize| -> [E; 4] {
            let dots: Vec<E> = (0..4).map(|j| r.mul(&s[offset + j], &half)).collect();
            let c: Vec<E> = (0..4)
                .map(|i| {
                    (0..4).fold(r.zero(), |acc, j| r.mul_add(&acc, &self.ginv[i][j], &dots[j]))
                })
                .collect();
            std::array::from_fn(|mu| {
                (0..4).fold(r.zero(), |acc, i| r.mul_add(&acc, &c[i], &self.momenta[i][mu]))
            })
        };
        let (k4, l4) = (four(3), four(7));
        let mu11 = r.sub(&minkowski(r, &k4, &k4), &s[0]);
        let mu12 = r.sub(&minkowski(r, &k4, &l4), &r.mul(&s[1], &half));
        let mu22 = r.sub(&minkowski(r, &l4, &l4), &s[2]);
        let (kx, lx) = realize_transverse(r, &mu11, &mu12, &mu22)?;
        let mut k = vec![r.zero(); d];
        let mut l = vec![r.zero(); d];
        k[..4].clone_from_slice(&k4);
        l[..4].clone_from_slice(&l4);
        k[4..6].clone_from_slice(&kx);
        l[4..6].clone_from_slice(&lx);
        Ok((k, l))
    }

    /// Inverse propagators of D-dimensional T1 loop momenta.
    pub fn rho<R: Ring<E = E>>(&self, r: &R, k: &[E], l: &[E], mh2: &E) -> [E; 11] {
        std::array::from_fn(|j| {
            let p = &self.lines[j];
            let shift = shift_vector(r, &self.momenta, &p.coeff);
            let q: Vec<E> = (0..k.len())
                .map(|mu| {
                    let mut v = r.add(
                        &r.scale_i64(&k[mu], i64::from(p.coeff[0])),
                        &r.scale_i64(&l[mu], i64::from(p.coeff[1])),
                    );
                    if mu < 4 {
                        v = r.add(&v, &shift[mu]);
                    }
                    v
                })
                .collect();
            r.sub(&minkowski(r, &q, &q), &mass_squared(r, p.mass, mh2))
        })
    }

    /// T1 loop momenta from native loop momenta (the inverse chart map).
    pub fn t1_from_native<R: Ring<E = E>>(
        &self,
        r: &R,
        map: &GraphMap,
        k: &[E],
        l: &[E],
    ) -> Result<(Vec<E>, Vec<E>), String> {
        let [a, b] = &map.native_in_t1.new_from_native;
        let det = i64::from(a[0]) * i64::from(b[1]) - i64::from(a[1]) * i64::from(b[0]);
        if det.abs() != 1 {
            return Err("chart map is not unimodular".into());
        }
        let (sa, sb) = (
            shift_vector(r, &self.momenta, a),
            shift_vector(r, &self.momenta, b),
        );
        let unshift = |v: &[E], s: &[E; 4]| -> Vec<E> {
            v.iter()
                .enumerate()
                .map(|(mu, x)| if mu < 4 { r.sub(x, &s[mu]) } else { x.clone() })
                .collect()
        };
        let (k0, l0) = (unshift(k, &sa), unshift(l, &sb));
        let comb = |x: i64, y: i64| -> Vec<E> {
            k0.iter()
                .zip(&l0)
                .map(|(p, q)| r.add(&r.scale_i64(p, x * det), &r.scale_i64(q, y * det)))
                .collect()
        };
        Ok((
            comb(i64::from(b[1]), -i64::from(a[1])),
            comb(-i64::from(b[0]), i64::from(a[0])),
        ))
    }

    /// Native loop momenta from T1 loop momenta.
    pub fn native<R: Ring<E = E>>(&self, r: &R, map: &GraphMap, k: &[E], l: &[E]) -> (Vec<E>, Vec<E>) {
        let row = |c: &Coeff| -> Vec<E> {
            let shift = shift_vector(r, &self.momenta, c);
            (0..k.len())
                .map(|mu| {
                    let mut v = r.add(
                        &r.scale_i64(&k[mu], i64::from(c[0])),
                        &r.scale_i64(&l[mu], i64::from(c[1])),
                    );
                    if mu < 4 {
                        v = r.add(&v, &shift[mu]);
                    }
                    v
                })
                .collect()
        };
        let [a, b] = &map.native_in_t1.new_from_native;
        (row(a), row(b))
    }
}

/// Two transverse vectors with Euclidean products μ11, μ12, μ22.
fn realize_transverse<R: Ring>(
    r: &R,
    m11: &R::E,
    m12: &R::E,
    m22: &R::E,
) -> Result<([R::E; 2], [R::E; 2]), String> {
    let one_sided = |a2: &R::E, ab: &R::E, b2: &R::E| -> Result<([R::E; 2], [R::E; 2]), String> {
        let a = r.sqrt_real(a2)?;
        let b = r.div(ab, &a)?;
        let c = r.sqrt_real(&r.sub(b2, &r.mul(&b, &b)))?;
        Ok(([a, r.zero()], [b, c]))
    };
    if !r.is_zero(m11) {
        one_sided(m11, m12, m22)
    } else if !r.is_zero(m22) {
        let (l, k) = one_sided(m22, m12, m11)?;
        Ok((k, l))
    } else {
        // Two null vectors with product μ12: k = (1, i), l = μ12 (1, −i)/2.
        let i = r.imaginary_unit();
        let h = r.div(m12, &r.int(2))?;
        Ok(([r.one(), i.clone()], [h.clone(), r.neg(&r.mul(&h, &i))]))
    }
}

/// Native-loop ranks in the T1 loops: total, kT, lT.
pub fn t1_ranks(graph: &ExactGraph, map: &GraphMap) -> Result<[usize; 3], String> {
    let [a, b] = map.native_in_t1.new_from_native;
    let with = |i: usize| -> BTreeSet<usize> {
        graph
            .info
            .edges
            .iter()
            .filter(|e| {
                let c = i32::from(e.loops[0]) * i32::from(a[i]) + i32::from(e.loops[1]) * i32::from(b[i]);
                match i {
                    2 => e.loops != [0; 2],
                    _ => c != 0,
                }
            })
            .map(|e| e.edge)
            .collect()
    };
    Ok([
        graph.root_degree(&with(2))?,
        graph.root_degree(&with(0))?,
        graph.root_degree(&with(1))?,
    ])
}

/// Words w with (#kT lines + #mixed) ≤ rk, (#lT lines + #mixed) ≤ rl and
/// total ≤ r. Every scalar product has degree at least one in its loops, so
/// this lower set contains the support of the numerator in ρ.
pub fn rho_sites(groups: &[u8; 11], [total, rk, rl]: [usize; 3]) -> Vec<[u8; 11]> {
    fn go(
        axis: usize,
        groups: &[u8; 11],
        left: [usize; 3],
        word: &mut [u8; 11],
        out: &mut Vec<[u8; 11]>,
    ) {
        if axis == 11 {
            out.push(*word);
            return;
        }
        let g = groups[axis];
        let mut cap = left[0];
        if g != 1 {
            cap = cap.min(left[1]);
        }
        if g != 0 {
            cap = cap.min(left[2]);
        }
        for n in 0..=cap {
            word[axis] = n as u8;
            let mut next = left;
            next[0] -= n;
            if g != 1 {
                next[1] -= n;
            }
            if g != 0 {
                next[2] -= n;
            }
            go(axis + 1, groups, next, word, out);
        }
        word[axis] = 0;
    }
    let mut out = Vec::new();
    go(0, groups, [total, rk, rl], &mut [0; 11], &mut out);
    out
}

/// Interpolation node n on a ρ axis.
pub fn rho_node(axis: usize, n: u8) -> Rational {
    Rational::from(i64::from(n) + 1 + axis as i64)
}

/// Sampling coordinates Y, linear in ρ: in each loop group one base line
/// (a square, weight 2 in its loop) and differences of the other lines with
/// the base (linear in the loop, weight 1); the mixed line minus both bases
/// (2kT·lT plus linear terms, weight (1, 1)).
pub struct YBasis {
    pub groups: [u8; 11],
    pub base: [usize; 2],
    /// (kT weight, lT weight) per Y coordinate.
    pub weights: [[usize; 2]; 11],
}

impl YBasis {
    pub fn new(groups: [u8; 11]) -> Result<Self, String> {
        let base = [0u8, 1].map(|g| groups.iter().position(|&x| x == g));
        let [Some(bk), Some(bl)] = base else {
            return Err("a chart needs lines of each single loop".into());
        };
        let weights = std::array::from_fn(|j| match groups[j] {
            0 if j == bk => [2, 0],
            0 => [1, 0],
            1 if j == bl => [0, 2],
            1 => [0, 1],
            _ => [1, 1],
        });
        Ok(Self {
            groups,
            base: [bk, bl],
            weights,
        })
    }

    pub fn rho<R: Ring>(&self, r: &R, y: &[R::E; 11]) -> [R::E; 11] {
        let [bk, bl] = self.base;
        std::array::from_fn(|j| match self.groups[j] {
            0 if j == bk => y[j].clone(),
            0 => r.add(&y[j], &y[bk]),
            1 if j == bl => y[j].clone(),
            1 => r.add(&y[j], &y[bl]),
            _ => r.add(&r.add(&y[j], &y[bk]), &y[bl]),
        })
    }

    pub fn y<R: Ring>(&self, r: &R, rho: &[R::E; 11]) -> [R::E; 11] {
        let [bk, bl] = self.base;
        std::array::from_fn(|j| match self.groups[j] {
            0 if j == bk => rho[j].clone(),
            0 => r.sub(&rho[j], &rho[bk]),
            1 if j == bl => rho[j].clone(),
            1 => r.sub(&rho[j], &rho[bl]),
            _ => r.sub(&r.sub(&rho[j], &rho[bk]), &rho[bl]),
        })
    }

    /// Monomials with weighted kT degree ≤ rk, lT degree ≤ rl, total ≤ r.
    pub fn sites(&self, [total, rk, rl]: [usize; 3]) -> Vec<[u8; 11]> {
        fn go(
            axis: usize,
            w: &[[usize; 2]; 11],
            left: [usize; 3],
            word: &mut [u8; 11],
            out: &mut Vec<[u8; 11]>,
        ) {
            if axis == 11 {
                out.push(*word);
                return;
            }
            let [a, b] = w[axis];
            let mut n = 0;
            loop {
                let need = [n * (a + b), n * a, n * b];
                if need.iter().zip(&left).any(|(x, y)| x > y) {
                    break;
                }
                word[axis] = n as u8;
                go(
                    axis + 1,
                    w,
                    [left[0] - need[0], left[1] - need[1], left[2] - need[2]],
                    word,
                    out,
                );
                n += 1;
            }
            word[axis] = 0;
        }
        let mut out = Vec::new();
        go(0, &self.weights, [total, rk, rl], &mut [0; 11], &mut out);
        out
    }
}

pub struct GraphTable<E> {
    /// Coefficients of Π ρ^w at ε^0, ε^1, ε^2.
    pub words: BTreeMap<[u8; 11], [E; 3]>,
    pub powers: [usize; 11],
    pub ranks: [usize; 3],
    /// Network samples per spin dimension.
    pub sites: usize,
}

impl<E: Clone> GraphTable<E> {
    /// Scalar requests: indices a = n − w.
    pub fn requests(&self) -> impl Iterator<Item = ([i32; 11], &[E; 3])> + '_ {
        self.words.iter().map(|(w, c)| {
            (
                std::array::from_fn(|j| self.powers[j] as i32 - i32::from(w[j])),
                c,
            )
        })
    }
}

/// Values of f at every site, in parallel, on at most eight threads (a
/// larger `threads` is silently capped at 8).
fn parallel_map<T: Send, E: Send>(
    items: &[T],
    threads: usize,
    f: impl Fn(&T) -> Result<E, String> + Sync,
) -> Result<Vec<E>, String>
where
    T: Sync,
{
    let threads = threads.clamp(1, 8);
    let chunk = items.len().div_ceil(threads).max(1);
    let parts: Vec<Result<Vec<E>, String>> = std::thread::scope(|s| {
        let handles: Vec<_> = items
            .chunks(chunk)
            .map(|c| s.spawn(|| c.iter().map(&f).collect::<Result<Vec<E>, String>>()))
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().unwrap_or_else(|_| Err("a sampling thread panicked".into())))
            .collect()
    });
    let mut out = Vec::with_capacity(items.len());
    for p in parts {
        out.extend(p?);
    }
    Ok(out)
}

/// The numerator of one graph as an exact polynomial in the chart's ρ.
/// Sampling uses at most eight threads (`threads` is capped at 8).
pub fn graph_table<R: Ring>(
    r: &R,
    bind: &ExactBinding<'_, R>,
    map: &GraphMap,
    chart: &ChartData<R::E>,
    threads: usize,
) -> Result<GraphTable<R::E>, String> {
    let ranks = t1_ranks(bind.graph, map)?;
    let basis = YBasis::new(chart.groups)?;
    // 1. Sample the network on the weighted grid in Y and interpolate.
    let ysites = basis.sites(ranks);
    let ynodes = NodeTable::with_nodes(r, &ysites, rho_node)?;
    let mut fits = Vec::new();
    for dim in 0..3 {
        let d = SPIN_DIMENSIONS[dim];
        let values = parallel_map(&ysites, threads, |w| {
            let y: [R::E; 11] = std::array::from_fn(|i| ynodes.value(i, w[i]).clone());
            let rho = basis.rho(r, &y);
            let (kt, lt) = chart.t1_momenta(r, &rho, d)?;
            let (k, l) = chart.native(r, map, &kt, &lt);
            bind.value(dim, &k, &l)
        })?;
        let mut values: BTreeMap<[u8; 11], R::E> = ysites.iter().copied().zip(values).collect();
        interpolate_lower_set(r, &mut values, &ysites, &ynodes);
        fits.push(values);
    }
    let q: BTreeMap<[u8; 11], [R::E; 3]> = ysites
        .iter()
        .map(|w| (*w, epsilon_coefficients(r, [&fits[0][w], &fits[1][w], &fits[2][w]])))
        .filter(|(_, e)| !e.iter().all(|x| r.is_zero(x)))
        .collect();
    // 2. Re-expand in monomials of ρ on the count-bounded lower set.
    let sites = rho_sites(&chart.groups, ranks);
    let nodes = NodeTable::with_nodes(r, &sites, rho_node)?;
    let at = parallel_map(&sites, threads, |w| {
        let rho: [R::E; 11] = std::array::from_fn(|i| nodes.value(i, w[i]).clone());
        Ok(evaluate_polynomial(r, &q, &basis.y(r, &rho)))
    })?;
    let mut words = BTreeMap::new();
    let mut per_eps = Vec::new();
    for e in 0..3 {
        let mut values: BTreeMap<[u8; 11], R::E> =
            sites.iter().copied().zip(at.iter().map(|v| v[e].clone())).collect();
        interpolate_lower_set(r, &mut values, &sites, &nodes);
        per_eps.push(values);
    }
    for w in &sites {
        let e = [0, 1, 2].map(|i| per_eps[i][w].clone());
        if !e.iter().all(|x| r.is_zero(x)) {
            words.insert(*w, e);
        }
    }
    Ok(GraphTable {
        words,
        powers: map.powers,
        ranks,
        sites: ysites.len(),
    })
}

/// A polynomial with ε^0..2 coefficients at a point, all three powers.
pub fn evaluate_polynomial<R: Ring>(
    r: &R,
    poly: &BTreeMap<[u8; 11], [R::E; 3]>,
    x: &[R::E; 11],
) -> [R::E; 3] {
    let mut max = [0u8; 11];
    for w in poly.keys() {
        for i in 0..11 {
            max[i] = max[i].max(w[i]);
        }
    }
    let powers: Vec<Vec<R::E>> = (0..11)
        .map(|i| {
            let mut v = vec![r.one()];
            for n in 1..=usize::from(max[i]) {
                v.push(r.mul(&v[n - 1], &x[i]));
            }
            v
        })
        .collect();
    let mut out = [r.zero(), r.zero(), r.zero()];
    for (w, c) in poly {
        let mut m = r.one();
        for (i, &n) in w.iter().enumerate() {
            if n > 0 {
                m = r.mul(&m, &powers[i][usize::from(n)]);
            }
        }
        for (o, ci) in out.iter_mut().zip(c) {
            *o = r.mul_add(o, &m, ci);
        }
    }
    out
}

/// Σ_w c_w(ε) Π ρ^w.
pub fn evaluate_words<R: Ring>(
    r: &R,
    words: &BTreeMap<[u8; 11], [R::E; 3]>,
    rho: &[R::E; 11],
    eps: &R::E,
) -> R::E {
    let mut out = r.zero();
    for (w, c) in words {
        let mut m = r.one();
        for (i, &n) in w.iter().enumerate() {
            if n > 0 {
                m = r.mul(&m, &r.pow(&rho[i], u32::from(n)));
            }
        }
        let ce = r.add(&c[0], &r.mul(eps, &r.add(&c[1], &r.mul(eps, &c[2]))));
        out = r.mul_add(&out, &m, &ce);
    }
    out
}

/// Σ_a C_a(ε) Π ρ^(−a), the integrand of a scalar-request table.
pub fn evaluate_requests<R: Ring>(
    r: &R,
    table: &BTreeMap<[i32; 11], [R::E; 3]>,
    rho: &[R::E; 11],
    eps: &R::E,
) -> Result<R::E, String> {
    let inv: Vec<R::E> = rho.iter().map(|x| r.inv(x)).collect::<Result<_, _>>()?;
    let mut out = r.zero();
    for (a, c) in table {
        let mut m = r.one();
        for (j, &n) in a.iter().enumerate() {
            if n > 0 {
                m = r.mul(&m, &r.pow(&inv[j], n as u32));
            } else if n < 0 {
                m = r.mul(&m, &r.pow(&rho[j], (-n) as u32));
            }
        }
        let ce = r.add(&c[0], &r.mul(eps, &r.add(&c[1], &r.mul(eps, &c[2]))));
        out = r.mul_add(&out, &m, &ce);
    }
    Ok(out)
}

/// Add a graph table into a family request table with a rational weight.
pub fn accumulate<R: Ring>(
    r: &R,
    family: &mut BTreeMap<[i32; 11], [R::E; 3]>,
    table: &GraphTable<R::E>,
    weight: &R::E,
) {
    for (a, c) in table.requests() {
        let entry = family
            .entry(a)
            .or_insert_with(|| [r.zero(), r.zero(), r.zero()]);
        for (e, x) in entry.iter_mut().zip(c) {
            *e = r.mul_add(e, weight, x);
        }
    }
}
