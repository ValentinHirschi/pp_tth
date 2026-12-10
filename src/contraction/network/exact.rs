//! Exact evaluation of a compiled graph network in any `Ring`, with the
//! external wavefunctions replaced by the exact Born density.
//!
//! The compiled nodes, axis sizes and contraction offsets are those of the
//! binary64 network. Only the leaf values and the scalar arithmetic differ:
//! numeric leaves use the exact Gaussian rationals of the native atoms, the
//! Clifford, SU(3) generator and structure-constant tables are rebuilt in the
//! ring (with an image of √3), and the four external ports read the Born
//! density ρ^p of the current colour pivot.
use super::{Network, Node, NodeId, Op, SamplingPlan, Space, Step, strides};
use crate::contraction::algebra::{Clifford, TensorLeaf};
use crate::exact::{born::Tensor4, field::Ring};
use rug::Rational;
use std::sync::Arc;
use symbolica::{atom::AtomView, coefficient::CoefficientView};

/// Exact value of a numeric atom as (real, imaginary) rationals.
pub(in crate::contraction) fn gaussian_rational(
    x: AtomView<'_>,
) -> Result<(Rational, Rational), String> {
    let AtomView::Num(n) = x else {
        return Err(format!("expected a number, found {x}"));
    };
    let parse = |s: String| s.parse::<Rational>().map_err(|e| format!("{s}: {e}"));
    match n.get_coeff_view() {
        CoefficientView::Natural(nr, dr, ni, di) => {
            Ok((Rational::from((nr, dr)), Rational::from((ni, di))))
        }
        CoefficientView::Large(re, im) => {
            Ok((parse(re.to_rat().to_string())?, parse(im.to_rat().to_string())?))
        }
        _ => Err(format!("numeric leaf {x} is not a Gaussian rational")),
    }
}

/// Constant tables of one spin dimension in a ring.
pub struct ExactConstants<E> {
    dim: usize,
    spin: usize,
    gamma: Vec<E>,
    generator: Vec<E>,
    structure: Vec<E>,
    inv_copies: E,
    inv_copies2: E,
}

fn exact_c64<R: Ring>(r: &R, z: crate::amplitude::C64) -> Result<R::E, String> {
    let q = |x: f64| -> Result<Rational, String> {
        if x.fract() != 0. || x.abs() > 1e15 {
            return Err(format!("numeric leaf {x} has no recorded exact value"));
        }
        Ok(Rational::from(x as i64))
    };
    r.gauss(&q(z.re)?, &q(z.im)?)
}

/// T^a = λ^a/2 with the exact image of `amplitude::colour_generator`.
fn generator_table<R: Ring>(r: &R) -> Result<Vec<R::E>, String> {
    let half = r.rational(&Rational::from((1, 2)))?;
    let ihalf = r.gauss(&Rational::new(), &Rational::from((1, 2)))?;
    let sqrt3 = r.sqrt_real(&r.int(3))?;
    let t8 = r.mul(&sqrt3, &r.rational(&Rational::from((1, 6)))?);
    let mut t = vec![r.zero(); 72];
    let mut set = |a: usize, i: usize, j: usize, v: R::E| t[(a * 3 + i) * 3 + j] = v;
    for (a, i, j) in [(0, 0, 1), (0, 1, 0), (3, 0, 2), (3, 2, 0), (5, 1, 2), (5, 2, 1), (2, 0, 0)] {
        set(a, i, j, half.clone());
    }
    set(2, 1, 1, r.neg(&half));
    for (a, i, j) in [(1, 0, 1), (4, 0, 2), (6, 1, 2)] {
        set(a, i, j, r.neg(&ihalf));
    }
    for (a, i, j) in [(1, 1, 0), (4, 2, 0), (6, 2, 1)] {
        set(a, i, j, ihalf.clone());
    }
    set(7, 0, 0, t8.clone());
    set(7, 1, 1, t8.clone());
    set(7, 2, 2, r.neg(&r.add(&t8, &t8)));
    Ok(t)
}

impl<E: Clone> ExactConstants<E> {
    pub fn new<R: Ring<E = E>>(r: &R, c: &Clifford) -> Result<Self, String> {
        let mut gamma = Vec::with_capacity(c.dim * c.spin * c.spin);
        for mu in 0..c.dim {
            for a in 0..c.spin {
                for b in 0..c.spin {
                    gamma.push(exact_c64(r, c.element(mu, a, b))?);
                }
            }
        }
        let generator = generator_table(r)?;
        let g = |a: usize, i: usize, j: usize| &generator[(a * 3 + i) * 3 + j];
        let mut structure = Vec::with_capacity(512);
        let minus_two_i = r.gauss(&Rational::new(), &Rational::from(-2))?;
        for a in 0..8 {
            for b in 0..8 {
                for cc in 0..8 {
                    let mut trace = r.zero();
                    for i in 0..3 {
                        for j in 0..3 {
                            for k in 0..3 {
                                let comm = r.sub(&r.mul(g(a, i, j), g(b, j, k)), &r.mul(g(b, i, j), g(a, j, k)));
                                trace = r.add(&trace, &r.mul(&comm, g(cc, k, i)));
                            }
                        }
                    }
                    structure.push(r.mul(&trace, &minus_two_i));
                }
            }
        }
        let inv_copies = r.inv(&r.int(c.copies as i64))?;
        Ok(Self {
            dim: c.dim,
            spin: c.spin,
            gamma,
            generator,
            structure,
            inv_copies2: r.mul(&inv_copies, &inv_copies),
            inv_copies,
        })
    }
}

#[derive(Clone, Copy)]
pub struct ExactInputs<'a, E> {
    pub momenta: &'a [[E; 4]; 5],
    pub edges: &'a [Vec<E>],
    pub colours: [usize; 4],
    pub density: &'a Tensor4<E>,
    pub constants: &'a ExactConstants<E>,
}

pub struct ExactCache<E> {
    cells: Vec<Arc<[E]>>,
}

impl Network {
    fn exact_leaf<R: Ring>(
        &self,
        r: &R,
        node: NodeId,
        leaf: &TensorLeaf,
        slots: &[usize],
        index: &[usize],
        input: &ExactInputs<'_, R::E>,
    ) -> Result<R::E, String> {
        let k = input.constants;
        Ok(match leaf {
            TensorLeaf::Number(z) => match self.exact_numbers.get(&node) {
                Some((re, im)) => r.gauss(re, im)?,
                None => exact_c64(r, *z)?,
            },
            TensorLeaf::TopMass => r.one(),
            TensorLeaf::Momentum(m) => input.momenta[*m]
                .get(index[0])
                .cloned()
                .unwrap_or_else(|| r.zero()),
            TensorLeaf::Edge(e) => input.edges[*e][index[0]].clone(),
            TensorLeaf::Metric(lorentz) => {
                if index[0] != index[1] {
                    r.zero()
                } else if *lorentz && index[0] > 0 {
                    r.int(-1)
                } else {
                    r.one()
                }
            }
            TensorLeaf::Gamma => k.gamma[(index[2] * k.spin + index[0]) * k.spin + index[1]].clone(),
            TensorLeaf::Generator => k.generator[(index[0] * 3 + index[2]) * 3 + index[1]].clone(),
            TensorLeaf::Structure => r.neg(&k.structure[(index[0] * 8 + index[1]) * 8 + index[2]]),
            TensorLeaf::ColourState => r.one(),
            TensorLeaf::Density => {
                let gg = self.axes[slots[2]].space == Space::Lorentz;
                if gg {
                    if index[0] / 4 != index[1] / 4 || index[2] >= 4 || index[3] >= 4 {
                        return Ok(r.zero());
                    }
                    r.mul(
                        input.density.get([index[0] % 4, index[1] % 4, index[2], index[3]]),
                        &k.inv_copies,
                    )
                } else {
                    if index[0] / 4 != index[1] / 4 || index[2] / 4 != index[3] / 4 {
                        return Ok(r.zero());
                    }
                    r.mul(
                        input.density.get([index[0] % 4, index[1] % 4, index[2] % 4, index[3] % 4]),
                        &k.inv_copies2,
                    )
                }
            }
            TensorLeaf::FermionPair(..)
            | TensorLeaf::Polarization(_)
            | TensorLeaf::EvanescentBorn(_) => {
                return Err("helicity external leaf in an exact density network".into());
            }
        })
    }

    fn exact_cell<R: Ring>(
        &self,
        r: &R,
        id: NodeId,
        n: &Node,
        input: &ExactInputs<'_, R::E>,
        data: &[Arc<[R::E]>],
    ) -> Result<Arc<[R::E]>, String> {
        let values: Vec<R::E> = match &n.op {
            Op::Leaf(leaf, slots) => {
                let shape = self.shape(&n.axes);
                let st = strides(&shape);
                let positions: Vec<_> = slots
                    .iter()
                    .map(|k| n.axes.binary_search(k).unwrap())
                    .collect();
                let mut d = vec![0; slots.len()];
                let total: usize = shape.iter().product();
                let mut out = Vec::with_capacity(total);
                for i in 0..total {
                    for (j, (&a, &pos)) in slots.iter().zip(&positions).enumerate() {
                        let slot = self.axes[a];
                        d[j] = match (slot.space, slot.leg) {
                            (Space::Fund | Space::Adj, Some(leg)) => input.colours[leg],
                            _ => (i / st[pos]) % shape[pos],
                        };
                    }
                    out.push(self.exact_leaf(r, id, leaf, slots, &d, input)?);
                }
                out
            }
            Op::Sum(ns) => {
                let mut v = data[ns[0]].to_vec();
                for &a in &ns[1..] {
                    for (o, x) in v.iter_mut().zip(data[a].iter()) {
                        *o = r.add(o, x);
                    }
                }
                v
            }
            Op::Contract(a, b, plan) => {
                let (da, db) = (&data[*a], &data[*b]);
                plan.free
                    .iter()
                    .map(|&(x, y)| {
                        let mut acc = r.zero();
                        for &(l, rr, s) in &plan.summed {
                            let p = r.mul(&da[x + l], &db[y + rr]);
                            acc = if s < 0. { r.sub(&acc, &p) } else { r.add(&acc, &p) };
                        }
                        acc
                    })
                    .collect()
            }
            Op::Power(a, n) => {
                let base = data[*a][0].clone();
                let mut out = r.pow(&base, n.unsigned_abs());
                if *n < 0 {
                    out = r.inv(&out)?;
                }
                vec![out]
            }
        };
        Ok(Arc::from(values))
    }

    /// Loop-independent cells that feed a loop-dependent operation.
    pub(in crate::contraction) fn exact_prepare<R: Ring>(
        &self,
        r: &R,
        root: NodeId,
        input: &ExactInputs<'_, R::E>,
        degrees: &[u8],
    ) -> Result<ExactCache<R::E>, String> {
        let empty: Arc<[R::E]> = Arc::from(Vec::new());
        let mut data: Vec<Arc<[R::E]>> = vec![empty.clone(); self.nodes.len()];
        let mut save = vec![false; self.nodes.len()];
        let mut live = vec![false; self.nodes.len()];
        live[root] = true;
        for (i, n) in self.nodes.iter().enumerate().rev() {
            if live[i] {
                n.op.sources(|j| live[j] = true);
            }
        }
        for (k, n) in self.nodes.iter().enumerate() {
            if !live[k] {
                continue;
            }
            if degrees[k] == 0 {
                data[k] = self.exact_cell(r, k, n, input, &data)?;
            } else {
                n.op.sources(|i| {
                    if degrees[i] == 0 {
                        save[i] = true;
                    }
                });
            }
        }
        save[root] = degrees[root] == 0;
        for (cell, keep) in data.iter_mut().zip(save) {
            if !keep {
                *cell = empty.clone();
            }
        }
        Ok(ExactCache { cells: data })
    }

    fn exact_stage<R: Ring>(
        &self,
        r: &R,
        steps: &[Step],
        input: &ExactInputs<'_, R::E>,
        data: &mut [Arc<[R::E]>],
    ) -> Result<(), String> {
        let empty: Arc<[R::E]> = Arc::from(Vec::new());
        for step in steps {
            data[step.node] = self.exact_cell(r, step.node, &self.nodes[step.node], input, data)?;
            for &j in &step.release {
                data[j] = empty.clone();
            }
        }
        Ok(())
    }

    /// Scalar root value at each colour pivot. `pivots` pairs each pivot's
    /// inputs (colours and density) with its prepared static cache.
    pub(in crate::contraction) fn exact_sample<R: Ring>(
        &self,
        r: &R,
        plan: &SamplingPlan,
        pivots: &[(ExactInputs<'_, R::E>, &ExactCache<R::E>)],
    ) -> Result<Vec<R::E>, String> {
        if !self.nodes[plan.root].axes.is_empty() {
            return Err(format!(
                "uncontracted ports {:?} in a density network",
                self.nodes[plan.root].axes
            ));
        }
        let (first, cache) = pivots.first().ok_or("missing colour pivots")?;
        if first.constants.dim != self.clifford.dim {
            return Err("exact constants of another spin dimension".into());
        }
        let mut shared = cache.cells.clone();
        self.exact_stage(r, &plan.shared, first, &mut shared)?;
        let mut out = Vec::with_capacity(pivots.len());
        for (input, cache) in pivots {
            let mut data = cache.cells.clone();
            for &j in &plan.shared_inputs {
                data[j] = shared[j].clone();
            }
            self.exact_stage(r, &plan.per_colour, input, &mut data)?;
            let root = data[plan.root].first().cloned();
            // A loop-independent root is kept in the static cache.
            out.push(match root {
                Some(v) => v,
                None => cache.cells[plan.root]
                    .first()
                    .cloned()
                    .ok_or("empty density root")?,
            });
        }
        Ok(out)
    }

}
