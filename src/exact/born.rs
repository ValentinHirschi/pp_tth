//! Exact Born spin and colour density.
//!
//! The existing Born projection is S = Σ_h Σ_ij G_ij conj(B_i(h)) A_j(h), with
//! the hand-coded Born vectors of `amplitude::{GgBorn, QqBorn}` (top units,
//! unit couplings) and the HEPKit external wavefunctions. Since A(h) is
//! multilinear in the external wavefunctions E_h, the helicity sum can be
//! moved onto the external ports:
//!
//!   ρ_i[ports'] = Σ_h conj(B_i(h)) E_h[ports']
//!              = Σ_ports conj(B_i^open[ports]) Π_legs W_leg[port, port'],
//!
//! with the open Born tensor B^open (the Born evaluated on basis
//! wavefunctions) and the helicity sums W_leg = Σ_h conj(e_h) ⊗ e_h:
//!
//!   ū(pt):    W[r,r'] = [γ⁰(p̸t+m)]_{r r'}
//!   v(pt̄):    W[s,s'] = [(p̸t̄−m)γ⁰]_{s' s}
//!   u(p1):    W[a,a'] = [p̸1 γ⁰]_{a' a}
//!   v̄(p2):    W[b,b'] = [γ⁰ p̸2]_{b b'}
//!   ε(p1,p2): W^{μμ'} = −g^{μμ'} + (p1^μ p2^μ' + p2^μ p1^μ')/(p1·p2)
//!
//! (the gluon states are transverse to both beams, ε⁰ = 0 in the beam frame).
//! The conjugate open tensor is the same multilinear expression with the
//! complex constants conjugated (i → −i in γ²) at real momenta; this holds as
//! a polynomial identity and therefore in every ring image.
//!
//! The colour decomposition of the graph pivots is folded in: the graph
//! value at colour pivot p is contracted with ρ^p = Σ_i c_{ip} ρ_i,
//! c_{ip} = Σ_j G_ij D_jp, where D is the pivot-to-basis map of
//! `contraction::decompose`.

use super::field::Ring;
use super::point::minkowski;
use crate::families::Channel;
use rug::Rational;

/// A 4×4×4×4 tensor, index order as listed for the channel:
/// gg: (ū_t r, v_t̄ s, ε1 μ, ε2 ν); qq̄: (u_q a, v̄_q̄ b, ū_t r, v_t̄ s).
#[derive(Clone, Debug)]
pub struct Tensor4<E> {
    pub data: Vec<E>,
}

impl<E: Clone> Tensor4<E> {
    pub fn get(&self, i: [usize; 4]) -> &E {
        &self.data[((i[0] * 4 + i[1]) * 4 + i[2]) * 4 + i[3]]
    }
}

type Spinor<E> = [E; 4];

struct Dirac<'a, R: Ring> {
    r: &'a R,
    conj: bool,
}

impl<'a, R: Ring> Dirac<'a, R> {
    /// Contravariant chiral-basis γ^μ acting on a column spinor (born.rs).
    fn gamma(&self, mu: usize, x: &Spinor<R::E>) -> Spinor<R::E> {
        let r = self.r;
        let mut i = r.imaginary_unit();
        if self.conj {
            i = r.neg(&i);
        }
        let n = |a: &R::E| r.neg(a);
        let m = |a: &R::E| r.mul(&i, a);
        match mu {
            0 => [x[2].clone(), x[3].clone(), x[0].clone(), x[1].clone()],
            1 => [x[3].clone(), x[2].clone(), n(&x[1]), n(&x[0])],
            2 => [n(&m(&x[3])), m(&x[2]), m(&x[1]), n(&m(&x[0]))],
            3 => [x[2].clone(), n(&x[3]), n(&x[0]), x[1].clone()],
            _ => unreachable!(),
        }
    }
    /// a̸ x with contravariant a.
    fn slash(&self, a: &[R::E; 4], x: &Spinor<R::E>) -> Spinor<R::E> {
        let r = self.r;
        let g: [Spinor<R::E>; 4] = std::array::from_fn(|mu| self.gamma(mu, x));
        std::array::from_fn(|j| {
            let mut v = r.mul(&g[0][j], &a[0]);
            for mu in 1..4 {
                v = r.sub(&v, &r.mul(&g[mu][j], &a[mu]));
            }
            v
        })
    }
    fn bilinear(&self, row: &Spinor<R::E>, col: &Spinor<R::E>) -> R::E {
        let r = self.r;
        let mut v = r.zero();
        for k in 0..4 {
            v = r.add(&v, &r.mul(&row[k], &col[k]));
        }
        v
    }
    /// Matrix of γ^μ: m[j][k].
    fn matrix(&self, mu: usize) -> [[R::E; 4]; 4] {
        let r = self.r;
        let cols: [Spinor<R::E>; 4] = std::array::from_fn(|k| {
            let e = std::array::from_fn(|j| if j == k { r.one() } else { r.zero() });
            self.gamma(mu, &e)
        });
        std::array::from_fn(|j| std::array::from_fn(|k| cols[k][j].clone()))
    }
    fn slash_matrix(&self, a: &[R::E; 4]) -> [[R::E; 4]; 4] {
        let r = self.r;
        let g: [[[R::E; 4]; 4]; 4] = std::array::from_fn(|mu| self.matrix(mu));
        std::array::from_fn(|j| {
            std::array::from_fn(|k| {
                let mut v = r.mul(&g[0][j][k], &a[0]);
                for mu in 1..4 {
                    v = r.sub(&v, &r.mul(&g[mu][j][k], &a[mu]));
                }
                v
            })
        })
    }
}

fn matmul<R: Ring>(r: &R, a: &[[R::E; 4]; 4], b: &[[R::E; 4]; 4]) -> [[R::E; 4]; 4] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mut v = r.zero();
            for k in 0..4 {
                v = r.add(&v, &r.mul(&a[i][k], &b[k][j]));
            }
            v
        })
    })
}

fn plus_mass<R: Ring>(r: &R, a: &[[R::E; 4]; 4], m: &R::E) -> [[R::E; 4]; 4] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| if i == j { r.add(&a[i][j], m) } else { a[i][j].clone() })
    })
}

/// Born kinematics in top units.
pub struct BornKinematics<E> {
    pub p: [[E; 4]; 5],
    pub mh2: E,
}

/// The colour-ordered gg Born amplitudes of `GgBorn::ordered_amplitudes`
/// for arbitrary wavefunctions (ū_t, v_t̄, ε1, ε2).
fn gg_born<R: Ring>(
    d: &Dirac<'_, R>,
    k: &BornKinematics<R::E>,
    ubar: &Spinor<R::E>,
    v: &Spinor<R::E>,
    e1: &[R::E; 4],
    e2: &[R::E; 4],
) -> Result<[R::E; 2], String> {
    let r = d.r;
    let [p1, p2, pt, ptbar, ph] = &k.p;
    let m = r.one();
    let neg_h: [R::E; 4] = std::array::from_fn(|i| r.neg(&ph[i]));
    let incoming = [p1.clone(), p2.clone(), neg_h];
    let squared = [r.zero(), r.zero(), k.mh2.clone()];
    let two = r.int(2);
    let left: Vec<([R::E; 4], R::E)> = (0..3)
        .map(|i| -> Result<_, String> {
            let mom = std::array::from_fn(|mu| r.sub(&pt[mu], &incoming[i][mu]));
            let den = r.sub(&squared[i], &r.mul(&two, &minkowski(r, pt, &incoming[i])));
            Ok((mom, r.inv(&den)?))
        })
        .collect::<Result<_, _>>()?;
    let right: Vec<([R::E; 4], R::E)> = (0..3)
        .map(|i| -> Result<_, String> {
            let mom = std::array::from_fn(|mu| r.sub(&incoming[i][mu], &ptbar[mu]));
            let den = r.sub(&squared[i], &r.mul(&two, &minkowski(r, ptbar, &incoming[i])));
            Ok((mom, r.inv(&den)?))
        })
        .collect::<Result<_, _>>()?;
    let apply = |prop: &([R::E; 4], R::E), x: &Spinor<R::E>| -> Spinor<R::E> {
        let px = d.slash(&prop.0, x);
        std::array::from_fn(|i| r.mul(&r.add(&px[i], &r.mul(&x[i], &m)), &prop.1))
    };
    let vertex = |i: usize, x: &Spinor<R::E>| -> Spinor<R::E> {
        match i {
            0 => d.slash(e1, x),
            1 => d.slash(e2, x),
            _ => x.clone(),
        }
    };
    let line = |[a, b, c]: [usize; 3]| -> R::E {
        let last = vertex(c, v);
        let rr = apply(&right[c], &last);
        let middle = vertex(b, &rr);
        let ll = apply(&left[a], &middle);
        d.bilinear(ubar, &vertex(a, &ll))
    };
    // Heavy current with both Higgs placements (born.rs heavy_currents).
    let (ta, tb) = (left[2].1.clone(), right[2].1.clone());
    let k_v = d.slash(ph, v);
    let rcol: Spinor<R::E> = std::array::from_fn(|j| r.sub(&r.mul(&v[j], &two), &k_v[j]));
    let scalar = d.bilinear(ubar, v);
    let vector: [R::E; 4] = std::array::from_fn(|mu| d.bilinear(ubar, &d.gamma(mu, &rcol)));
    let ab = r.add(&ta, &tb);
    let h: [R::E; 4] = std::array::from_fn(|mu| {
        r.add(
            &r.mul(&vector[mu], &ab),
            &r.mul(&scalar, &r.mul(&r.mul(&two, &ta), &ph[mu])),
        )
    });
    let pair = minkowski(r, e1, e2);
    let e1_p2 = minkowski(r, e1, p2);
    let e2_p1 = minkowski(r, e2, p1);
    let s = r.mul(&two, &minkowski(r, p1, p2));
    let inv_s = r.inv(&s)?;
    let three: [R::E; 4] = std::array::from_fn(|mu| {
        let a = r.mul(&pair, &r.sub(&p1[mu], &p2[mu]));
        let b = r.mul(&r.mul(&e2[mu], &e1_p2), &two);
        let c = r.mul(&r.mul(&e1[mu], &e2_p1), &two);
        r.mul(&r.sub(&r.add(&a, &b), &c), &inv_s)
    });
    let s_channel = minkowski(r, &h, &three);
    let mut amp = [s_channel.clone(), r.neg(&s_channel)];
    for (order, [first, second]) in [[0, 1], [1, 0]].into_iter().enumerate() {
        for vs in [[2, first, second], [first, 2, second], [first, second, 2]] {
            amp[order] = r.add(&amp[order], &line(vs));
        }
    }
    Ok(amp)
}

/// The q q̄ Born of `QqBorn::from_point` for arbitrary (u_q, v̄_q̄, ū_t, v_t̄).
fn qq_born<R: Ring>(
    d: &Dirac<'_, R>,
    k: &BornKinematics<R::E>,
    u: &Spinor<R::E>,
    vbar: &Spinor<R::E>,
    ubar: &Spinor<R::E>,
    v: &Spinor<R::E>,
) -> Result<R::E, String> {
    let r = d.r;
    let [p1, p2, pt, ptbar, ph] = &k.p;
    let two = r.int(2);
    let a = r.inv(&r.add(&r.mul(&two, &minkowski(r, pt, ph)), &k.mh2))?;
    let b = r.inv(&r.add(&r.mul(&two, &minkowski(r, ptbar, ph)), &k.mh2))?;
    let k_v = d.slash(ph, v);
    let rcol: Spinor<R::E> = std::array::from_fn(|j| r.sub(&r.mul(&v[j], &two), &k_v[j]));
    let scalar = d.bilinear(ubar, v);
    let vector: [R::E; 4] = std::array::from_fn(|mu| d.bilinear(ubar, &d.gamma(mu, &rcol)));
    let ab = r.add(&a, &b);
    let h: [R::E; 4] = std::array::from_fn(|mu| {
        r.add(
            &r.mul(&vector[mu], &ab),
            &r.mul(&scalar, &r.mul(&r.mul(&two, &a), &ph[mu])),
        )
    });
    let j: [R::E; 4] = std::array::from_fn(|mu| d.bilinear(vbar, &d.gamma(mu, u)));
    let s_hat = r.mul(&two, &minkowski(r, p1, p2));
    Ok(r.mul(&minkowski(r, &j, &h), &r.inv(&s_hat)?))
}

fn basis<R: Ring>(r: &R, k: usize) -> [R::E; 4] {
    std::array::from_fn(|j| if j == k { r.one() } else { r.zero() })
}

/// Ward identities of both colour-ordered gg Born amplitudes with on-shell
/// heavy quarks (ū = rows of p̸t + m, v = columns of p̸t̄ − m): replacing
/// one gluon polarization by its momentum, with the other transverse to both
/// beams, gives exactly zero. Returns (amplitudes checked, nonzero ones,
/// nonzero amplitudes with both polarizations physical).
pub fn gg_ward<R: Ring>(r: &R, k: &BornKinematics<R::E>) -> Result<(usize, usize, usize), String> {
    let d = Dirac { r, conj: false };
    let [p1, p2, pt, ptbar, _] = &k.p;
    let ub = plus_mass(r, &d.slash_matrix(pt), &r.one());
    let vm = plus_mass(r, &d.slash_matrix(ptbar), &r.neg(&r.one()));
    let (mut checked, mut nonzero, mut physical) = (0, 0, 0);
    for a in 0..4 {
        for b in 0..4 {
            let v: Spinor<R::E> = std::array::from_fn(|j| vm[j][b].clone());
            for phys in [1, 2] {
                let e = basis(r, phys);
                for (e1, e2) in [(p1.clone(), e.clone()), (e.clone(), p2.clone())] {
                    for amp in gg_born(&d, k, &ub[a], &v, &e1, &e2)? {
                        checked += 1;
                        if !r.is_zero(&amp) {
                            nonzero += 1;
                        }
                    }
                }
                for amp in gg_born(&d, k, &ub[a], &v, &e, &basis(r, 3 - phys))? {
                    if !r.is_zero(&amp) {
                        physical += 1;
                    }
                }
            }
        }
    }
    Ok((checked, nonzero, physical))
}

/// Open Born tensors per Born colour component, conj = true for conj(B).
pub fn open_born<R: Ring>(
    r: &R,
    channel: Channel,
    k: &BornKinematics<R::E>,
    conj: bool,
) -> Result<Vec<Tensor4<R::E>>, String> {
    let d = Dirac { r, conj };
    let n = match channel {
        Channel::Gg => 2,
        Channel::Qqbar => 1,
    };
    let mut out = vec![Vec::with_capacity(256); n];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for e in 0..4 {
                    let (x, y, z, w) = (basis(r, a), basis(r, b), basis(r, c), basis(r, e));
                    match channel {
                        Channel::Gg => {
                            let amp = gg_born(&d, k, &x, &y, &z, &w)?;
                            out[0].push(amp[0].clone());
                            out[1].push(amp[1].clone());
                        }
                        Channel::Qqbar => out[0].push(qq_born(&d, k, &x, &y, &z, &w)?),
                    }
                }
            }
        }
    }
    Ok(out.into_iter().map(|data| Tensor4 { data }).collect())
}

/// Helicity sums W_leg[port, port'] in the order of the channel's ports.
pub fn helicity_sums<R: Ring>(
    r: &R,
    channel: Channel,
    k: &BornKinematics<R::E>,
) -> Result<[[[R::E; 4]; 4]; 4], String> {
    let d = Dirac { r, conj: false };
    let [p1, p2, pt, ptbar, _] = &k.p;
    let g0 = d.matrix(0);
    let one = r.one();
    let transpose = |m: [[R::E; 4]; 4]| -> [[R::E; 4]; 4] {
        std::array::from_fn(|i| std::array::from_fn(|j| m[j][i].clone()))
    };
    let ubar_t = matmul(r, &g0, &plus_mass(r, &d.slash_matrix(pt), &one));
    let v_tb = transpose(matmul(r, &plus_mass(r, &d.slash_matrix(ptbar), &r.neg(&one)), &g0));
    Ok(match channel {
        Channel::Gg => {
            let p12 = minkowski(r, p1, p2);
            let inv = r.inv(&p12)?;
            let pol: [[R::E; 4]; 4] = std::array::from_fn(|mu| {
                std::array::from_fn(|nu| {
                    let metric = match (mu, nu) {
                        (0, 0) => r.int(-1),
                        (a, b) if a == b => r.one(),
                        _ => r.zero(),
                    };
                    let cross = r.add(&r.mul(&p1[mu], &p2[nu]), &r.mul(&p2[mu], &p1[nu]));
                    r.add(&metric, &r.mul(&cross, &inv))
                })
            });
            [ubar_t, v_tb, pol.clone(), pol]
        }
        Channel::Qqbar => {
            let u_q = transpose(matmul(r, &d.slash_matrix(p1), &g0));
            let vbar_q = matmul(r, &g0, &d.slash_matrix(p2));
            [u_q, vbar_q, ubar_t, v_tb]
        }
    })
}

/// Colour pivots of `contraction::pivots` and the coefficients c_{ip}.
pub fn pivot_weights(channel: Channel) -> Vec<([usize; 4], Vec<Rational>)> {
    let q = |n: i64, d: i64| Rational::from((n, d));
    match channel {
        // G = [[16/3,-2/3,4],[-2/3,16/3,4],[4,4,24]], D = diag(4,4,1) on pivots.
        Channel::Gg => vec![
            ([0, 3, 1, 2], vec![q(64, 3), q(-8, 3)]),
            ([3, 0, 1, 2], vec![q(-8, 3), q(64, 3)]),
            ([0, 0, 2, 2], vec![q(4, 1), q(4, 1)]),
        ],
        // G = diag(2, 9); octet = 2 row0, singlet = row1 + row0/3; B = (amp, 0).
        Channel::Qqbar => vec![([0, 1, 0, 1], vec![q(4, 1)])],
    }
}

/// ρ^p for every pivot: Σ_i c_ip Σ_ports conj(B_i^open) Π W.
pub fn densities<R: Ring>(
    r: &R,
    channel: Channel,
    k: &BornKinematics<R::E>,
) -> Result<Vec<([usize; 4], Tensor4<R::E>)>, String> {
    let conj = open_born(r, channel, k, true)?;
    let w = helicity_sums(r, channel, k)?;
    // Contract one leg at a time.
    let contract_leg = |t: &Tensor4<R::E>, leg: usize| -> Tensor4<R::E> {
        let mut data = vec![r.zero(); 256];
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    for e in 0..4 {
                        let idx = [a, b, c, e];
                        let x = t.get(idx);
                        if r.is_zero(x) {
                            continue;
                        }
                        for np in 0..4 {
                            let wv = &w[leg][idx[leg]][np];
                            if r.is_zero(wv) {
                                continue;
                            }
                            let mut j = idx;
                            j[leg] = np;
                            let k = ((j[0] * 4 + j[1]) * 4 + j[2]) * 4 + j[3];
                            data[k] = r.add(&data[k], &r.mul(x, wv));
                        }
                    }
                }
            }
        }
        Tensor4 { data }
    };
    let rho: Vec<Tensor4<R::E>> = conj
        .iter()
        .map(|t| {
            let mut x = t.clone();
            for leg in 0..4 {
                x = contract_leg(&x, leg);
            }
            x
        })
        .collect();
    pivot_weights(channel)
        .into_iter()
        .map(|(pivot, c)| {
            let mut data = vec![r.zero(); 256];
            for (ci, rho_i) in c.iter().zip(&rho) {
                let ce = r.rational(ci)?;
                for (o, x) in data.iter_mut().zip(&rho_i.data) {
                    *o = r.add(o, &r.mul(&ce, x));
                }
            }
            Ok((pivot, Tensor4 { data }))
        })
        .collect()
}

/// The Born square Σ_h Σ_ij G_ij conj(B_i) B_j by contracting the density with
/// the unconjugated open Born: a check that needs no spinors.
pub fn born_square<R: Ring>(
    r: &R,
    channel: Channel,
    k: &BornKinematics<R::E>,
) -> Result<R::E, String> {
    let open = open_born(r, channel, k, false)?;
    let conj = open_born(r, channel, k, true)?;
    let w = helicity_sums(r, channel, k)?;
    // Σ conj(B_i)[x] W[x,y] B_j[y] for each pair, with G and the basis.
    let gram: Vec<Vec<Rational>> = match channel {
        Channel::Gg => vec![
            vec![Rational::from((16, 3)), Rational::from((-2, 3))],
            vec![Rational::from((-2, 3)), Rational::from((16, 3))],
        ],
        Channel::Qqbar => vec![vec![Rational::from(2)]],
    };
    let mut total = r.zero();
    for (i, ci) in conj.iter().enumerate() {
        for (j, bj) in open.iter().enumerate() {
            let mut s = r.zero();
            for x in 0..256 {
                let xi = [x >> 6, (x >> 4) & 3, (x >> 2) & 3, x & 3];
                let cx = &ci.data[x];
                if r.is_zero(cx) {
                    continue;
                }
                for y in 0..256 {
                    let yi = [y >> 6, (y >> 4) & 3, (y >> 2) & 3, y & 3];
                    let mut f = r.mul(cx, &bj.data[y]);
                    for leg in 0..4 {
                        f = r.mul(&f, &w[leg][xi[leg]][yi[leg]]);
                    }
                    s = r.add(&s, &f);
                }
            }
            total = r.add(&total, &r.mul(&s, &r.rational(&gram[i][j])?));
        }
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::amplitude::{C64, ExternalStates, GG_COLOUR_GRAM, GgBorn, QqBorn};
    use crate::exact::{field::HighPrecision, point::ExactPoint};

    fn hp_kinematics(point: &ExactPoint) -> (HighPrecision, BornKinematics<rug::Complex>) {
        let hp = HighPrecision::default();
        let p = point.momenta(&hp).unwrap();
        let mh2 = hp.rational(&point.higgs_mass_squared).unwrap();
        (hp, BornKinematics { p, mh2 })
    }

    fn c(z: &rug::Complex) -> C64 {
        let (a, b) = HighPrecision::to_f64(z);
        C64::new(a, b)
    }

    #[test]
    fn helicity_sums_match_hepkit_wavefunctions() {
        let point = ExactPoint::fresh();
        let (hp, k) = hp_kinematics(&point);
        let f = point.f64_point().unwrap();
        for channel in [Channel::Gg, Channel::Qqbar] {
            let w = helicity_sums(&hp, channel, &k).unwrap();
            let s = ExternalStates::from_point(channel, &f).unwrap();
            let legs = match channel {
                Channel::Gg => [s.top_bar, s.antitop, s.beam1, s.beam2],
                Channel::Qqbar => [s.beam1, s.beam2, s.top_bar, s.antitop],
            };
            for (leg, states) in legs.iter().enumerate() {
                for a in 0..4 {
                    for b in 0..4 {
                        let direct = states
                            .iter()
                            .fold(C64::default(), |acc, e| acc + e[a].conj() * e[b]);
                        let d = direct - c(&w[leg][a][b]);
                        assert!(d.norm_squared().sqrt() < 1e-12, "{channel:?} leg {leg} {a}{b}");
                    }
                }
            }
        }
    }

    #[test]
    fn open_born_reproduces_the_helicity_born_and_its_square() {
        let point = ExactPoint::fresh();
        let (hp, k) = hp_kinematics(&point);
        let f = point.f64_point().unwrap();
        // gg
        let open = open_born(&hp, Channel::Gg, &k, false).unwrap();
        let born = GgBorn::from_point(&f).unwrap();
        let s = ExternalStates::from_point(Channel::Gg, &f).unwrap();
        let mut sum = 0.;
        for row in &born.helicities {
            let ix = |h: i8| usize::from(h > 0);
            let [h1, h2, h3, h4] = row.helicities;
            let e = [s.top_bar[ix(h3)], s.antitop[ix(h4)], s.beam1[ix(h1)], s.beam2[ix(h2)]];
            for order in 0..2 {
                let mut v = C64::default();
                for x in 0..256 {
                    let i = [x >> 6, (x >> 4) & 3, (x >> 2) & 3, x & 3];
                    v += c(&open[order].data[x]) * e[0][i[0]] * e[1][i[1]] * e[2][i[2]] * e[3][i[3]];
                }
                let d = v - row.amplitudes[order];
                assert!(d.norm_squared().sqrt() < 1e-11 * (1. + row.amplitudes[order].norm_squared().sqrt()));
            }
            let a = row.amplitudes;
            for i in 0..2 {
                for j in 0..2 {
                    sum += (a[i].conj() * a[j] * GG_COLOUR_GRAM[i][j]).re;
                }
            }
        }
        let sq = c(&born_square(&hp, Channel::Gg, &k).unwrap());
        assert!((sq.re - sum).abs() < 1e-11 * sum.abs() && sq.im.abs() < 1e-11 * sum.abs());
        // q qbar
        let qb = QqBorn::from_point(&f).unwrap();
        let sq = c(&born_square(&hp, Channel::Qqbar, &k).unwrap());
        assert!((sq.re - qb.spin_colour_sum).abs() < 1e-11 * qb.spin_colour_sum);
    }
}
