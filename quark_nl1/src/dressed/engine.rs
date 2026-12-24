//! Assembly of one graph: numerators -> exact reduction -> scalar integrals -> Laurent coefficients.
use crate::dressed::amf::*;
use crate::dressed::fpx::*;
use crate::dressed::numer::*;
use crate::dressed::reduce::Family;
use numerica::domains::rational::Rational;
use std::collections::BTreeMap;

pub struct Prepared {
    pub name: String,
    pub colour: Rational,
    /// definition of a two-gluon exchange graph; None for the graphs of top.rs
    pub graph: Option<Graph>,
    pub fam: Family,
    pub sys: System,      // all subsets
    pub sys_long: System, // subsets of the lines of the longitudinal part
    pub metric: (Poly, Poly),
    /// numerator of the longitudinal part over the lines s_long: Ward form, or the full q q numerator
    pub ward: (Poly, Poly),
    pub s0: u8,
    pub s_long: u8,
    pub s: Rational,
    /// (-1)^(number of loop lines) from 1/(p^2-m^2) = -1/P
    pub sign: i64,
}
/// `full`: keep the longitudinal numerator in full even where the Ward identities apply
pub fn prepare_with(kin: &Kin, name: &str, full: bool) -> Prepared {
    if crate::dressed::top::TOPSIDE.contains(&name) || crate::dressed::top::TOPLINE.contains(&name) {
        return prepare_top(kin, name);
    }
    let g = graph(kin, name);
    let nm = numerators(kin, &g);
    let fam = Family::new(kin, &g.lines, g.dressed);
    // exact Ward identity is asserted for every point
    let pp = g.ward.iter().fold(Poly::c(q(1)), |a, &i| a.mul(&prop_poly(kin, &g.lines[i])));
    if g.has_ward {
        for (l, w) in [(&nm.long.0, &nm.ward.0), (&nm.long.1, &nm.ward.1)] {
            let mut df = pp.mul(w);
            df.add(&l.scale(&q(-1)));
            assert!(df.is_zero(), "Ward identity violated in {}", g.name);
        }
    }
    let short = g.has_ward && !full;
    let cancelled: Vec<usize> = if short { g.ward.clone() } else { vec![] };
    let ln = if short { &nm.ward } else { &nm.long };
    let colour = Rational::from(g.colour);
    let absent = g.absent.clone();
    let mut p = assemble(kin, name, colour, fam, &absent, &cancelled, &nm.metric, ln);
    p.graph = Some(g);
    p
}
fn prepare_top(kin: &Kin, name: &str) -> Prepared {
    let g = crate::dressed::top::top_graph(kin, name);
    let (m, l) = crate::dressed::top::top_numerators(kin, &g);
    let fam = Family::new(kin, &g.lines, g.dressed);
    // the undressed s-channel gluon of the two-loop graph: one more 1/s than in a two-gluon exchange graph
    let w = kin.inv[0].inv();
    let sc = |x: &(Poly, Poly)| (x.0.scale(&w), x.1.scale(&w));
    assemble(kin, name, g.colour.clone(), fam, &g.absent, &[], &sc(&m), &sc(&l))
}
fn assemble(kin: &Kin, name: &str, colour: Rational, fam: Family, absent: &[usize], cancelled: &[usize], m: &(Poly, Poly), ln: &(Poly, Poly)) -> Prepared {
    let (mut s0, mut s_long) = (0u8, 0u8);
    for (i, l) in fam.lines.iter().enumerate() {
        if !absent.contains(l) {
            s0 |= 1 << i;
            if !cancelled.contains(l) {
                s_long |= 1 << i;
            }
        }
    }
    let metric = (fam.to_q(kin, &m.0), fam.to_q(kin, &m.1));
    let ward = (fam.to_q(kin, &ln.0), fam.to_q(kin, &ln.1));
    let sys = System::new(&fam, &[s0]);
    let sys_long = System::new(&fam, &[s_long]);
    let sign = if (s0.count_ones() + 1) % 2 == 1 { -1 } else { 1 };
    Prepared { name: name.into(), colour, graph: None, fam, sys, sys_long, metric, ward, s0, s_long, s: kin.inv[0].clone(), sign }
}
pub fn at_d(p: &(Poly, Poly), d: &Rational) -> Poly {
    let mut r = p.0.clone();
    r.add(&p.1.scale(d));
    r
}
pub type Coef = BTreeMap<(u8, i32), Rational>;
pub fn contract_values<const N: usize>(sys: &System, c: &Coef, v: &Values<N>) -> C<N> {
    let mut r = C::ZERO;
    for ((s, m), x) in c {
        assert!(*m <= 0 && (-*m as usize) < LEV - 1, "shift outside the computed levels");
        r += v.lev[(-m) as usize][sys.index[*s as usize]][0].scale(&Fp::from_rat(x));
    }
    r
}
/// common factor of the colour-stripped quantity: 2/s (16 pi^2)^-2 c_Pi(eps) (-1)^lines, in units m_t = 1, raw measure
pub fn prefactor<const N: usize>(ctx: &Ctx<N>, s: &Rational, eps: &Rational, sign: i64) -> Fp<N> {
    let e = Fp::<N>::from_rat(eps);
    let one = Fp::one();
    let g1m = ctx.gamma(&(one - e));
    // c_Pi = -4(1-eps)/(3-2eps) Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps)
    let bub = ctx.gamma(&e) * g1m * g1m * ctx.gamma(&(Fp::from_u64(2) - e.mul_2exp(1))).recip();
    let cp = Fp::from_rat(&(&(&q(-4) * &(&q(1) - eps)) / &(&q(3) - &(&q(2) * eps)))) * bub;
    let k = (ctx.pi * ctx.pi).mul_u64(16).recip();
    Fp::from_rat(&(&q(2 * sign) / s)) * k * k * cp
}
/// Laurent coefficients eps^-4 .. from samples of F(eps): interpolation of eps^4 F(eps)
pub fn laurent<const N: usize>(eps: &[Rational], val: &[C<N>], nout: usize) -> Vec<C<N>> {
    let n = eps.len();
    // Newton divided differences, then expansion to monomials; exact nodes
    let mut dd: Vec<C<N>> = (0..n).map(|i| val[i].scale(&Fp::from_rat(&eps[i].pow(4)))).collect();
    for k in 1..n {
        for i in (k..n).rev() {
            let w = Fp::<N>::from_rat(&(&eps[i] - &eps[i - k]).inv());
            dd[i] = (dd[i] - dd[i - 1]).scale(&w);
        }
    }
    let mut poly = vec![C::<N>::ZERO; n];
    for k in (0..n).rev() {
        // poly = poly * (x - eps_k) + dd_k
        let e = Fp::<N>::from_rat(&eps[k]);
        for i in (0..n).rev() {
            let lo = if i > 0 { poly[i - 1] } else { C::ZERO };
            poly[i] = lo - poly[i].scale(&e);
        }
        poly[0] += dd[k];
    }
    poly.truncate(nout);
    poly
}
/// multiply a Laurent series by exp(a eps)
pub fn times_exp<const N: usize>(c: &[C<N>], a: &Fp<N>) -> Vec<C<N>> {
    (0..c.len())
        .map(|k| {
            let mut r = C::ZERO;
            let mut w = Fp::<N>::one();
            for j in 0..=k {
                r += c[k - j].scale(&w);
                w = (w * *a).div_u64((j + 1) as u64);
            }
            r
        })
        .collect()
}
/// m_t^2 in GeV^2 (exact)
pub fn mt2() -> Rational {
    Rational::from(crate::masses::mt2())
}
/// the normalisation of the result = raw * exp(2 eps (ln mt^2 + gamma_E))
pub fn contract_chart<const N: usize>(ctx: &Ctx<N>, c: &[C<N>]) -> Vec<C<N>> {
    let im = Fp::<N>::from_rat(&mt2().inv());
    times_exp(c, &ctx.euler.mul_2exp(1)).iter().map(|x| x.scale(&im)).collect()
}
#[derive(Clone)]
pub struct EpsSet {
    pub h: Rational,
    pub n: usize, // nodes +-j h
}
impl EpsSet {
    pub fn nodes(&self) -> Vec<Rational> {
        (0..self.n).map(|i| &self.h * &q(if i % 2 == 0 { i as i64 / 2 + 1 } else { -(i as i64 / 2 + 1) })).collect()
    }
}
