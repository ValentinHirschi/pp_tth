//! Sum of all diagrams, renormalisation and subtraction of the infrared poles.
use crate::diagrams::{build, Current, Diagram, Kind, Leg, Process, COLOUR_UNIT};
use crate::kinematics::{mdot, Channel, Event};
use crate::num::{cut, exp_e, gamma_series_with, Eps, Real, C};
use crate::numerators::Externals;
use crate::scalars::{evaluate_with, Cut, Path, Scalars};
use crate::tensors::{moments, weights, Moments};
use std::sync::OnceLock;

pub fn process(channel: Channel) -> &'static Process {
    static P: [OnceLock<Process>; 2] = [OnceLock::new(), OnceLock::new()];
    P[(channel == Channel::Gg) as usize].get_or_init(|| build(channel))
}

/// Deliberate errors, only for tests of the checks.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub enum Fault {
    #[default]
    None,
    /// Wrong sign of one diagram.
    Sign(usize),
    /// Wrong sign of a whole class: 0 top loops with the Higgs boson, 1 top loops without, 2 light-quark loops,
    /// 3 gluon and ghost loops, 4 loops on the top line, 5 loops on the light line, 6 two-gluon exchange.
    Class(usize),
    /// The part -2e of the gluon dimension is left out.
    GluonDimension,
    /// One scalar integral changed by the given relative amount at every order, in 4 - 2e dimensions only.
    Integral(usize, f64),
    /// The same, and the higher dimensions follow the wrong value.
    IntegralEverywhere(usize, f64),
    /// The square of the momentum of a set of legs changed by a relative amount, in the scalar integrals only.
    Invariant(usize, f64),
    /// One colour coefficient of a diagram changed by one per cent.
    Colour(usize, usize),
    /// Finite part of a counterterm left out: 0 mass and Yukawa coupling, 1 field of the top, 2 top loop in the gluon.
    Counterterm(usize),
    /// Wrong sign of the three-parton term in the two-loop poles.
    ThreeParton,
}

/// How one evaluation is done. Two different ones give an error estimate.
#[derive(Clone, Copy, Debug)]
pub struct Way { pub path: Path, pub rotated: bool, pub last_line: bool }

pub type Colours<X> = [X; 3];

/// All integrals of an event. They do not depend on helicities or polarisations.
pub struct Loops<T, const L: usize> { pub event: Event<T>, pub scalars: Scalars<T, L>, pub moments: Vec<Moments<T, L>>, weights: Vec<Vec<Eps<T, L>>>, pub fault: Fault, pub last_line: bool, pub path: Path }

/// Amplitudes in units of the top mass, without the factor 1/(16 pi^2), at mu = m_t.
pub struct Bare<T, const L: usize> {
    pub event: Event<T>,
    pub born: Vec<Colours<C<T>>>,
    pub insertion: Vec<Colours<C<T>>>,
    /// All diagrams without a light quark loop.
    pub rest: Vec<Colours<Eps<T, L>>>,
    /// Light quark loops, one flavour.
    pub light: Vec<Colours<Eps<T, L>>>,
    /// `rest` with gluons of four components instead of 4 - 2e.
    pub four: Vec<Colours<Eps<T, L>>>,
    /// Top loops with the Higgs boson and two off-shell gluons that end on conserved currents; contained in `rest`.
    pub triangles: Vec<Colours<Eps<T, L>>>,
    /// The quark loops in the propagator of the s-channel gluon: one massless flavour, and the top.
    pub bubbles: [Vec<Colours<Eps<T, L>>>; 2],
    pub smallest_gram: f64,
    pub smallest_xs: f64,
    pub fault: Fault,
    pub path: Path,
}

fn colour<T: Real>(c: (i64, i64)) -> C<T> { C::new(T::ratio(c.0, COLOUR_UNIT), T::ratio(c.1, COLOUR_UNIT)) }

pub fn bare<T: Real, const L: usize>(channel: Channel, p: &[[f64; 4]; 5], mt: f64, mh: f64, way: Way, fault: Fault) -> Result<Bare<T, L>, String> {
    bare_at(Event::<T>::new(channel, p, mt, mh, way.rotated)?, way, fault)
}

/// The same for a prepared event; tests use it with changed external states.
pub fn bare_at<T: Real, const L: usize>(ev: Event<T>, way: Way, fault: Fault) -> Result<Bare<T, L>, String> {
    let l = loops(ev, way, fault)?;
    Ok(sum_diagrams(&l.event, &l))
}

pub fn loops<T: Real, const L: usize>(ev: Event<T>, way: Way, fault: Fault) -> Result<Loops<T, L>, String> {
    let plan = &process(ev.channel).tensors;
    let mut square = ev.square;
    if let Fault::Invariant(s, r) = fault { for s in [s, 31 ^ s] { square[s] = square[s] * T::from_f64(1.0 + r); } }
    let early = if let Fault::IntegralEverywhere(i, r) = fault { Some((i, r)) } else { None };
    let mut scalars = evaluate_with::<T, L>(&plan.scalars, &square, way.path, early)?;
    if let Fault::Integral(i, r) = fault { let v = &mut scalars.value[i][0]; *v = v.scale(T::from_f64(1.0 + r)); }
    let moments = moments(plan, &ev, &scalars, way.last_line)?;
    let weights = plan.routed.iter().zip(&moments).map(|(r, m)| weights(m, r.lines.len(), r.rank)).collect();
    Ok(Loops { event: ev, scalars, moments, weights, fault, last_line: way.last_line, path: way.path })
}

/// The product of the two beam vertices, the gluon and the sign of the release for q qbar, as a power of i.
fn global_phase(channel: Channel) -> u8 { if channel == Channel::Qqbar { 2 } else { 0 } }

/// Colour vector of a diagram with all its signs and factors.
fn prefactor<T: Real>(channel: Channel, id: usize, d: &Diagram, fault: Fault) -> Vec<C<T>> {
    let mut f = T::ratio(d.factor.0, d.factor.1);
    let class = match &d.kind {
        Kind::Quarks { heavy: true, legs } => if legs.contains(&Leg::Higgs) { 0 } else { 1 },
        Kind::Quarks { .. } => 2,
        Kind::Gluons { .. } | Kind::Ghosts { .. } => 3,
        Kind::Line { heavy, .. } => if *heavy { 4 } else { 5 },
        Kind::Exchange { .. } => 6,
    };
    if fault == Fault::Sign(id) || fault == Fault::Class(class) { f = -f; }
    d.colour.iter().enumerate().map(|(k, c)| { let f = if fault == Fault::Colour(id, k) { f * T::ratio(101, 100) } else { f }; colour::<T>(*c).mul_i(d.phase + global_phase(channel)).scale(f) }).collect()
}

/// Sum of all diagrams with the integrals of `l`. The external states are those of `ev`, whose momenta must be those of `l`.
pub fn sum_diagrams<T: Real, const L: usize>(ev: &Event<T>, l: &Loops<T, L>) -> Bare<T, L> {
    let (channel, fault) = (ev.channel, l.fault);
    let proc = process(channel);
    let mut ext = Externals::new(ev);
    let zero = || vec![[Eps::<T, L>::ZERO; 3]; 16];
    let (mut rest, mut light, mut four, mut triangles) = (zero(), zero(), zero(), zero());
    let mut bubbles = [zero(), zero()];
    let one = T::one();
    let ds = if fault == Fault::GluonDimension { T::ZERO } else { T::int(-2) };
    for (id, d) in proc.diagrams.iter().enumerate() {
        crate::stop::check();
        let w = &l.weights[d.routed];
        let col = prefactor::<T>(channel, id, d, fault);
        let is_light = matches!(d.kind, Kind::Quarks { heavy: false, .. });
        let is_triangle = matches!(&d.kind, Kind::Quarks { heavy: true, legs } if legs.len() == 3 && legs.contains(&Leg::Higgs) && legs.contains(&Leg::Gluon(Current::Tops)));
        let is_bubble = matches!(&d.kind, Kind::Quarks { legs, .. } if legs.len() == 2 && legs.contains(&Leg::Gluon(Current::TopsHiggs)));
        for (h, n) in ext.numerators(d).iter().enumerate() {
            let Some(n) = n else { continue };
            let (mut main, mut extra) = (Eps::ZERO, Eps::ZERO);
            for (c, w) in n.main.iter().zip(w.iter()) { if !c.is_zero() { main.add_cscaled(w, *c); } }
            for (c, w) in n.extra.iter().zip(w.iter()) { if !c.is_zero() { extra.add_cscaled(w, *c); } }
            // Of the D_s = 4 - 2e components of a gluon five are in `main`, -1 - 2e in `extra`.
            let v = main + extra.lin(-one, ds);
            for k in 0..3 {
                if col[k].is_zero() { continue; }
                if is_bubble { bubbles[!is_light as usize][h][k].add_cscaled(&v, col[k]); }
                if is_light { light[h][k].add_cscaled(&v, col[k]); continue; }
                rest[h][k].add_cscaled(&v, col[k]);
                four[h][k].add_cscaled(&(main - extra), col[k]);
                if is_triangle { triangles[h][k].add_cscaled(&v, col[k]); }
            }
        }
    }
    let (born, insertion) = trees(&proc.trees, channel, &mut ext);
    Bare { born, insertion, rest, light, four, triangles, bubbles, smallest_gram: l.scalars.smallest_gram, smallest_xs: l.scalars.smallest_xs, event: ev.clone(), fault, path: l.path }
}

/// The tree amplitudes and their top mass insertions.
fn trees<T: Real>(list: &[(Vec<Leg>, [(i64, i64); 3])], channel: Channel, ext: &mut Externals<T>) -> (Vec<Colours<C<T>>>, Vec<Colours<C<T>>>) {
    let mut born = vec![[C::ZERO; 3]; 16];
    let mut insertion = born.clone();
    for (legs, c) in list {
        let sign = (2 * (legs.len() as u8 + 1) + global_phase(channel)) & 3;
        for (h, (b, m)) in ext.tree(legs).into_iter().enumerate() {
            for k in 0..3 { let c = colour::<T>(c[k]).mul_i(sign); born[h][k] += b * c; insertion[h][k] += m * c; }
        }
    }
    (born, insertion)
}

/// The tree amplitudes alone, without any loop.
pub fn born<T: Real>(ev: &Event<T>) -> Vec<Colours<C<T>>> { trees(&process(ev.channel).trees, ev.channel, &mut Externals::new(ev)).0 }

/// Sum over all loop gluons of all q qbar diagrams with K^mu K^nu instead of the propagator, per helicity and colour,
/// and the largest single contribution per order.
///
/// A gauge parameter of the loop gluons multiplies such terms: the propagator may be changed by K^mu K^nu f(K^2) with any f
/// without a change of the amplitude. With f = 1 the gluon line is cancelled, ghosts and external self-energies
/// give scaleless integrals, and the sum must vanish by itself at every order in e.
pub fn longitudinal_sum<T: Real, const L: usize>(l: &Loops<T, L>) -> Result<(Vec<Colours<Eps<T, L>>>, [f64; L]), String> {
    let ev = &l.event;
    let proc = process(ev.channel);
    let mom = moments(&proc.longitudinal_tensors, ev, &l.scalars, l.last_line)?;
    let mut ext = Externals::new(ev);
    let mut sum = vec![[Eps::<T, L>::ZERO; 3]; 16];
    let mut largest = [0f64; L];
    for x in &proc.longitudinal {
        let d = &proc.diagrams[x.diagram];
        let r = &proc.longitudinal_tensors.routed[x.routed];
        let w = weights(&mom[x.routed], r.lines.len(), r.rank);
        let col = prefactor::<T>(ev.channel, x.diagram, d, l.fault);
        for (h, n) in ext.longitudinal_numerators(d, x.position).iter().enumerate() {
            let Some(n) = n else { continue };
            let mut v = Eps::ZERO;
            for (c, w) in n.iter().zip(&w) { if !c.is_zero() { v.add_cscaled(w, *c); } }
            for k in 0..3 {
                let v = v.cmul(col[k]);
                for o in 0..L { largest[o] = largest[o].max(v.0[o].abs_f64()); }
                sum[h][k] = sum[h][k] + v;
            }
        }
    }
    Ok((sum, largest))
}

/// Everything per helicity in the normalisation of the release. Orders e^-2, e^-1, ...
pub struct Parts<T, const L: usize> {
    pub born: Vec<Colours<C<T>>>,
    pub bare: Vec<Colours<Eps<T, L>>>,
    pub renormalized: Vec<Colours<Eps<T, L>>>,
    pub hard: Vec<Colours<Eps<T, L>>>,
    pub light_bare: Vec<Colours<Eps<T, L>>>,
    pub light_renormalized: Vec<Colours<Eps<T, L>>>,
    /// Infrared poles e^-2, e^-1 from the general structure.
    pub poles: Vec<Colours<[C<T>; 2]>>,
}

/// Weights of the colour dipoles 12, 13, 14, 23, 24, 34 (Becher and Neubert, arXiv:0904.1021, eq. 10).
pub(crate) fn dipoles<T: Real>(ev: &Event<T>, l_mu: T, pi: T, cut_log: bool) -> [C<T>; 6] {
    let leg = |i: usize| &ev.sum[1usize << i];
    let two = |i: usize, j: usize| mdot(leg(i), leg(j)).abs().mul_pow2(1);
    let mixed = |i, j| { let l = two(i, j).ln(); C::real(l_mu.half() - if cut_log { cut(l) } else { l }) };
    // w - 1 = (p3 - p4)^2 (-1/2); the difference keeps its digits near the threshold.
    let d: [T; 4] = std::array::from_fn(|m| leg(2)[m] - leg(3)[m]);
    let w1 = -mdot(&d, &d).half();
    let sinh = (w1 * (w1 + T::int(2))).sqrt();
    let w = w1 + T::one();
    let eta = (w + sinh).ln();
    let cusp = C::new(-(eta * w / sinh), pi * w / sinh);
    [C::new(l_mu - two(0, 1).ln(), pi), mixed(0, 2), mixed(0, 3), mixed(1, 2), mixed(1, 3), cusp]
}

fn infrared<T: Real>(channel: Channel, b: &Colours<C<T>>, w: &[C<T>; 6], n_light: i64) -> Colours<[C<T>; 2]> {
    let q = |a, b| T::ratio(a, b);
    let o = C::ZERO;
    let (a, bb) = (b[0], b[1]);
    // T_i.T_j on the Born vector, and Casimir and collinear coefficient of the beams.
    let (t, cas, gam): ([Colours<C<T>>; 6], T, T) = match channel {
        Channel::Qqbar => {
            let (s, d, c) = ([a.scale(q(1, 6)), o, o], [a.scale(q(-7, 6)), a.scale(q(-2, 9)), o], [a.scale(q(-1, 3)), a.scale(q(2, 9)), o]);
            ([s, d, c, c, d, s], q(4, 3), q(-4, 1))
        }
        Channel::Gg => {
            let h = q(-3, 2);
            let tr = (a + bb).scale(q(-1, 4));
            let (s, d, c, e) = ([a.scale(h), bb.scale(h), tr], [a.scale(h), o, bb.scale(q(1, 4))], [o, bb.scale(h), a.scale(q(1, 4))], [a.scale(q(1, 6)), bb.scale(q(1, 6)), tr]);
            ([s, d, c, c, d, e], q(3, 1), -q(33 - 2 * n_light, 3))
        }
    };
    std::array::from_fn(|k| {
        let mut one = b[k].scale(gam - q(8, 3));
        for (w, t) in w.iter().zip(&t) { one += *w * t[k].scale(T::int(2)); }
        [b[k].scale(-(cas.mul_pow2(1))), one]
    })
}

/// Counterterms of the top quark in units of 1/(16 pi^2), at the logarithm `l_mu` = ln(mu^2/m^2).
pub struct Counterterms<T, const L: usize> {
    /// delta m / m; the Yukawa coupling moves with the mass.
    pub mass: Eps<T, L>,
    /// Field of the external tops: one half for each of the two.
    pub field: Eps<T, L>,
    /// Top loop in the gluon propagator at zero momentum: decoupling from the coupling, and the field of external gluons.
    /// Both cancel for g g.
    pub heavy: Eps<T, L>,
}
pub fn counterterms<T: Real, const L: usize>(channel: Channel, l_mu: T, fault: Fault, path: &Path) -> Counterterms<T, L> {
    // A = exp(gamma e) Gamma(1+e) (mu^2/m^2)^e
    let a: Vec<T> = { let g = gamma_series_with::<T>(L, &path.constants()); let e = exp_e(C::real(l_mu), L); (0..L).map(|n| (0..=n).fold(T::ZERO, |s, j| s + g[j].re * e[n - j].re)).collect() };
    let mut r = Counterterms { mass: Eps::ZERO, field: Eps::ZERO, heavy: Eps::ZERO };
    for k in 0..L - 1 {
        // -4/3 A (3 - 2e) / (e (1 - 2e)), with (3 - 2e)/(1 - 2e) = 3 + 4e + 8e^2 + ...
        let c = |j: usize| if j == 0 { T::int(3) } else { T::int(1 << (j + 1)) };
        let four = if path.cut == Cut::Counterterm { cut(T::ratio(-4, 3)) } else { T::ratio(-4, 3) };
        let mass = C::real((0..=k).fold(T::ZERO, |s, j| s + c(j) * a[k - j]) * four);
        if !(k > 0 && fault == Fault::Counterterm(0)) { r.mass.0[k + 1] = mass; }
        if !(k > 0 && fault == Fault::Counterterm(1)) { r.field.0[k + 1] = mass; }
        if channel == Channel::Qqbar && !(k > 0 && fault == Fault::Counterterm(2)) { r.heavy.0[k + 1] = C::real(a[k] * T::ratio(2, 3)); }
    }
    r
}

/// Top mass, ln(mu^2/m^2) and 1/(16 pi^2).
#[derive(Clone, Copy, Debug)]
pub struct Scale<T> { pub mass: T, pub l_mu: T, pub measure: T }
impl<T: Real> Scale<T> {
    /// With `path.second` the logarithm is split and the measure put together in another way, so that lost digits show.
    pub fn new(mass: T, mu2: T, path: &Path) -> Self {
        let k = path.constants::<T>();
        let ln = |x: T| if path.cut == Cut::Scale { cut(x.ln()) } else { x.ln() };
        let part = |x: T| if path.cut == Cut::Measure { cut(x) } else { x };
        if path.second {
            let c = T::ratio(7, 5);
            let q = part((k.pi * T::int(4)).recip());
            Scale { mass, l_mu: ln(mu2 / (mass * mass * c)) + ln(c), measure: q * q }
        } else { Scale { mass, l_mu: ln(mu2 / (mass * mass)), measure: part((k.pi * k.pi * T::int(16)).recip()) } }
    }
}

/// `mu2`: square of the scale in the units of the masses. `n_light`: number of massless flavours in the loops and in the running coupling.
pub fn assemble<T: Real, const L: usize>(b: &Bare<T, L>, mt: f64, mu2: f64, n_light: i64) -> Parts<T, L> {
    assemble_at(b, &Scale::new(T::from_f64(mt), T::from_f64(mu2), &b.path), n_light)
}
pub fn assemble_at<T: Real, const L: usize>(b: &Bare<T, L>, scale: &Scale<T>, n_light: i64) -> Parts<T, L> {
    let channel = b.event.channel;
    let (m, l_mu) = (scale.mass, scale.l_mu);
    let norm = scale.measure / m;
    let scale: Vec<C<T>> = exp_e(C::real(l_mu), L).into_iter().map(|c| c.scale(norm)).collect();
    let ct = counterterms::<T, L>(channel, l_mu, b.fault, &b.path);
    let glue = Eps::<T, L>::ZERO.plus(1, C::real(T::int(-11)));
    let born_ct = (ct.field + ct.mass + ct.heavy + glue).scale(norm);
    let mass_ct = ct.mass.scale(norm);
    let light_ct = Eps::<T, L>::ZERO.plus(1, C::real(T::ratio(2, 3) * norm));
    let nl = T::int(n_light);
    let w = dipoles(&b.event, l_mu, b.path.constants::<T>().pi, b.path.cut == Cut::Dipole);
    let mut p = Parts { born: vec![], bare: vec![], renormalized: vec![], hard: vec![], light_bare: vec![], light_renormalized: vec![], poles: vec![] };
    for h in 0..16 {
        let (bo, ins) = (&b.born[h], &b.insertion[h]);
        let lb: Colours<Eps<T, L>> = std::array::from_fn(|k| b.light[h][k].mul_pow(&scale));
        let lr: Colours<Eps<T, L>> = std::array::from_fn(|k| lb[k] + light_ct.cmul(bo[k]));
        let rb: Colours<Eps<T, L>> = std::array::from_fn(|k| b.rest[h][k].mul_pow(&scale));
        let all: Colours<Eps<T, L>> = std::array::from_fn(|k| rb[k] + lb[k].scale(nl));
        let ren: Colours<Eps<T, L>> = std::array::from_fn(|k| rb[k] + lr[k].scale(nl) + born_ct.cmul(bo[k]) + mass_ct.cmul(ins[k]));
        let pole = infrared(channel, bo, &w, n_light).map(|x| x.map(|c| c.scale(norm)));
        p.hard.push(std::array::from_fn(|k| { let mut v = ren[k]; v.0[0] -= pole[k][0]; v.0[1] -= pole[k][1]; v }));
        p.born.push(bo.map(|c| c.scale(m.recip())));
        p.bare.push(all);
        p.renormalized.push(ren);
        p.light_bare.push(lb);
        p.light_renormalized.push(lr);
        p.poles.push(pole);
    }
    p
}

/// Colour metric of the two bases, times 3.
pub fn gram3(channel: Channel) -> [[i64; 3]; 3] {
    match channel { Channel::Qqbar => [[6, 0, 0], [0, 27, 0], [0, 0, 0]], Channel::Gg => [[16, -2, 12], [-2, 16, 12], [12, 12, 72]] }
}
/// Sum over colours of conj(a) times b.
pub fn colour_product<T: Real>(channel: Channel, a: &Colours<C<T>>, b: &Colours<C<T>>) -> C<T> {
    let g = gram3(channel);
    let mut s = C::ZERO;
    for i in 0..3 { for j in 0..3 { if g[i][j] != 0 { s += a[i].conj() * b[j].scale(T::ratio(g[i][j], 3)); } } }
    s
}
