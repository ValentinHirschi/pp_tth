//! The call with a request for a number of correct digits. Without such a request `api::evaluate` does what it always did.
//!
//! N digits: the stated error of every number asked for is at most 10^-N of it (sums: real part of itself, imaginary part of the
//! modulus; single helicities and colours: of the largest entry of the same quantity and order). N chooses the number type,
//! starting with the shortest that can do it; a longer one follows when N is not reached.
//!
//! Three evaluations: A gives the value. B has the same number type and another frame, reference line, path, and constants from
//! series instead of literals. C has a longer number type and a third path. The stated error is ten times the largest difference, plus the
//! largest difference of the block, the poles that do not cancel, the misses of the exact relations, and the last bits of the type.
use crate::amplitude::*;
use crate::api::{self, Block, Diagnostics, Helicity, Interference, OneLoop, Refusal, QUANTITIES};
use crate::checks::{bubble_series, relations, simple, Relation};
use crate::fl::Fl;
use crate::kinematics::{cdot, rdot, Channel, Event};
use crate::num::{cut, exp_e, Constants, Dd, Eps, Real, Wide, C, LITERAL_DECIMALS, Q256};
use crate::numerators::{bilinear, gamma};
use crate::point::{Number, Point};
use crate::poles::{self, Form, Soft};
use crate::scalars::{Cut, Path};

/// Most digits that can be asked for: 512 bits, checked with 768.
pub const MOST: u32 = 130;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Contribution {
    /// One-loop amplitudes and their interference with the tree.
    FullVirtual,
    /// Square of the one-loop amplitude, e^-4 to e^0.
    OneLoopSquared,
    /// Terms of order n_l^2 of the double virtual: two-loop interference and square, per n_l^2.
    LightSquared,
    /// Infrared poles e^-4 to e^-1 of the two-loop amplitude, g g with five light flavours: 2 <M0|M2>.
    GluonPoles,
    /// The part of these poles linear in the number of light flavours, times `n_light`, both channels.
    LightPoles,
    /// Tree with colour correlations, infrared poles and counterterms of the one-loop amplitude.
    BornAndPoles,
    /// Loops of light quarks in the one-loop amplitude, times `n_light`.
    LightQuark,
}
impl Contribution {
    pub const ALL: [Self; 7] = [Self::FullVirtual, Self::OneLoopSquared, Self::LightSquared, Self::GluonPoles, Self::LightPoles, Self::BornAndPoles, Self::LightQuark];
    pub fn name(self) -> &'static str { match self { Self::FullVirtual => "full_virtual", Self::OneLoopSquared => "one_loop_squared", Self::LightSquared => "light_squared_double_virtual", Self::GluonPoles => "full_gluon_poles", Self::LightPoles => "two_loop_light_poles", Self::BornAndPoles => "born_and_poles", Self::LightQuark => "light_quark" } }
    /// Those that use `poles.rs`.
    pub fn has_poles(self) -> bool { matches!(self, Self::GluonPoles | Self::LightPoles | Self::BornAndPoles) }
    /// Those with a highest order in e that can be chosen.
    pub fn has_last_order(self) -> bool { matches!(self, Self::FullVirtual | Self::LightQuark) }
}

/// An event as given.
#[derive(Clone, Debug)]
pub enum Given { Momenta(Box<[[Number; 4]; 5]>), Line(String) }

#[derive(Clone, Debug)]
pub struct Request {
    pub channel: Channel,
    pub contribution: Contribution,
    pub event: Given,
    pub top_mass: Number,
    pub higgs_mass: Number,
    pub mu_squared: Number,
    pub n_light: i64,
    /// 0, 1 or 2, for the amplitudes.
    pub last_order: i32,
    pub digits: u32,
    /// Only the sums over helicities count and are written.
    pub summed: bool,
    #[doc(hidden)]
    pub fault: Fault,
    #[doc(hidden)]
    pub cut: Cut,
}
impl Request {
    pub fn new(channel: Channel, contribution: Contribution, event: Given, top: Number, higgs: Number, mu_squared: Number, n_light: i64, last_order: i32, digits: u32) -> Self {
        Request { channel, contribution, event, top_mass: top, higgs_mass: higgs, mu_squared, n_light, last_order, digits, summed: false, fault: Fault::None, cut: Cut::None }
    }
    pub fn point(&self) -> Result<Point, String> { match &self.event { Given::Momenta(p) => Point::new(p, &self.top_mass, &self.higgs_mass), Given::Line(l) => Point::from_line(l, &self.top_mass, &self.higgs_mass) } }
}

/// Colour amplitudes per order [order][helicity][colour], errors for the numerics at the printed event and for the input.
#[derive(Clone, Debug)]
pub struct Amplitude { pub name: &'static str, pub first: i32, pub zero: Vec<bool>, pub value: Vec<Vec<Vec<C<Wide>>>>, pub error: Vec<Vec<Vec<f64>>>, pub input: Vec<Vec<Vec<f64>>> }
/// A number per order, for each helicity and summed.
#[derive(Clone, Debug)]
pub struct Sum { pub name: String, pub real: bool, pub first: i32, pub zero: Vec<bool>, pub value: Vec<C<Wide>>, pub error: Vec<f64>, pub input: Vec<f64>, pub helicity: Vec<Vec<C<Wide>>>, pub helicity_error: Vec<Vec<f64>>, pub helicity_input: Vec<Vec<f64>> }

#[derive(Clone, Debug)]
pub struct Answer {
    pub requested: u32,
    /// From the worst number that was asked for, rounded down.
    pub reached: u32,
    /// The number that has the fewest digits, and the part of its error that is largest.
    pub limited_by: String,
    pub bits: u32,
    pub bits_of_test: u32,
    /// The event used, as written into the answer: digits enough to give it back in this number type.
    pub event: Point,
    pub decimals: usize,
    pub line: String,
    pub amplitudes: Vec<Amplitude>,
    /// The first entry is the tree.
    pub sums: Vec<Sum>,
    pub diagnostics: Diagnostics,
}
impl Answer { pub fn is_reached(&self) -> bool { self.reached >= self.requested } }

/// Refuses a number of digits that the program cannot give, with the reason.
pub fn check_digits(n: u32) -> Result<(), String> {
    if n == 0 { return Err("digits must be at least 1".into()); }
    if n as usize > LITERAL_DECIMALS - 10 { return Err(format!("digits = {n} is beyond the literal of zeta(5) in num.rs, which has {LITERAL_DECIMALS} decimals; at most {MOST} digits")); }
    if n > MOST { return Err(format!("digits = {n} is beyond the longest number type that can be tested with a longer one, 512 bits: at most {MOST} digits")); }
    Ok(())
}

pub fn evaluate(r: &Request) -> Result<Answer, Refusal> {
    let input = |s: &str| Refusal::Input(s.into());
    check_digits(r.digits).map_err(Refusal::Input)?;
    if !r.mu_squared.value.is_pos() { return Err(input("mu_squared must be positive")); }
    if !(0..=5).contains(&r.n_light) { return Err(input("n_light must be 0 to 5")); }
    if !(0..=2).contains(&r.last_order) { return Err(Refusal::Input(format!("order e^{} is not available, only 0 to 2", r.last_order))); }
    if r.contribution == Contribution::GluonPoles && (r.channel != Channel::Gg || r.n_light != 5) { return Err(input("full_gluon_poles requires channel gg and n_light = 5 with one decoupled massive top")); }
    let point = r.point().map_err(Refusal::Input)?;
    let long = r.contribution == Contribution::OneLoopSquared || r.contribution.has_last_order() && r.last_order == 2;
    let first = match r.digits { 0..=23 => 0, 24..=62 => 1, 63..=100 => 2, _ => 3 };
    let mut reason: Option<String> = None;
    let mut last = Err(input("no number type"));
    for level in first..4 {
        let x = match (level, long) {
            (0, false) => once::<Dd, 5, Q256, 5>(r, &point),
            (0, true) => once::<Dd, 6, Q256, 6>(r, &point),
            (1, false) => once::<Q256, 5, Fl<6>, 6>(r, &point),
            (1, true) => once::<Q256, 6, Fl<6>, 6>(r, &point),
            (2, _) => once::<Fl<6>, 6, Fl<8>, 6>(r, &point),
            _ => once::<Fl<8>, 6, Wide, 6>(r, &point),
        };
        let why = match &x { Ok(a) if a.is_reached() => None, Ok(a) => Some(format!("{} bits reached {} digits, limited by {}", a.bits, a.reached, a.limited_by)), Err(Refusal::Input(_)) => return x, Err(e) => Some(e.to_string()) };
        last = x.map(|mut a| { a.diagnostics.repeated = reason.clone(); a });
        match why { None => break, Some(w) => reason = Some(match reason.take() { None => w, Some(r) => format!("{r}; {w}") }) }
        // Two longer types than the first: beyond that a planted or real mistake is likelier than rounding.
        if level >= first + 2 { break; }
    }
    last
}

/// Three different paths for the integrals; they also change with the request, so that two requests never share their nodes.
fn paths(n: u32, cut: Cut) -> [Path; 3] {
    let v = (n / 10 % 5) as f64;
    let p = |start: f64, end: f64, steps: usize, terms: usize, second: bool| Path { start, end, extra_steps: steps, extra_terms: terms, second, strict: true, cut };
    [p(2.0 + 0.07 * v, 0.5 - 0.013 * v, 0, 6, false), p(2.7 + 0.05 * v, 0.41 - 0.011 * v, 2, 10, true), p(3.3 - 0.06 * v, 0.45 - 0.017 * v, 1, 14, true)]
}

/// Amplitudes of one evaluation; [order][helicity][colour], `first` the power of the first order. `weight`: only for two-loop poles, by
/// how much an error of the one-loop hard amplitude enters each order; the orders are then judged one by one.
struct Amp<T> { name: &'static str, first: i32, zero: Vec<bool>, v: Vec<Vec<Colours<C<T>>>>, weight: Option<Vec<f64>> }
struct Rule { name: String, terms: Vec<(usize, usize, i64)>, real: bool, first: i32, last: Option<i32> }

struct Run<T, const L: usize> { loops: Loops<T, L>, bare: Bare<T, L>, parts: Parts<T, L>, amps: Vec<Amp<T>> }

fn event<T: Real>(r: &Request, p: &[[Wide; 4]; 5], rotated: bool) -> Result<Event<T>, Refusal> {
    let q = p.map(|v| v.map(|x| T::from_wide(&x)));
    let f = q.map(|v| v.map(|x| x.to_f64()));
    Event::build(r.channel, &q, &f, r.top_mass.to(), r.higgs_mass.to(), rotated, r.cut == Cut::Unit).map_err(Refusal::Singular)
}

/// `exchanged`: with the two gluons in the other order; the amplitudes are put back into the order of the request.
fn run<T: Real, const L: usize>(r: &Request, p: &[[Wide; 4]; 5], way: Way, exchanged: bool) -> Result<Run<T, L>, Refusal> {
    let p = if exchanged { [p[1], p[0], p[2], p[3], p[4]] } else { *p };
    let mut ev = event::<T>(r, &p, way.rotated)?;
    if r.cut == Cut::Polarisation { for s in &mut ev.states[0] { *s = s.map(|c| C::new(cut(c.re), cut(c.im))); } }
    let loops = loops::<T, L>(ev, way, r.fault).map_err(Refusal::Singular)?;
    let bare = sum_diagrams(&loops.event, &loops);
    let scale = Scale::new(r.top_mass.to::<T>(), r.mu_squared.to::<T>(), &way.path);
    let parts = assemble_at(&bare, &scale, r.n_light);
    let mut amps = if r.contribution.has_poles() { pole_amplitudes(r, &loops, &parts, &scale) } else { amplitudes(r, &loops, &parts, &scale) };
    if exchanged {
        for a in &mut amps { for v in &mut a.v { *v = (0..16).map(|h| { let x = v[h & 3 | (h & 4) << 1 | (h & 8) >> 1]; [x[1], x[0], x[2]] }).collect(); } }
        // Colour correlations: 13 and 23, 14 and 24.
        if r.contribution == Contribution::BornAndPoles { for (i, j) in [(4, 6), (5, 7)] { let x = std::mem::take(&mut amps[i].v); amps[i].v = std::mem::replace(&mut amps[j].v, x); } }
    }
    Ok(Run { loops, bare, parts, amps })
}

/// Vacuum polarisation of one massless flavour in the s-channel gluon, as a factor of the tree: -2 (1-e)/(3-2e) times the bubble.
/// From the solved integral, or (`path.second`) from Gamma functions. At mu = m_t, without the factor of the measure.
fn polarisation<T: Real, const L: usize>(l: &Loops<T, L>, closed: bool) -> Eps<T, L> {
    if closed {
        let s = bubble_series(l.event.square[3], &l.path.constants());
        let mut r = Eps::ZERO;
        for o in 0..(L - 1).min(5) { r.0[o] = s[o].scale(T::ratio(-2, 3)); }
        r
    } else { simple(l, 0, Some(3)).lin(T::int(-2), T::int(2)).div_lin(T::int(3), T::int(-2)) }
}

fn product<T: Real, const L: usize>(p: &Eps<T, L>, x: &Eps<T, L>) -> Eps<T, L> {
    // e^(i-2) e^(j-2) = e^(k-2) with k = i + j - 2; what would come below e^-2 vanishes, because both start with e^-1.
    let mut r = Eps::ZERO;
    for i in 1..L - 1 { for j in 1..L - 1 { if i + j - 2 < L - 1 { r.0[i + j - 2] += p.0[i] * x.0[j]; } } }
    r
}

fn amplitudes<T: Real, const L: usize>(r: &Request, l: &Loops<T, L>, p: &Parts<T, L>, scale: &Scale<T>) -> Vec<Amp<T>> {
    let qq = r.channel == Channel::Qqbar;
    let last = match r.contribution { Contribution::OneLoopSquared => 2, Contribution::LightSquared => 1, _ => r.last_order };
    // What vanishes because theory says so: orders below the first one of each quantity.
    let amp = |name, x: &[Colours<Eps<T, L>>], start: i32, last: i32| Amp { name, first: -2, zero: (-2..=last).map(|o| o < start).collect(), v: (0..(last + 3) as usize).map(|o| x.iter().map(|h| h.map(|e| e.0[o])).collect()).collect(), weight: None };
    let mut v = vec![born(p)];
    let light = [if qq { -1 } else { 0 }, if qq { 0 } else { -1 }];
    if r.contribution == Contribution::LightQuark {
        let n = T::int(r.n_light);
        for (name, x, s) in [("light_bare", &p.light_bare, light[0]), ("light_renormalized", &p.light_renormalized, light[1])] {
            let x: Vec<_> = x.iter().map(|h| h.map(|e| e.scale(n))).collect();
            v.push(amp(name, &x, if r.n_light == 0 { 3 } else { s }, last));
        }
        return v;
    }
    if r.contribution != Contribution::LightSquared {
        for (n, x, s) in [("bare", &p.bare, -2), ("renormalized", &p.renormalized, -2), ("hard", &p.hard, 0), ("light_bare", &p.light_bare, light[0]), ("light_renormalized", &p.light_renormalized, light[1])] { v.push(amp(n, x, s, last)); }
        return v;
    }
    let (bare, ren, hard) = two_light_loops(l, p, scale);
    // The product of two series that are complete through e^1 and start with e^-1 is complete through e^0.
    v.push(amp("one_loop_bare", &p.light_bare, light[0], 1));
    v.push(amp("one_loop_renormalized", &p.light_renormalized, light[1], 1));
    v.push(amp("one_loop_hard", if qq { &p.light_renormalized } else { &p.light_bare }, 0, 1));
    v.push(amp("two_loop_bare", &bare, if qq { -2 } else { -1 }, 0));
    v.push(amp("two_loop_renormalized", &ren, if qq { 0 } else { -2 }, 0));
    v.push(amp("two_loop_hard", &hard, 0, 0));
    v
}

fn born<T: Real, const L: usize>(p: &Parts<T, L>) -> Amp<T> { Amp { name: "born", first: 0, zero: vec![false], v: vec![p.born.clone()], weight: None } }

/// The two-loop amplitude of order n_l^2, through e^0: bare, renormalised and hard.
#[allow(clippy::type_complexity)]
fn two_light_loops<T: Real, const L: usize>(l: &Loops<T, L>, p: &Parts<T, L>, scale: &Scale<T>) -> (Vec<Colours<Eps<T, L>>>, Vec<Colours<Eps<T, L>>>, Vec<Colours<Eps<T, L>>>) {
    let qq = l.event.channel == Channel::Qqbar;
    // With P the polarisation, L the one-loop amplitude of one flavour, z = 2/3 /(16 pi^2 e):
    //   q qbar: bare P L, renormalised (P + z) (L + z M0); the hard amplitude is the renormalised one.
    //   g g:    bare P L, renormalised (P + 2 z) L + z^2 M0, hard (P + z) L with hard one-loop amplitude L.
    let z = T::ratio(2, 3) * scale.measure;
    let z = if l.path.cut == Cut::Light { cut(z) } else { z };
    let factor: Vec<C<T>> = exp_e(C::real(scale.l_mu), L).into_iter().map(|c| c.scale(scale.measure)).collect();
    let pol = polarisation(l, l.path.second).mul_pow(&factor);
    let with = |k: i64| pol.plus(1, C::real(z * T::int(k)));
    let times = |a: &Eps<T, L>, x: &[Colours<Eps<T, L>>]| -> Vec<Colours<Eps<T, L>>> { x.iter().map(|h| h.map(|e| product(a, &e))).collect() };
    let bare = times(&pol, &p.light_bare);
    let (ren, hard) = if qq { let x = times(&with(1), &p.light_renormalized); (x.clone(), x) } else {
        let mut x = times(&with(2), &p.light_bare);
        for (x, b) in x.iter_mut().zip(&p.born) { for k in 0..3 { x[k].0[0] += b[k].scale(z * z); } }
        (x, times(&with(1), &p.light_bare))
    };
    (bare, ren, hard)
}

/// The one-loop input of the pole operator in units of alpha_s/(4 pi), split into powers of n_l.
fn pole_input<T: Real, const L: usize>(r: &Request, l: &Loops<T, L>, p: &Parts<T, L>, scale: &Scale<T>) -> poles::Input<T> {
    let inv = scale.measure.recip();
    let n = T::int(r.n_light);
    let ren = two_light_loops(l, p, scale).1;
    let of = |f: &dyn Fn(usize, usize, usize) -> C<T>| -> Vec<[poles::Vector<T>; 2]> { (0..16).map(|h| std::array::from_fn(|o| std::array::from_fn(|k| f(h, k, o)))).collect() };
    poles::Input {
        tree: p.born.clone(),
        hard: of(&|h, k, o| (p.hard[h][k].0[o + 2] - p.light_renormalized[h][k].0[o + 2].scale(n)).scale(inv)),
        light: of(&|h, k, o| p.light_renormalized[h][k].0[o + 2].scale(inv)),
        single: p.poles.iter().map(|x| x.map(|c| c[1].scale(inv))).collect(),
        squared: of(&|h, k, o| ren[h][k].0[o].scale(inv * inv)),
        n_light: r.n_light,
    }
}

/// Evaluation B, which is told by its reference line, uses the other form of the anomalous dimensions, and for the light flavours the
/// polynomial in n_l instead of its coefficient written out.
fn pole_amplitudes<T: Real, const L: usize>(r: &Request, l: &Loops<T, L>, p: &Parts<T, L>, scale: &Scale<T>) -> Vec<Amp<T>> {
    let mut v = vec![born(p)];
    let turned = |x: Vec<Vec<Colours<C<T>>>>| -> Vec<Vec<Colours<C<T>>>> { (0..x[0].len()).map(|o| x.iter().map(|h| h[o]).collect()).collect() };
    if r.contribution == Contribution::BornAndPoles {
        v.push(Amp { name: "infrared_poles", first: -2, zero: vec![false; 2], v: (0..2).map(|o| p.poles.iter().map(|x| x.map(|c| c[o])).collect()).collect(), weight: None });
        v.push(Amp { name: "ultraviolet_counterterm", first: -2, zero: (0..5).map(|o| o == 0).collect(), v: (0..5).map(|o| (0..16).map(|h| std::array::from_fn(|k| p.renormalized[h][k].0[o] - p.bare[h][k].0[o])).collect()).collect(), weight: Some(vec![0.0; 5]) });
        for (i, name) in ["charges_12", "charges_13", "charges_14", "charges_23", "charges_24", "charges_34"].into_iter().enumerate() { v.push(Amp { name, first: 0, zero: vec![false], v: vec![p.born.iter().map(|b| poles::charges(r.channel, i, b)).collect()], weight: Some(vec![0.0]) }); }
        return v;
    }
    let x = pole_input(r, l, p, scale);
    let soft = Soft::new(&l.event, scale.l_mu, &l.path, if l.last_line { Form::Charges } else { Form::Mixing }, l.fault, false);
    let inv = scale.measure.recip().to_f64();
    // Gamma0'/4 = -2 C and the largest entry of Gamma0/2.
    let unit = |k: usize| std::array::from_fn(|i| if i == k { C::<T>::one() } else { C::ZERO });
    let largest = (0..3).flat_map(|k| soft.gamma0(r.n_light, &unit(k))).map(|z| z.abs_f64()).fold(0.0, f64::max);
    let weight = vec![0.0, 0.0, 6.0 * inv, (6.0 + largest) * inv];
    let mut push = |name, zero: [bool; 4], weight: Vec<f64>, f: &dyn Fn(usize) -> [Colours<C<T>>; 4]| v.push(Amp { name, first: -4, zero: zero.to_vec(), v: turned((0..16).map(|h| f(h).to_vec()).collect()), weight: Some(weight) });
    if r.contribution == Contribution::GluonPoles {
        push("two_loop_poles", [false; 4], weight, &|h| soft.poles(r.n_light, &x.tree[h], Some(&x.at(h, r.n_light))));
        push("two_loop_poles_of_the_tree", [false; 4], vec![0.0; 4], &|h| soft.poles(r.n_light, &x.tree[h], None));
        return v;
    }
    let n = T::int(r.n_light);
    let zero = [true, r.n_light == 0, r.n_light == 0, r.n_light == 0];
    let light = |h: usize, with_hard: bool| if l.last_line { soft.light_polynomial(&x.tree[h], &if with_hard { x.hard[h] } else { [[C::ZERO; 3]; 2] }, &x.light[h]) } else { soft.light_poles(&x.tree[h], with_hard.then_some(&x.hard[h][0]), &x.light[h]) }.map(|v| poles::times(&v, n));
    push("light_poles", zero, weight.clone(), &|h| light(h, true));
    if r.channel == Channel::Gg { push("light_poles_without_pure_one_loop", zero, weight, &|h| light(h, false)); }
    v
}

fn rules(r: &Request) -> Vec<Rule> {
    let mut v = vec![Rule { name: "born".into(), terms: vec![(0, 0, 1)], real: true, first: 0, last: None }];
    let loops = |name: &str, i: usize, first: i32, last: i32| Rule { name: name.into(), terms: vec![(0, i, 2)], real: false, first, last: Some(last) };
    match r.contribution {
        Contribution::GluonPoles => for (i, q) in ["two_loop_poles", "two_loop_poles_of_the_tree"].iter().enumerate() { v.push(loops(q, i + 1, -4, -1)); },
        Contribution::LightPoles => for (i, q) in ["light_poles", "light_poles_without_pure_one_loop"].iter().enumerate().take(if r.channel == Channel::Gg { 2 } else { 1 }) { v.push(loops(q, i + 1, -4, -1)); },
        Contribution::LightQuark => for (i, q) in ["light_bare", "light_renormalized"].iter().enumerate() { v.push(loops(q, i + 1, -2, r.last_order)); },
        Contribution::BornAndPoles => {
            v.push(loops("infrared_poles", 1, -2, -1));
            v.push(loops("ultraviolet_counterterm", 2, -2, 2));
            for (i, q) in ["12", "13", "14", "23", "24", "34"].iter().enumerate() { v.push(Rule { name: format!("born_charges_{q}"), terms: vec![(0, i + 3, 1)], real: true, first: 0, last: Some(0) }); }
        }
        Contribution::FullVirtual => for (i, q) in QUANTITIES.iter().enumerate() { v.push(Rule { name: q.to_string(), terms: vec![(0, i + 1, 2)], real: false, first: -2, last: None }); },
        Contribution::OneLoopSquared => for (i, q) in QUANTITIES.iter().enumerate() { v.push(Rule { name: q.to_string(), terms: vec![(i + 1, i + 1, 1)], real: true, first: -4, last: None }); },
        Contribution::LightSquared => for (i, s) in ["bare", "renormalized", "hard"].iter().enumerate() {
            v.push(Rule { name: format!("born_two_loop_{s}"), terms: vec![(0, i + 4, 2)], real: false, first: -2, last: None });
            v.push(Rule { name: format!("one_loop_squared_{s}"), terms: vec![(i + 1, i + 1, 1)], real: true, first: -2, last: None });
            v.push(Rule { name: format!("double_virtual_{s}"), terms: vec![(0, i + 4, 2), (i + 1, i + 1, 1)], real: true, first: -2, last: None });
        },
    }
    v
}
impl Rule {
    /// Highest power for which every factor is there.
    fn last(&self, last_order: i32) -> i32 { if let Some(l) = self.last { l } else if self.name == "born" || self.first == -4 { 0 } else if self.terms == [(0, self.terms[0].1, 2)] && !self.name.starts_with("born_two") { last_order } else { 0 } }
    /// Index pairs of the orders of two amplitudes that make the power p.
    fn pairs<T>(&self, a: &Amp<T>, b: &Amp<T>, p: i32) -> Vec<(usize, usize)> { (0..a.v.len()).filter_map(|i| { let j = p - a.first - i as i32 - b.first; (0..b.v.len() as i32).contains(&j).then_some((i, j as usize)) }).collect() }
    fn helicities<T: Real>(&self, ch: Channel, x: &[Amp<T>], p: i32) -> Vec<C<T>> {
        (0..16).map(|h| {
            let mut s = C::ZERO;
            for &(l, r, f) in &self.terms { for (i, j) in self.pairs(&x[l], &x[r], p) { s += colour_product(ch, &x[l].v[i][h], &x[r].v[j][h]).scale(T::int(f)); } }
            if self.real { s.im = T::ZERO; }
            s
        }).collect()
    }
}

/// Exact statements about the constants and the external states, in addition to those of `checks.rs`.
fn more_relations<T: Real, const L: usize>(r: &Request, l: &Loops<T, L>, p: &Point) -> Vec<Relation> {
    let ev = &l.event;
    let mut v = vec![Relation { name: "constants", miss: Path { second: false, ..l.path }.constants::<T>().miss(&Constants::series()) }];
    // Spinors: psi-bar gamma^mu psi = 2 p^mu, zero between different helicities; gluons: e.e'* = -delta, e.p = 0.
    let mut miss = 0f64;
    let mut see = |x: C<T>, size: f64| { let m = x.abs_f64() / size; if !(m <= miss) { miss = m; } };
    for leg in 0..4 {
        let k = ev.sum[1 << leg];
        let k = if leg < 2 { k } else { k.map(|x| -x) };
        let size = k[0].to_f64().abs();
        for a in 0..2 { for b in 0..2 {
            let (x, y) = (&ev.states[leg][a], &ev.states[leg][b]);
            if leg < 2 && r.channel == Channel::Gg {
                see(cdot(x, &y.map(|c| c.conj())) + if a == b { C::one() } else { C::ZERO }, 1.0);
                if b == 0 { see(rdot(x, &k), size); }
            } else {
                // Legs 1 and 2 are rows, 0 and 3 columns; the bar takes one into the other.
                let dual = [y[2].conj(), y[3].conj(), y[0].conj(), y[1].conj()];
                let current = |m: usize| if leg == 1 || leg == 2 { bilinear(x, &gamma(m, &dual)) } else { bilinear(&dual, &gamma(m, x)) };
                // A massive spinor of the other helicity has a space-like current; only the mass term and the time component vanish.
                for m in 0..4 { let c = current(m); if a == b { see(c - C::real(k[m].mul_pow2(1)), size); } else if m == 0 { see(c, size); } }
            }
        } }
    }
    v.push(Relation { name: "external_states", miss });
    // The event in units of the top mass against the one that is printed: tops and beam directions are kept, all stand on their shells.
    let (m, mut miss) = (r.top_mass.value, 0f64);
    let top = p.momenta[0][0].to_f64();
    for i in 0..5 { for c in 0..4 { let u = ev.sum[1 << i][c].wide() * m; let d = (if i < 2 { u } else { -u }) - p.momenta[i][c]; miss = miss.max(d.to_f64().abs() / top); } }
    v.push(Relation { name: "event", miss });
    let (a, b) = (polarisation(l, false), polarisation(l, true));
    let top = b.0.iter().map(|c| c.abs_f64()).fold(0.0, f64::max);
    v.push(Relation { name: "light_polarisation", miss: (0..(L - 1).min(5)).map(|o| (a.0[o] - b.0[o]).abs_f64() / top).fold(0.0, f64::max) });
    v
}

/// Change of every number under the rounding of the input: [quantity][order][helicity][colour], [sum][order][helicity], [sum][order].
struct Moved { amps: Vec<Vec<Vec<Vec<f64>>>>, sums: Vec<Vec<(Vec<f64>, f64)>> }

fn moved<T: Real, const L: usize>(r: &Request, p: &Point, rules: &[Rule], used: &[usize], colours: usize) -> Result<Moved, Refusal> {
    let way = Way { path: paths(r.digits, Cut::None)[0], rotated: false, last_line: false };
    let r = &Request { cut: Cut::None, ..r.clone() };
    // The shift is enlarged until this number type resolves it; the change is linear.
    let top = p.momenta.iter().map(|v| v[0].to_f64()).fold(0.0, f64::max);
    let largest = p.size.iter().flatten().fold(0.0f64, |a, b| a.max(*b));
    let gain = (2f64.powi(-(T::BITS as i32) * 2 / 5).max(1e-20) * top / largest).max(1.0);
    let base = run::<T, L>(r, &p.momenta, way, false)?;
    let last = r.last_order;
    let mut out = Moved { amps: base.amps.iter().map(|a| vec![vec![vec![0.0; colours]; 16]; a.v.len()]).collect(), sums: rules.iter().map(|u| vec![(vec![0.0; 16], 0.0); (u.last(last) - u.first + 1) as usize]).collect() };
    for sample in 0..2 {
        let mut sign = api::signs(sample);
        let q: [[Wide; 4]; 5] = std::array::from_fn(|i| std::array::from_fn(|m| p.momenta[i][m] + Wide::from_f64_any(p.size[i][m] * gain * sign())));
        let x = run::<T, L>(r, &q, way, false)?;
        for (o, (a, b)) in out.amps.iter_mut().zip(x.amps.iter().zip(&base.amps)) { for i in 0..a.v.len() { for &h in used { for k in 0..colours { o[i][h][k] = o[i][h][k].max((a.v[i][h][k] - b.v[i][h][k]).abs_f64() / gain); } } } }
        for (o, u) in out.sums.iter_mut().zip(rules) { for (i, o) in o.iter_mut().enumerate() {
            let (a, b) = (u.helicities(r.channel, &x.amps, u.first + i as i32), u.helicities(r.channel, &base.amps, u.first + i as i32));
            let mut s = C::<T>::ZERO;
            for &h in used { let d = a[h] - b[h]; s += d; o.0[h] = o.0[h].max(d.abs_f64() / gain); }
            o.1 = o.1.max(s.abs_f64() / gain);
        } }
    }
    // Never below the mean over all helicities.
    let mean = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len().max(1) as f64).sqrt();
    for a in out.amps.iter_mut().flatten() { let f = mean(&used.iter().flat_map(|h| a[*h].clone()).collect::<Vec<_>>()); for h in used { for x in a[*h].iter_mut() { *x = api::INPUT_SAFETY * x.max(f); } } }
    for (v, s) in out.sums.iter_mut().flatten() { let f = mean(&used.iter().map(|h| v[*h]).collect::<Vec<_>>()); for h in used { v[*h] = api::INPUT_SAFETY * v[*h].max(f); } *s = api::INPUT_SAFETY * s.max(f * (used.len() as f64).sqrt()); }
    Ok(out)
}

/// One number type `T`, tested with the longer type `U`.
fn once<T: Real, const L: usize, U: Real, const M: usize>(r: &Request, p: &Point) -> Result<Answer, Refusal> {
    let path = paths(r.digits, r.cut);
    let colours = if r.channel == Channel::Gg { 3 } else { 2 };
    let used: Vec<usize> = (0..16).filter(|h| r.channel == Channel::Gg || (h >> 3 ^ h >> 2) & 1 == 1).collect();
    let a = run::<T, L>(r, &p.momenta, Way { path: path[0], rotated: false, last_line: false }, false)?;
    let b = run::<T, L>(r, &p.momenta, Way { path: path[1], rotated: true, last_line: true }, false)?;
    // For the poles also with the two gluons exchanged.
    let c = run::<U, M>(r, &p.momenta, Way { path: path[2], rotated: true, last_line: false }, r.contribution.has_poles() && r.channel == Channel::Gg)?;
    let gram = a.bare.smallest_gram;
    let (mut rest, mut largest) = (0f64, 0f64);
    let mut see = |x: C<T>| { let v = x.abs_f64(); if !(v <= rest) { rest = v; } };
    for h in 0..16 { for k in 0..colours { for o in 0..2 { see(a.parts.hard[h][k].0[o]); see(b.parts.hard[h][k].0[o]); largest = largest.max(a.parts.poles[h][k][o].abs_f64()); } } }
    let pole_rest = rest / largest;
    let mut rel = relations(&a.loops, &a.bare, path[1]).map_err(Refusal::Singular)?;
    rel.extend(more_relations(r, &a.loops, p));
    if r.contribution.has_poles() {
        let scale = Scale::new(r.top_mass.to::<T>(), r.mu_squared.to::<T>(), &path[0]);
        rel.extend(poles::relations(&a.loops.event, &scale, &path[0], &path[1], r.fault, &pole_input(r, &a.loops, &a.parts, &scale)).into_iter().map(|(name, miss)| Relation { name, miss }));
    }
    let worst = rel.iter().fold(&rel[0], |w, x| if x.miss > w.miss || x.miss.is_nan() { x } else { w }).clone();
    let last_bits = 2f64.powi(3 - T::BITS as i32);

    // Differences per amplitude: [quantity][order][helicity][colour].
    let up = |z: C<T>| C::<U>::new(U::from_wide(&z.re.wide()), U::from_wide(&z.im.wide()));
    let (mut ab, mut ac, mut two_way) = (vec![], vec![], 0f64);
    for q in 0..a.amps.len() {
        let (x, y, z) = (&a.amps[q], &b.amps[q], &c.amps[q]);
        let d = |f: &dyn Fn(usize, usize, usize) -> f64| -> Vec<Vec<Vec<f64>>> { (0..x.v.len()).map(|o| (0..16).map(|h| (0..colours).map(|k| f(o, h, k)).collect()).collect()).collect() };
        ab.push(d(&|o, h, k| (x.v[o][h][k] - y.v[o][h][k]).abs_f64()));
        ac.push(d(&|o, h, k| (up(x.v[o][h][k]) - z.v[o][h][k]).abs_f64()));
    }
    let top = |v: &Vec<Vec<f64>>| v.iter().flatten().fold(0.0f64, |m, x| if *x > m || x.is_nan() { *x } else { m });
    // Size of a quantity through e^0 and through the order in question.
    let size: Vec<Vec<f64>> = a.amps.iter().map(|x| { let m: Vec<f64> = x.v.iter().map(|v| v.iter().flatten().map(|c| c.abs_f64()).fold(0.0, f64::max)).collect(); (0..m.len()).map(|o| if x.weight.is_some() { m[o] } else { m[..=o.max((-x.first) as usize).min(m.len() - 1)].iter().copied().fold(0.0, f64::max) }).collect() }).collect();
    let mut amps: Vec<Amplitude> = vec![];
    let (mut third, mut remainder) = (0f64, 0f64);
    for (q, x) in a.amps.iter().enumerate() {
        // What is left of orders that vanish by theory. In the n_l^2 part it is the only place where a common factor shows.
        let left = x.v.iter().zip(&x.zero).filter(|(_, z)| **z).flat_map(|(v, _)| v.iter().flatten()).map(|c| c.abs_f64()).fold(0.0, f64::max);
        let whole = size[q].iter().copied().fold(0.0, f64::max);
        remainder = remainder.max(if whole > 0.0 { left / whole } else { 0.0 });
        let error: Vec<Vec<Vec<f64>>> = (0..x.v.len()).map(|o| {
            let (s, t) = (top(&ab[q][o]), top(&ac[q][o]));
            if !(s + t).is_finite() { return vec![vec![f64::INFINITY; colours]; 16]; }
            if size[q][o] > 0.0 || s.max(t) > 0.0 { two_way = two_way.max(s / size[q][o]); third = third.max(t / size[q][o]); }
            let common = s.max(t) + 10.0 * match &x.weight { Some(w) => rest * w[o], None => if q > 0 { rest.max(left) } else { 0.0 } } + (10.0 * worst.miss + last_bits) * size[q][o];
            (0..16).map(|h| (0..colours).map(|k| if used.contains(&h) { 10.0 * ab[q][o][h][k].max(ac[q][o][h][k]) + common } else { 0.0 }).collect()).collect()
        }).collect();
        let value = x.v.iter().map(|v| v.iter().map(|h| h[..colours].iter().map(|z| C { re: z.re.wide(), im: z.im.wide() }).collect()).collect()).collect();
        let n = x.v.len();
        amps.push(Amplitude { name: x.name, first: x.first, zero: x.zero.clone(), value, error, input: vec![vec![vec![0.0; colours]; 16]; n] });
    }
    if amps.iter().any(|a| a.error.iter().flatten().flatten().any(|e| !e.is_finite())) { return Err(Refusal::Unstable { difference: f64::INFINITY, limit: api::LIMIT_NORMAL, smallest_gram: gram }); }
    // What is refused without `digits` is refused here too.
    if !(two_way.max(third) <= api::LIMIT_NORMAL) { return Err(Refusal::Unstable { difference: two_way.max(third), limit: api::LIMIT_NORMAL, smallest_gram: gram }); }
    if !(pole_rest <= api::LIMIT_NORMAL) { return Err(Refusal::Poles { rest: pole_rest, limit: api::LIMIT_NORMAL }); }
    if !(worst.miss <= api::LIMIT_NORMAL) { return Err(Refusal::Relation { name: worst.name, miss: worst.miss, limit: api::LIMIT_NORMAL }); }

    let g = gram3(r.channel);
    let rules = rules(r);
    let mut sums: Vec<Sum> = vec![];
    for u in &rules {
        let n = (u.last(r.last_order) - u.first + 1) as usize;
        let mut s = Sum { name: u.name.clone(), real: u.real, first: u.first, zero: vec![], value: vec![], error: vec![], input: vec![0.0; n], helicity: vec![], helicity_error: vec![], helicity_input: vec![vec![0.0; 16]; n] };
        for i in 0..n {
            let p = u.first + i as i32;
            let (x, y, z) = (u.helicities(r.channel, &a.amps, p), u.helicities(r.channel, &b.amps, p), u.helicities(r.channel, &c.amps, p));
            // Linear propagation of the errors of the amplitudes, helicity by helicity.
            let mut e = vec![0f64; 16];
            let mut zero = true;
            for &(l, m, f) in &u.terms { for (i, j) in u.pairs(&a.amps[l], &a.amps[m], p) {
                zero &= a.amps[l].zero[i] || a.amps[m].zero[j];
                for &h in &used { for k in 0..colours { for n in 0..colours {
                    let w = f as f64 / 3.0 * g[k][n].abs() as f64;
                    e[h] += w * (a.amps[l].v[i][h][k].abs_f64() * amps[m].error[j][h][n] + amps[l].error[i][h][k] * a.amps[m].v[j][h][n].abs_f64());
                } } }
            } }
            let add = |v: &[C<T>]| v.iter().fold(C::ZERO, |s, x| s + *x);
            let (sx, sy, sz) = (add(&x), add(&y), z.iter().fold(C::<U>::ZERO, |s, x| s + *x));
            let direct = 10.0 * (sx - sy).abs_f64().max((up(sx) - sz).abs_f64());
            for h in &used { e[*h] = e[*h].max(10.0 * (x[*h] - y[*h]).abs_f64()) + last_bits * x[*h].abs_f64(); }
            s.zero.push(zero);
            s.value.push(C { re: sx.re.wide(), im: sx.im.wide() });
            s.error.push(e.iter().sum::<f64>().max(direct));
            s.helicity.push(x.iter().map(|z| C { re: z.re.wide(), im: z.im.wide() }).collect());
            s.helicity_error.push(e);
        }
        sums.push(s);
    }

    // The digits of the worst number that was asked for.
    let (mut ratio, mut at) = (0f64, String::new());
    let mut judge = |x: f64, name: &dyn Fn() -> String| if !(x <= ratio) { ratio = x; at = name(); };
    for s in &sums { for o in 0..s.value.len() {
        if s.zero[o] { continue; }
        let (v, e, power) = (s.value[o], s.error[o], s.first + o as i32);
        let modulus = v.re.to_f64().hypot(v.im.to_f64());
        judge(e / v.re.to_f64().abs(), &|| format!("{} e^{power}, sum over helicities", s.name));
        if !s.real { judge(e / modulus, &|| format!("{} e^{power}, sum over helicities", s.name)); }
        if r.summed { continue; }
        let top = s.helicity[o].iter().map(|z| z.re.to_f64().hypot(z.im.to_f64())).fold(0.0, f64::max);
        judge(s.helicity_error[o].iter().copied().fold(0.0, f64::max) / top, &|| format!("{} e^{power}, single helicities", s.name));
    } }
    if !r.summed { for x in &amps { for o in 0..x.value.len() {
        if x.zero[o] { continue; }
        let top = x.value[o].iter().flatten().map(|z| z.re.to_f64().hypot(z.im.to_f64())).fold(0.0, f64::max);
        judge(x.error[o].iter().flatten().copied().fold(0.0, f64::max) / top, &|| format!("{} e^{}, colour amplitudes", x.name, x.first + o as i32));
    } } }
    let causes = [(10.0 * two_way, format!("difference of two evaluations with {} bits", T::BITS)), (10.0 * third, format!("difference from {} bits and a third path", U::BITS)), (10.0 * worst.miss, format!("exact relation {}", worst.name)), (10.0 * pole_rest.max(remainder), "poles that do not cancel".into()), (last_bits, "last bits of the number type".into())];
    let cause = causes.iter().fold(&causes[0], |a, b| if b.0 > a.0 { b } else { a });
    let reached = if ratio.is_finite() && ratio < 1.0 { (-ratio.log10()).floor() as u32 } else { 0 };

    let decimals = (T::BITS as f64 * std::f64::consts::LOG10_2) as usize + 3;
    let line = p.line((r.digits as usize + 40).min(190)).map_err(Refusal::Singular)?;
    let mut answer = Answer {
        requested: r.digits, reached, limited_by: format!("{at}: {}", cause.1), bits: T::BITS, bits_of_test: U::BITS, event: p.clone(), decimals, line, amplitudes: amps, sums,
        diagnostics: Diagnostics { bits: T::BITS, repeated: None, relations: rel, pole_rest, two_way_difference: two_way.max(third), input_shift: p.misfit, smallest_gram: gram, diagrams: process(r.channel).diagrams.len(), scalar_integrals: process(r.channel).tensors.scalars.nodes.len() },
    };
    // The input only when the digits are there, or nothing better follows: it costs three evaluations.
    if p.size.iter().flatten().any(|x| *x > 0.0) {
        let m = match moved::<Dd, L>(r, p, &rules, &used, colours) { Err(Refusal::Singular(_)) => moved::<Q256, L>(r, p, &rules, &used, colours)?, x => x? };
        for (x, m) in answer.amplitudes.iter_mut().zip(m.amps) { x.input = m; }
        for (x, m) in answer.sums.iter_mut().zip(m.sums) { for (o, (h, s)) in m.into_iter().enumerate() { x.helicity_input[o] = h; x.input[o] = s; } }
    }
    Ok(answer)
}

/// The sum of |tree|^2 over helicities and colours, without any loop: value, error, and the change under the rounding of the input.
/// Two frames, the second with the longer number type; longer types until the digits asked for are there. The loop entries of `r` are not used.
pub fn tree(r: &Request) -> Result<(Wide, f64, f64), Refusal> {
    check_digits(r.digits).map_err(Refusal::Input)?;
    let p = r.point().map_err(Refusal::Input)?;
    fn sum<T: Real>(r: &Request, p: &[[Wide; 4]; 5], rotated: bool) -> Result<Wide, Refusal> {
        let ev = event::<T>(r, p, rotated)?;
        let s = crate::amplitude::born(&ev).iter().fold(C::<T>::ZERO, |s, b| s + colour_product(r.channel, b, b));
        let m = r.top_mass.to::<T>();
        Ok((s.re / (m * m)).wide())
    }
    fn pair<T: Real, U: Real>(r: &Request, p: &Point) -> Result<(Wide, f64), Refusal> {
        let (a, b) = (sum::<T>(r, &p.momenta, false)?, sum::<U>(r, &p.momenta, true)?);
        Ok((a, 10.0 * (a - b).to_f64().abs() + 2f64.powi(3 - T::BITS as i32) * a.to_f64().abs()))
    }
    let enough = |x: &(Wide, f64)| x.1 <= 10f64.powi(-(r.digits as i32)) * x.0.to_f64().abs();
    let mut x = (Wide::ZERO, f64::INFINITY);
    for level in match r.digits { 0..=23 => 0, 24..=62 => 1, 63..=100 => 2, _ => 3 }..4 {
        x = match level { 0 => pair::<Dd, Q256>(r, &p)?, 1 => pair::<Q256, Fl<6>>(r, &p)?, 2 => pair::<Fl<6>, Fl<8>>(r, &p)?, _ => pair::<Fl<8>, Wide>(r, &p)? };
        if enough(&x) { break; }
    }
    if !x.1.is_finite() { return Err(Refusal::Unstable { difference: f64::INFINITY, limit: api::LIMIT_NORMAL, smallest_gram: 0.0 }); }
    let mut input = 0f64;
    if p.size.iter().flatten().any(|x| *x > 0.0) {
        // Enlarged until doubles of doubles resolve it; the change is linear.
        let (top, largest) = (p.momenta.iter().map(|v| v[0].to_f64()).fold(0.0, f64::max), p.size.iter().flatten().fold(0.0f64, |a, b| a.max(*b)));
        let gain = (1e-12 * top / largest).max(1.0);
        for sample in 0..2 {
            let mut sign = api::signs(sample);
            let q: [[Wide; 4]; 5] = std::array::from_fn(|i| std::array::from_fn(|m| p.momenta[i][m] + Wide::from_f64_any(p.size[i][m] * gain * sign())));
            input = input.max((sum::<Q256>(r, &q, false)? - x.0).to_f64().abs() / gain);
        }
    }
    Ok((x.0, x.1, api::INPUT_SAFETY * input))
}

/// The answer for the amplitudes in the form of `api`: doubles, whose errors contain the last bit of a double.
pub fn as_doubles(r: &Request, x: &Answer) -> Option<OneLoop> {
    if r.contribution != Contribution::FullVirtual { return None; }
    let z = |c: &C<Wide>| C { re: c.re.to_f64(), im: c.im.to_f64() };
    let ulp = |c: &C<Wide>, e: f64| e + f64::EPSILON * z(c).abs_f64();
    let sum = |s: &Sum| Interference { value: s.value.iter().map(z).collect(), error: s.value.iter().zip(&s.error).map(|(v, e)| ulp(v, *e)).collect(), input: s.input.clone() };
    let one = |s: &Sum, h: usize| Interference { value: s.helicity.iter().map(|v| z(&v[h])).collect(), error: (0..s.value.len()).map(|o| ulp(&s.helicity[o][h], s.helicity_error[o][h])).collect(), input: s.helicity_input.iter().map(|v| v[h]).collect() };
    let sign = |h: usize, bit: usize| if h >> bit & 1 == 1 { 1i8 } else { -1 };
    let helicities = (0..16).map(|h| {
        let b = &x.amplitudes[0];
        Helicity {
            helicities: [sign(h, 3), sign(h, 2), sign(h, 1), sign(h, 0)], born: b.value[0][h].iter().map(z).collect(), born_error: b.value[0][h].iter().zip(&b.error[0][h]).map(|(v, e)| ulp(v, *e)).collect(), born_squared: x.sums[0].helicity[0][h].re.to_f64(),
            amplitudes: std::array::from_fn(|q| { let a = &x.amplitudes[q + 1]; Block { value: a.value.iter().map(|v| v[h].iter().map(z).collect()).collect(), error: a.value.iter().zip(&a.error).map(|(v, e)| v[h].iter().zip(&e[h]).map(|(v, e)| ulp(v, *e)).collect()).collect(), input: a.input.iter().map(|v| v[h].clone()).collect() } }),
            interference: std::array::from_fn(|q| one(&x.sums[q + 1], h)),
        }
    }).collect();
    let born = &x.sums[0];
    Some(OneLoop { channel: r.channel, mu_squared: r.mu_squared.f64(), last_order: r.last_order, helicities, born: born.value[0].re.to_f64(), born_error: ulp(&born.value[0], born.error[0]), born_input: born.input[0], n_light: r.n_light, interference: std::array::from_fn(|q| sum(&x.sums[q + 1])), diagnostics: x.diagnostics.clone() })
}
