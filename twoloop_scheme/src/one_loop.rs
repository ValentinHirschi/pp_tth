//! One-loop amplitude and its mass insertion for every helicity, colour structure, power of N and
//! flavour of the closed loop.
use crate::colour::{Poly, diagram};
use crate::dual::Du;
use crate::insertion::dual_scalars;
use crate::series::{Ser, Vect, vzero};
use oneloop_live::amplitude::{Way, process};
use oneloop_live::diagrams::{COLOUR_UNIT, Kind};
use oneloop_live::kinematics::{Channel, Event};
use oneloop_live::num::{C, Eps, Real, exp_e};
use oneloop_live::numerators::Externals;
use oneloop_live::scalars::evaluate;
use oneloop_live::tensors::{moments, weights};
use std::sync::OnceLock;

/// Orders of eps that are kept: the amplitude is given through `eps^LAST`.
const LAST: usize = 2;
const LENGTH: usize = 8;

fn colours(channel: Channel) -> &'static Vec<[Poly; 3]> {
    static LISTS: [OnceLock<Vec<[Poly; 3]>>; 2] = [OnceLock::new(), OnceLock::new()];
    LISTS[(channel == Channel::Gg) as usize]
        .get_or_init(|| process(channel).diagrams.iter().map(|d| diagram(&d.kind)).collect())
}

/// Amplitudes in units of the top mass, without `1/(16 pi^2)`, at mu = m_t.
pub struct Amplitude<T> {
    pub event: Event<T>,
    pub born: Vec<Vect<T>>,
    /// `m dB/dm` and `m^2 d^2B/dm^2` with respect to the mass of the inner top lines.
    pub first: Vec<Vect<T>>,
    pub second: Vec<Vect<T>>,
    pub loops: Vec<Vect<T>>,
    /// `m d/dm` of the loops in the same sense.
    pub insertion: Vec<Vect<T>>,
    /// Internal tests: two forms of the derivatives of integrals and of the tree.
    pub miss: f64,
}

fn lift<T: Real>(e: &Event<T>) -> Event<Du<T>> {
    let r = |x: T| Du { v: x, d: T::ZERO };
    Event {
        channel: e.channel,
        sum: e.sum.map(|v| v.map(r)),
        square: e.square.map(r),
        states: e.states.map(|s| s.map(|v| v.map(|c| C::new(r(c.re), r(c.im))))),
    }
}

pub fn evaluate_event<T: Real>(event: &Event<T>, way: Way) -> Result<Amplitude<T>, String> {
    let channel = event.channel;
    let list = process(channel);
    let plan = &list.tensors;
    let scalars = evaluate::<T, LENGTH>(&plan.scalars, &event.square, way.path)?;
    let (scalars, mut miss) = dual_scalars(&plan.scalars, &event.square, &scalars, LAST as i64);
    let lifted = lift(event);
    let moments = moments(plan, &lifted, &scalars, way.last_line)?;
    let routed = plan.routed.iter().zip(&moments);
    let weights: Vec<Vec<Eps<Du<T>, LENGTH>>> =
        routed.map(|(r, m)| weights(m, r.lines.len(), r.rank)).collect();
    // Beam vertices, gluon and sign of the release, as in the library.
    let global = if channel == Channel::Qqbar { 2 } else { 0 };
    let mut external = Externals::new(&lifted);
    let new = || (0..16).map(|_| vzero::<T>()).collect::<Vec<_>>();
    let (mut loops, mut insertion) = (new(), new());
    for (d, colour) in list.diagrams.iter().zip(colours(channel)) {
        let (heavy, light) = match &d.kind {
            Kind::Quarks { heavy, .. } => (*heavy as u8, !*heavy as u8),
            _ => (0, 0),
        };
        let factor = T::ratio(d.factor.0, d.factor.1);
        let w = &weights[d.routed];
        for (h, n) in external.numerators(d).iter().enumerate() {
            let Some(n) = n else { continue };
            let (mut main, mut extra) = (Eps::<Du<T>, LENGTH>::ZERO, Eps::<Du<T>, LENGTH>::ZERO);
            for (sum, list) in [(&mut main, &n.main), (&mut extra, &n.extra)] {
                for (c, w) in list.iter().zip(w.iter()) {
                    if !c.is_zero() {
                        sum.add_cscaled(w, *c);
                    }
                }
            }
            let v = main + extra.lin(-Du::one(), Du::int(-2));
            for (k, polynomial) in colour.iter().enumerate() {
                for (n, c) in polynomial {
                    let part = |q: crate::colour::Q| T::ratio(q.0 as i64, q.1 as i64);
                    let c = C::new(part(c[0]), part(c[1])).mul_i(d.phase + global).scale(factor);
                    for o in 0..LAST + 3 {
                        let (e, x) = (o as i32 - 2, v.0[o]);
                        loops[h][k].add_at((*n, heavy, light), e, C::new(x.re.v, x.im.v) * c);
                        insertion[h][k].add_at((*n, heavy, light), e, C::new(x.re.d, x.im.d) * c);
                    }
                }
            }
        }
    }
    let (mut born, mut first, mut second) = (new(), new(), new());
    for (legs, c) in &list.trees {
        let sign = (2 * (legs.len() as u8 + 1) + global) & 3;
        for (h, (b, m)) in external.tree(legs).into_iter().enumerate() {
            miss = miss.max((C::new(b.re.d, b.im.d) - C::new(m.re.v, m.im.v)).abs_f64());
            for k in 0..3 {
                let c = C::new(T::ratio(c[k].0, COLOUR_UNIT), T::ratio(c[k].1, COLOUR_UNIT)).mul_i(sign);
                born[h][k].add_at((0, 0, 0), 0, C::new(b.re.v, b.im.v) * c);
                first[h][k].add_at((0, 0, 0), 0, C::new(m.re.v, m.im.v) * c);
                second[h][k].add_at((0, 0, 0), 0, C::new(m.re.d, m.im.d) * c);
            }
        }
    }
    Ok(Amplitude { event: event.clone(), born, first, second, loops, insertion, miss })
}

/// Multiplies every order by `exp(l eps)`.
pub fn at_scale<T: Real>(v: &Vect<T>, l: T) -> Vect<T> {
    let e: Vec<T> = exp_e(C::real(l), 9).iter().map(|c| c.re).collect();
    let s = Ser::real((0, 0, 0), 0, &e);
    v.clone().map(|x| x.mul(&s))
}
