//! Exact relations that are tested in every run. They see mistakes that change finite parts only and leave the poles alone.
//!
//! | relation | channel | what it ties together |
//! |---|---|---|
//! | Ward identity of gluon 1 and of gluon 2 | g g | all diagrams, tensors, mass counterterm |
//! | loop gluons may carry any longitudinal part | q qbar | all diagrams with a loop gluon on a quark line, tensors |
//! | gluons of 4 instead of 4 - 2e components | both | place where the dimension of the gluon enters |
//! | integrals solved directly in 6 - 2e dimensions | both | every scalar integral |
//! | top triangle from its reduction by hand | both | sign and size of the top loops with the Higgs boson |
//! | counterterms from on-shell integrals | both | finite parts of mass, field and decoupling |
//! | quark loops in the s-channel gluon by hand | both | sign and size of the light loops and of the top loops without the Higgs boson |
//! | light-quark loop in closed form | q qbar | logarithm of that loop |
use crate::amplitude::{assemble, counterterms, longitudinal_sum, process, sum_diagrams, Bare, Colours, Loops};
use crate::diagrams::Current;
use crate::kinematics::{cdot, rdot, Channel};
use crate::num::{exp_e, Constants, Eps, Real, C};
use crate::numerators::Externals;
use crate::scalars::{dimension_miss, Path, ALL};

/// A relation with its miss, relative to the size of its terms.
#[derive(Clone, Debug, PartialEq)]
pub struct Relation { pub name: &'static str, pub miss: f64 }

fn largest<T: Real, const L: usize>(x: &[Colours<Eps<T, L>>], o: usize) -> f64 {
    // A not-a-number must not get lost in a maximum.
    x.iter().flatten().map(|e| e.0[o].abs_f64()).fold(0.0, |a, b| if b > a || b.is_nan() { b } else { a })
}
fn worse(a: f64, b: f64) -> f64 { if b > a || b.is_nan() { b } else { a } }

/// `other`: a path for the integrals that differs from the one used for `l`.
pub fn relations<T: Real, const L: usize>(l: &Loops<T, L>, b: &Bare<T, L>, other: Path) -> Result<Vec<Relation>, String> {
    let channel = l.event.channel;
    let mut out = vec![];
    if channel == Channel::Gg {
        out.push(Relation { name: "ward_gluon_1", miss: ward(l, b, 0) });
        out.push(Relation { name: "ward_gluon_2", miss: ward(l, b, 1) });
    } else {
        let (sum, size) = longitudinal_sum(l)?;
        // Orders that vanish are measured against the size up to e^0.
        let mut top = size[..3].iter().copied().fold(0.0, f64::max);
        let miss = (0..L - 1).fold(0.0, |m, o| { top = top.max(size[o]); worse(m, largest(&sum, o) / top) });
        out.push(Relation { name: "longitudinal_loop_gluons", miss });
        out.push(Relation { name: "light_loop", miss: light_loop(b) });
    }
    out.push(Relation { name: "gluon_dimension", miss: gluon_dimension(b) });
    out.push(Relation { name: "integrals_in_6_dimensions", miss: dimension_miss(&process(channel).tensors.scalars, &l.scalars, other)? });
    out.push(Relation { name: "top_counterterms", miss: top_counterterms(l) });
    out.push(Relation { name: "quark_bubbles", miss: quark_bubbles(l, b) });
    out.push(Relation { name: "top_triangle", miss: triangle(l, b) });
    Ok(out)
}

/// A gluon polarised along its momentum decouples from the renormalised amplitude, order by order in e and for each colour
/// structure. The light-quark loops vanish separately. Relative to the amplitude times the energy of the gluon in units of m_t.
fn ward<T: Real, const L: usize>(l: &Loops<T, L>, b: &Bare<T, L>, leg: usize) -> f64 {
    let zero = sum_diagrams(&l.event.longitudinal(leg), l);
    let (z, f) = (assemble(&zero, 1.0, 1.0, 5), assemble(b, 1.0, 1.0, 5));
    let energy = l.event.sum[1 << leg][0].to_f64().abs().max(1.0);
    let mut top = (0..3).map(|o| largest(&f.renormalized, o) * energy).fold(0.0, f64::max);
    (0..L - 1).fold(0.0, |m, o| {
        top = top.max(largest(&f.renormalized, o) * energy);
        worse(m, worse(largest(&z.renormalized, o), largest(&z.light_bare, o)) / top)
    })
}

/// The amplitude with D_s = 4 - 2e gluon components minus that with D_s = 4 is -2e dA/dD_s; at e^0 it is fixed by the pole of dA/dD_s.
///
/// That pole follows from how the known poles depend on D_s:
/// * collinear: P_qq has -(4 - D_s)/2 (1 - z), so gamma_q = C_F (3/2 - (D_s-4)/4); gamma_g = C_A (11/6 - (D_s-4)/12) + ... .
///   Each beam contributes -gamma/e: together 2 C_F/4 = 2/3 for q qbar, 2 C_A/12 = 1/2 for g g;
/// * mass and field of the top: d(delta m/m)/dD_s = -C_F e^(gamma e) Gamma(1+e) / (2 e (1-e)), pole -2/3, the same for the field;
///   Born takes it twice (field, Yukawa coupling), the mass insertion once;
/// * coupling: beta_0 = 11 - (D_s-4)/2, so the counterterm -beta_0/e changes by +1/2.
///
/// Bare diagrams = infrared pole - counterterms: Born x (2/3 + 4/3 - 1/2) or (1/2 + 4/3 - 1/2), insertion x 2/3.
fn gluon_dimension<T: Real, const L: usize>(b: &Bare<T, L>) -> f64 {
    let c = if b.event.channel == Channel::Gg { T::ratio(4, 3) } else { T::ratio(3, 2) };
    let (mut miss, size) = (0f64, largest(&b.rest, 2));
    for h in 0..16 { for k in 0..3 {
        let d = b.rest[h][k] - b.four[h][k];
        let want = (b.born[h][k].scale(c) + b.insertion[h][k].scale(T::ratio(2, 3))).scale(T::int(-2));
        for x in [d.0[0], d.0[1], d.0[2] - want] { miss = worse(miss, x.abs_f64()); }
    } }
    miss / size
}

/// 3/2 x 2 (1-e)/(3-2e) x massless bubble x e, at mu = m_t, orders e^-1 (coefficient of the pole; the entry before it is zero) and up:
/// 3 (1-e)/((3-2e)(1-2e)) = 1 + 5/3 e + 28/9 e^2 + 164/27 e^3 + ..., times exp(l e), times
/// exp(gamma e) Gamma(1+e) Gamma(1-e)^2 / Gamma(1-2e) = 1 - pi^2/12 e^2 - 7/3 zeta(3) e^3 + ... .
pub fn bubble_series<T: Real>(s: T, k: &Constants<T>) -> [C<T>; 5] {
    let l = C::new(-s.ln(), k.pi);
    let r = |a, b| C::real(T::ratio(a, b));
    let one = r(5, 3) + l;
    let z = C::real(k.pi * k.pi / T::int(12));
    let two = r(28, 9) + l * r(5, 3) + (l * l).half_c() - z;
    let l2 = (l * l).half_c();
    let three = r(164, 27) + l * r(28, 9) + l2 * r(5, 3) + l2 * l * r(1, 3) - z * one - C::real(k.zeta3) * r(7, 3);
    [C::ZERO, C::one(), one, two, three]
}

/// q qbar: one massless flavour in the gluon propagator is -4/3 (1-e)/(3-2e) x 3/2 x bubble x Born; at mu = m_t
/// -(2/3) [1/e + 5/3 + l + (28/9 + 5/3 l + l^2/2 - pi^2/12) e], l = -ln(-s).
fn light_loop<T: Real, const L: usize>(b: &Bare<T, L>) -> f64 {
    let series = bubble_series(b.event.square[3], &b.path.constants());
    let (mut miss, mut size) = (0f64, 0f64);
    for o in 0..L - 1 { for h in 0..16 { for k in 0..2 {
        let want = b.born[h][k] * series[o].scale(T::ratio(-2, 3));
        miss = worse(miss, (b.light[h][k].0[o] - want).abs_f64());
        size = size.max(want.abs_f64());
    } } }
    miss / size
}

/// The counterterms are written with Gamma functions. The same from two integrals of the event, solved with all the others:
/// delta m/m = delta Z = -4/3 (3 - 2e) B0(m^2; 0, m) and, for the top loop at zero momentum, 2/3 (e - 1) J1(m).
fn top_counterterms<T: Real, const L: usize>(l: &Loops<T, L>) -> f64 {
    let ch = l.event.channel;
    let nodes = &process(ch).tensors.scalars.nodes;
    let at = |f: &dyn Fn(&[(u8, u8)]) -> bool| nodes.iter().position(|n| f(&n.lines)).expect("on-shell integral");
    let bubble = l.scalars.value[at(&|x| x.len() == 2 && x[0].0 != x[1].0 && x.iter().any(|y| y.1 == 4 || y.1 == 8))][0];
    let tadpole = l.scalars.value[at(&|x| x.len() == 1 && x[0].0 == 1)][0];
    // At ln(mu^2/m^2) = 1, so that the logarithms are tested too.
    let c = counterterms::<T, L>(ch, T::one(), l.fault, &l.path);
    let scale = exp_e(C::one(), L);
    let mass = bubble.lin(T::int(3), T::int(-2)).scale(T::ratio(-4, 3)).mul_pow(&scale);
    let mut pairs = vec![(c.mass, mass), (c.field, mass)];
    if ch == Channel::Qqbar { pairs.push((c.heavy, tadpole.lin(-T::one(), T::one()).scale(T::ratio(2, 3)).mul_pow(&scale))); }
    pairs.iter().flat_map(|(a, b)| (0..L - 1).map(move |o| (a.0[o] - b.0[o]).abs_f64())).fold(0.0, worse)
}

/// The integral of one or two top (or massless) lines, as 1/D or 1/(D D).
pub(crate) fn simple<T: Real, const L: usize>(l: &Loops<T, L>, mass: u8, s: Option<u8>) -> Eps<T, L> {
    let nodes = &process(l.event.channel).tensors.scalars.nodes;
    let i = nodes.iter().position(|n| n.lines.iter().all(|x| x.0 == mass) && match s { None => n.lines.len() == 1, Some(s) => n.lines.len() == 2 && n.lines.iter().all(|x| x.1 == s || x.1 == ALL ^ s) }).expect("integral of a closed quark loop");
    let v = l.scalars.value[i][0];
    if s.is_none() { -v } else { v }
}
/// Colour vector of an s-channel gluon with the sign of the release, colour trace tr(T^a T^b) = 1/2 taken out twice:
/// the pair of gluons carries f^abc T^c = -i [T^a, T^b]; for q qbar the sign is -1.
fn s_channel<T: Real>(channel: Channel) -> [C<T>; 3] {
    let one = C::<T>::one();
    if channel == Channel::Gg { [one.mul_i(3), one.mul_i(1), C::ZERO] } else { [-one, C::ZERO, C::ZERO] }
}

/// Quark loop in the propagator of the s-channel gluon (momentum q) between conserved currents J1 and J2:
/// 4 J1.J2 [2 B00 - T + q^2 B0 / 2], (3 - 2e) B00 = T/2 + (m^2 - q^2/4) B0, with a closed loop (-1) and tr(T^a T^b) = 1/2.
/// The Ward identities tie all other loops of the same quark to this one, but not their common sign.
fn quark_bubbles<T: Real, const L: usize>(l: &Loops<T, L>, b: &Bare<T, L>) -> f64 {
    let ev = &l.event;
    let mut ext = Externals::new(ev);
    let (j1, j2) = (ext.current(if ev.channel == Channel::Gg { Current::G12 } else { Current::Beams }), ext.current(Current::TopsHiggs));
    let col = s_channel::<T>(ev.channel);
    let s = ev.square[3];
    let mut worst = 0f64;
    for mass in 0..2u8 {
        let t = if mass == 1 { simple(l, 1, None) } else { Eps::ZERO };
        let b0 = simple(l, mass, Some(3));
        let b00 = (t.scale(T::ratio(1, 2)) + b0.scale(T::int(mass as i64) - s.mul_pow2(-2))).div_lin(T::int(3), T::int(-2));
        let loop_ = (b00.scale(T::int(2)) - t + b0.scale(s.half())).scale(T::int(-2));
        let (mut miss, mut size) = (0f64, 0f64);
        for h in 0..16 {
            let jj = cdot(&j1.v[h], &j2.v[h]);
            for k in 0..3 { for o in 0..L - 1 {
                let want = loop_.0[o] * jj * col[k];
                size = size.max(want.abs_f64());
                miss = worse(miss, (b.bubbles[mass as usize][h][k].0[o] - want).abs_f64());
            } }
        }
        worst = worse(worst, miss / size);
    }
    worst
}

/// Top loop with the Higgs boson between two gluons that end on conserved currents J1 (momentum q1) and J2 (q2).
///
/// The trace, with k on the line between the gluons, is 4 [4 J1.k J2.k + J1.q2 J2.q1 - J1.J2 (k^2 - 1 + q1.q2)] in units of m_t;
/// both directions of the loop are equal. Its two tensor coefficients C00 and C12 are taken from the contraction
/// identities of Passarino and Veltman, not from the reduction of tensors.rs.
fn triangle<T: Real, const L: usize>(l: &Loops<T, L>, b: &Bare<T, L>) -> f64 {
    let ev = &l.event;
    let plan = &process(ev.channel).tensors.scalars;
    let (s1, s2, sh) = (3u8, 12u8, 16u8);
    let bubble = |s: u8| simple(l, 1, Some(s));
    let i3 = plan.nodes.iter().position(|n| n.lines.len() == 3 && n.lines.iter().all(|x| x.0 == 1 && [s1, s2, sh].contains(&x.1))).expect("top triangle");
    // Integrals of 1/(D D) and 1/(D D D); D1 stands after gluon 1, D2 before gluon 2.
    let (b01, b02, b12, c0) = (bubble(s1), bubble(s2), bubble(sh), -l.scalars.value[i3][0]);
    let (q1, q2) = (ev.sum[s1 as usize], ev.sum[s2 as usize]);
    let (a, d) = (ev.square[s1 as usize], ev.square[s2 as usize]);
    // p1 = q1, p2 = -q2; x = p1.p2 = -(q1.q2)
    let q12 = (ev.square[sh as usize] - a - d).half();
    let x = -q12;
    let det = (a * d - x * x).recip();
    let r1 = (b02 - b12 - c0.scale(a)).scale(T::ratio(1, 2));
    let r2 = (b01 - b12 - c0.scale(d)).scale(T::ratio(1, 2));
    let c1 = (r1.scale(d) - r2.scale(x)).scale(det);
    let c2 = (r2.scale(a) - r1.scale(x)).scale(det);
    let c00 = (b12.scale(T::ratio(1, 2)) + c0 + (c1.scale(a) + c2.scale(d)).scale(T::ratio(1, 2))).div_lin(T::int(2), T::int(-2));
    let quarter = T::ratio(1, 4);
    let e2 = (b12 - b02).scale(quarter) - c2.scale(a.half()); // a C12 + x C22
    let e4 = b12.scale(quarter) - c2.scale(d.half()) - c00; // x C12 + d C22
    let c12 = (e2.scale(d) - e4.scale(x)).scale(det);
    let mut ext = Externals::new(ev);
    let gg = ev.channel == Channel::Gg;
    let (j1, j2) = (ext.current(if gg { Current::G12 } else { Current::Beams }), ext.current(Current::Tops));
    // Three vertices i, three propagators i, a closed loop: +1. Colour: tr(T^a T^b) = 1/2, two directions.
    let col = s_channel::<T>(ev.channel);
    let (mut miss, mut size) = (0f64, largest(&b.rest, 2));
    for h in 0..16 {
        let (v1, v2) = (&j1.v[h], &j2.v[h]);
        let (jj, m) = (cdot(v1, v2), rdot(v1, &q2) * rdot(v2, &q1));
        let four = T::int(4);
        let v = (c00.cmul(jj) - c12.cmul(m)).scale(four) + c0.cmul(m) - (b12 + c0.scale(q12)).cmul(jj);
        let v = v.scale(four);
        for k in 0..3 { for o in 0..L - 1 {
            let (want, got) = (v.0[o] * col[k], b.triangles[h][k].0[o]);
            size = size.max(want.abs_f64());
            miss = worse(miss, (got - want).abs_f64());
        } }
    }
    miss / size
}
