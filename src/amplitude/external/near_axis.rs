//! Tops, antitops and beams along the z axis and close to it: spinors against HEPKit's own expression
//! with many digits, trees against those of a rotated event, both also with the old binary64 expression.
use super::*;
use crate::amplitude::{GgBorn, QqBorn};
use feynkit_kinematics::Rotation;
use std::{array, cell::Cell};
use symbolica::prelude::{Float, Real, RealLike};

thread_local! { static OLD: Cell<bool> = const { Cell::new(false) }; }
pub(super) fn old_expression() -> bool {
    OLD.get()
}
/// Run `f` with HEPKit's binary64 spinors, on this thread only.
pub(crate) fn with_old_expression<T>(f: impl FnOnce() -> T) -> T {
    OLD.set(true);
    let out = f();
    OLD.set(false);
    out
}

const MASS: [f64; 5] = [0., 0., 173.3, 173.3, 125.];
const KINDS: [WavefunctionKind; 4] =
    [WavefunctionKind::U, WavefunctionKind::UBar, WavefunctionKind::V, WavefunctionKind::VBar];
const PT: [f64; 12] = [100., 10., 1., 0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 0.];
const GOAL: f64 = 1e-13;
/// HEPKit's |p|+p_z loses twice the digits of p_T/|p|, here up to 410 decimal digits.
const BITS: u32 = 2000;

fn on_shell(p: [f64; 3], m: f64) -> [f64; 4] {
    [m.hypot(p[0]).hypot(p[1]).hypot(p[2]), p[0], p[1], p[2]]
}
/// Top (`leg` 2) or antitop (`leg` 3) with this transverse momentum along ±z; the other one is generic.
fn event(leg: usize, pt: f64, sign: f64) -> [[f64; 4]; 5] {
    let mut v = [[50., 80., 20.]; 2];
    v[leg - 2] = [0.6 * pt, -0.8 * pt, sign * 200.];
    let [t, a] = v;
    let [t, a, h] = [(t, 2), (a, 3), (array::from_fn(|i| -t[i] - a[i]), 4)].map(|(p, i)| on_shell(p, MASS[i]));
    let e = (t[0] + a[0] + h[0]) / 2.;
    [[e, 0., 0., e], [e, 0., 0., -e], t, a, h]
}
fn size(z: C64) -> f64 {
    z.re.hypot(z.im)
}
fn precise(x: f64) -> Float {
    Float::with_val(BITS, x)
}
/// HEPKit with many digits; the energy follows from the mass.
fn reference(p: [f64; 4], m: f64, kind: WavefunctionKind) -> [[C64; 4]; 2] {
    let [_, x, y, z] = p.map(precise);
    let m = precise(m);
    let square = |v: &Float| v.clone() * v.clone();
    let e = (square(&x) + square(&y) + square(&z) + square(&m)).sqrt();
    let q = FourMomentum::from_args(e, x, y, z);
    SPINS.map(|h| {
        let w = q.wavefunction(kind, h).unwrap();
        array::from_fn(|i| C64::new(w.components()[i].re.to_f64(), w.components()[i].im.to_f64()))
    })
}

/// Largest error of the two-component spinors, with their phases. Both have length one.
fn spinor_miss(p: [f64; 4]) -> f64 {
    let q = FourMomentum::from(p.map(precise));
    let mut miss = 0f64;
    for sign in [Sign::Negative, Sign::Positive] {
        for (a, b) in helicity_spinor(p, sign).into_iter().zip(q.helicity_spinor(sign)) {
            miss = miss.max(size(a - C64::new(b.re.to_f64(), b.im.to_f64())));
        }
    }
    miss
}

#[test]
fn spinors_with_phases() {
    let (mut worst, mut old) = (0f64, 0f64);
    for pt in PT.into_iter().chain([1e-12, 1e-20, 1e-100, 1e-200]) {
        for z in [200., -200., -1e-3, -40000.] {
            for [cos, sin] in [[0.6, -0.8], [-1., 0.], [0., 1.], [-0.28, -0.96]] {
                let p = on_shell([cos * pt, sin * pt, z], 173.3);
                worst = worst.max(spinor_miss(p));
                old = old.max(with_old_expression(|| spinor_miss(p)));
            }
        }
    }
    println!("spinors: {worst:.1e}, old expression {old:.1e}");
    assert!(worst < 4. * f64::EPSILON && old > 1.);
    // The stated convention on the axis and at rest.
    let c = |x| C64::new(x, 0.);
    for p in [[200., 0., 0., -200.], [173.3, 0., 0., 0.]] {
        assert_eq!(helicity_spinor(p, Sign::Positive), [c(0.), c(-1.)]);
        assert_eq!(helicity_spinor(p, Sign::Negative), [c(1.), c(0.)]);
    }
}

/// Away from the axis nothing changes: equal to HEPKit for p_z ≥ 0, to a few units of the last place else.
#[test]
fn ordinary_states_are_those_of_hepkit() {
    let mut worst = 0f64;
    for (i, [x, y]) in [[40., 70.], [-120., 30.], [15., -90.], [-60., -60.]].into_iter().enumerate() {
        for z in [0., 35., 170., -35., -80., -100.] {
            for m in [0., 173.3] {
                let p = on_shell([x, y, z + i as f64], m);
                for kind in KINDS {
                    let new = external_states(p, kind).unwrap();
                    for (new, h) in new.iter().zip(SPINS) {
                        let old = FourMomentum::from(p).wavefunction(kind, h).unwrap();
                        for (a, b) in new.iter().zip(old.components()) {
                            if p[3] >= 0. {
                                assert_eq!(a, b);
                            }
                            worst = worst.max(size(a - b) / p[0].sqrt());
                        }
                    }
                }
            }
        }
    }
    println!("ordinary states: {:.1} units of the last place", worst / f64::EPSILON);
    assert!(worst < 16. * f64::EPSILON);
}

/// Largest difference between the amplitudes of an event and those of the rotated event, relative to the
/// largest one. Rotated states get a phase; it is taken from the precise states of the event itself,
/// so that a wrong phase of the tree counts as well.
fn tree_miss(channel: Channel, p: [[f64; 4]; 5]) -> f64 {
    use WavefunctionKind::*;
    let rotation = Rotation::euler(0.9, 1.1, 0.4);
    let q = p.map(|v| {
        let r = rotation.rotate_four(&FourMomentum::from(v));
        [r.temporal.value, r.spatial.px, r.spatial.py, r.spatial.pz]
    });
    let point = |p| PhaseSpacePoint::new(p, MASS[2], MASS[4]).unwrap();
    let (here, there) = (point(p), point(q));
    let kinds = match channel {
        Channel::Qqbar => [U, VBar, UBar, V],
        Channel::Gg => [Epsilon, Epsilon, UBar, V],
    };
    let s = ExternalStates::from_point(channel, &there).unwrap();
    let phases: [[C64; 2]; 4] = array::from_fn(|leg| {
        let expected = reference(p[leg], MASS[leg], kinds[leg]);
        let actual = [&s.beam1, &s.beam2, &s.top_bar, &s.antitop][leg];
        array::from_fn(|h| {
            let r = Wavefunction::from_components(kinds[leg], expected[h].to_vec()).unwrap();
            let r = r.rotate(&rotation).unwrap();
            let pairs = r.components().iter().zip(&actual[h]);
            let overlap = pairs.fold(C64::default(), |s, (r, a)| s + r.conj() * *a);
            let norm = r.components().iter().map(|z| z.norm_squared()).sum::<f64>();
            let phase = overlap / norm;
            assert!((size(phase) - 1.).abs() < 1e-14, "{leg} {h} {phase:?}");
            phase
        })
    });
    let amplitudes = |p: &PhaseSpacePoint| -> Vec<[C64; 2]> {
        match channel {
            Channel::Qqbar => QqBorn::from_point(p).unwrap().helicities.map(|h| [h.amplitude, C64::default()]).to_vec(),
            Channel::Gg => GgBorn::from_point(p).unwrap().helicities.map(|h| h.amplitudes).to_vec(),
        }
    };
    let (a, b) = (amplitudes(&here), amplitudes(&there));
    let (mut miss, mut largest) = (0f64, 0f64);
    for i in 0..16 {
        let phase = (0..4).fold(C64::new(1., 0.), |z, leg| z * phases[leg][(i >> (3 - leg)) & 1]);
        for (a, b) in a[i].into_iter().zip(b[i]) {
            miss = miss.max(size(a * phase - b));
            largest = largest.max(size(b));
        }
    }
    miss / largest
}

#[test]
fn trees_against_the_rotated_event() {
    for channel in [Channel::Qqbar, Channel::Gg] {
        for leg in [2, 3] {
            for sign in [1., -1.] {
                let (mut worst, mut old) = (0f64, 0f64);
                for pt in PT {
                    let p = event(leg, pt, sign);
                    let new = tree_miss(channel, p);
                    assert!(new < GOAL, "{channel:?} leg {leg} {sign} {pt}: {new:.1e}");
                    // The rotated event is far from the axis, hence only the event itself sees the old expression.
                    let before = with_old_expression(|| tree_miss(channel, p));
                    if sign < 0. {
                        println!("  pT {pt:?} GeV: {new:.1e}, old expression {before:.1e}");
                    }
                    (worst, old) = (worst.max(new), old.max(before));
                }
                println!("{channel:?} leg {leg} direction {sign}: {worst:.1e}, old expression {old:.1e}");
                assert_eq!(old > GOAL, sign < 0.);
                assert!(sign > 0. || old > 0.1);
            }
        }
    }
}

/// A frame turned by a tiny angle puts an incoming quark or antiquark next to the negative z axis.
#[test]
fn beams_next_to_the_axis() {
    let mut old = 0f64;
    for channel in [Channel::Qqbar, Channel::Gg] {
        for angle in [1e-3, 1e-6, 1e-9, 1e-11] {
            let turn = Rotation::euler(angle, 0.7 * angle, 0.);
            let mut p = event(2, 100., 1.).map(|v| {
                let r = turn.rotate_four(&FourMomentum::from(v));
                [r.temporal.value, r.spatial.px, r.spatial.py, r.spatial.pz]
            });
            for exchange in [false, true] {
                if exchange {
                    p.swap(0, 1);
                }
                let new = tree_miss(channel, p);
                assert!(new < GOAL, "{channel:?} {angle} {exchange}: {new:.1e}");
                old = old.max(with_old_expression(|| tree_miss(channel, p)));
            }
        }
    }
    println!("beams, old expression: {old:.1e}");
    assert!(old > 0.1);
}
