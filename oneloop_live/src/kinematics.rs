//! Event geometry and external wavefunctions (phases of HEPKit / MadGraph) for any number type.
use crate::num::{Real, C};
use crate::scalars::{Set, ALL};

pub type Vector<T> = [C<T>; 4];
pub type Spinor<T> = [C<T>; 4];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Channel { Qqbar, Gg }

/// Event in units of the top mass. All momenta count as incoming.
#[derive(Clone, Debug)]
pub struct Event<T> {
    pub channel: Channel,
    /// Sum of the momenta of every set of legs.
    pub sum: [[T; 4]; 32],
    /// Its square; exact for single legs, equal for a set and its complement.
    pub square: [T; 32],
    /// [leg][helicity - or +], legs 0..4. Beams, outgoing top (row), outgoing antitop (column).
    pub states: [[Spinor<T>; 2]; 4],
}

pub fn mdot<T: Real>(a: &[T; 4], b: &[T; 4]) -> T { a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3] }
pub fn cdot<T: Real>(a: &Vector<T>, b: &Vector<T>) -> C<T> { a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3] }
pub fn rdot<T: Real>(a: &Vector<T>, b: &[T; 4]) -> C<T> { a[0].scale(b[0]) - a[1].scale(b[1]) - a[2].scale(b[2]) - a[3].scale(b[3]) }

fn norm3<T: Real>(p: &[T; 4]) -> T { (p[1] * p[1] + p[2] * p[2] + p[3] * p[3]).sqrt() }

/// Two-component helicity spinor, with the phase of HELAS on the negative z axis.
fn xi<T: Real>(p: &[T; 4], plus: bool) -> [C<T>; 2] {
    let n = norm3(p);
    let (o, i) = (C::ZERO, C::<T>::one());
    // Not |p| + pz = 0: that holds after rounding also for a small pT, whose azimuth is the phase.
    if n.is_zero() || (p[3].to_f64() < 0.0 && (p[1] * p[1] + p[2] * p[2]).is_zero()) { return if plus { [o, -i] } else { [i, o] }; }
    // For p close to the negative z axis use |p| + pz = pT^2 / (|p| - pz).
    let sum = if p[3].to_f64() < 0.0 { (p[1] * p[1] + p[2] * p[2]) / (n - p[3]) } else { n + p[3] };
    let f = (n * sum).mul_pow2(1).sqrt().recip();
    let (a, b) = (f * sum, C::new(p[1] * f, p[2] * f));
    if plus { [C::real(a), b] } else { [C::new(-b.re, b.im), C::real(a)] }
}

/// sqrt(E + |p|) and sqrt(E - |p|); the second from the mass, free of cancellations.
fn factors<T: Real>(p: &[T; 4], mass: T) -> (T, T) { let up = (p[0] + norm3(p)).sqrt(); (up, mass / up) }

fn u_spinor<T: Real>(p: &[T; 4], mass: T, plus: bool) -> Spinor<T> {
    let (up, down) = factors(p, mass);
    let x = xi(p, plus);
    let (l, u) = if plus { (down, up) } else { (up, down) };
    [x[0].scale(l), x[1].scale(l), x[0].scale(u), x[1].scale(u)]
}
fn v_spinor<T: Real>(p: &[T; 4], mass: T, plus: bool) -> Spinor<T> {
    let (up, down) = factors(p, mass);
    let x = xi(p, !plus);
    let (l, u) = if plus { (-up, down) } else { (down, -up) };
    [x[0].scale(l), x[1].scale(l), x[0].scale(u), x[1].scale(u)]
}
fn bar<T: Real>(s: &Spinor<T>) -> Spinor<T> { [s[2].conj(), s[3].conj(), s[0].conj(), s[1].conj()] }
fn epsilon<T: Real>(p: &[T; 4], plus: bool) -> Vector<T> {
    let n = norm3(p);
    let pt = (p[1] * p[1] + p[2] * p[2]).sqrt();
    let o = T::ZERO;
    let (a, b) = if pt.is_zero() {
        ([o, T::one(), o, o], [o, o, if p[3].to_f64() > 0.0 { T::one() } else { -T::one() }, o])
    } else {
        let f = (pt * n).recip();
        ([o, p[1] * p[3] * f, p[2] * p[3] * f, -(pt / n)], [o, -(p[2] / pt), p[1] / pt, o])
    };
    let r = T::int(2).sqrt().recip();
    std::array::from_fn(|i| C::new(if plus { -a[i] } else { a[i] } * r, -b[i] * r))
}

/// A fixed rotation, given by the quaternion (4, 1, -2, 3) / sqrt(30).
fn rotate_vector<T: Real>(v: &Vector<T>) -> Vector<T> {
    let [w, x, y, z] = [4i64, 1, -2, 3];
    let m = [
        [w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z],
    ];
    let mut r = [v[0]; 4];
    for i in 0..3 { r[i + 1] = (0..3).fold(C::ZERO, |s, j| s + v[j + 1].scale(T::ratio(m[i][j], 30))); }
    r
}
fn rotate_spinor<T: Real>(v: &Spinor<T>, conj: bool) -> Spinor<T> {
    // cos - i n.sigma sin = [[w - i z, -y - i x], [y - i x, w + i z]]
    let n = T::int(30).sqrt().recip();
    let c = |a: i64, b: i64| C::new(T::int(a) * n, T::int(if conj { -b } else { b }) * n);
    let m = [[c(4, -3), c(2, -1)], [c(-2, -1), c(4, 3)]];
    let f = |a: C<T>, b: C<T>| [m[0][0] * a + m[0][1] * b, m[1][0] * a + m[1][1] * b];
    let (x, y) = (f(v[0], v[1]), f(v[2], v[3]));
    [x[0], x[1], y[0], y[1]]
}

/// Relative size by which an event may miss energy-momentum conservation and the mass shells.
pub const SHELL_TOLERANCE: f64 = 1e-9;

impl<T: Real> Event<T> {
    /// `p`: beams incoming, top, antitop, Higgs outgoing, in the unit of the masses.
    /// The three-momenta of both tops and the beam directions are kept; energies follow from the masses
    /// and one common factor on the beam energies puts the Higgs boson on its shell.
    pub fn new(channel: Channel, p: &[[f64; 4]; 5], mt: f64, mh: f64, rotated: bool) -> Result<Self, String> { Self::moved(channel, p, &[[0.0; 4]; 5], mt, mh, rotated) }

    /// The event p + shift; the shift may be far below the last digit of p.
    pub fn moved(channel: Channel, p: &[[f64; 4]; 5], shift: &[[f64; 4]; 5], mt: f64, mh: f64, rotated: bool) -> Result<Self, String> {
        if p.iter().flatten().any(|x| !x.is_finite()) || !(mt.is_finite() && mt > 0.0 && mh.is_finite() && mh > 0.0) { return Err("momenta and masses must be finite, masses positive".into()); }
        let q: [[T; 4]; 5] = std::array::from_fn(|i| std::array::from_fn(|m| T::from_f64(p[i][m]) + T::from_f64(shift[i][m])));
        Self::build(channel, &q, p, T::from_f64(mt), T::from_f64(mh), rotated, false)
    }

    /// The same for an event in the working type. `p`: the momenta again, as doubles, for the test of the shells.
    pub fn build(channel: Channel, q: &[[T; 4]; 5], p: &[[f64; 4]; 5], mass: T, higgs: T, rotated: bool, cut_unit: bool) -> Result<Self, String> {
        let mt = mass.to_f64();
        let unit = if cut_unit { crate::num::cut(mass.recip()) } else { mass.recip() };
        let h2 = { let h = higgs * unit; h * h };
        let vec = |i: usize| -> [T; 4] { std::array::from_fn(|m| q[i][m] * unit) };
        let shell = |i: usize, m2: T| { let mut v = vec(i); v[0] = (v[1] * v[1] + v[2] * v[2] + v[3] * v[3] + m2).sqrt(); v };
        let (a, b, t, tb) = (shell(0, T::ZERO), shell(1, T::ZERO), shell(2, T::one()), shell(3, T::one()));
        let add = |x: &[T; 4], y: &[T; 4]| -> [T; 4] { std::array::from_fn(|m| x[m] + y[m]) };
        let (q, k) = (add(&a, &b), add(&t, &tb));
        let (qq, qk, kk) = (mdot(&q, &q), mdot(&q, &k), mdot(&k, &k));
        let disc = qk * qk - qq * (kk - h2);
        if !(qq.to_f64() > 0.0 && disc.to_f64() > 0.0) { return Err("not a physical event: no positive energy for the Higgs boson".into()); }
        let f = (qk + disc.sqrt()) / qq;
        let scale = p.iter().map(|v| v[0].abs()).fold(0.0, f64::max);
        let (a, b) = (a.map(|x| x * f), b.map(|x| x * f));
        let q = add(&a, &b);
        let h: [T; 4] = std::array::from_fn(|m| q[m] - k[m]);
        let used = [a, b, t, tb, h];
        for (i, u) in used.iter().enumerate() {
            for m in 0..4 {
                let d = (u[m].to_f64() * mt - p[i][m]).abs();
                if !(d <= SHELL_TOLERANCE * scale) { return Err(format!("momentum {} misses its mass shell or conservation by {:.1e} of the largest energy", i + 1, d / scale)); }
            }
        }
        let (zero, one) = (T::ZERO, T::one());
        let mut states = match channel {
            Channel::Qqbar => [
                [u_spinor(&a, zero, false), u_spinor(&a, zero, true)],
                [bar(&v_spinor(&b, zero, false)), bar(&v_spinor(&b, zero, true))],
                [bar(&u_spinor(&t, one, false)), bar(&u_spinor(&t, one, true))],
                [v_spinor(&tb, one, false), v_spinor(&tb, one, true)],
            ],
            Channel::Gg => [
                [epsilon(&a, false), epsilon(&a, true)],
                [epsilon(&b, false), epsilon(&b, true)],
                [bar(&u_spinor(&t, one, false)), bar(&u_spinor(&t, one, true))],
                [v_spinor(&tb, one, false), v_spinor(&tb, one, true)],
            ],
        };
        let mut legs = [a, b, t.map(|x| -x), tb.map(|x| -x), h.map(|x| -x)];
        if rotated {
            for l in legs.iter_mut() { *l = rotate_vector(&l.map(C::real)).map(|c| c.re); }
            for (leg, s) in states.iter_mut().enumerate() {
                for s in s.iter_mut() { *s = if leg < 2 && channel == Channel::Gg { rotate_vector(s) } else { rotate_spinor(s, leg == 1 || leg == 2) }; }
            }
        }
        let sum: [[T; 4]; 32] = std::array::from_fn(|s| { let mut r = [T::ZERO; 4]; for (i, l) in legs.iter().enumerate() { if s >> i & 1 == 1 { r = add(&r, l); } } r });
        let mass2 = [zero, zero, one, one, h2];
        let mut square = [T::ZERO; 32];
        for s in 1..31u8 {
            let small: Set = if s.count_ones() <= 2 { s } else { ALL ^ s };
            let l: Vec<usize> = (0..5).filter(|i| small >> i & 1 == 1).collect();
            square[s as usize] = if l.len() == 1 { mass2[l[0]] } else { mass2[l[0]] + mass2[l[1]] + mdot(&legs[l[0]], &legs[l[1]]).mul_pow2(1) };
        }
        Ok(Event { channel, sum, square, states })
    }

    /// The same event with the polarisation of gluon `leg` replaced by its momentum.
    pub fn longitudinal(&self, leg: usize) -> Self {
        let mut r = self.clone();
        r.states[leg] = [self.sum[1 << leg].map(C::real); 2];
        r
    }
}
