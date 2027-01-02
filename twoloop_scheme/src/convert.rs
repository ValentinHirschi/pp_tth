//! The conversions between forms and scales.
use crate::colour::gram;
use crate::constants::Constants2;
use crate::infrared::Soft;
use crate::one_loop::{Amplitude, at_scale, evaluate_event};
use crate::series::*;
use oneloop_live::amplitude::Way;
use oneloop_live::kinematics::{Channel, Event};
use oneloop_live::num::{C, Constants, Q256, Real, Wide};
use oneloop_live::point::{Number, Point, decimal};
use oneloop_live::scalars::{PATH_A, PATH_B};
use std::collections::BTreeMap;

/// Powers of eps of a row: `eps^-4` to `eps^0`.
pub const ORDERS: usize = 5;
type T = Q256;
type Terms = BTreeMap<Row, [C<T>; ORDERS]>;

/// What the numbers of an interference contain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    /// The sum of the two-loop graphs, in units of the renormalised coupling at mu.
    Bare,
    /// With all counterterms; the infrared poles are still there.
    Renormalised,
    /// The finite remainder: minimal subtraction of the infrared poles at amplitude level.
    Subtracted,
}

/// A coefficient of `n_l^a n_h^b N^c`. In the quark channel `(N^2 - 1)/4` is put in as 2.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Row {
    pub n_l: u8,
    pub n_h: u8,
    pub power_of_n: i32,
    /// Gluons: colour order of the Born amplitude, 0 for `T1 T2` and 1 for `T2 T1`. Quarks: 0.
    pub born_order: u8,
}

/// Value in GeV^-2 and estimated error. Real and imaginary part of `2 sum conj(M0) M2`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Value {
    pub re: f64,
    pub im: f64,
    pub error: f64,
}

/// The interference by powers, every row from `eps^-4` to `eps^0`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Interference(pub BTreeMap<Row, [Value; ORDERS]>);

impl Interference {
    /// The sum of all rows at N = 3, `n_h = 1` and `n_l` light flavours; errors add linearly.
    pub fn total(&self, n_l: u32) -> [Value; ORDERS] {
        let mut sum = [Value::default(); ORDERS];
        for (row, values) in &self.0 {
            let factor = 3f64.powi(row.power_of_n) * f64::from(n_l).powi(row.n_l.into());
            for (s, v) in sum.iter_mut().zip(values) {
                s.re += factor * v.re;
                s.im += factor * v.im;
                s.error += factor * v.error;
            }
        }
        sum
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// The point is not physical, or the one-loop amplitude refused it.
    Point(String),
    /// The scale is no positive number.
    Scale(f64),
    /// The sum has other rows with these powers of n_l and n_h, but this one is absent. If it is
    /// zero it must be given as zero.
    MissingRow(Row),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Point(why) => write!(f, "one-loop amplitude: {why}"),
            Self::Scale(mu) => write!(f, "the scale must be positive and finite, not {mu}"),
            Self::MissingRow(row) => write!(f, "the sum has no row {row:?}"),
        }
    }
}

impl std::error::Error for Error {}

/// The one-loop amplitudes of a point, from which every conversion at that point follows.
pub struct LowerOrders {
    amplitude: Amplitude<T>,
    top_mass: T,
}

/// Everything beside the bare sum, at one scale.
struct Parts {
    counterterms: Terms,
    infrared: Terms,
}

fn log(mu: f64, top_mass: T) -> Result<T, Error> {
    if !(mu.is_finite() && mu > 0.0) {
        return Err(Error::Scale(mu));
    }
    let ratio = T::from_f64(mu) / top_mass;
    Ok((ratio * ratio).ln())
}

fn add(sum: &mut Terms, terms: &Terms, factor: T) {
    for (row, values) in terms {
        let entry = sum.entry(*row).or_insert([C::ZERO; ORDERS]);
        for (x, y) in entry.iter_mut().zip(values) {
            *x += y.scale(factor);
        }
    }
}

impl LowerOrders {
    /// `invariants`: s12, t13, t14, t23, t24 in units of m_t^2; `higgs`: `(m_H/m_t)^2`; the top
    /// mass in GeV. All numbers as decimals or fractions, of any length.
    pub fn new(channel: Channel, invariants: [&str; 5], higgs: &str, top_mass: &str) -> Result<Self, Error> {
        Self::with_way(channel, invariants, higgs, top_mass, false)
    }

    /// The same with another way through the integrals and another spin frame. The difference of
    /// the two is an estimate of the rounding.
    pub fn second_way(channel: Channel, invariants: [&str; 5], higgs: &str, top_mass: &str) -> Result<Self, Error> {
        Self::with_way(channel, invariants, higgs, top_mass, true)
    }

    fn with_way(
        channel: Channel,
        invariants: [&str; 5],
        higgs: &str,
        top_mass: &str,
        second: bool,
    ) -> Result<Self, Error> {
        let number = |text: &str| Number::parse(text).map_err(Error::Point);
        let one = Number::exact(Wide::one());
        let higgs = number(higgs)?.value;
        if !(higgs.is_pos()) {
            return Err(Error::Point("the Higgs mass must be positive".into()));
        }
        let higgs = Number::exact(<Wide as Real>::sqrt(higgs));
        let fractions = invariants.map(|x| if x.contains('/') { x.to_owned() } else { format!("{x}/1") });
        let line = format!("NL1v1 {} 1", fractions.join(" "));
        let point = Point::from_line(&line, &one, &higgs).map_err(Error::Point)?;
        let exact = point.momenta.map(|v| v.map(|x| T::from_wide(&x)));
        let rounded = point.momenta.map(|v| v.map(|x| x.to_f64()));
        let way = Way { path: if second { PATH_B } else { PATH_A }, rotated: second, last_line: second };
        let higgs = T::from_wide(&higgs.value);
        let event = Event::build(channel, &exact, &rounded, T::one(), higgs, way.rotated, false).map_err(Error::Point)?;
        let amplitude = evaluate_event(&event, way).map_err(Error::Point)?;
        let top_mass = T::from_wide(&number(top_mass)?.value);
        if top_mass.to_f64() <= 0.0 {
            return Err(Error::Point("the top mass must be positive".into()));
        }
        Ok(Self { amplitude, top_mass })
    }

    /// Largest miss of the internal tests of the one-loop amplitude, relative.
    pub fn miss(&self) -> f64 {
        self.amplitude.miss
    }

    /// `sum |M0|^2` by powers of N, GeV^-2.
    pub fn born(&self) -> BTreeMap<Row, f64> {
        let born = &self.amplitude.born;
        let terms = self.interference(0, 0, |h| born[h].clone());
        terms.into_iter().map(|(row, v)| (row, v[0].re.half().to_f64())).collect()
    }

    /// The poles that the bare sum must have at the scale `mu` (GeV): the test of every
    /// calculation of the graphs. The place of `eps^0` is zero.
    pub fn bare_poles(&self, mu: f64) -> Result<Interference, Error> {
        let parts = self.parts(log(mu, self.top_mass)?);
        Ok(rounded(&poles(&parts)))
    }

    /// The same at `mu` equal to the top mass in full length: 70 digits, real and imaginary part,
    /// from `eps^-4` to `eps^-1`. For a sum at finite eps, where the highest pole is larger than
    /// `eps^0` by many orders. [`Self::second_way`] tells how many of the digits are good.
    pub fn bare_poles_in_full(&self) -> BTreeMap<Row, [[String; 2]; ORDERS - 1]> {
        let text = |x: T| decimal(&x.wide(), 70);
        let row = |v: &[C<T>; ORDERS]| std::array::from_fn(|k| [text(v[k].re), text(v[k].im)]);
        poles(&self.parts(T::ZERO)).iter().map(|(name, v)| (*name, row(v))).collect()
    }

    /// Everything that turns the bare sum into the form `to` at the same scale.
    pub fn additions(&self, to: Form, mu: f64) -> Result<Interference, Error> {
        let parts = self.parts(log(mu, self.top_mass)?);
        Ok(rounded(&additions(&parts, to)))
    }

    /// Converts between forms and scales (GeV). The bare poles that enter at another scale are
    /// those that follow from the lower orders, so the errors of `sum` stay as they are.
    ///
    /// Powers of `n_l` and `n_h` that the sum does not have at all stay absent, so that a part
    /// of the sum, for example `n_l^0`, can be converted alone.
    pub fn convert(&self, sum: &Interference, from: (Form, f64), to: (Form, f64)) -> Result<Interference, Error> {
        let (l, m) = (log(from.1, self.top_mass)?, log(to.1, self.top_mass)?);
        let (a, b) = (self.parts(l), if from.1 == to.1 { None } else { Some(self.parts(m)) });
        let mut change = Terms::new();
        add(&mut change, &additions(&a, from.0), -T::one());
        add(&mut change, &additions(b.as_ref().unwrap_or(&a), to.0), T::one());
        if b.is_some() {
            // Two loops: the bare sum is proportional to mu^(4 eps).
            let step = (m - l).mul_pow2(1);
            for (row, values) in poles(&a) {
                let entry = change.entry(row).or_insert([C::ZERO; ORDERS]);
                for order in 1..ORDERS {
                    let mut factor = T::one();
                    for j in 1..=order {
                        factor = factor * step / T::int(j as i64);
                        entry[order] += values[order - j].scale(factor);
                    }
                }
            }
        }
        let largest = change.values().flatten().map(|c| c.abs_f64()).fold(0.0, f64::max);
        let mut out = sum.clone();
        for (row, values) in &change {
            if !sum.0.keys().any(|r| (r.n_l, r.n_h) == (row.n_l, row.n_h)) {
                continue;
            }
            match out.0.get_mut(row) {
                Some(entry) => {
                    for (x, y) in entry.iter_mut().zip(values) {
                        x.re += y.re.to_f64();
                        x.im += y.im.to_f64();
                    }
                }
                None if values.iter().all(|c| c.abs_f64() <= 1e-30 * largest) => {}
                None => return Err(Error::MissingRow(*row)),
            }
        }
        Ok(out)
    }

    /// `2 sum conj(M0) x` in GeV^-2 from `eps^low` on, where `x` has the given number of loops.
    fn interference(&self, loops: u32, low: i32, x: impl Fn(usize) -> Vect<T>) -> Terms {
        let pi = T::pi();
        let mut unit = (self.top_mass * self.top_mass).recip();
        for _ in 0..loops {
            unit = unit / (pi * pi * T::int(16));
        }
        let gluons = self.amplitude.event.channel == Channel::Gg;
        let metric = operator::<T>(&gram());
        let mut sums = [Ser::zero(), Ser::zero()];
        for h in 0..16 {
            let right = x(h);
            for (order, sum) in sums.iter_mut().enumerate().take(if gluons { 2 } else { 1 }) {
                let left = self.amplitude.born[h][order].at((0, 0, 0), 0).conj().scale(unit);
                if gluons {
                    for (g, v) in metric[order].iter().zip(&right) {
                        *sum = sum.add(&g.mul(v).cscale(left.scale(T::int(2))));
                    }
                } else {
                    // Octet with octet is (N^2 - 1)/4, put in as 2. The singlet has no part in a tree.
                    *sum = sum.add(&right[0].cscale(left.scale(T::int(4))));
                }
            }
        }
        let mut out = Terms::new();
        for (order, sum) in sums.iter().enumerate() {
            for (power_of_n, n_h, n_l) in sum.0.keys().copied() {
                let values = std::array::from_fn(|k| {
                    if low + k as i32 <= 0 { sum.at((power_of_n, n_h, n_l), low + k as i32) } else { C::ZERO }
                });
                if values.iter().any(|c: &C<T>| !c.is_zero()) {
                    out.insert(Row { n_l, n_h, power_of_n, born_order: order as u8 }, values);
                }
            }
        }
        out
    }

    fn parts(&self, l: T) -> Parts {
        let a = &self.amplitude;
        let k = Constants::<T>::literal();
        let c = Constants2::new(a.event.channel, l, &k);
        let soft = Soft::new(&a.event, l, &k);
        let helicity = |h: usize| -> (Vect<T>, Vect<T>) {
            let (b, d, dd) = (&a.born[h], &a.first[h], &a.second[h]);
            let (loops, insertion) = (at_scale(&a.loops[h], l), at_scale(&a.insertion[h], l));
            let counterterms = [
                // Coupling and fields times the loop; the mass in the loop.
                vmul(&loops, &c.loop_factor),
                vmul(&insertion, &c.delta1),
                // The mass in the tree: with a one-loop factor, at two loops, twice.
                vmul(d, &c.z1.mul(&c.delta1)),
                vmul(d, &c.delta2),
                vmul(dd, &c.delta1.mul(&c.delta1).scale(T::ratio(1, 2))),
                // Coupling, fields and Yukawa coupling at two loops.
                vmul(b, &c.z2),
            ];
            let renormalised = vadd(&loops, &vadd(&vmul(b, &c.z1), &vmul(d, &c.delta1)));
            let hard = vsub(&renormalised, &soft.one_loop(b));
            let counterterms = counterterms.iter().fold(vzero(), |s, x| vadd(&s, x));
            (counterterms, soft.two_loops(b, &hard))
        };
        let all: Vec<_> = (0..16).map(helicity).collect();
        Parts {
            counterterms: self.interference(2, -4, |h| all[h].0.clone()),
            infrared: self.interference(2, -4, |h| all[h].1.clone()),
        }
    }
}

/// The poles of the bare sum; `eps^0` is not known from lower orders.
fn poles(parts: &Parts) -> Terms {
    let mut out = parts.infrared.clone();
    add(&mut out, &parts.counterterms, -T::one());
    for values in out.values_mut() {
        values[ORDERS - 1] = C::ZERO;
    }
    out
}

fn additions(parts: &Parts, to: Form) -> Terms {
    let mut out = Terms::new();
    if to != Form::Bare {
        add(&mut out, &parts.counterterms, T::one());
    }
    if to == Form::Subtracted {
        add(&mut out, &parts.infrared, -T::one());
    }
    out
}

fn rounded(terms: &Terms) -> Interference {
    let value = |c: &C<T>| Value { re: c.re.to_f64(), im: c.im.to_f64(), error: 0.0 };
    Interference(terms.iter().map(|(row, v)| (*row, std::array::from_fn(|k| value(&v[k])))).collect())
}
