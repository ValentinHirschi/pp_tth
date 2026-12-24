//! The one call: an event in, amplitudes with errors out, or a reason why not.
use crate::amplitude::{assemble, bare_at, Bare, colour_product, gram3, loops, process, sum_diagrams, Colours, Fault, Parts, Way};
use crate::checks::{relations, Relation};
use crate::kinematics::{Channel, Event};
use crate::num::{Dd, Eps, Q256, Real, C};
use crate::scalars::{PATH_A, PATH_B};
use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Setting {
    /// Double-double numbers; repeated with 256 bits if the errors or poles are not good enough.
    Normal,
    /// 256-bit numbers from the start, with stricter limits.
    Fine,
}

#[derive(Clone, Debug)]
pub struct Request {
    pub channel: Channel,
    /// Beams incoming; top, antitop, Higgs outgoing; [E, px, py, pz] in the unit of the masses (GeV).
    pub momenta: [[f64; 4]; 5],
    pub top_mass: f64,
    pub higgs_mass: f64,
    pub mu_squared: f64,
    /// Highest order in e: 0 or 1.
    pub last_order: i32,
    pub setting: Setting,
    /// Massless quark flavours in the loops and in the running of the coupling, 0 to 5. The top is always decoupled.
    pub n_light: i64,
    /// Test the exact relations of `checks.rs`; a miss is a refusal.
    pub relations: bool,
    #[doc(hidden)]
    pub fault: Fault,
}

/// One quantity per order (from e^-2) and colour structure, with two absolute errors for each entry:
/// `error` for the evaluation at exactly the given event, `input` for the rounding of the given momenta.
#[derive(Clone, Debug, Default)]
pub struct Block { pub value: Vec<Vec<C<f64>>>, pub error: Vec<Vec<f64>>, pub input: Vec<Vec<f64>> }
/// 2 < Born | quantity > per order, summed over colours.
#[derive(Clone, Debug, Default)]
pub struct Interference { pub value: Vec<C<f64>>, pub error: Vec<f64>, pub input: Vec<f64> }

/// The five quantities: bare, renormalised, renormalised minus infrared poles, one light flavour bare and renormalised.
pub const QUANTITIES: [&str; 5] = ["bare", "renormalized", "hard", "light_bare", "light_renormalized"];

#[derive(Clone, Debug)]
pub struct Helicity {
    pub helicities: [i8; 4],
    pub born: Vec<C<f64>>,
    pub born_error: Vec<f64>,
    pub born_squared: f64,
    pub amplitudes: [Block; 5],
    pub interference: [Interference; 5],
}

#[derive(Clone, Debug)]
pub struct OneLoop {
    pub channel: Channel,
    pub mu_squared: f64,
    pub last_order: i32,
    pub helicities: Vec<Helicity>,
    pub born: f64,
    pub born_error: f64,
    pub born_input: f64,
    pub n_light: i64,
    pub interference: [Interference; 5],
    pub diagnostics: Diagnostics,
}

#[derive(Clone, Debug, Default)]
pub struct Diagnostics {
    pub bits: u32,
    /// 256 bits were needed after a first evaluation with double-double numbers, for this reason.
    pub repeated: Option<String>,
    /// The exact relations and their relative misses; empty if they were switched off.
    pub relations: Vec<Relation>,
    /// Largest part of the 1/e^2 and 1/e poles that does not cancel, relative to the largest pole.
    pub pole_rest: f64,
    /// Largest difference of the two evaluations relative to the largest amplitude of the same order.
    pub two_way_difference: f64,
    /// Largest relative change of a momentum component when the event is put exactly on its mass shells.
    pub input_shift: f64,
    pub smallest_gram: f64,
    pub diagrams: usize,
    pub scalar_integrals: usize,
}

#[derive(Clone, Debug)]
pub enum Refusal {
    /// The request is not a physical event or not covered.
    Input(String),
    /// A determinant vanishes: the reduction does not exist at this event.
    Singular(String),
    /// The two evaluations do not agree well enough, even with 256 bits.
    Unstable { difference: f64, limit: f64, smallest_gram: f64 },
    /// The poles do not have the known infrared structure.
    Poles { rest: f64, limit: f64 },
    /// An exact relation is violated: finite parts cannot be trusted either.
    Relation { name: &'static str, miss: f64, limit: f64 },
}
impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Refusal::Input(s) => write!(f, "input: {s}"),
            Refusal::Singular(s) => write!(f, "singular event: {s}"),
            Refusal::Unstable { difference, limit, smallest_gram } => write!(f, "unstable: the two evaluations differ by {difference:.1e} of the largest amplitude, limit {limit:.0e}; smallest scaled Gram determinant {smallest_gram:.1e}"),
            Refusal::Poles { rest, limit } => write!(f, "poles: {rest:.1e} of the largest infrared pole does not cancel, limit {limit:.0e}"),
            Refusal::Relation { name, miss, limit } => write!(f, "relation: {name} is violated by {miss:.1e} of its largest term, limit {limit:.0e}"),
        }
    }
}
impl std::error::Error for Refusal {}
impl Refusal {
    pub fn kind(&self) -> &'static str { match self { Refusal::Input(_) => "input", Refusal::Singular(_) => "singular", Refusal::Unstable { .. } => "unstable", Refusal::Poles { .. } => "poles", Refusal::Relation { .. } => "relation" } }
}

/// Limits on the relative two-way difference, on the rest of the poles and on the misses of the exact relations.
pub const LIMIT_NORMAL: f64 = 1e-13;
pub const LIMIT_FINE: f64 = 1e-25;
/// Safety factor on the difference of the two evaluations.
const SAFETY: f64 = 10.0;
/// The same for the effect of rounded momenta, measured with two sets of random signs.
pub(crate) const INPUT_SAFETY: f64 = 3.0;

const WAY_A: Way = Way { path: PATH_A, rotated: false, last_line: false };
const WAY_B: Way = Way { path: PATH_B, rotated: true, last_line: true };

pub fn evaluate(r: &Request) -> Result<OneLoop, Refusal> {
    if !(r.mu_squared.is_finite() && r.mu_squared > 0.0) { return Err(Refusal::Input("mu_squared must be finite and positive".into())); }
    if !(0..=5).contains(&r.n_light) { return Err(Refusal::Input("n_light must be 0 to 5".into())); }
    match r.last_order { 0 => with_length::<4>(r), 1 => with_length::<5>(r), n => Err(Refusal::Input(format!("order e^{n} is not available, only 0 or 1"))) }
}

fn with_length<const L: usize>(r: &Request) -> Result<OneLoop, Refusal> {
    // Checks the event itself, so that its errors are not mistaken for numerical ones.
    Event::<Dd>::new(r.channel, &r.momenta, r.top_mass, r.higgs_mass, false).map_err(Refusal::Input)?;
    if r.setting == Setting::Normal {
        let reason = match once::<Dd, L>(r, LIMIT_NORMAL) { Ok(x) => return Ok(x), Err(e) => e.to_string() };
        let mut x = once::<Q256, L>(r, LIMIT_NORMAL)?;
        x.diagnostics.repeated = Some(reason);
        return Ok(x);
    }
    once::<Q256, L>(r, LIMIT_FINE)
}

type Vectors<'a, T, const L: usize> = &'a [Colours<Eps<T, L>>];

/// Fixed random signs for the rounding of the momenta.
pub(crate) fn signs(sample: u64) -> impl FnMut() -> f64 {
    let mut x = 0x9e37_79b9_7f4a_7c15u64.wrapping_mul(2 * sample + 1);
    move || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; if x >> 40 & 1 == 1 { 1.0 } else { -1.0 } }
}

/// By how much each component of the input is uncertain: half of its last bit. If the momenta miss conservation or the mass
/// shells by more than rounding explains, they were given with fewer digits: then all components are uncertain by that miss.
pub fn input_uncertainty(p: &[[f64; 4]; 5], misfit: f64) -> [[f64; 4]; 5] {
    let top = p.iter().map(|p| p[0].abs()).fold(0.0, f64::max);
    let floor = if misfit > 16.0 * f64::EPSILON { misfit * top } else { 0.0 };
    p.map(|v| v.map(|x| (0.5 * f64::EPSILON * x.abs()).max(floor)))
}

fn quantities<T, const L: usize>(p: &Parts<T, L>) -> [Vectors<'_, T, L>; 5] { [&p.bare, &p.renormalized, &p.hard, &p.light_bare, &p.light_renormalized] }

fn once<T: Real, const L: usize>(r: &Request, limit: f64) -> Result<OneLoop, Refusal> {
    let event = |shift: &[[f64; 4]; 5], way: Way| Event::<T>::moved(r.channel, &r.momenta, shift, r.top_mass, r.higgs_mass, way.rotated).map_err(Refusal::Singular);
    let none = [[0.0; 4]; 5];
    let all = loops::<T, L>(event(&none, WAY_A)?, WAY_A, r.fault).map_err(Refusal::Singular)?;
    let bare_a = sum_diagrams(&all.event, &all);
    let bare_b = bare_at::<T, L>(event(&none, WAY_B)?, WAY_B, r.fault).map_err(Refusal::Singular)?;
    let gram = bare_a.smallest_gram;
    let mut shift = 0f64;
    let top = r.momenta.iter().map(|p| p[0].abs()).fold(0.0, f64::max);
    for (i, p) in r.momenta.iter().enumerate() { for m in 0..4 { let u = all.event.sum[1 << i][m].to_f64() * r.top_mass * if i < 2 { 1.0 } else { -1.0 }; shift = shift.max((u - p[m]).abs() / top); } }
    let finish = |b: &Bare<T, L>| assemble(b, r.top_mass, r.mu_squared, r.n_light);
    let (a, b) = (finish(&bare_a), finish(&bare_b));
    let colours = if r.channel == Channel::Gg { 3 } else { 2 };
    let orders = L - 1;
    let (all_a, all_b) = (quantities(&a), quantities(&b));
    let mut worst = 0f64;
    // Largest difference per quantity and order, and scale of an order: that of the bare amplitude.
    let mut spread = [[0f64; L]; 5];
    for o in 0..orders {
        let mut scale = 0f64;
        for h in 0..16 { for k in 0..colours { scale = scale.max(a.bare[h][k].0[o].abs_f64()); } }
        for q in 0..5 {
            for h in 0..16 { for k in 0..colours { let d = (all_a[q][h][k].0[o] - all_b[q][h][k].0[o]).abs_f64(); if !d.is_finite() { return Err(Refusal::Unstable { difference: f64::INFINITY, limit, smallest_gram: gram }); } spread[q][o] = spread[q][o].max(d); } }
            worst = worst.max(spread[q][o] / scale);
        }
    }
    let (mut rest, mut largest) = (0f64, 0f64);
    for h in 0..16 { for k in 0..colours { for o in 0..2 { rest = rest.max(a.hard[h][k].0[o].abs_f64()).max(b.hard[h][k].0[o].abs_f64()); largest = largest.max(a.poles[h][k][o].abs_f64()); } } }
    let pole_rest = rest / largest;
    if !(worst <= limit) { return Err(Refusal::Unstable { difference: worst, limit, smallest_gram: gram }); }
    if !(pole_rest <= limit) { return Err(Refusal::Poles { rest: pole_rest, limit }); }
    let relations = if r.relations { relations(&all, &bare_a, PATH_B).map_err(Refusal::Singular)? } else { vec![] };
    if let Some(x) = relations.iter().find(|x| !(x.miss <= limit)) { return Err(Refusal::Relation { name: x.name, miss: x.miss, limit }); }

    // The same event with rounded momenta, twice.
    let size = input_uncertainty(&r.momenta, shift);
    let mut moved: Vec<Parts<T, L>> = vec![];
    for sample in 0..2 {
        let mut sign = signs(sample);
        let shift = size.map(|v| v.map(|x| x * sign()));
        let b = bare_at::<T, L>(event(&shift, WAY_A)?, WAY_A, r.fault).map_err(Refusal::Singular)?;
        moved.push(finish(&b));
    }

    let ulp = f64::EPSILON;
    let g = gram3(r.channel);
    let product = |b: &Colours<C<T>>, x: &Colours<Eps<T, L>>, o: usize| colour_product(r.channel, b, &x.map(|e| e.0[o])).scale(T::int(2));
    // Effect of the rounded momenta on each amplitude and each interference, never below the mean over all helicities.
    let mean = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len().max(1) as f64).sqrt();
    let used: Vec<usize> = (0..16).filter(|h| r.channel == Channel::Gg || (h >> 3 ^ h >> 2) & 1 == 1).collect();
    let input_amplitude = |q: usize, o: usize| -> [[f64; 3]; 16] {
        let mut e = [[0f64; 3]; 16];
        for m in &moved { let x = quantities(m)[q]; for &h in &used { for k in 0..colours { e[h][k] = e[h][k].max((x[h][k].0[o] - all_a[q][h][k].0[o]).abs_f64()); } } }
        let floor = mean(&used.iter().flat_map(|&h| e[h][..colours].to_vec()).collect::<Vec<_>>());
        for &h in &used { for k in 0..colours { e[h][k] = INPUT_SAFETY * e[h][k].max(floor); } }
        e
    };
    let input_interference = |q: usize, o: usize| -> ([f64; 16], f64) {
        let (mut e, mut sum) = ([0f64; 16], 0f64);
        for m in &moved {
            let (x, mut s) = (quantities(m)[q], C::<T>::ZERO);
            for &h in &used { let d = product(&m.born[h], &x[h], o) - product(&a.born[h], &all_a[q][h], o); e[h] = e[h].max(d.abs_f64()); s += d; }
            sum = sum.max(s.abs_f64());
        }
        let floor = mean(&used.iter().map(|&h| e[h]).collect::<Vec<_>>());
        for &h in &used { e[h] = INPUT_SAFETY * e[h].max(floor); }
        (e, INPUT_SAFETY * sum.max(floor * (used.len() as f64).sqrt()))
    };
    let input_a: Vec<Vec<_>> = (0..5).map(|q| (0..orders).map(|o| input_amplitude(q, o)).collect()).collect();
    let input_i: Vec<Vec<_>> = (0..5).map(|q| (0..orders).map(|o| input_interference(q, o)).collect()).collect();

    let mut helicities = vec![];
    let mut total: [Interference; 5] = std::array::from_fn(|q| Interference { value: vec![C::ZERO; orders], error: vec![0.0; orders], input: input_i[q].iter().map(|x| x.1).collect() });
    let mut sums = vec![vec![C::<T>::ZERO; orders]; 5];
    let (mut born, mut born_error) = (T::ZERO, 0f64);
    for h in 0..16usize {
        let b0 = &a.born[h];
        let bb = colour_product(r.channel, b0, b0).re;
        born += bb;
        let b0_error: Vec<f64> = (0..colours).map(|k| ulp * b0[k].abs_f64() + SAFETY * (b0[k] - b.born[h][k]).abs_f64()).collect();
        // Forward and backward equal beam helicities vanish for massless quarks: no error there.
        let empty = !used.contains(&h);
        let amplitudes: [Block; 5] = std::array::from_fn(|q| {
            let mut x = Block::default();
            for o in 0..orders {
                x.value.push((0..colours).map(|k| all_a[q][h][k].0[o].f64()).collect());
                x.error.push((0..colours).map(|k| if empty { 0.0 } else { let v = all_a[q][h][k].0[o]; SAFETY * (v - all_b[q][h][k].0[o]).abs_f64() + spread[q][o] + SAFETY * rest + ulp * v.abs_f64() }).collect());
                x.input.push(input_a[q][o][h][..colours].to_vec());
            }
            x
        });
        for i in 0..colours { for j in 0..colours { born_error += 2.0 / 3.0 * (g[i][j].abs() as f64) * b0[i].abs_f64() * b0_error[j]; } }
        let interference: [Interference; 5] = std::array::from_fn(|q| {
            let mut x = Interference::default();
            for o in 0..orders {
                let v = product(b0, &all_a[q][h], o);
                sums[q][o] += v;
                x.value.push(v.f64());
                let mut e = ulp * v.abs_f64();
                for i in 0..colours { for j in 0..colours { e += 2.0 / 3.0 * (g[i][j].abs() as f64) * b0[i].abs_f64() * amplitudes[q].error[o][j]; } }
                x.error.push(e);
                x.input.push(input_i[q][o].0[h]);
                total[q].error[o] += e;
            }
            x
        });
        let sign = |bit: usize| if h >> bit & 1 == 1 { 1i8 } else { -1 };
        helicities.push(Helicity { helicities: [sign(3), sign(2), sign(1), sign(0)], born: b0[..colours].iter().map(|c| c.f64()).collect(), born_error: b0_error, born_squared: bb.to_f64(), amplitudes, interference });
    }
    for q in 0..5 { for o in 0..orders { total[q].value[o] = sums[q][o].f64(); } }
    let born_input = {
        let of = |p: &Parts<T, L>| -> Vec<T> { used.iter().map(|&h| colour_product(r.channel, &p.born[h], &p.born[h]).re).collect() };
        let here = of(&a);
        INPUT_SAFETY * moved.iter().map(|m| { let d: Vec<f64> = of(m).iter().zip(&here).map(|(x, y)| (*x - *y).to_f64()).collect(); d.iter().sum::<f64>().abs().max(mean(&d) * (d.len() as f64).sqrt()) }).fold(0.0, f64::max)
    };
    let p = process(r.channel);
    Ok(OneLoop {
        channel: r.channel, mu_squared: r.mu_squared, last_order: r.last_order, helicities, born: born.to_f64(), born_error: born_error + ulp * born.to_f64(), born_input, n_light: r.n_light, interference: total,
        diagnostics: Diagnostics { bits: T::BITS, repeated: None, relations, pole_rest, two_way_difference: worst, input_shift: shift, smallest_gram: gram, diagrams: p.diagrams.len(), scalar_integrals: p.tensors.scalars.nodes.len() },
    })
}
