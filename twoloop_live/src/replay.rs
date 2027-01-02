//! Coefficients of the basis integrals by the elimination of a chosen list of equations.
//!
//! Stored is only which equations, in which order, and where an entry is exactly zero. The
//! pattern of the elimination is found again while the numbers are calculated, because the
//! columns are always taken from the most difficult integral down.
use crate::long::Long;
use crate::order::{PRIME, order};
#[cfg(target_arch = "x86_64")]
use crate::wide::{Avx2, Avx512};
use crate::wide::{LANES, Modular, Number, Plain, Simd, Wide};
use rug::{Float, Rational};
use std::collections::HashMap;

/// Powers of the eleven lines of an integral; the last three are numerators only.
pub type Index = [i8; 11];
/// Integral and its coefficient: factors of `1, eps, eps^2`.
pub type Request = (Index, [Rational; 3]);
pub type Res<T> = Result<T, Fault>;
/// Forms the numerators once more, exactly.
pub type Exact<'a> = &'a dyn Fn() -> Res<Vec<Vec<Request>>>;
/// Asked about every millisecond; true ends the calculation with [`Fault::Stopped`].
pub type Stop<'a> = &'a (dyn Fn() -> bool + Sync);

/// Why there are no coefficients.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Fault {
    /// The caller stopped the calculation.
    Stopped,
    /// The pivot of this row vanishes at the event.
    Pivot(usize),
    /// An integral outside the basis stays although the numbers are exact: a coefficient of the
    /// equations vanishes at the event.
    Unfinished,
    /// The elimination made for this event is so much longer than the usual one.
    Long,
    /// Too many digits are lost, also with the widest numbers.
    Accuracy(String),
    /// The record is damaged or does not fit to the numerators.
    Data(String),
}
impl From<&str> for Fault {
    fn from(x: &str) -> Self {
        Self::Data(x.into())
    }
}
impl From<String> for Fault {
    fn from(x: String) -> Self {
        Self::Data(x)
    }
}
impl std::fmt::Display for Fault {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Stopped => write!(f, "stopped"),
            Self::Pivot(r) => write!(f, "the pivot of row {r} vanishes at this event"),
            Self::Unfinished => write!(f, "a word does not end on the basis integrals"),
            Self::Long => write!(f, "pivots vanish at this event, and an elimination made for it is too long"),
            Self::Accuracy(x) | Self::Data(x) => write!(f, "{x}"),
        }
    }
}

const LINES: usize = 11;
const PROPAGATORS: usize = 8;
const OPERATORS: usize = 12;
/// A point without any relation between its numbers. What vanishes here vanishes everywhere.
const GENERIC: [(i32, u32); 5] = [(104729, 7919), (-7877, 5651), (-9973, 4507), (-6007, 3571), (-8837, 3037)];

fn generic() -> [Rational; 5] {
    GENERIC.map(Rational::from)
}
/// The primes of the recording and of its test.
pub type First = Modular<1125899906842597>;
pub type Second = Modular<1125899906842589>;

pub fn sector(n: &Index) -> usize {
    (0..PROPAGATORS).filter(|&i| n[i] > 0).map(|i| 1 << i).sum()
}

fn pack(n: &Index) -> u64 {
    n.iter().fold(0, |a, &x| a << 4 | (x + 8) as u64)
}

fn unpack(key: u64) -> Index {
    std::array::from_fn(|i| ((key >> (4 * (10 - i))) & 15) as i8 - 8)
}

/// The order of the integrals: number of lines, sector, dots and numerators together,
/// numerators, dots, indices. Basis integrals come first in their sector.
fn weight(key: u64, basis: bool) -> u128 {
    let n = unpack(key);
    let m = sector(&n);
    let dots: i32 = n[..8].iter().map(|&x| (x as i32 - 1).max(0)).sum();
    let rank: i32 = n.iter().map(|&x| (-x as i32).max(0)).sum();
    let mut w = (m.count_ones() as u128) << 8 | m as u128;
    w = w << 15 | if basis { 0 } else { ((dots + rank) as u128) << 10 | (rank as u128) << 5 | dots as u128 };
    for &x in &n {
        w = w << 4 | (8 - x as i32) as u128 & 15;
    }
    w
}

/// Where [`Record::reordered`] looks for the next pivot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Search {
    Everywhere,
    /// Among the integrals with the most lines.
    Lines,
    /// In one sector after the other, the highest first.
    Sectors,
}

/// Family and chosen equations of a chart.
#[derive(Clone)]
pub struct Equations {
    /// Massive or not, and the momentum in `k, l, p1, p2, t, tbar`.
    pub lines: Vec<(bool, [i64; 6])>,
    /// By bit mask of the lines: false if all integrals of the sector vanish.
    pub sectors: Vec<bool>,
    pub masters: Vec<Index>,
    /// Seed and number of the operator, in the order of the elimination.
    pub rows: Vec<(Index, u8)>,
    /// The integrals that the rows give, one after the other, if that is not always the
    /// highest one in the order of [`weight`].
    pub pivots: Vec<Index>,
}

/// The equations of a chart, ready for the elimination at any event.
#[derive(Clone)]
pub struct Record {
    pub equations: Equations,
    /// For every row, as `(row, place)`: at this place of its entries, counted from the
    /// most difficult one down, the number is exactly zero.
    pub zeros: Vec<(u32, u32)>,
    /// The last row that needs a row.
    pub last: Vec<u32>,
    /// Entries of finished rows that are needed at the same time, for [`Record::memory`].
    pub live: usize,
    /// Equations that follow from the others at a general event. At a special event one of them
    /// can be needed.
    pub spare: Vec<(Index, u8)>,
    /// Doubles of the numbers to begin with, 3 to 5: what the chart needed at the events
    /// tested so far. The loss is measured at every event all the same.
    pub doubles: u8,
    /// Good bits that the coefficients need, relative to the largest one of a numerator, for
    /// eight digits of a graph line: the fit in eps and the cancellation between integrals
    /// take the others. Measured at one event.
    pub bits: u8,
}

/// An operator with numbers at an event: `a[i][k] = (j, factor)` and `b[i]`.
pub(crate) struct Operator {
    a: Vec<Vec<(usize, Rational)>>,
    b: Vec<Rational>,
    /// Whether `b[i]` is different from zero at a general event.
    general: Vec<bool>,
}

/// Scalar products of `p1, p2, t, tbar` from the five invariants.
fn gram(v: &[Rational; 5], higgs: &Rational) -> [[Rational; 4]; 4] {
    let half = |x: Rational| x / 2u32;
    let h = |i: usize| half(Rational::from(1 - &v[i]));
    let (s, a, b, c, d) = (half(v[0].clone()), h(1), h(2), h(3), h(4));
    let sum = Rational::from(&a + &b) + &c + &d;
    let e = half(Rational::from(higgs - &v[0]) - 2u32) + sum;
    let (o, l) = (Rational::new(), Rational::from(1));
    [
        [o.clone(), s.clone(), a.clone(), b.clone()],
        [s, o, c.clone(), d.clone()],
        [a, c, l.clone(), e.clone()],
        [b, d, e, l],
    ]
}

/// Scalar products in terms of the lines: inverse of the matrix of the eleven lines.
fn inverse(lines: &[(bool, [i64; 6])]) -> Res<Vec<Vec<Rational>>> {
    let mut m: Vec<Vec<Rational>> = lines
        .iter()
        .enumerate()
        .map(|(n, (_, c))| {
            let (a, b) = (c[0], c[1]);
            let mut r = vec![a * a, 2 * a * b, b * b];
            r.extend((0..4).map(|j| 2 * a * c[2 + j]));
            r.extend((0..4).map(|j| 2 * b * c[2 + j]));
            r.extend((0..LINES).map(|j| (j == n) as i64));
            r.into_iter().map(Rational::from).collect()
        })
        .collect();
    for c in 0..LINES {
        let p = (c..LINES).find(|&i| m[i][c] != 0).ok_or("the lines are not independent")?;
        m.swap(c, p);
        let f = m[c][c].clone();
        m[c].iter_mut().for_each(|x| *x /= &f);
        let row = m[c].clone();
        for (i, other) in m.iter_mut().enumerate() {
            if i != c && other[c] != 0 {
                let f = other[c].clone();
                other.iter_mut().zip(&row).for_each(|(x, y)| *x -= Rational::from(&f * y));
            }
        }
    }
    Ok(m.into_iter().map(|r| r[LINES..].to_vec()).collect())
}

/// The operators at an event, with the terms that they have at a general event.
fn operators(e: &Equations, point: &Point) -> Res<Vec<Operator>> {
    let mut out = terms_at(e, point.invariants, point.higgs)?;
    for (op, pattern) in out.iter_mut().zip(terms_at(e, &generic(), point.higgs)?) {
        for (a, pattern) in op.a.iter_mut().zip(pattern.a) {
            let all = std::mem::take(a);
            a.extend(pattern.into_iter().filter(|x| x.1 != 0).map(|(j, _)| (j, all[j].1.clone())));
        }
        op.general = pattern.b.iter().map(|b| *b != 0).collect();
    }
    Ok(out)
}

fn terms_at(e: &Equations, v: &[Rational; 5], higgs: &Rational) -> Res<Vec<Operator>> {
    let g = gram(v, higgs);
    let dot = |u: &[i64], v: &[i64]| {
        let mut s = Rational::new();
        for i in 0..4 {
            for j in 0..4 {
                if u[i] * v[j] != 0 {
                    s += Rational::from(&g[i][j] * (u[i] * v[j]));
                }
            }
        }
        s
    };
    let back = inverse(&e.lines)?;
    let constant = e.lines.iter().map(|(m, c)| dot(&c[2..], &c[2..]) - *m as u32);
    let constant: Vec<Rational> = constant.collect();
    let mut out = vec![];
    for loop_ in 0..2 {
        for v in 0..6 {
            let mut op = Operator { a: vec![], b: vec![], general: vec![] };
            for (_, c) in &e.lines {
                let twice = 2 * c[loop_];
                let mut l = [0i64; LINES];
                let mut b = Rational::new();
                match v {
                    0 | 1 => {
                        l[v] += c[0];
                        l[v + 1] += c[1];
                        (0..4).for_each(|j| l[3 + 4 * v + j] += c[2 + j]);
                    }
                    _ => {
                        l[3 + v - 2] += c[0];
                        l[7 + v - 2] += c[1];
                        let unit: [i64; 4] = std::array::from_fn(|j| (j == v - 2) as i64);
                        b = dot(&c[2..], &unit) * twice;
                    }
                }
                let mut a = vec![];
                for j in 0..LINES {
                    let mut s = Rational::new();
                    for k in 0..LINES {
                        if l[k] != 0 {
                            s += Rational::from(&back[k][j] * (twice * l[k]));
                        }
                    }
                    b -= Rational::from(&s * &constant[j]);
                    a.push((j, s));
                }
                op.a.push(a);
                op.b.push(b);
            }
            out.push(op);
        }
    }
    Ok(out)
}

/// Columns and terms of the equations, the same at every event.
pub(crate) struct Layout {
    keys: Vec<u64>,
    columns: HashMap<u64, u32, Mix>,
    /// Column and number in the table of factors, row by row.
    terms: Vec<(u32, u16)>,
    start: Vec<u32>,
    /// Place of `b[i]` and of `a[i][k]` in the table.
    places: Vec<Vec<(u16, Vec<u16>)>>,
}

#[derive(Default, Clone)]
struct Mix;
struct Mixer(u64);
impl std::hash::BuildHasher for Mix {
    type Hasher = Mixer;
    fn build_hasher(&self) -> Mixer {
        Mixer(0)
    }
}
impl std::hash::Hasher for Mixer {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("keys are u64")
    }
    fn write_u64(&mut self, x: u64) {
        let x = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = x ^ (x >> 29);
    }
}

/// Number of values of an index, `-8..8`.
const VALUES: u16 = 16;

fn layout(e: &Equations, ops: &[Operator]) -> Layout {
    let mut next = 1; // place 0 is the space-time dimension
    let places: Vec<Vec<(u16, Vec<u16>)>> = ops
        .iter()
        .map(|o| {
            o.a.iter()
                .map(|a| {
                    let mut place = || {
                        next += VALUES;
                        next - VALUES
                    };
                    (place(), a.iter().map(|_| place()).collect())
                })
                .collect()
        })
        .collect();
    let mut columns: HashMap<u64, u32, Mix> = HashMap::default();
    let mut keys = vec![];
    let mut terms = vec![];
    let mut start = vec![0];
    let unit: [u64; LINES] = std::array::from_fn(|i| 1 << (4 * (10 - i)));
    for (n, o) in &e.rows {
        let op = &ops[*o as usize];
        let key = pack(n);
        // Sectors of n, of n with line i raised, and with line j lowered.
        let bit = |j: usize| if j < PROPAGATORS { 1 << j } else { 0 };
        let m = sector(n);
        let mut push = |key: u64, sector: usize, place: u16| {
            if e.sectors[sector] {
                let column = *columns.entry(key).or_insert_with(|| {
                    keys.push(key);
                    keys.len() as u32 - 1
                });
                terms.push((column, place));
            }
        };
        if (*o % 6) as usize == (*o / 6) as usize {
            push(key, m, 0);
        }
        for i in 0..LINES {
            if n[i] == 0 {
                continue;
            }
            let (b, a) = &places[*o as usize][i];
            let power = (n[i] + 8) as u16;
            let up = if n[i] > -1 { m | bit(i) } else { m };
            let raised = key + unit[i];
            if op.general[i] {
                push(raised, up, b + power);
            }
            for ((j, _), place) in op.a[i].iter().zip(a) {
                let now = n[*j] + (i == *j) as i8 - 1;
                let s = if now > 0 { up | bit(*j) } else { up & !bit(*j) };
                push(raised - unit[*j], s, place + power);
            }
        }
        start.push(terms.len() as u32);
    }
    for x in &e.masters {
        columns.entry(pack(x)).or_insert_with(|| {
            keys.push(pack(x));
            keys.len() as u32 - 1
        });
    }
    let basis: std::collections::HashSet<u64> = e.masters.iter().map(pack).collect();
    let mut order: Vec<(u128, u32)> =
        keys.iter().enumerate().map(|(i, k)| (weight(*k, basis.contains(k)), i as u32)).collect();
    order.sort_unstable();
    if !e.pivots.is_empty() {
        // What is never a pivot comes first, then the pivots, the first one last.
        let own: HashMap<u64, usize> = e.pivots.iter().enumerate().map(|(i, n)| (pack(n), i)).collect();
        order.sort_by_key(|x| own.get(&keys[x.1 as usize]).map_or(0, |i| e.pivots.len() - i));
    }
    let mut rank = vec![0; keys.len()];
    order.iter().enumerate().for_each(|(r, x)| rank[x.1 as usize] = r as u32);
    columns.values_mut().for_each(|c| *c = rank[*c as usize]);
    terms.iter_mut().for_each(|t| t.0 = rank[t.0 as usize]);
    let keys = order.iter().map(|x| keys[x.1 as usize]).collect();
    Layout { keys, columns, terms, start, places }
}

/// One set of numbers that goes through the elimination.
pub(crate) trait Sheet: Send {
    fn begin(&mut self);
    fn terms(&mut self, slots: &[u32], terms: &[(u32, u16)], locals: usize);
    /// Subtracts a finished row times the number at `slot`.
    fn subtract(&mut self, slot: u32, row: usize, slots: &[u32], locals: usize);
    fn is_zero(&self, slot: u32) -> bool;
    /// False if an exact number shows that it is not zero.
    fn may_be_zero(&self, slot: u32) -> bool;
    /// False if the number is zero or none at all in one of the lanes.
    fn may_be_pivot(&self, slot: u32) -> bool;
    fn finish(&mut self, pivot: u32, slots: &[u32]);
    /// The row has nothing left.
    fn finish_nothing(&mut self);
    /// No row needs this finished row any more.
    fn release(&mut self, row: usize);
    /// A word at the beginning, at its slots.
    fn word(&mut self, word: usize, slots: &[u32], locals: usize);
    /// Writes zeros where another column of the word stood.
    fn empty(&mut self, word: usize, slot: u32);
    fn subtract_from_word(&mut self, word: usize, slot: u32, row: usize, slots: &[u32], locals: usize);
    fn results(&mut self, word: usize, columns: &[u32], slots: &[u32]);
}

struct Numbers<T: Number> {
    table: Vec<T>,
    words: Vec<Vec<T>>,
    /// Finished rows, empty once they are released.
    done: Vec<Vec<T>>,
    row: Vec<T>,
    out: Vec<Vec<(u32, T)>>,
    wide: u8,
}

/// New places with zeros. Written with whole registers: a register that is read from several
/// smaller stores just before has to wait for them.
#[inline(always)]
fn grow<S: Simd, T: Number>(row: &mut Vec<T>, locals: usize) {
    let old = row.len();
    if locals > old {
        row.reserve(locals - old);
        let zero = T::zero().load::<S>();
        for x in &mut row.spare_capacity_mut()[..locals - old] {
            // SAFETY: a number is plain doubles, `store` writes all of them without a look.
            unsafe { &mut *x.as_mut_ptr() }.store::<S>(zero);
        }
        // SAFETY: written just now.
        unsafe { row.set_len(locals) };
    }
}
#[inline(always)]
fn subtract<S: Simd, T: Number>(row: &mut Vec<T>, done: &[T], slot: u32, slots: &[u32], locals: usize) {
    grow::<S, T>(row, locals);
    let c = T::negative::<S>(T::normal(row[slot as usize].load()));
    for (v, &s) in done.iter().zip(slots) {
        // SAFETY: the sweep gives slots below the number of locals, for which `row` was made.
        let x = unsafe { row.get_unchecked_mut(s as usize) };
        x.store::<S>(T::add_product(x.load(), c, v.load()));
    }
}
#[inline(always)]
fn finish<S: Simd, T: Number>(row: &[T], done: &mut Vec<T>, pivot: u32, slots: &[u32]) {
    let f = T::inverse::<S>(T::normal(row[pivot as usize].load()));
    for &s in slots {
        let mut x = T::zero();
        let y = T::normal(row[s as usize].load());
        x.store::<S>(T::normal(T::add_product(x.load(), y, f)));
        done.push(x);
    }
}
#[inline(always)]
fn add<S: Simd, T: Number>(row: &mut Vec<T>, table: &[T], slots: &[u32], terms: &[(u32, u16)], locals: usize) {
    grow::<S, T>(row, locals);
    for (s, t) in slots.iter().zip(terms) {
        let x = &mut row[*s as usize];
        x.store::<S>(T::add(x.load(), table[t.1 as usize].load()));
    }
}

/// The three loops above for every kind of registers.
macro_rules! compiled {
    ($name:ident, $s:ty $(, $features:literal)?) => {
        mod $name {
            use super::*;
            $(#[target_feature(enable = $features)])?
            pub fn subtract<T: Number>(row: &mut Vec<T>, done: &[T], slot: u32, slots: &[u32], locals: usize) {
                super::subtract::<$s, T>(row, done, slot, slots, locals)
            }
            $(#[target_feature(enable = $features)])?
            pub fn finish<T: Number>(row: &[T], done: &mut Vec<T>, pivot: u32, slots: &[u32]) {
                super::finish::<$s, T>(row, done, pivot, slots)
            }
            $(#[target_feature(enable = $features)])?
            pub fn add<T: Number>(row: &mut Vec<T>, table: &[T], slots: &[u32], terms: &[(u32, u16)], locals: usize) {
                super::add::<$s, T>(row, table, slots, terms, locals)
            }
        }
    };
}
compiled!(plain, Plain);
#[cfg(target_arch = "x86_64")]
compiled!(avx2, Avx2, "avx2,fma");
#[cfg(target_arch = "x86_64")]
compiled!(avx512, Avx512, "avx512f,fma");

/// Calls one of the three loops compiled for this machine.
macro_rules! best {
    ($wide:expr, $name:ident, $($x:expr),*) => {{
        #[cfg(target_arch = "x86_64")]
        // SAFETY: `vectors` has found these instructions.
        match $wide {
            2 => unsafe { avx512::$name($($x),*) },
            1 => unsafe { avx2::$name($($x),*) },
            _ => plain::$name($($x),*),
        }
        #[cfg(not(target_arch = "x86_64"))]
        plain::$name($($x),*)
    }};
}

fn vectors() -> u8 {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("fma") {
            return 2;
        }
        if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
            return 1;
        }
    }
    0
}

impl<T: Number> Sheet for Numbers<T> {
    fn begin(&mut self) {
        self.row.clear();
    }
    fn terms(&mut self, slots: &[u32], terms: &[(u32, u16)], locals: usize) {
        best!(self.wide, add, &mut self.row, &self.table, slots, terms, locals)
    }
    fn subtract(&mut self, slot: u32, row: usize, slots: &[u32], locals: usize) {
        best!(self.wide, subtract, &mut self.row, &self.done[row], slot, slots, locals)
    }
    fn is_zero(&self, slot: u32) -> bool {
        self.row[slot as usize].is_zero()
    }
    fn may_be_zero(&self, slot: u32) -> bool {
        !T::EXACT || self.is_zero(slot)
    }
    fn may_be_pivot(&self, slot: u32) -> bool {
        self.row[slot as usize].can_divide()
    }
    fn finish(&mut self, pivot: u32, slots: &[u32]) {
        let mut done = Vec::with_capacity(slots.len());
        best!(self.wide, finish, &self.row, &mut done, pivot, slots);
        self.done.push(done);
    }
    fn finish_nothing(&mut self) {
        self.done.push(vec![]);
    }
    fn release(&mut self, row: usize) {
        self.done[row] = vec![];
    }
    fn word(&mut self, word: usize, slots: &[u32], locals: usize) {
        let mut row = vec![T::zero(); locals];
        self.words[word].iter().zip(slots).for_each(|(x, s)| row[*s as usize] = *x);
        self.words[word] = row;
    }
    fn empty(&mut self, word: usize, slot: u32) {
        if let Some(x) = self.words[word].get_mut(slot as usize) {
            *x = T::zero();
        }
    }
    fn subtract_from_word(&mut self, word: usize, slot: u32, row: usize, slots: &[u32], locals: usize) {
        best!(self.wide, subtract, &mut self.words[word], &self.done[row], slot, slots, locals)
    }
    fn results(&mut self, word: usize, columns: &[u32], slots: &[u32]) {
        let value = |s: &u32| {
            let mut x = T::zero();
            x.store::<Plain>(T::normal(self.words[word][*s as usize].load()));
            x
        };
        self.out.push(columns.iter().zip(slots).map(|(c, s)| (*c, value(s))).collect());
    }
}

/// Set bits below a moving limit, taken from the highest down.
struct Columns {
    words: Vec<u64>,
    summary: Vec<u64>,
    top: usize,
}
impl Columns {
    fn new(n: usize) -> Self {
        let words = n / 64 + 1;
        Self { words: vec![0; words], summary: vec![0; words / 64 + 1], top: 0 }
    }
    #[inline(always)]
    fn insert(&mut self, c: u32) {
        let w = c as usize / 64;
        self.words[w] |= 1 << (c % 64);
        self.summary[w / 64] |= 1 << (w % 64);
    }
    #[inline(always)]
    fn pop(&mut self) -> Option<u32> {
        while self.summary[self.top] == 0 {
            if self.top == 0 {
                return None;
            }
            self.top -= 1;
        }
        let w = self.top * 64 + 63 - self.summary[self.top].leading_zeros() as usize;
        let b = 63 - self.words[w].leading_zeros();
        self.words[w] &= !(1 << b);
        if self.words[w] == 0 {
            self.summary[self.top] &= !(1 << (w % 64));
        }
        Some(w as u32 * 64 + b)
    }
}

const NONE: u32 = u32::MAX;

/// Values of eps for exact numbers. None is close to a simple fraction: factors like `eps - 13`
/// must not vanish in a lane.
fn test_eps() -> Vec<Rational> {
    (0..LANES as i32).map(|i| Rational::from((1_299_709 + 7_919 * i, 611_953))).collect()
}

/// What the sweep found, when it records.
#[derive(Default)]
struct Found {
    zeros: Vec<(u32, u32)>,
    dependent: Vec<u32>,
    /// Row of every column that is a pivot.
    pivots: Vec<u32>,
    /// The last row that needs a row.
    last: Vec<u32>,
}

/// Work of a sweep.
#[derive(Default, Clone, Copy, Debug)]
pub struct Work {
    pub columns: usize,
    pub entries: usize,
    pub products: u64,
    pub products_words: u64,
    pub steps: u64,
    /// Most entries of finished rows at the same time, and the same for the words.
    pub live: usize,
    pub open: usize,
}

struct Sweep<'a> {
    layout: &'a Layout,
    zeros: &'a [(u32, u32)],
    /// The last row that needs a row; nothing while recording.
    last: &'a [u32],
    /// Columns of every word.
    words: &'a [Vec<u32>],
    record: bool,
    /// More products than this end it with [`Fault::Long`].
    most: u64,
}

/// A word, which is reduced in step with the rows: as soon as a row is finished, its integral
/// is replaced in all words. That needs rows in the order of their integrals, the most
/// difficult one first.
struct Word {
    /// Slot of every column that stands in the word.
    place: Vec<u32>,
    free: Vec<u32>,
    count: usize,
}
impl Word {
    /// The slot, and whether it has to be emptied first.
    #[inline(always)]
    fn slot(&mut self, c: u32) -> (u32, bool) {
        let place = &mut self.place[c as usize];
        if *place != NONE {
            return (*place, false);
        }
        let free = self.free.pop();
        *place = free.unwrap_or(self.count as u32);
        self.count += free.is_none() as usize;
        (*place, free.is_some())
    }
}

impl Sweep<'_> {
    fn run(&self, sheets: &mut [Box<dyn Sheet + '_>], stop: Stop) -> Res<(Work, Found)> {
        let l = self.layout;
        let n = l.keys.len();
        let rows = l.start.len() - 1;
        let mut found = Found { last: (0..rows as u32).collect(), ..Default::default() };
        let mut work = Work { columns: n, ..Default::default() };
        let mut live = Columns::new(n);
        let (mut pivot, mut local, mut seen) = (vec![NONE; n], vec![0u32; n], vec![0u32; n]);
        let mut entries: Vec<Vec<u32>> = Vec::with_capacity(rows);
        let (mut slots, mut left): (Vec<u32>, Vec<u32>) = (vec![], vec![]);
        let mut zeros = self.zeros.iter().peekable();
        // Rows by the row that needs them last.
        let mut ending: Vec<u32> = (0..self.last.len() as u32).collect();
        ending.sort_by_key(|k| self.last[*k as usize]);
        let mut ending = ending.into_iter().peekable();
        let mut now = 0;
        let word = || Word { place: vec![NONE; n], free: vec![], count: 0 };
        let mut words: Vec<Word> = self.words.iter().map(|_| word()).collect();
        for (w, columns) in self.words.iter().enumerate() {
            let first: Vec<u32> = columns.iter().map(|&c| words[w].slot(c).0).collect();
            sheets.iter_mut().for_each(|s| s.word(w, &first, words[w].count));
        }
        for r in 0..rows {
            if r % 1024 == 0 && stop() {
                return Err(Fault::Stopped);
            }
            if work.products > self.most {
                return Err(Fault::Long);
            }
            let mark = r as u32 + 1;
            let mut locals = 0u32;
            live.top = live.summary.len() - 1;
            slots.clear();
            let mut slot_of = |c: u32, live: &mut Columns| {
                let k = c as usize;
                // SAFETY: columns are ranks below `n`.
                unsafe {
                    if *seen.get_unchecked(k) != mark {
                        *seen.get_unchecked_mut(k) = mark;
                        *local.get_unchecked_mut(k) = locals;
                        locals += 1;
                        live.insert(c);
                    }
                    *local.get_unchecked(k)
                }
            };
            sheets.iter_mut().for_each(|s| s.begin());
            let terms = &l.terms[l.start[r] as usize..l.start[r + 1] as usize];
            slots.extend(terms.iter().map(|t| slot_of(t.0, &mut live)));
            let mut count = slots.iter().max().map_or(0, |m| *m as usize + 1);
            sheets.iter_mut().for_each(|s| s.terms(&slots, terms, count));
            let mut place = 0;
            let mut own = None;
            left.clear();
            let mut mine: Vec<u32> = vec![];
            while let Some(c) = live.pop() {
                // The slot is known: the column was seen in this row.
                let slot = slot_of(c, &mut live);
                let here = place;
                place += 1;
                if self.record {
                    if sheets[0].is_zero(slot) {
                        found.zeros.push((r as u32, here));
                        continue;
                    }
                } else if zeros.next_if(|z| **z == (r as u32, here)).is_some() {
                    if !sheets.iter().all(|s| s.may_be_zero(slot)) {
                        return Err(format!("row {r}: a zero of the record is none at this event").into());
                    }
                    continue;
                }
                let k = pivot[c as usize];
                if own.is_some() {
                    left.push(slot);
                    mine.push(c);
                } else if k == NONE {
                    own = Some((c, slot));
                } else {
                    // Its values are gone after the last step the record knows: an empty row
                    // would be a wrong number without a word.
                    if self.last.get(k as usize).is_some_and(|last| *last < r as u32) {
                        return Err(format!("row {r} needs row {k}, which the record does not need any more").into());
                    }
                    slots.clear();
                    slots.extend(entries[k as usize].iter().map(|&c| slot_of(c, &mut live)));
                    // The slots so far: one more than the largest.
                    count = count.max(slots.iter().fold(0, |m, s| m.max(*s as usize + 1)));
                    sheets.iter_mut().for_each(|s| s.subtract(slot, k as usize, &slots, count));
                    found.last[k as usize] = r as u32;
                    work.steps += 1;
                    work.products += slots.len() as u64;
                }
            }
            let Some((c, slot)) = own else {
                if !self.record {
                    return Err(format!("row {r} has nothing left").into());
                }
                // Its zeros are not needed: the row is left out.
                while found.zeros.last().is_some_and(|z| z.0 == r as u32) {
                    found.zeros.pop();
                }
                found.dependent.push(r as u32);
                entries.push(vec![]);
                sheets.iter_mut().for_each(|s| s.finish_nothing());
                continue;
            };
            if !sheets.iter().all(|s| s.may_be_pivot(slot)) {
                return Err(Fault::Pivot(r));
            }
            pivot[c as usize] = r as u32;
            sheets.iter_mut().for_each(|s| s.finish(slot, &left));
            work.entries += mine.len();
            now += mine.len();
            work.live = work.live.max(now);
            for (w, word) in words.iter_mut().enumerate() {
                let here = std::mem::replace(&mut word.place[c as usize], NONE);
                if here == NONE {
                    continue;
                }
                slots.clear();
                for &c in &mine {
                    let (slot, used) = word.slot(c);
                    if used {
                        sheets.iter_mut().for_each(|s| s.empty(w, slot));
                    }
                    slots.push(slot);
                }
                sheets.iter_mut().for_each(|s| s.subtract_from_word(w, here, r, &slots, word.count));
                word.free.push(here);
                work.products += mine.len() as u64;
                work.products_words += mine.len() as u64;
            }
            entries.push(mine);
            while let Some(k) = ending.next_if(|k| self.last[*k as usize] <= r as u32) {
                now -= entries[k as usize].len();
                entries[k as usize] = vec![];
                sheets.iter_mut().for_each(|s| s.release(k as usize));
            }
        }
        for (w, word) in words.iter().enumerate() {
            let columns: Vec<u32> = (0..n as u32).filter(|c| word.place[*c as usize] != NONE).collect();
            let slots: Vec<u32> = columns.iter().map(|c| word.place[*c as usize]).collect();
            sheets.iter_mut().for_each(|s| s.results(w, &columns, &slots));
            work.open += word.count;
        }
        found.pivots = pivot;
        Ok((work, found))
    }
}

/// The factors of the equations at an event in the order of their places, without the first one,
/// the dimension. They do not depend on eps.
pub(crate) fn factors(ops: &[Operator], layout: &Layout, mut put: impl FnMut(Rational)) {
    let mut next = 1;
    for (op, places) in ops.iter().zip(&layout.places) {
        for i in 0..LINES {
            let factors = std::iter::once(&op.b[i]).chain(op.a[i].iter().map(|x| &x.1));
            let places = std::iter::once(&places[i].0).chain(&places[i].1);
            for (x, place) in factors.zip(places) {
                debug_assert_eq!(next, *place as usize);
                (-8i32..8).for_each(|n| put(Rational::from(x * -n)));
                next += VALUES as usize;
            }
        }
    }
}

/// All factors, for eight values of eps.
fn table<T: Number>(ops: &[Operator], layout: &Layout, eps: &[Rational]) -> Vec<T> {
    let dimension: Vec<Rational> = eps.iter().map(|e| 4 - Rational::from(e * 2)).collect();
    let mut out = vec![T::from_rationals(&dimension)];
    factors(ops, layout, |x| out.push(T::from_rationals(&[x])));
    out
}

/// An event in exact invariants, in units of the top mass squared.
pub struct Point<'a> {
    pub invariants: &'a [Rational; 5],
    pub higgs: &'a Rational,
}

fn word_columns(layout: &Layout, sectors: &[bool], words: &[Vec<Request>]) -> Res<Vec<Vec<u32>>> {
    let column = |r: &Request| {
        let c = layout.columns.get(&pack(&r.0)).copied();
        c.ok_or_else(|| Fault::Data(format!("integral {:?} is in no equation", r.0)))
    };
    words.iter().map(|w| w.iter().filter(|r| sectors[sector(&r.0)]).map(column).collect()).collect()
}

fn numbers<T: Number>(e: &Equations, ops: &[Operator], l: &Layout, words: &[Vec<Request>], eps: &[Rational]) -> Numbers<T> {
    assert!(!eps.is_empty() && eps.len() <= LANES);
    let value = |[a, b, c]: &[Rational; 3]| {
        let x: Vec<Rational> = eps.iter().map(|e| (Rational::from(c * e) + b) * e + a).collect();
        T::from_rationals(&x)
    };
    let alive = |x: &&Request| e.sectors[sector(&x.0)];
    Numbers {
        table: table(ops, l, eps),
        words: words.iter().map(|w| w.iter().filter(alive).map(|x| value(&x.1)).collect()).collect(),
        done: Vec::with_capacity(e.rows.len()),
        row: Vec::with_capacity(4096),
        out: vec![],
        wide: vectors(),
    }
}

/// `[word][k] = (master, value in eight lanes)`, for one group of values of eps. A number after
/// the last master stands for other integrals, which must cancel.
pub type Values<T> = Vec<Vec<(usize, T)>>;

/// What [`Record::judged`] reads of a number with several lanes.
trait Lane {
    fn lane(&self, lane: usize) -> Float;
}
impl<T: Number> Lane for T {
    fn lane(&self, lane: usize) -> Float {
        self.float(lane)
    }
}
impl Lane for Vec<Float> {
    fn lane(&self, lane: usize) -> Float {
        self[lane].clone()
    }
}

impl Record {
    /// Bytes that the coefficients of so many numerators need at `eps` values of eps, if the
    /// width to begin with is enough; one double more takes a third more. Peaks of 437 charts at
    /// 8 and 16 values of eps were at most 1.14 times this, in the middle 0.8 times.
    pub fn memory(&self, eps: usize, words: usize) -> usize {
        let doubles = self.doubles as usize;
        let number = (eps.div_ceil(LANES) * doubles + doubles - 1) * size_of::<[f64; LANES]>();
        let rows = self.equations.rows.len();
        self.live * (number + 4) + words * (rows / 8) * number + 1300 * rows
    }

    /// Leaves out the dependent equations of the list and notes the zeros, modulo a prime at a
    /// general event.
    pub fn make(equations: Equations, higgs: &Rational) -> Res<(Self, Work)> {
        Self::make_at(equations, &Point { invariants: &generic(), higgs }, u64::MAX, &|| false)
    }

    /// The same at a given event, where a pivot of the general record may vanish. With more products than `most` it is
    /// given up; the first elimination, in the order of the list and with the dependent equations, may have twice as many.
    fn make_at(equations: Equations, point: &Point, most: u64, stop: Stop) -> Res<(Self, Work)> {
        let (l, _, found) = Self::recorded(&equations, point, most.saturating_mul(2), stop)?;
        // The same elimination with the rows in the order of the integrals that they give, so
        // that the words can go along and rows can be forgotten.
        let mut order: Vec<(u32, u32)> = vec![];
        order.extend(found.pivots.iter().enumerate().filter(|x| *x.1 != NONE).map(|(c, r)| (c as u32, *r)));
        order.reverse();
        let spare = found.dependent.iter().map(|r| equations.rows[*r as usize]).collect();
        let mut sorted = equations.clone();
        sorted.rows = order.iter().map(|x| equations.rows[x.1 as usize]).collect();
        sorted.pivots = order.iter().map(|x| unpack(l.keys[x.0 as usize])).collect();
        let (_, work, found) = Self::recorded(&sorted, point, most, stop)?;
        if !found.dependent.is_empty() {
            return Err("the sorted equations are not independent".into());
        }
        let mut record = Self { equations: sorted, zeros: found.zeros, last: found.last, live: 0, spare, doubles: 3, bits: 100 };
        record.live = record.reduce::<First, First>(point, &[], &[&test_eps()], false, &|| false)?.2.live;
        Ok((record, work))
    }

    fn recorded(equations: &Equations, point: &Point, most: u64, stop: Stop) -> Res<(Layout, Work, Found)> {
        let ops = operators(equations, point)?;
        let l = layout(equations, &ops);
        let mut n = numbers::<First>(equations, &ops, &l, &[], &test_eps());
        let sweep = Sweep { layout: &l, zeros: &[], last: &[], words: &[], record: true, most };
        let (work, found) = sweep.run(&mut [Box::new(&mut n)], stop)?;
        Ok((l, work, found))
    }

    /// The same record in today's form, if it comes from a file of the first one.
    pub fn renewed(self, higgs: &Rational) -> Res<Self> {
        if !self.last.is_empty() {
            return Ok(self);
        }
        let (mut new, _) = Self::make(self.equations, higgs)?;
        new.spare.extend(self.spare);
        (new.doubles, new.bits) = (self.doubles, self.bits);
        Ok(new)
    }

    /// The same equations and basis in an order that makes fewer products; whether it does depends
    /// on the chart and on the search. The results are the same, the lost digits are not.
    pub fn reordered(&self, higgs: &Rational, search: Search) -> Res<(Self, Work)> {
        let point = Point { invariants: &generic(), higgs };
        let ops = operators(&self.equations, &point)?;
        let l = layout(&self.equations, &ops);
        let mut n = numbers::<First>(&self.equations, &ops, &l, &[], &test_eps());
        let sweep = Sweep { layout: &l, zeros: &self.zeros, last: &self.last, words: &[], record: false, most: u64::MAX };
        let (_, found) = sweep.run(&mut [Box::new(&mut n)], &|| false)?;
        let allowed: Vec<bool> = found.pivots.iter().map(|p| *p != NONE).collect();
        let factors: Vec<u64> = table::<First>(&ops, &l, &test_eps()).iter().map(|x| x.residue(0) % PRIME).collect();
        let rows = l.start.windows(2).map(|s| {
            let mut row: HashMap<u32, u64> = HashMap::new();
            for (c, place) in &l.terms[s[0] as usize..s[1] as usize] {
                let x = row.entry(*c).or_default();
                *x = (*x + factors[*place as usize]) % PRIME;
            }
            row.into_iter().filter(|x| x.1 != 0).collect()
        });
        let names: Vec<Index> = l.keys.iter().map(|k| unpack(*k)).collect();
        // Only now the order of `weight` matters: higher sectors have their turn first.
        let class = |n: &Index| match search {
            Search::Everywhere => 0,
            Search::Lines => sector(n).count_ones(),
            Search::Sectors => sector(n).count_ones() << 16 | sector(n) as u32,
        };
        let mut classes: Vec<u32> = names.iter().map(class).collect();
        classes.sort_unstable();
        classes.dedup();
        let group = |n| classes.binary_search(&class(n)).expect("listed") as u32;
        let groups: Vec<u32> = names.iter().map(group).collect();
        let order = order(rows.collect(), &allowed, &groups).ok_or("a row without a pivot")?;
        let mut e = self.equations.clone();
        e.rows = order.iter().map(|x| self.equations.rows[x.0 as usize]).collect();
        e.pivots = order.iter().map(|x| names[x.1 as usize]).collect();
        let (mut new, work) = Self::make_at(e, &point, u64::MAX, &|| false)?;
        new.spare.extend(&self.spare);
        (new.doubles, new.bits) = (self.doubles, self.bits);
        Ok((new, work))
    }

    /// The record for an event at which this one divides by zero. At events with a symmetry many pivots vanish, and some
    /// of these records fill up: then another way to the chart is cheaper ([`crate::zeros`]).
    fn special(&self, point: &Point, stop: Stop) -> Res<Self> {
        let usual = self.reduce::<First, First>(&Point { invariants: &generic(), higgs: point.higgs }, &[], &[&test_eps()], false, stop)?.2.products;
        let mut all = self.equations.clone();
        all.rows.extend(&self.spare);
        Ok(Self::make_at(all, point, LONG * usual, stop)?.0)
    }

    /// Exact test modulo a prime: `words`, the numerators at the event `point`, end on the
    /// basis integrals, no pivot vanishes there and the zeros are zeros. (Single integrals of
    /// a numerator need not be reducible with the chosen equations, only their sum.)
    pub fn test(&self, point: &Point, words: &[Vec<Request>]) -> Res<Work> {
        Ok(self.reduce::<Second, Second>(point, words, &[&test_eps()], false, &|| false)?.2)
    }

    /// The same test; `[word][master]` is true where the coefficient is exactly zero.
    fn vanishing(&self, point: &Point, words: &[Vec<Request>]) -> Res<Vec<Vec<bool>>> {
        let values = self.reduce::<Second, Second>(point, words, &[&test_eps()], false, &|| false)?.0;
        let mut out = vec![vec![true; self.equations.masters.len()]; words.len()];
        for (zero, word) in out.iter_mut().zip(&values[0]) {
            word.iter().filter(|x| !x.1.is_zero()).for_each(|x| zero[x.0] = false);
        }
        Ok(out)
    }

    fn named<T: Number>(&self, l: &Layout, out: Vec<Vec<(u32, T)>>) -> Res<Values<T>> {
        let place: HashMap<u64, usize> = self.equations.masters.iter().enumerate().map(|(i, m)| (pack(m), i)).collect();
        // With exact numbers other integrals are an error. Otherwise they must be rounding errors;
        // `judged` looks at their size, under the number after the last basis integral.
        let name = |(c, v): (u32, T)| match place.get(&l.keys[c as usize]) {
            Some(p) => Some(Ok((*p, v))),
            None if T::EXACT && !v.is_zero() => Some(Err(Fault::Unfinished)),
            None if T::EXACT => None,
            None => Some(Ok((place.len(), v))),
        };
        out.into_iter().map(|w| w.into_iter().filter_map(name).collect()).collect()
    }

    /// The coefficients of `words` for groups of at most eight values of eps, all in one sweep:
    /// with numbers `T` for every group and with numbers `G` for the first one.
    pub fn reduce<T: Number, G: Number>(&self, point: &Point, words: &[Vec<Request>], groups: &[&[Rational]], guard: bool, stop: Stop) -> Res<(Vec<Values<T>>, Option<Values<G>>, Work)> {
        let ops = operators(&self.equations, point)?;
        let l = layout(&self.equations, &ops);
        let columns = word_columns(&l, &self.equations.sectors, words)?;
        let mut all: Vec<Numbers<T>> = groups.iter().map(|e| numbers(&self.equations, &ops, &l, words, e)).collect();
        let mut second = guard.then(|| numbers::<G>(&self.equations, &ops, &l, words, groups[0]));
        let sweep = Sweep { layout: &l, zeros: &self.zeros, last: &self.last, words: &columns, record: false, most: u64::MAX };
        let mut sheets: Vec<Box<dyn Sheet + '_>> = vec![];
        sheets.extend(all.iter_mut().map(|s| Box::new(s) as Box<dyn Sheet>));
        sheets.extend(second.iter_mut().map(|s| Box::new(s) as Box<dyn Sheet>));
        let (work, _) = sweep.run(&mut sheets, stop)?;
        drop(sheets);
        let all = all.into_iter().map(|s| self.named(&l, s.out)).collect::<Res<Vec<_>>>()?;
        Ok((all, second.map(|s| self.named(&l, s.out)).transpose()?, work))
    }

    /// `reduce`, on several threads if there are several groups. The numbers are the same.
    fn shared<T: Number, G: Number>(&self, point: &Point, words: &[Vec<Request>], groups: &[&[Rational]], threads: usize, stop: Stop) -> Res<(Vec<Values<T>>, Values<G>)> {
        let parts = groups.chunks(groups.len().div_ceil(threads.max(1))).collect::<Vec<_>>();
        let parts = std::thread::scope(|scope| {
            let part = |i: usize| self.reduce::<T, G>(point, words, parts[i], i == 0, stop);
            let others: Vec<_> = (1..parts.len()).map(|i| scope.spawn(move || part(i))).collect();
            let mut all = vec![part(0)];
            all.extend(others.into_iter().map(|t| crate::common::joined(t.join())));
            all.into_iter().collect::<Res<Vec<_>>>()
        })?;
        let mut guard = None;
        let mut values = vec![];
        for (v, g, _) in parts {
            values.extend(v);
            guard = guard.or(g);
        }
        Ok((values, guard.expect("of the first group")))
    }

    /// The coefficients of `words` at all values of eps, with an estimated error.
    ///
    /// Three doubles, and two doubles beside them for the eight smallest values. What two doubles
    /// lose, three lose too, but 53 bits further down. If a coefficient that matters is worse
    /// than `self.bits`, exact numbers tell whether the event needs its own record; then the same is
    /// done with four and three doubles, and with five and four. A record can say that its
    /// chart begins with more than three.
    ///
    /// What five doubles do not reach is done with [`Long`] numbers, which have as many bits as
    /// needed: an event close to a zero of a pivot, but not on it, can cost more than sixty digits.
    ///
    /// `words` may be rounded (to 300 bits or more); `exact` is asked for them only where
    /// exact numbers are needed.
    pub fn coefficients(&self, point: &Point, words: &[Vec<Request>], exact: Exact, eps: &[Rational], threads: usize, stop: Stop) -> Res<Coefficients> {
        // The smallest eps lose most digits, so their group comes first: it has the guard.
        let smallest = |g: &[Rational]| g.iter().map(|e| e.to_f64().abs()).fold(f64::INFINITY, f64::min);
        let mut order: Vec<usize> = (0..eps.len().div_ceil(LANES)).collect();
        let of = |i: usize| &eps[i * LANES..eps.len().min((i + 1) * LANES)];
        order.sort_by(|a, b| smallest(of(*a)).total_cmp(&smallest(of(*b))));
        let groups: Vec<&[Rational]> = order.iter().map(|i| of(*i)).collect();
        let goal = 2f64.powi(-(self.bits as i32));
        let attempt = |record: &Self, doubles: u8| -> Res<Coefficients> {
            if doubles == 3 {
                let (v, g) = record.shared::<Wide<3>, Wide<2>>(point, words, &groups, threads, stop)?;
                return Ok(record.judged(&v, &g, &groups, Wide::<3>::BITS, Wide::<2>::BITS));
            }
            if doubles == 4 {
                let (v, g) = record.shared::<Wide<4>, Wide<3>>(point, words, &groups, threads, stop)?;
                return Ok(record.judged(&v, &g, &groups, Wide::<4>::BITS, Wide::<3>::BITS));
            }
            let (v, g) = record.shared::<Wide<5>, Wide<4>>(point, words, &groups, threads, stop)?;
            Ok(record.judged(&v, &g, &groups, Wide::<5>::BITS, Wide::<4>::BITS))
        };
        let in_order = |mut found: Coefficients, special: bool| {
            let mut places = vec![0; eps.len()];
            let given = order.iter().flat_map(|i| i * LANES..eps.len().min((i + 1) * LANES));
            given.enumerate().for_each(|(now, place)| places[place] = now);
            for values in found.values.iter_mut().flatten().flatten() {
                *values = places.iter().map(|&now| values[now].clone()).collect();
            }
            found.special = special;
            found
        };
        let mut doubles = self.doubles;
        // Once five doubles were not enough: the bits, and the numerators without rounding.
        let mut long: Option<u32> = None;
        let mut full: Option<Vec<Vec<Request>>> = None;
        let mut special: Option<Self> = None;
        let mut zero: Option<Vec<Vec<bool>>> = None;
        loop {
            let record = special.as_ref().unwrap_or(self);
            let found = match long {
                None => attempt(record, doubles),
                Some(bits) => record.long(point, full.as_ref().expect("made before"), &groups, bits, stop),
            };
            let found = match found {
                // Too large or too small for a double, if it is not a zero.
                Err(Fault::Pivot(_)) if long.is_none() => None,
                other => Some(other?),
            };
            if zero.is_none() && found.as_ref().is_none_or(|f| f.worst() > goal) {
                // Exact numbers: which coefficients vanish, and whether a pivot does.
                let words = &*full.insert(exact()?);
                match self.vanishing(point, words) {
                    Ok(z) => zero = Some(z),
                    Err(Fault::Stopped) => return Err(Fault::Stopped),
                    Err(_) => {
                        let own = self.special(point, stop)?;
                        zero = Some(own.vanishing(point, words)?);
                        special = Some(own);
                        continue;
                    }
                }
            }
            if let Some(mut found) = found {
                found.without(zero.as_deref().unwrap_or_default());
                if found.worst() <= goal {
                    return Ok(in_order(found, special.is_some()));
                }
                if let Some(bits) = long.filter(|b| *b >= MOST_BITS) {
                    let left = format!("relative error {:.1e} with {bits} bits", found.worst());
                    return Err(Fault::Accuracy(format!("{}: {left}", crate::error::DIGITS)));
                }
            }
            if doubles < 5 {
                doubles += 1;
            } else {
                long = Some(long.map_or(FIRST_BITS, |bits| 2 * bits));
            }
        }
    }

    /// The coefficients with `bits` bits, and with one limb less beside them for the first group.
    fn long(&self, point: &Point, words: &[Vec<Request>], groups: &[&[Rational]], bits: u32, stop: Stop) -> Res<Coefficients> {
        let ops = operators(&self.equations, point)?;
        let l = layout(&self.equations, &ops);
        let columns = word_columns(&l, &self.equations.sectors, words)?;
        let alive = |x: &&Request| self.equations.sectors[sector(&x.0)];
        let words: Vec<Vec<&Request>> = words.iter().map(|w| w.iter().filter(alive).collect()).collect();
        let less = bits - 64;
        let all = groups.iter().map(|e| (bits, *e)).chain([(less, groups[0])]);
        let mut all: Vec<Long> = all.map(|(bits, e)| Long::new(bits, &ops, &l, &words, e)).collect();
        let sweep = Sweep { layout: &l, zeros: &self.zeros, last: &self.last, words: &columns, record: false, most: u64::MAX };
        let mut sheets: Vec<Box<dyn Sheet + '_>> = all.iter_mut().map(|s| Box::new(s) as Box<dyn Sheet>).collect();
        sweep.run(&mut sheets, stop)?;
        drop(sheets);
        let place: HashMap<u64, usize> = self.equations.masters.iter().enumerate().map(|(i, m)| (pack(m), i)).collect();
        let name = |c: u32| place.get(&l.keys[c as usize]).copied().unwrap_or(place.len());
        let named = |s: Long| s.out.into_iter().map(|w| w.into_iter().map(|(c, v)| (name(c), v)).collect()).collect();
        let mut all: Vec<Values<Vec<Float>>> = all.into_iter().map(named).collect();
        let guard = all.pop().expect("the last one");
        Ok(self.judged(&all, &guard, groups, bits, less))
    }

    /// The largest distance between a coefficient with 512 bits and with five doubles, over the largest one of its
    /// word, and the largest estimated error of the doubles; `own`: with a record made for this event.
    #[cfg(test)]
    pub(crate) fn long_against_five(&self, point: &Point, words: &[Vec<Request>], eps: &[Rational], own: bool) -> Res<[f64; 2]> {
        let go_on = || false;
        let own = if own { Some(self.special(point, &go_on)?) } else { None };
        let record = own.as_ref().unwrap_or(self);
        record.vanishing(point, words)?;
        let groups: Vec<&[Rational]> = eps.chunks(LANES).collect();
        let (v, g) = record.shared::<Wide<5>, Wide<4>>(point, words, &groups, 1, &go_on)?;
        let five = record.judged(&v, &g, &groups, Wide::<5>::BITS, Wide::<4>::BITS);
        let long = record.long(point, words, &groups, FIRST_BITS, &go_on)?;
        let mut apart = 0f64;
        for (w, size) in long.sizes.iter().enumerate().filter(|x| *x.1 > 0.0) {
            for (a, b) in long.values[w].iter().zip(&five.values[w]) {
                let all = a.as_ref().or(b.as_ref()).map_or(0, Vec::len);
                let number = |x: &Option<Vec<Float>>, k: usize| x.as_ref().map_or(Float::new(FIRST_BITS), |x| x[k].clone());
                (0..all).for_each(|k| apart = apart.max((number(a, k) - number(b, k)).to_f64().abs() / size));
            }
        }
        Ok([apart, five.worst()])
    }

    /// `v` with `bits` bits against `guard` with `less`.
    fn judged<T: Lane, G: Lane>(&self, v: &[Values<T>], guard: &Values<G>, groups: &[&[Rational]], bits: u32, less: u32) -> Coefficients {
        let (words, masters) = (guard.len(), self.equations.masters.len());
        let mut out = Coefficients { values: vec![vec![None; masters]; words], errors: vec![vec![0.0; masters]; words], sizes: vec![0.0; words], open: vec![0.0; words], doubles: bits.div_ceil(53), special: false };
        let safety = if bits > Wide::<3>::BITS { 64.0 * SAFETY } else { SAFETY };
        for w in 0..words {
            let mut largest = 0f64;
            for (k, (master, g)) in guard[w].iter().enumerate() {
                let number = |group: usize, lane: usize| v[group][w][k].1.lane(lane);
                let all: Vec<Float> = (0..groups.len()).flat_map(|i| (0..groups[i].len()).map(move |l| (i, l))).map(|(i, l)| number(i, l)).collect();
                let size = all.iter().fold(0f64, |m, x| m.max(x.to_f64().abs()));
                if *master == masters {
                    let size = if size.is_finite() { size } else { f64::INFINITY };
                    out.open[w] = out.open[w].max(size);
                    continue;
                }
                let mut lost = 0f64;
                for lane in 0..groups[0].len() {
                    let d = (g.lane(lane) - &all[lane]).to_f64().abs();
                    lost = if d.is_finite() && size.is_finite() { lost.max(d) } else { f64::INFINITY };
                }
                largest = largest.max(lost);
                let error = (lost + size * 2f64.powi(-(less as i32))) * 2f64.powi(less as i32 - bits as i32) * safety;
                out.sizes[w] = out.sizes[w].max(size);
                out.errors[w][*master] = error;
                if size > 0.0 || !error.is_finite() {
                    out.values[w][*master] = Some(all);
                }
            }
            // The guard has lost nearly everything: then its difference does not tell how
            // much the longer numbers have lost.
            if largest > out.sizes[w] * GUARD_LOSS {
                out.errors[w].fill(f64::INFINITY);
            }
        }
        out
    }
}

/// The estimated errors are larger than the differences they are made of by this factor; with
/// four doubles by 64 times more. Measured over all charts at two events.
const SAFETY: f64 = 256.0;
/// The bits after five doubles, doubled until they are enough.
const FIRST_BITS: u32 = 512;
/// More would take hours: a loss of thousands of digits is a damaged record.
const MOST_BITS: u32 = 1 << 14;
/// So many times the usual products may a record for one event have. Five neighbours cost five times as much as a chart.
const LONG: u64 = 3;
/// The shorter numbers must be this good, relative to the largest coefficient.
const GUARD_LOSS: f64 = 1e-3;

/// Coefficients at an event.
pub struct Coefficients {
    /// `values[word][master][eps]`; `None` is zero. Another coefficient that is zero stands
    /// here as a rounding error, smaller than its estimated error.
    pub values: Vec<Vec<Option<Vec<Float>>>>,
    /// Estimated error of every coefficient.
    pub errors: Vec<Vec<f64>>,
    /// The largest coefficient of every word.
    pub sizes: Vec<f64>,
    /// What is left of every word in front of other integrals than the basis. Zero once exact
    /// numbers have shown that it cancels.
    open: Vec<f64>,
    pub doubles: u32,
    /// A pivot of the record vanishes at this event; another one was made for it.
    pub special: bool,
}

impl Coefficients {
    /// Takes out what is known to be exactly zero: only rounding errors stand there.
    fn without(&mut self, zero: &[Vec<bool>]) {
        for (w, zero) in zero.iter().enumerate() {
            for (master, _) in zero.iter().enumerate().filter(|z| *z.1) {
                self.values[w][master] = None;
                self.errors[w][master] = 0.0;
            }
            self.open[w] = 0.0;
            let all = self.values[w].iter().flatten().flatten();
            self.sizes[w] = all.fold(0f64, |m, x| m.max(x.to_f64().abs()));
        }
    }

    /// Largest error relative to the largest coefficient of the same word. Integrals outside the
    /// basis that do not cancel count as errors.
    pub fn worst(&self) -> f64 {
        let relative = |((errors, size), open): ((&Vec<f64>, &f64), &f64)| {
            let error = errors.iter().fold(*open, |m, e| if e.is_nan() { f64::INFINITY } else { m.max(*e) });
            if error == 0.0 { 0.0 } else { error / size }
        };
        self.errors.iter().zip(&self.sizes).zip(&self.open).map(relative).fold(0.0, f64::max)
    }
}

// The file of a record: packed numbers, seven bits a byte, smallest first.
fn put(out: &mut Vec<u8>, mut x: u64) {
    while x > 127 {
        out.push(x as u8 | 128);
        x >>= 7;
    }
    out.push(x as u8);
}
struct Reader<'a>(&'a [u8]);
impl Reader<'_> {
    fn byte(&mut self) -> Res<u8> {
        let (x, rest) = self.0.split_first().ok_or("a record is cut short")?;
        self.0 = rest;
        Ok(*x)
    }
    fn get(&mut self) -> Res<u64> {
        let mut x = 0;
        for shift in (0..64).step_by(7) {
            let b = self.byte()?;
            x |= ((b & 127) as u64) << shift;
            if b < 128 {
                return Ok(x);
            }
        }
        Err("a damaged record".into())
    }
    fn count(&mut self) -> Res<usize> {
        let n = self.get()? as usize;
        if n > 1 << 28 { Err("a damaged record".into()) } else { Ok(n) }
    }
    fn index(&mut self) -> Res<Index> {
        let mut n = [0; LINES];
        for x in &mut n {
            *x = self.byte()? as i8 - 8;
            if !(-7..8).contains(x) {
                return Err("a damaged record".into());
            }
        }
        Ok(n)
    }
}
const MAGIC: &[u8; 8] = b"ttHred05";
/// The first form, without the order of the integrals: see [`Record::renewed`].
const MAGIC_OLD: &[u8; 8] = b"ttHred03";

impl Record {
    pub fn to_bytes(&self) -> Vec<u8> {
        let e = &self.equations;
        let mut out = MAGIC.to_vec();
        out.extend([self.doubles, self.bits]);
        for (massive, c) in &e.lines {
            out.push(*massive as u8);
            out.extend(c.iter().map(|x| (x + 8) as u8));
        }
        out.extend(e.sectors.iter().map(|x| *x as u8));
        put(&mut out, e.masters.len() as u64);
        e.masters.iter().for_each(|m| out.extend(m.iter().map(|x| (x + 8) as u8)));
        put(&mut out, e.rows.len() as u64);
        put(&mut out, self.live as u64);
        // Line by line, which packs better.
        for i in 0..LINES {
            out.extend(e.rows.iter().map(|r| (r.0[i] + 8) as u8));
        }
        out.extend(e.rows.iter().map(|r| r.1));
        let mut zeros = self.zeros.iter().peekable();
        let (mut counts, mut gaps) = (vec![], vec![]);
        for r in 0..e.rows.len() as u32 {
            let (mut n, mut before) = (0, 0);
            while let Some(z) = zeros.next_if(|z| z.0 == r) {
                put(&mut gaps, (z.1 - before) as u64);
                before = z.1;
                n += 1;
            }
            put(&mut counts, n);
        }
        out.extend(counts);
        out.extend(gaps);
        put(&mut out, self.spare.len() as u64);
        for (n, o) in &self.spare {
            out.extend(n.iter().map(|x| (x + 8) as u8));
            out.push(*o);
        }
        (0..LINES).for_each(|i| out.extend(e.pivots.iter().map(|n| (n[i] + 8) as u8)));
        self.last.iter().enumerate().for_each(|(r, last)| put(&mut out, *last as u64 - r as u64));
        out
    }

    pub fn from_bytes(bytes: &[u8]) -> Res<Self> {
        let old = bytes.starts_with(MAGIC_OLD);
        let start = if old { MAGIC_OLD } else { MAGIC };
        let mut r = Reader(bytes.strip_prefix(start).ok_or("no record of a reduction")?);
        let (doubles, bits) = (r.byte()?, r.byte()?);
        if !(3..=5).contains(&doubles) || bits > 200 {
            return Err("a damaged record".into());
        }
        let mut lines = vec![];
        for _ in 0..LINES {
            let massive = r.byte()? != 0;
            let mut c = [0; 6];
            for x in &mut c {
                *x = r.byte()? as i64 - 8;
            }
            lines.push((massive, c));
        }
        let sectors = (0..1 << PROPAGATORS).map(|_| Ok(r.byte()? != 0)).collect::<Res<Vec<_>>>()?;
        let masters = (0..r.count()?).map(|_| r.index()).collect::<Res<Vec<_>>>()?;
        let n = r.count()?;
        let live = r.count()?;
        let mut rows = vec![([0i8; LINES], 0u8); n];
        for i in 0..LINES {
            for row in &mut rows {
                row.0[i] = r.byte()? as i8 - 8;
                if !(-7..7).contains(&row.0[i]) {
                    return Err("a damaged record".into());
                }
            }
        }
        for row in &mut rows {
            row.1 = r.byte()?;
            if row.1 as usize >= OPERATORS {
                return Err("a damaged record".into());
            }
        }
        let counts = (0..n).map(|_| r.count()).collect::<Res<Vec<_>>>()?;
        let mut zeros = vec![];
        for (row, count) in counts.into_iter().enumerate() {
            let mut place = 0;
            for _ in 0..count {
                place += r.count()? as u32;
                zeros.push((row as u32, place));
            }
        }
        let mut spare = vec![];
        for _ in 0..r.count()? {
            if old {
                r.count()?; // the place where it once stood
            }
            let (n, o) = (r.index()?, r.byte()?);
            if o as usize >= OPERATORS {
                return Err("a damaged record".into());
            }
            spare.push((n, o));
        }
        let mut pivots = vec![[0i8; LINES]; if old { 0 } else { n }];
        for i in 0..LINES {
            for n in &mut pivots {
                n[i] = r.byte()? as i8 - 8;
            }
        }
        let mut last = vec![];
        for row in 0..if old { 0 } else { n } {
            last.push((row + r.count()?) as u32);
        }
        if last.iter().any(|x| *x as usize >= n) {
            return Err("a damaged record".into());
        }
        if !r.0.is_empty() {
            return Err("a record is too long".into());
        }
        Ok(Self { equations: Equations { lines, sectors, masters, rows, pivots }, zeros, last, live, spare, doubles, bits })
    }
}

impl<S: Sheet + ?Sized> Sheet for &mut S {
    fn begin(&mut self) {
        (**self).begin()
    }
    fn terms(&mut self, slots: &[u32], terms: &[(u32, u16)], locals: usize) {
        (**self).terms(slots, terms, locals)
    }
    fn subtract(&mut self, slot: u32, row: usize, slots: &[u32], locals: usize) {
        (**self).subtract(slot, row, slots, locals)
    }
    fn is_zero(&self, slot: u32) -> bool {
        (**self).is_zero(slot)
    }
    fn may_be_zero(&self, slot: u32) -> bool {
        (**self).may_be_zero(slot)
    }
    fn may_be_pivot(&self, slot: u32) -> bool {
        (**self).may_be_pivot(slot)
    }
    fn finish(&mut self, pivot: u32, slots: &[u32]) {
        (**self).finish(pivot, slots)
    }
    fn finish_nothing(&mut self) {
        (**self).finish_nothing()
    }
    fn release(&mut self, row: usize) {
        (**self).release(row)
    }
    fn word(&mut self, word: usize, slots: &[u32], locals: usize) {
        (**self).word(word, slots, locals)
    }
    fn empty(&mut self, word: usize, slot: u32) {
        (**self).empty(word, slot)
    }
    fn subtract_from_word(&mut self, word: usize, slot: u32, row: usize, slots: &[u32], locals: usize) {
        (**self).subtract_from_word(word, slot, row, slots, locals)
    }
    fn results(&mut self, word: usize, columns: &[u32], slots: &[u32]) {
        (**self).results(word, columns, slots)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ROWS: usize = 6;
    const COLUMNS: usize = 10;

    /// Full rows; the second pivot is `small` once the first column is out.
    fn rows(small: &Rational) -> Vec<Vec<Rational>> {
        let mut seed = 7u64;
        let mut next = || {
            seed = seed.wrapping_mul(0x5851_f42d_4c95_7f2d).wrapping_add(1);
            Rational::from(((seed >> 40) as i64 - (1 << 23), 1_299_709))
        };
        let mut a: Vec<Vec<Rational>> = (0..=ROWS).map(|_| (0..COLUMNS).map(|_| next()).collect()).collect();
        let (first, second) = (COLUMNS - 1, COLUMNS - 2);
        a[1][second] = Rational::from(&a[1][first] * &a[0][second]) / &a[0][first] + small;
        a
    }
    /// The last row without the columns of the others, the highest first.
    fn exact(mut a: Vec<Vec<Rational>>) -> Vec<Rational> {
        for r in 0..ROWS {
            let (done, rest) = a.split_at_mut(r + 1);
            let pivot = COLUMNS - 1 - r;
            for row in rest {
                let c = Rational::from(&row[pivot] / &done[r][pivot]);
                row.iter_mut().zip(&done[r]).for_each(|(x, y)| *x -= Rational::from(&c * y));
            }
        }
        a.pop().expect("the word")[..COLUMNS - ROWS].to_vec()
    }
    fn eliminate(a: &[Vec<Rational>], last: &[u32], sheet: &mut dyn Sheet) -> Result<(), Fault> {
        let layout = Layout {
            keys: vec![0; COLUMNS],
            columns: Default::default(),
            terms: (0..ROWS * COLUMNS).map(|k| ((k % COLUMNS) as u32, k as u16)).collect(),
            start: (0..=ROWS).map(|r| (r * COLUMNS) as u32).collect(),
            places: vec![],
        };
        assert_eq!(a.len(), ROWS + 1);
        let words = [(0..COLUMNS as u32).collect()];
        let sweep = Sweep { layout: &layout, zeros: &[], last, words: &words, record: false, most: u64::MAX };
        sweep.run(&mut [Box::new(sheet)], &|| false).map(|_| ())
    }
    /// Largest error relative to the largest number.
    fn worst(exact: &[Rational], found: impl Fn(usize) -> Float) -> f64 {
        let size = exact.iter().map(|x| x.to_f64().abs()).fold(0.0, f64::max);
        let error = |(k, x): (usize, &Rational)| (found(k) - x).to_f64().abs() / size;
        exact.iter().enumerate().map(error).fold(0.0, f64::max)
    }
    fn long(a: &[Vec<Rational>], bits: u32) -> f64 {
        // The second lane has the same equations times three.
        let two = |x: &Rational, f: i32| [Float::with_val(bits, x), Float::with_val(bits, Rational::from(x * f))];
        let table = a[..ROWS].iter().flatten().flat_map(|x| two(x, 3)).collect();
        let mut sheet = Long::of(bits, 2, table, vec![a[ROWS].iter().flat_map(|x| two(x, 1)).collect()]);
        eliminate(a, &[], &mut sheet).expect("no pivot vanishes");
        let exact = exact(a.to_vec());
        let out = &sheet.out[0];
        assert!(out.iter().enumerate().all(|(k, x)| x.0 == k as u32) && out.len() == exact.len());
        (0..2).map(|lane| worst(&exact, |k| out[k].1[lane].clone())).fold(0.0, f64::max)
    }
    fn five(a: &[Vec<Rational>]) -> f64 {
        let number = |x: &Rational| Wide::<5>::from_rationals(std::slice::from_ref(x));
        let mut sheet = Numbers {
            table: a[..ROWS].iter().flatten().map(number).collect(),
            words: vec![a[ROWS].iter().map(number).collect()],
            done: vec![],
            row: vec![],
            out: vec![],
            wide: vectors(),
        };
        eliminate(a, &[], &mut sheet).expect("no pivot vanishes");
        worst(&exact(a.to_vec()), |k| sheet.out[0][k].1.float(0))
    }

    #[test]
    fn a_row_needed_after_its_last_use_is_an_error() {
        let a = rows(&Rational::from((3, 7)));
        let sheet = || {
            let table = a[..ROWS].iter().flatten().map(|x| Float::with_val(512, x)).collect();
            Long::of(512, 1, table, vec![a[ROWS].iter().map(|x| Float::with_val(512, x)).collect()])
        };
        // Every row needs all rows before it.
        let mut last = [ROWS as u32 - 1; ROWS];
        assert!(eliminate(&a, &last, &mut sheet()).is_ok());
        last[1] = 2;
        let fault = eliminate(&a, &last, &mut sheet()).expect_err("row 3 needs row 1");
        assert!(matches!(fault, Fault::Data(t) if t.contains("row 3 needs row 1")));
    }
    #[test]
    fn long_numbers_reach_what_five_doubles_do_not() {
        let easy = rows(&Rational::from((3, 7)));
        assert!(five(&easy) < 1e-70);
        assert!(long(&easy, 512) < 1e-140);
        // A pivot close to zero costs its size, more than once.
        let small = Rational::from((1, rug::Integer::from(rug::Integer::u_pow_u(10, 60))));
        let close = rows(&small);
        assert!(five(&close) > 1e-30);
        assert!(long(&close, 512) < 1e-80);
        assert!(long(&close, 1024) < 1e-230);
    }
}
