//! Thresholds of a system, and how many samples a straight way between two points needs.
use twoloop_data::charts::Placement;
use twoloop_data::system::System;
use crate::error::{Error, Result};
use crate::node::fraction;
use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

/// `s12, t13, t14, t23, t24` of an event as a system sees them that is used at `placement`.
pub fn placed(x: &[f64; 5], placement: Placement) -> [f64; 5] {
    placement.order().map(|i| x[i])
}

/// A propagator: whether it has the top mass, and its momentum in `k1, k2, p1, p2, p3, p4`.
pub type Line = (bool, [i64; 6]);

/// The thresholds of one system: `form[0] + sum form[i] x[i-1] = 0` in units of `m_t^2`.
#[derive(Debug, Clone, PartialEq)]
pub struct Walls {
    pub forms: Vec<[f64; 6]>,
}

impl Walls {
    /// The thresholds of a system of the data folder.
    pub fn of(system: &System) -> Result<Self> {
        let lines: Vec<Line> = system.lines.iter().map(|(top, k)| (*top, k.map(i64::from))).collect();
        let sectors: Vec<usize> = system.sectors.iter().map(|s| usize::from(*s)).collect();
        let bad = || Error::Data(format!("system {}: the mass {:?} is no fraction", system.name, system.mh2_over_mt2));
        Ok(Self::new(&lines, &sectors, fraction(&system.mh2_over_mt2).ok_or_else(bad)?))
    }

    /// All cuts through two and three of the first eight lines that lie in a sector that does not
    /// vanish: the same list as the transport itself uses.
    pub fn new(lines: &[Line], sectors: &[usize], higgs_mass_squared: f64) -> Self {
        let gram = gram(higgs_mass_squared);
        let mut forms: BTreeMap<([i64; 4], i64), [f64; 6]> = BTreeMap::new();
        let mut cut = |members: &[(usize, i64)]| {
            let mask = members.iter().fold(0, |m, (i, _)| m | 1 << i);
            let momentum: [i64; 6] = std::array::from_fn(|k| members.iter().map(|(i, s)| s * lines[*i].1[k]).sum());
            let masses: i64 = members.iter().map(|(i, _)| i64::from(lines[*i].0)).sum();
            if momentum[0] != 0 || momentum[1] != 0 || !sectors.iter().any(|s| s & mask == mask) {
                return;
            }
            let mut p = [momentum[2], momentum[3], momentum[4], momentum[5]];
            match p.iter().find(|x| **x != 0) {
                None => return,
                Some(first) if *first < 0 => p = p.map(|x| -x),
                _ => {}
            }
            let mut form = [0.0; 6];
            form[0] = -(masses * masses) as f64;
            for a in 0..4 {
                for b in 0..4 {
                    for (f, g) in form.iter_mut().zip(&gram[a][b]) {
                        *f += (p[a] * p[b]) as f64 * g;
                    }
                }
            }
            if form[1..].iter().any(|x| *x != 0.0) {
                forms.insert((p, masses * masses), form);
            }
        };
        for i in 0..8 {
            for j in 0..i {
                for s in [1, -1] {
                    cut(&[(i, 1), (j, s)]);
                }
                for h in 0..j {
                    for (s, t) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
                        cut(&[(i, 1), (j, s), (h, t)]);
                    }
                }
            }
        }
        Self { forms: forms.into_values().collect() }
    }

    fn value(form: &[f64; 6], x: &[f64; 5]) -> f64 {
        form[0] + form[1..].iter().zip(x).map(|(f, x)| f * x).sum::<f64>()
    }

    /// Zeros of the walls in the parameter of the way, 0 at `from` and 1 at `to`. `None` if a wall
    /// lies between the points or so close to one of them that doubles do not tell.
    fn zeros(&self, from: &[f64; 5], to: &[f64; 5]) -> Option<Vec<f64>> {
        let mut zeros = Vec::new();
        for form in &self.forms {
            let (a, b) = (Self::value(form, from), Self::value(form, to));
            if a.abs() < 1e-11 || b.abs() < 1e-11 || a * b < 0.0 || !(a * b).is_finite() {
                return None;
            }
            if a != b {
                zeros.push(a / (a - b));
            }
        }
        Some(zeros)
    }

    /// Correct digits for each sample on the straight way, in the best of the variables that the
    /// transport tries: `log10` of the ellipse through the nearest threshold. `None`: no such way.
    /// Infinite if no threshold changes on the way.
    pub fn rate(&self, from: &[f64; 5], to: &[f64; 5]) -> Option<f64> {
        let zeros = self.zeros(from, to)?;
        let left = zeros.iter().copied().filter(|x| *x < 0.0).reduce(f64::max);
        let right = zeros.iter().copied().filter(|x| *x > 1.0).reduce(f64::min);
        let mut best = ellipse(&zeros, |x| (x, 0.0));
        if let Some(a) = left {
            best = best.max(ellipse(&zeros, |x| logarithm(x - a)));
        }
        if let Some(b) = right {
            best = best.max(ellipse(&zeros, |x| {
                let l = logarithm(b - x);
                (-l.0, -l.1)
            }));
        }
        if let (Some(a), Some(b)) = (left, right) {
            let map = |x: f64| {
                let (p, q) = (logarithm(x - a), logarithm(b - x));
                let angle = p.1 + q.1;
                (p.0 - q.0, angle - TAU * (angle / TAU).round())
            };
            // The last image is that of infinity.
            let length = map(1.0).0 - map(0.0).0;
            let infinity = opening((-2.0 * map(0.0).0 / length - 1.0, 2.0 * PI / length));
            best = best.max(ellipse(&zeros, map).min(infinity));
        }
        Some(best.log10())
    }

    /// Length of the way in the metric of the cell between the walls (Hilbert's metric): the
    /// logarithm of a ratio of distances to the walls in front and behind. Moderate lengths give
    /// `rate = log10(4 pi / length)` at least, if infinity and far walls are the limit.
    pub fn length(&self, from: &[f64; 5], to: &[f64; 5]) -> Option<f64> {
        let zeros = self.zeros(from, to)?;
        let left = zeros.iter().copied().filter(|x| *x < 0.0).reduce(f64::max);
        let right = zeros.iter().copied().filter(|x| *x > 1.0).reduce(f64::min);
        Some(left.map_or(0.0, |a| ((1.0 - a) / -a).ln()) + right.map_or(0.0, |b| (b / (b - 1.0)).ln()))
    }
}

fn logarithm(x: f64) -> (f64, f64) {
    (x.abs().ln(), if x < 0.0 { PI } else { 0.0 })
}

/// Sum of the semiaxes of the ellipse with foci -1 and 1 through a point.
fn opening((x, y): (f64, f64)) -> f64 {
    let s = 0.5 * ((x - 1.0).hypot(y) + (x + 1.0).hypot(y));
    s + (s * s - 1.0).max(0.0).sqrt()
}

/// Smallest ellipse through the images of the zeros, for the way between the images of 0 and 1.
fn ellipse(zeros: &[f64], map: impl Fn(f64) -> (f64, f64)) -> f64 {
    let start = map(0.0).0;
    let length = map(1.0).0 - start;
    zeros
        .iter()
        .map(|x| map(*x))
        .filter(|image| image.0.is_finite())
        .map(|image| opening((2.0 * (image.0 - start) / length - 1.0, 2.0 * image.1 / length)))
        .fold(f64::INFINITY, f64::min)
}

/// Scalar products of `p1, p2, p3, p4` as `[1, s12, t13, t14, t23, t24]`, in units of `m_t^2`.
fn gram(mh2: f64) -> [[[f64; 6]; 4]; 4] {
    let with = |c: f64, i: usize, x: f64| -> [f64; 6] {
        std::array::from_fn(|k| if k == 0 { c } else if k == i { x } else { 0.0 })
    };
    let (zero, one, s) = ([0.0; 6], with(1.0, 1, 0.0), with(0.0, 1, 0.5));
    let [a, b, c, d] = [2, 3, 4, 5].map(|i| with(0.5, i, -0.5));
    let first = with((mh2 - 2.0) / 2.0, 1, -0.5);
    let k = std::array::from_fn(|i| first[i] + a[i] + b[i] + c[i] + d[i]);
    [[zero, s, a, b], [s, zero, c, d], [a, c, one, k], [b, d, k, one]]
}
