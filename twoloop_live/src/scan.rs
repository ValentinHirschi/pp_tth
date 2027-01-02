//! Many events at once: those on a common straight line in the invariants share one transport.
//!
//! The differential equations are solved along a line, and the solution is known at every place
//! of it. Such lines are common in scans: if the top pair turns about the direction of the Higgs
//! while all energies and the angle of the Higgs to the beams stay, the invariants move along
//! `(0, 1, -1, -1, 1)`. An exchange of momenta maps lines to lines, so a line of events is a line
//! for every chart.
//!
//! 1. [`rotations`] makes such events, [`common_lines`] finds lines in any list.
//! 2. [`prepare`] carries the integrals of all charts along the lines of a list, where that is
//!    cheaper: from a stored event to one end of the line, then once across.
//! 3. [`Chart::evaluate_with`] then finds them in the cache.
use crate::calculator::TransportCache;
use crate::chart::{Chart, Options};
use crate::common::parallel;
use crate::error::{Error, Result};
use crate::grid::NEAREST;
use crate::integrals::Along;
use crate::kinematics::Event;
use rug::{Integer, Rational};
use rustflow::RunContext;
use std::collections::BTreeMap;

/// Events of a list on one straight line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chord {
    /// Number in the list and place, 0 at the first and 1 at the last; at least three.
    pub places: Vec<(usize, Rational)>,
}

fn difference(a: &[Rational; 5], b: &[Rational; 5]) -> [Rational; 5] {
    std::array::from_fn(|i| Rational::from(&a[i] - &b[i]))
}

/// Groups of at least `least` (three or more) events that lie **exactly** on a line, the largest
/// first, no event in two of them. Other events are in no group. Invariants that were rounded one
/// by one are on no common line: make the events of a scan with [`rotations`].
///
/// The work grows with the square of the number of events.
pub fn common_lines(events: &[Event], least: usize) -> Vec<Chord> {
    let least = least.max(3);
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (i, event) in events.iter().enumerate() {
        // Later events by their direction from this one.
        let mut directions: BTreeMap<[Rational; 5], Vec<usize>> = BTreeMap::new();
        for (j, other) in events.iter().enumerate().skip(i + 1) {
            let d = difference(&other.invariants, &event.invariants);
            let Some(unit) = d.iter().find(|x| **x != 0).cloned() else { continue };
            directions.entry(d.map(|x| x / &unit)).or_default().push(j);
        }
        groups.extend(directions.into_values().filter(|v| v.len() + 1 >= least).map(|v| [vec![i], v].concat()));
    }
    // A line with n events was found from all but its last events; the longest list is complete.
    groups.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.cmp(b)));
    let mut free = vec![true; events.len()];
    let mut chords = Vec::new();
    for group in groups {
        let group: Vec<usize> = group.into_iter().filter(|i| free[*i]).collect();
        if group.len() < least {
            continue;
        }
        for i in &group {
            free[*i] = false;
        }
        chords.push(chord(events, &group));
    }
    chords
}

/// The places of events that are known to lie on a line.
fn chord(events: &[Event], group: &[usize]) -> Chord {
    let origin = &events[group[0]].invariants;
    let moves = |i: usize| difference(&events[i].invariants, origin);
    let axis = (0..5).find(|k| moves(group[1])[*k] != 0).expect("different events");
    let mut along: Vec<(Rational, usize)> = group.iter().map(|i| (moves(*i)[axis].clone(), *i)).collect();
    along.sort();
    let first = along[0].0.clone();
    let length = Rational::from(&along[along.len() - 1].0 - &first);
    Chord { places: along.into_iter().map(|(x, i)| (i, (x - &first) / &length)).collect() }
}

/// The top pair turned about the direction of the Higgs: the events with the energies and the angle
/// of the Higgs of `event`, one for each of `cosines` between -1 and 1, the cosine of the angle
/// between the plane of the top pair and that of Higgs and beams. All lie exactly on one line.
///
/// -1 and 1 are refused: there all momenta lie in one plane.
pub fn rotations(event: &Event, cosines: &[f64]) -> Result<Vec<Event>> {
    let x = event.invariants.each_ref().map(Rational::to_f64);
    let higgs = crate::kinematics::higgs_mass_squared().to_f64();
    // The determinant of the transverse momenta is a parabola in the shift of t13.
    let determinant = |shift: f64| {
        let y = [x[0], x[1] + shift, x[2] - shift, x[3] - shift, x[4] + shift];
        let (a, b, c, d) = (1.0 - y[1], 1.0 - y[2], 1.0 - y[3], 1.0 - y[4]);
        let tops = higgs + 2.0 - y.iter().sum::<f64>();
        let mixed = (a * d + b * c) / (2.0 * y[0]) - tops / 2.0;
        (a * c / y[0] - 1.0) * (b * d / y[0] - 1.0) - mixed * mixed
    };
    let (low, zero, high) = (determinant(-1.0), determinant(0.0), determinant(1.0));
    let (second, first) = ((high + low) / 2.0 - zero, (high - low) / 2.0);
    let root = (first * first - 4.0 * second * zero).sqrt() / (2.0 * second.abs());
    let middle = -first / (2.0 * second);
    if !(second < 0.0 && root.is_finite() && root > 0.0) {
        return Err(Error::Kinematics("the event has no plane of the top pair to turn".into()));
    }
    let scale = Integer::from(1) << 56u32;
    let turned = cosines.iter().map(|cosine| {
        if !(cosine.abs() < 1.0) {
            return Err(Error::Kinematics(format!("{cosine} is no cosine between -1 and 1")));
        }
        let shift = Rational::from_f64(middle + cosine * root).expect("finite");
        let (shift, _) = (shift * &scale).round().into_numer_denom();
        let shift = Rational::from((shift, scale.clone()));
        let [s, a, b, c, d] = event.invariants.clone();
        Event::new([s, a + &shift, b - &shift, c - &shift, d + &shift], event.top_mass.clone())
    });
    turned.collect()
}

/// What [`prepare`] found and did.
#[derive(Debug, Clone)]
pub struct Prepared {
    pub chords: Vec<Chord>,
    /// Forecast of the samples that the transports across the lines save.
    pub saved_samples: usize,
}

/// Makes the transports that events on common lines can share and leaves them in `cache`. Then
/// call [`Chart::evaluate_with`] for every event with the same options and this cache: it finds
/// them there and carries the rest. One cache serves all events, lines or not.
///
/// With [`Options::second_start`] every event has a second way of its own that does not use the
/// line. Without it, `evaluate_with` needs [`Options::unguarded`], for RustFlow does not test the
/// growth of errors before the end of a way.
pub fn prepare(charts: &[Chart], events: &[Event], options: &Options, context: &RunContext, cache: &TransportCache) -> Result<Prepared> {
    let chords = common_lines(events, 3);
    let threads = options.threads.max(1);
    let jobs: Vec<(&Chord, &Chart)> = chords.iter().flat_map(|chord| charts.iter().map(move |chart| (chord, chart))).collect();
    let at_once = threads.min(jobs.len()).max(1);
    let saved = parallel(at_once, jobs.len(), |i| {
        context.cancellation.check()?;
        let (chord, chart) = jobs[i];
        let node = options.start.as_deref().unwrap_or(NEAREST);
        chart.along(&Along { events, chord, node, digits: options.integral_digits, check: options.check, threads: threads / at_once, context, cache })
    });
    let saved_samples = saved.into_iter().sum::<Result<usize>>()?;
    Ok(Prepared { chords, saved_samples })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn event() -> Event {
        Event::new(["12", "-147/50", "-19/5", "-399/100", "-73/25"].map(|x| x.parse().unwrap()), 1.into()).unwrap()
    }

    #[test]
    fn a_rotation_is_a_line_and_is_found_among_others() {
        let cosines: Vec<f64> = (0..8).map(|k| (std::f64::consts::PI * (2 * k + 1) as f64 / 16.0).cos()).collect();
        let mut events = rotations(&event(), &cosines).unwrap();
        let energies = |e: &Event| {
            let v = &e.invariants;
            [v[0].clone(), Rational::from(&v[1] + &v[3]), Rational::from(&v[2] + &v[4]), Rational::from(&v[1] + &v[2])]
        };
        assert!(events.iter().all(|e| energies(e) == energies(&event())), "energies and the angle of the Higgs stay");
        // Another line with five events, and single events between them.
        let other = Event::new(["12", "-3", "-7/2", "-4", "-3"].map(|x| x.parse().unwrap()), 1.into()).unwrap();
        events.extend(rotations(&other, &[-0.5, 0.0, 0.1, 0.5, 0.9]).unwrap());
        events.insert(3, event());
        events.push(Event::new(["13", "-3", "-7/2", "-4", "-3"].map(|x| x.parse().unwrap()), 1.into()).unwrap());
        let chords = common_lines(&events, 3);
        assert_eq!(chords.iter().map(|c| c.places.len()).collect::<Vec<_>>(), [9, 5], "the event itself is on its line");
        for c in &chords {
            let (a, b) = (&events[c.places[0].0].invariants, &events[c.places.last().unwrap().0].invariants);
            assert_eq!((c.places[0].1.clone(), c.places.last().unwrap().1.clone()), (0.into(), 1.into()));
            for (i, x) in &c.places {
                for k in 0..5 {
                    assert_eq!(events[*i].invariants[k], Rational::from(&b[k] - &a[k]) * x + &a[k]);
                }
            }
        }
        assert!(common_lines(&events, 10).is_empty());
    }

    #[test]
    fn equal_events_and_short_lists_make_no_line() {
        assert!(common_lines(&[event(), event(), event(), event()], 3).is_empty());
        assert!(common_lines(&[event()], 3).is_empty());
        assert!(common_lines(&[], 3).is_empty());
    }

    #[test]
    fn turning_further_than_possible_is_refused() {
        for bad in [1.0, -1.0, 1.5, f64::NAN] {
            assert!(rotations(&event(), &[bad]).is_err());
        }
    }
}
