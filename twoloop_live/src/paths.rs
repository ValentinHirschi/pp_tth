//! What is known of the ways on which the integrals of an answer came to its event, for people.
//!
//! A way that crosses a singular surface of its equations can end on other values. An answer over
//! ways that nobody has tested is given, and says so; see `ways.json` in `twoloop_data/FORMAT.md`.
use crate::chart::Evaluation;
use crate::integrals::TransportReport;
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use twoloop_data::verdicts::{Link, Word};

/// The ways of an answer, back to points where the integrals were not carried. A system counts
/// with its worst word.
#[derive(Debug, Clone, PartialEq, Eq, Default, Serialize)]
pub struct Paths {
    pub systems: usize,
    pub not_tested: usize,
    /// A singular surface is crossed, the way converged, and nobody has shown that the values are
    /// regular there.
    pub crossed: usize,
    /// Only with [`Options::unguarded`](crate::chart::Options::unguarded).
    pub stopped: usize,
    /// The pieces of the ways that are not good, each with the number of its systems.
    pub pieces: Vec<Piece>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct Piece {
    /// `None`: the start is not known.
    pub from: Option<String>,
    /// A stored point, or `None` for the event.
    pub to: Option<String>,
    pub word: String,
    pub systems: usize,
}

/// The name of the system in a report; a chart folder has one system without a name there.
pub(crate) fn system(report: &TransportReport) -> &str {
    report.start.split_whitespace().nth(1).unwrap_or(&report.start)
}

/// The own way of a report, if it carried anything, and all before it.
fn links(report: &TransportReport) -> impl Iterator<Item = (Option<&str>, Option<&str>, Word)> {
    let node = report.start.split_whitespace().next();
    let own = (report.steps > 0).then_some((node, None, report.way));
    own.into_iter().chain(report.start_ways.iter().map(|Link { from, to, word }| (from.as_deref(), Some(to.as_str()), *word)))
}

/// The worst word of a report; nothing known is not tested.
pub(crate) fn word(report: &TransportReport) -> Word {
    if report.start_ways.is_empty() { return Word::NotTested.max(report.way) }
    links(report).map(|l| l.2).max().unwrap_or_default()
}

impl Paths {
    pub fn of<'a>(evaluations: impl IntoIterator<Item = &'a Evaluation>) -> Self {
        let mut words: BTreeMap<&str, Word> = BTreeMap::new();
        let mut pieces: BTreeMap<_, BTreeSet<&str>> = BTreeMap::new();
        for report in evaluations.into_iter().flat_map(|e| &e.transports) {
            let system = system(report);
            let worst = words.entry(system).or_insert(Word::OwnFlow);
            *worst = word(report).max(*worst);
            for (from, to, word) in links(report).filter(|l| !l.2.is_good()) {
                pieces.entry((from, to, word)).or_default().insert(system);
            }
        }
        let count = |word| words.values().filter(|w| **w == word).count();
        let piece = |((from, to, word), systems): ((Option<&str>, Option<&str>, Word), BTreeSet<&str>)| Piece {
            from: from.map(Into::into),
            to: to.map(Into::into),
            word: word.to_string(),
            systems: systems.len(),
        };
        Self {
            systems: words.len(),
            not_tested: count(Word::NotTested),
            crossed: count(Word::Crossed),
            stopped: count(Word::Stopped),
            pieces: pieces.into_iter().map(piece).collect(),
        }
    }

    /// One line for the top of an answer; `None` if every way is good.
    pub fn warning(&self) -> Option<String> {
        let all = self.systems;
        let parts = [
            (self.stopped, "STOPPED: a threshold is crossed, or two ways gave different values"),
            (self.crossed, "the path to this point crosses a surface where the values have not been shown to be regular"),
            (self.not_tested, "the path to this point has not been checked for singular points"),
        ];
        let parts = parts.iter().filter(|p| p.0 > 0).map(|(n, text)| format!("{text}: {n} of {all} systems"));
        let text = parts.collect::<Vec<_>>().join("; ");
        (!text.is_empty()).then_some(text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chart::Channel;

    fn report(start: &str, steps: u32, way: Word, before: &[(Option<&str>, &str, Word)]) -> TransportReport {
        let start_ways = before.iter().map(|(f, t, w)| Link { from: f.map(Into::into), to: (*t).into(), word: *w }).collect::<Vec<_>>();
        let start_guarded = !before.is_empty() && before.iter().all(|b| b.2.is_good());
        TransportReport {
            start: start.into(), seconds: 0.0, cpu_seconds: 0.0, samples: 0, cells: 0, steps, own_error: 0.0, inherited_error: 0.0,
            close_poles: String::new(), error_growth: String::new(), way, start_ways, start_guarded,
            guarded: way.is_good() && start_guarded, saved: false,
        }
    }

    #[test]
    fn every_system_counts_once_with_its_worst_word() {
        use Word::*;
        let own = (None, "T2", OwnFlow);
        let good = report("T2 M1 Identity a", 1, Clear, &[own]);
        let chart = |transports: Vec<TransportReport>| Evaluation {
            chart: String::new(), channel: Channel::Quarks, lines: vec![], guarded: transports.iter().all(|t| t.guarded), transports,
            seconds_numerators: 0.0, seconds_coefficients: 0.0, seconds_total: 0.0, cpu_seconds: 0.0, around: None,
        };
        assert_eq!(Paths::of(&[chart(vec![good.clone()])]).warning(), None);
        let all = [
            chart(vec![good.clone(), report("N600 M1 Beams a", 1, NotTested, &[(Some("T2"), "N600", Clear), own])]),
            chart(vec![report("N600 M2 Identity a", 0, OwnFlow, &[(Some("T2"), "N600", Crossed), own])]),
            chart(vec![report("N600 M3 Identity a", 0, OwnFlow, &[]), report("T2 M4 Identity a", 1, Clear, &[own])]),
        ];
        let found = Paths::of(&all);
        assert_eq!((found.systems, found.not_tested, found.crossed, found.stopped), (4, 2, 1, 0));
        let text = found.warning().unwrap();
        assert!(text.contains("regular: 1 of 4 systems") && text.contains("singular points: 2 of 4 systems"), "{text}");
        let crossed = Piece { from: Some("T2".into()), to: Some("N600".into()), word: "crossed".into(), systems: 1 };
        assert!(found.pieces.contains(&crossed), "{:?}", found.pieces);
    }
}
