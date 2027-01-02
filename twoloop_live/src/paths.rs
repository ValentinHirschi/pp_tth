//! What is known of the ways on which the integrals of an answer came to its event, for people.
//!
//! A way that crosses a singular surface of its equations can end on other values. An answer over
//! ways that nobody has tested is given, and says so; see `ways.json` in `twoloop_data/FORMAT.md`.
use crate::chart::Evaluation;
use crate::integrals::{TransportReport, TwoStarts};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use twoloop_data::verdicts::{Link, Word};

/// The ways of an answer, back to points where the integrals were not carried. A system counts
/// with its worst word.
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
pub struct Paths {
    pub systems: usize,
    /// Nothing was carried, or no singular surface is crossed.
    pub clear: usize,
    pub regular_by_second_way: usize,
    /// A singular surface is crossed, or nobody looked for one, and the way converged: strong evidence
    /// and no proof, so not good.
    pub converged: usize,
    /// Of these, systems for which two start events gave the same values; their origin is the same or not
    /// known, so this is no proof either.
    pub two_starts_agree: usize,
    /// A second start was asked for, and some transport of these systems has no second way that tests it,
    /// see [`TwoStarts::NotApart`]. They keep the word that they have with one start.
    pub no_second_way: usize,
    /// Largest relative difference of an integral between two starts that was above three times its
    /// errors; it was small enough and is part of the stated errors.
    pub largest_difference: Option<f64>,
    pub not_tested: usize,
    /// A singular surface is crossed, and the convergence is not known or says nothing.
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
    if report.two_starts == Some(TwoStarts::AgreeFromTwoOrigins) { return Word::Regular }
    if report.start_ways.is_empty() { return Word::NotTested.max(report.way) }
    links(report).map(|l| l.2).max().unwrap_or_default()
}

impl Paths {
    pub fn of<'a>(evaluations: impl IntoIterator<Item = &'a Evaluation>) -> Self {
        Self::of_reports(evaluations.into_iter().flat_map(|e| &e.transports))
    }

    pub(crate) fn of_reports<'a>(reports: impl IntoIterator<Item = &'a TransportReport>) -> Self {
        let mut words: BTreeMap<&str, Word> = BTreeMap::new();
        let mut pieces: BTreeMap<_, BTreeSet<&str>> = BTreeMap::new();
        let mut alone: BTreeSet<&str> = BTreeSet::new();
        let mut not_apart: BTreeSet<&str> = BTreeSet::new();
        let mut largest_difference: Option<f64> = None;
        for report in reports {
            let system = system(report);
            largest_difference = report.difference.map(|x| x.max(largest_difference.unwrap_or(0.0))).or(largest_difference);
            let worst = words.entry(system).or_insert(Word::OwnFlow);
            *worst = word(report).max(*worst);
            if matches!(report.two_starts, None | Some(TwoStarts::NotApart)) {
                alone.insert(system);
            }
            if report.two_starts == Some(TwoStarts::NotApart) {
                not_apart.insert(system);
            }
            for (from, to, word) in links(report).filter(|l| !l.2.is_good() && !self::word(report).is_good()) {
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
            clear: count(Word::OwnFlow) + count(Word::Clear),
            regular_by_second_way: count(Word::Regular),
            converged: count(Word::Converged),
            two_starts_agree: words.iter().filter(|(system, word)| **word == Word::Converged && !alone.contains(*system)).count(),
            no_second_way: not_apart.len(),
            largest_difference,
            not_tested: count(Word::NotTested),
            crossed: count(Word::Crossed),
            stopped: count(Word::Stopped),
            pieces: pieces.into_iter().map(piece).collect(),
        }
    }

    /// Why a request that wants only good ways is refused, and what would help.
    pub(crate) fn refusal(&self) -> String {
        let all = self.systems;
        let parts = [
            (self.converged, "only converged, which is strong evidence and no proof"),
            (self.not_tested, "were not tested"),
            (self.crossed, "cross a singular surface and nothing says that they converged"),
            (self.stopped, "cross a threshold or have another way with other values"),
        ];
        let parts = parts.iter().filter(|p| p.0 > 0).map(|(n, text)| format!("{n} of {all} systems {text}"));
        let parts = parts.collect::<Vec<_>>().join(", ");
        let mut agree = if self.two_starts_agree > 0 { format!(" (for {} of them two starts of one origin agree)", self.two_starts_agree) } else { String::new() };
        if self.no_second_way > 0 {
            agree += &format!(" ({})", self.no_second());
        }
        format!(
            "the request wants only ways that are known to be regular (`require_guarded`), and {parts}{agree}; what would confirm them is \
             `second_start`: a second stored point whose values rest on another own flow than those of the first, at the price of the transports once more"
        )
    }

    fn no_second(&self) -> String {
        format!(
            "for {} of {} systems the second start gave no second way that tests the first: no other stored point can serve, or both ways end with the same \
             piece close to the event; they count as with one start",
            self.no_second_way, self.systems
        )
    }

    /// A plain line for an answer over ways that converged and are not proven, or for which a second
    /// start was asked and not found; `None` without such ways.
    pub fn check(&self) -> Option<String> {
        if self.converged == 0 {
            return (self.no_second_way > 0).then(|| format!("path check: {}", self.no_second()));
        }
        let mut text = format!(
            "path check: {} of {} systems clear or confirmed, {} crossed a singular surface of the equations, or were not searched for one, and converged, \
             which is strong evidence and no proof",
            self.clear + self.regular_by_second_way, self.systems, self.converged
        );
        if self.two_starts_agree > 0 {
            text += &format!("; for {} of them two start events gave the same values", self.two_starts_agree);
        }
        if let Some(x) = self.largest_difference {
            text += &format!("; integrals from two start events differed by up to {x:.1e} of their size, which is part of the errors");
        }
        if self.no_second_way > 0 {
            text += &format!("; {}", self.no_second());
        }
        Some(text)
    }

    /// One line for the top of an answer over ways that are worse than `converged`, or of which nothing
    /// is known; `None` without such ways.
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
            guarded: way.is_good() && start_guarded, saved: false, convergence: None, outside: false, two_starts: None, difference: None,
        }
    }

    #[test]
    fn every_system_counts_once_with_its_worst_word() {
        use Word::*;
        let own = (None, "T2", OwnFlow);
        let good = report("T2 M1 Identity a", 1, Clear, &[own]);
        let chart = |transports: Vec<TransportReport>| Evaluation {
            chart: String::new(), channel: Channel::Quarks, lines: vec![], guarded: transports.iter().all(|t| t.guarded), transports,
            seconds_numerators: 0.0, seconds_coefficients: 0.0, doubles: 0, seconds_total: 0.0, cpu_seconds: 0.0, around: None,
        };
        assert_eq!(Paths::of(&[chart(vec![good.clone()])]).warning(), None);
        assert_eq!(Paths::of(&[chart(vec![good.clone()])]).check(), None);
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
        assert_eq!((found.clear, found.regular_by_second_way, found.converged), (1, 0, 0));
        // Not good, and counted apart from everything else.
        let all = [chart(vec![report("T2 M1 Identity a", 1, Converged, &[own]), report("T2 M2 Identity a", 1, Regular, &[own])])];
        let found = Paths::of(&all);
        assert_eq!((found.clear, found.regular_by_second_way, found.converged, found.not_tested), (0, 1, 1, 0));
        assert!(!all[0].guarded && found.pieces.len() == 1 && found.pieces[0].word == "converged" && found.warning().is_none());
        assert!(found.check().unwrap().starts_with("path check: 1 of 2 systems clear or confirmed, 1 crossed"));
        let text = found.refusal();
        assert!(text.contains("1 of 2 systems only converged") && text.contains("second_start") && !text.contains("agree"), "{text}");
        // Two starts that agree, of one origin and of two.
        let pair = |first: &[(Option<&str>, &str, Word)]| {
            let (mut a, mut b) = (report("N600 M1 Identity a", 1, Converged, first), report("T2 M1 Identity a", 1, Converged, &[(Some("P500"), "T2", Converged), (None, "P500", OwnFlow)]));
            TransportReport::agree(&mut a, &mut b);
            Paths::of_reports(&[a, b])
        };
        let one = pair(&[(Some("T2"), "N600", Converged), (Some("P500"), "T2", Converged), (None, "P500", OwnFlow)]);
        assert_eq!((one.systems, one.converged, one.two_starts_agree), (1, 1, 1));
        assert!(one.refusal().contains("for 1 of them two starts of one origin agree"), "{}", one.refusal());
        let two = pair(&[(None, "N600", Regular)]);
        assert!((two.regular_by_second_way, two.converged) == (1, 0) && two.pieces.is_empty());
        assert_eq!((one.no_second_way, two.no_second_way), (0, 0));
    }

    /// A named start that is also the nearest one was once taken for a second way that agrees.
    #[test]
    fn a_second_name_for_the_same_start_does_not_test_the_way() {
        for origin in [Word::OwnFlow, Word::Regular] {
            for way in [Word::Converged, Word::Crossed, Word::NotTested] {
                let mut first = report("N600 M1 Identity a", 1, way, &[(None, "N600", origin)]);
                // The exchange of momenta does not make it another event.
                let mut other = TransportReport { saved: true, start: "N600 M1 Tops a".into(), ..first.clone() };
                TransportReport::agree(&mut first, &mut other);
                assert!([&first, &other].iter().all(|r| !r.guarded && word(r) == way));
                let paths = Paths::of_reports(&[first, other]);
                assert_eq!((paths.regular_by_second_way, paths.two_starts_agree, paths.no_second_way), (0, 0, 1));
                assert_eq!(paths.warning().is_some(), way != Word::Converged);
                assert!(paths.check().unwrap().contains("no second way") && paths.refusal().contains("no second way"));
            }
        }
    }
}
