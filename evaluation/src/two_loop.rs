//! The complete two-loop part: what it is asked, and what it says beside its numbers.
//!
//! The work is done by `twoloop_live`, connected in `trunk.rs`. The feature `two-loop` builds it in (default); without it the
//! program is built in a quarter of the time and says for these terms that they are not in this build.
use super::error::Result;
use super::monitor::Monitor;
use super::parameters::Parameters;
use super::terms::{Channel, Scheme, Term};
use oneloop_live::num::Wide;
use rug::Rational;
use std::path::PathBuf;

/// Whether a term can be calculated.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum State {
    There,
    /// With the reason, for the message of `UnsupportedError`.
    NotThere(String),
}

/// How the calculation runs; nothing here changes a number beyond its error.
#[derive(Clone, Debug)]
pub struct Settings {
    /// Folder of the data; none: `$PP_TTH_DATA_DIR`, else `$XDG_DATA_HOME/pp_tth`, else `~/.local/share/pp_tth`.
    pub data: Option<PathBuf>,
    /// Folder for finished parts, which a repeated call takes; none: `$XDG_CACHE_HOME/pp_tth`, else `~/.cache/pp_tth`.
    pub save: Option<PathBuf>,
    /// GiB that the parts running side by side may need together, by estimate; one that needs more runs alone.
    pub memory: f64,
    /// Name of the stored event to start from; none: the nearest for each part.
    pub start: Option<String>,
    /// Carry the integrals over a second way too, from the next nearest stored event, and compare. Twice the time.
    pub second_start: bool,
    /// All values of eps that the data have, for every family of graphs: about twice the time. Without it each has one set of eight; the
    /// true error is then still small, but the stated one is about a thousand times larger.
    pub all_sets: bool,
    /// What happens to families whose error is too large for the precision.
    pub second_set: SecondSet,
    /// Refuse every path that is not known to be regular, also those that only converged.
    pub require_guarded: bool,
    /// For tests: give a number also over a path that is known to be bad.
    pub unguarded: bool,
}

/// Whether families of graphs take their other values of eps when the error is too large for the precision.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SecondSet {
    Never,
    #[default]
    Auto,
}

impl SecondSet {
    pub fn parse(word: &str) -> Result<Self> {
        match word {
            "never" => Ok(Self::Never),
            "auto" => Ok(Self::Auto),
            _ => Err(super::error::Error::InvalidInput(format!("second_set: \"never\" or \"auto\" expected, not {word:?}"))),
        }
    }
}

impl Default for Settings {
    fn default() -> Self {
        Self { data: None, save: None, memory: 32.0, start: None, second_start: false, all_sets: false, second_set: SecondSet::Auto, require_guarded: false, unguarded: false }
    }
}

/// One point and what is asked for at it.
pub struct Request<'a> {
    /// `gg` or `q q~`, never `q~ q`: the beams are in order already.
    pub channel: Channel,
    pub scheme: Scheme,
    /// `s12, t13, t14, t23, t24` in units of m_t^2; the order of the legs is beam, beam, top, antitop, Higgs.
    pub invariants: &'a [Rational; 5],
    pub parameters: &'a Parameters,
    /// In GeV^2.
    pub mu_squared: &'a Rational,
    /// Relative goal for every coefficient.
    pub precision: f64,
    pub threads: usize,
    pub settings: &'a Settings,
    pub terms: &'a [Term],
}

/// The coefficient of one power of eps.
#[derive(Clone, Debug)]
pub struct Coefficient {
    pub power: i32,
    pub value: Wide,
    /// Estimate of the absolute error.
    pub error: f64,
    /// Zero by theory.
    pub zero: bool,
}

/// What a detailed answer says about the complete two-loop part at a point.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Report {
    /// Stored events from which the integrals were carried to the point.
    pub start: Vec<String>,
    /// Every path from a stored event, and those to the stored events, was checked for singular points and is good.
    pub guarded: bool,
    /// `way` has something worse than a way that converged.
    pub warn: bool,
    /// The same in words, with the numbers of systems of equations; the text of the warning.
    pub way: String,
    /// What was asked for and not reached.
    pub not_met: Vec<String>,
    /// Number of poles in eps, by powers of N, n_l and n_h, that were compared with those predicted from one loop. All agree, or there
    /// is no number.
    pub poles_compared: usize,
    /// All errors are multiplied by this, because a pole differs from its exact value by so many errors.
    pub errors_raised_by: f64,
    /// CPU seconds of the program during the calculation, elapsed seconds, and its largest memory in GiB so far.
    pub cpu_seconds: f64,
    pub elapsed_seconds: f64,
    pub peak_gib: f64,
    pub threads: usize,
    /// Ways of integrals and how many of them were taken from an earlier call; families of graphs.
    pub ways: usize,
    pub ways_saved: usize,
    pub charts: usize,
    /// Families that were calculated once more, because their error was too large.
    pub repeated: Vec<String>,
    /// Families that could not be calculated at the point itself, where a denominator of the equations vanishes, and were interpolated
    /// from points close by; each with their number and the largest difference to other such points, which is in the errors.
    pub from_neighbours: Vec<String>,
    /// Whether every file of the data was compared with its index, and one digest for all of them.
    pub data: String,
    /// The commit of the program, if it was built with git.
    pub program: String,
    /// Where the finished parts are.
    pub save: String,
}

/// A field of a report, for JSON and Python.
pub enum Field {
    Number(f64),
    Flag(bool),
    Text(String),
    List(Vec<String>),
}

impl Report {
    pub fn fields(&self) -> Vec<(&'static str, Field)> {
        vec![
            ("start", Field::List(self.start.clone())),
            ("guarded", Field::Flag(self.guarded)),
            ("way", Field::Text(self.way.clone())),
            ("not_met", Field::List(self.not_met.clone())),
            ("poles_compared", Field::Number(self.poles_compared as f64)),
            ("errors_raised_by", Field::Number(self.errors_raised_by)),
            ("cpu_seconds", Field::Number(self.cpu_seconds)),
            ("elapsed_seconds", Field::Number(self.elapsed_seconds)),
            ("peak_gib", Field::Number(self.peak_gib)),
            ("threads", Field::Number(self.threads as f64)),
            ("charts", Field::Number(self.charts as f64)),
            ("repeated", Field::List(self.repeated.clone())),
            ("from_neighbours", Field::List(self.from_neighbours.clone())),
            ("ways", Field::Number(self.ways as f64)),
            ("ways_saved", Field::Number(self.ways_saved as f64)),
            ("data", Field::Text(self.data.clone())),
            ("program", Field::Text(self.program.clone())),
            ("save", Field::Text(self.save.clone())),
        ]
    }
}

pub trait TwoLoop: Sync {
    /// Asked before anything is calculated.
    fn state(&self, term: &Term, channel: Channel, scheme: Scheme) -> State;
    /// One list of coefficients per term, in the order of `request.terms`, with the powers of `Term::powers`; and the report, unless the
    /// terms need neither charts nor data.
    ///
    /// The coefficients are those of `(alpha_s/(4 pi))^2` with `g_s = 1` and the top-Higgs vertex 1, summed over spins and colours and
    /// not averaged, in GeV^-2.
    fn evaluate(&self, request: &Request, monitor: &Monitor) -> Result<(Vec<Vec<Coefficient>>, Option<Report>)>;
}

/// The package that calculates the complete two-loop part.
#[cfg(feature = "two-loop")]
pub fn provider() -> &'static dyn TwoLoop {
    static TRUNK: super::trunk::Trunk = super::trunk::Trunk::new();
    &TRUNK
}
#[cfg(not(feature = "two-loop"))]
pub fn provider() -> &'static dyn TwoLoop {
    &NotThere
}

/// A build without the package.
#[cfg(not(feature = "two-loop"))]
struct NotThere;

#[cfg(not(feature = "two-loop"))]
impl TwoLoop for NotThere {
    fn state(&self, term: &Term, channel: Channel, _: Scheme) -> State {
        State::NotThere(format!("{} for {} is not in this build: it was made without the feature two-loop", term.name(), channel.name()))
    }
    fn evaluate(&self, request: &Request, _: &Monitor) -> Result<(Vec<Vec<Coefficient>>, Option<Report>)> {
        let names: Vec<String> = request.terms.iter().map(Term::name).collect();
        Err(super::error::Error::Unsupported(format!("{}: not in this build", names.join(", "))))
    }
}
