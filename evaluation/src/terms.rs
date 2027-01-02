//! The names of the terms, and what is there for which channel and scheme.
//!
//! A name is a square or an interference, and in brackets the part of it: `2Re(2loop tree*)[nl^1 nh^0]` is the coefficient of
//! `n_l^1 n_h^0`, of all powers of `N`. What is not named is summed over. `poles` restricts the powers of eps to -4 ... -1.
use super::error::{Error, Result};

/// Partonic channel. `q~ q` is `q q~` with the beams exchanged.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Channel {
    Gluons,
    Quarks,
    QuarksExchanged,
}

impl Channel {
    /// `gg`, `qq~` (also `qqbar`), `q~q`, or a process such as `u u~ > t t~ h`.
    pub fn parse(text: &str) -> Result<Self> {
        let bad = || Error::InvalidInput(format!("unknown channel {text:?}: gg, qq~ or q~q expected, or a process such as \"g g > t t~ h\""));
        let lower = text.to_lowercase();
        let (initial, last) = lower.split_once('>').map_or((lower.as_str(), None), |(a, b)| (a, Some(b)));
        if last.is_some_and(|f| !matches!(f.split_whitespace().collect::<String>().as_str(), "tt~h" | "ttbarh")) {
            return Err(bad());
        }
        let initial: String = initial.split_whitespace().collect::<String>().replace("bar", "~");
        if initial == "gg" {
            return Ok(Self::Gluons);
        }
        let quark = |c: char| "qudscb".contains(c);
        match initial.chars().collect::<Vec<_>>()[..] {
            [a, b, '~'] if a == b && quark(a) => Ok(Self::Quarks),
            [a, '~', b] if a == b && quark(a) => Ok(Self::QuarksExchanged),
            _ => Err(bad()),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Gluons => "gg",
            Self::Quarks => "qq~",
            Self::QuarksExchanged => "q~q",
        }
    }
    pub fn process(self) -> &'static str {
        match self {
            Self::Gluons => "g g > t t~ h",
            Self::Quarks => "q q~ > t t~ h",
            Self::QuarksExchanged => "q~ q > t t~ h",
        }
    }
    /// Product of the numbers of spins and colours of the beams.
    pub(super) fn average(self) -> f64 {
        if self == Self::Gluons { 256.0 } else { 36.0 }
    }
}

/// What the loop amplitudes are.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Scheme {
    /// Before renormalisation: bare coupling, mass and Yukawa coupling, measure exp(eps gamma_E) mu^(2 eps) d^dk/(i pi^(d/2)).
    Bare,
    /// alpha_s in MS-bar with five light flavours and the top decoupled, top mass, field and Yukawa coupling on shell.
    Renormalised,
    /// Renormalised, and the infrared poles taken out of the amplitude minimally: M_fin = Z^-1 M.
    Subtracted,
}

impl Scheme {
    pub const ALL: [Self; 3] = [Self::Bare, Self::Renormalised, Self::Subtracted];
    pub fn parse(text: &str) -> Result<Self> {
        match text.to_lowercase().as_str() {
            "bare" => Ok(Self::Bare),
            "renormalised" | "renormalized" => Ok(Self::Renormalised),
            "subtracted" | "hard" | "remainder" => Ok(Self::Subtracted),
            _ => Err(Error::InvalidInput(format!("unknown scheme {text:?}: bare, renormalised or subtracted expected"))),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Bare => "bare",
            Self::Renormalised => "renormalised",
            Self::Subtracted => "subtracted",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Base {
    Tree,
    OneLoopTree,
    OneLoopSquared,
    TwoLoopTree,
}

impl Base {
    fn name(self) -> &'static str {
        match self {
            Self::Tree => "|tree|^2",
            Self::OneLoopTree => "2Re(1loop tree*)",
            Self::OneLoopSquared => "|1loop|^2",
            Self::TwoLoopTree => "2Re(2loop tree*)",
        }
    }
    /// Power of alpha_s/(4 pi) relative to the tree.
    pub fn loops(self) -> i32 {
        match self {
            Self::Tree => 0,
            Self::OneLoopTree => 1,
            Self::OneLoopSquared | Self::TwoLoopTree => 2,
        }
    }
}

/// One quantity: a square or interference and the part of it that is asked for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Term {
    pub base: Base,
    /// Power of the number of light flavours in closed loops.
    pub light: Option<u8>,
    /// Power of the number of closed top loops.
    pub heavy: Option<u8>,
    /// Power of the number of colours.
    pub colours: Option<i8>,
    /// Only eps^-4 ... eps^-1.
    pub poles: bool,
}

impl Term {
    const fn of(base: Base) -> Self {
        Self { base, light: None, heavy: None, colours: None, poles: false }
    }
    const fn light(self, n: u8) -> Self {
        Self { light: Some(n), ..self }
    }
    const fn heavy(self, n: u8) -> Self {
        Self { heavy: Some(n), ..self }
    }
    const fn poles(self) -> Self {
        Self { poles: true, ..self }
    }

    /// Reads a name or an identifier of `all()`. Blanks and capitals do not matter.
    pub fn parse(text: &str) -> Result<Self> {
        let bad = |why: &str| Error::InvalidInput(format!("unknown term {text:?}{why}; `pp_tth terms` and pp_tth.terms() list the names"));
        let key: String = text.chars().filter(|c| !c.is_whitespace()).collect::<String>().to_lowercase();
        if let Some(x) = ALL.iter().find(|x| x.id == key) {
            return Ok(x.term);
        }
        let (base, part) = match key.split_once('[') {
            None => (key.as_str(), None),
            Some((b, p)) => (b, Some(p.strip_suffix(']').ok_or_else(|| bad(": the bracket is not closed"))?)),
        };
        let base = match base {
            "|tree|^2" | "|born|^2" => Base::Tree,
            "2re(1looptree*)" | "2re(tree*1loop)" => Base::OneLoopTree,
            "|1loop|^2" => Base::OneLoopSquared,
            "2re(2looptree*)" | "2re(tree*2loop)" => Base::TwoLoopTree,
            _ => return Err(bad("")),
        };
        let mut term = Self::of(base);
        // The blanks are gone; each factor begins with its own letters.
        let mut rest = part.unwrap_or("");
        if part == Some("") {
            return Err(bad(": the bracket is empty"));
        }
        while !rest.is_empty() {
            rest = rest.trim_start_matches(',');
            if let Some(r) = rest.strip_prefix("poles") {
                if term.poles { return Err(bad(": poles stands there twice")); }
                term.poles = true;
                rest = r;
                continue;
            }
            let (name, r) = [("nl^", 0), ("nh^", 1), ("n^", 2)]
                .iter()
                .find_map(|(p, i)| rest.strip_prefix(p).map(|r| (*i, r)))
                .ok_or_else(|| bad(": in the bracket nl^a, nh^b, N^c and poles are known"))?;
            let end = r.char_indices().find(|(i, c)| !(c.is_ascii_digit() || *i == 0 && *c == '-')).map_or(r.len(), |x| x.0);
            let power: i8 = r[..end].parse().map_err(|_| bad(": a power is missing in the bracket"))?;
            rest = &r[end..];
            let count = |slot: &mut Option<u8>| -> Result<()> {
                if slot.is_some() || power < 0 { return Err(bad(": a power in the bracket is negative or stands there twice")); }
                *slot = Some(power as u8);
                Ok(())
            };
            match name {
                0 => count(&mut term.light)?,
                1 => count(&mut term.heavy)?,
                _ => if term.colours.replace(power).is_some() { return Err(bad(": N^c stands there twice")); },
            }
        }
        if base != Base::TwoLoopTree && !ALL.iter().any(|x| x.term == term) {
            return Err(bad(": this part has no name of its own"));
        }
        if term.light.unwrap_or(0) + term.heavy.unwrap_or(0) > 2 {
            return Err(bad(": a two-loop amplitude has at most two closed quark loops"));
        }
        Ok(term)
    }

    pub fn name(&self) -> String {
        let mut part: Vec<String> = vec![];
        if let Some(n) = self.light { part.push(format!("nl^{n}")); }
        if let Some(n) = self.heavy { part.push(format!("nh^{n}")); }
        if let Some(n) = self.colours { part.push(format!("N^{n}")); }
        if self.poles { part.push("poles".into()); }
        let base = self.base.name();
        if part.is_empty() { base.into() } else { format!("{base}[{}]", part.join(" ")) }
    }

    /// First and last power of eps of the result.
    pub fn powers(&self) -> (i32, i32) {
        match (self.base, self.light) {
            (Base::Tree, _) => (0, 0),
            (Base::OneLoopTree, _) => (-2, 1),
            (Base::OneLoopSquared, None) => (-4, 0),
            (Base::OneLoopSquared, Some(_)) => (-2, 0),
            (Base::TwoLoopTree, _) if self.poles => (-4, -1),
            (Base::TwoLoopTree, Some(2)) => (-2, 0),
            (Base::TwoLoopTree, _) => (-4, 0),
        }
    }

    /// Where the numbers of this term come from.
    pub fn find(&self, channel: Channel, scheme: Scheme) -> Found {
        use Calculation as C;
        let quarks = channel != Channel::Gluons;
        // The sums of the programs for one event are called bare, renormalized, hard.
        let pick = |names: [&'static str; 3]| names[scheme as usize];
        let only = |s: Scheme, c: C, sum: &'static str| if s == scheme { Found::There(c, sum) } else { Found::OtherScheme(s) };
        if self.colours.is_some() {
            return Found::Complete;
        }
        match (self.base, self.light, self.heavy, self.poles) {
            (Base::Tree, None, None, false) => Found::There(C::Tree, "born"),
            (Base::OneLoopTree, None, None, false) => Found::There(C::OneLoop, pick(["bare", "renormalized", "hard"])),
            // The infrared poles of one light flavour: those of the gluons' anomalous dimension, which cancel the counterterm.
            (Base::OneLoopTree, Some(1), None, false) => Found::There(C::OneLoop, pick(["light_bare", "light_renormalized", if quarks { "light_renormalized" } else { "light_bare" }])),
            (Base::OneLoopSquared, None, None, false) => Found::There(C::OneLoopSquared, pick(["bare", "renormalized", "hard"])),
            (Base::OneLoopSquared, Some(2), None, false) => Found::There(C::LightSquared, pick(["one_loop_squared_bare", "one_loop_squared_renormalized", "one_loop_squared_hard"])),
            (Base::TwoLoopTree, Some(2), None | Some(0), false) => Found::There(C::LightSquared, pick(["born_two_loop_bare", "born_two_loop_renormalized", "born_two_loop_hard"])),
            (Base::TwoLoopTree, None, None, true) if !quarks => only(Scheme::Renormalised, C::GluonPoles, "two_loop_poles"),
            (Base::TwoLoopTree, Some(1), None, true) => only(Scheme::Renormalised, C::LightPoles, "light_poles"),
            (Base::TwoLoopTree, Some(1), None, false) if quarks => only(Scheme::Subtracted, C::LightFinite, "interference"),
            (Base::TwoLoopTree, Some(1), Some(0), false) if quarks => only(Scheme::Subtracted, C::LightFinite, "interference_light"),
            (Base::TwoLoopTree, Some(1), Some(1), false) if quarks => only(Scheme::Subtracted, C::LightFinite, "interference_light_heavy"),
            _ => Found::Complete,
        }
    }
}

/// Whether the finite part of this term needs the complete two-loop part: CPU hours and data.
pub fn long(term: &Term, channel: Channel) -> bool {
    !term.poles && term.find(channel, Scheme::Subtracted) == Found::Complete
}

/// One run of a program for one point; it gives several terms at once.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Calculation {
    Tree,
    OneLoop,
    OneLoopSquared,
    LightSquared,
    GluonPoles,
    LightPoles,
    LightFinite,
    /// Everything that `two_loop.rs` gives.
    Complete,
}

impl Calculation {
    pub fn name(self) -> &'static str {
        match self {
            Self::Tree => "tree",
            Self::OneLoop => "one loop",
            Self::OneLoopSquared => "one loop squared",
            Self::LightSquared => "two light-quark loops",
            Self::GluonPoles => "two-loop poles of the gluons",
            Self::LightPoles => "two-loop poles of one light flavour",
            Self::LightFinite => "two loops with one light-quark loop",
            Self::Complete => "complete two loops",
        }
    }
}

/// Where a term is found.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Found {
    /// This calculation, and the name of the sum in its answer.
    There(Calculation, &'static str),
    /// Only in another scheme, apart from the complete two-loop part.
    OtherScheme(Scheme),
    /// Only from the complete two-loop part, see `two_loop.rs`.
    Complete,
}

/// A row of the list of terms.
pub struct Listed {
    pub term: Term,
    pub id: &'static str,
    /// What the term is, and for which masses and scales.
    pub text: &'static str,
}

const TWO: Term = Term::of(Base::TwoLoopTree);
/// The list that `pp_tth terms` shows. Terms of two loops without a note on masses need m_H/m_t = 1250/1733.
/// Further parts of the two-loop interference, by powers of N for example, can be named too.
pub static ALL: [Listed; 16] = [
    Listed { term: Term::of(Base::Tree), id: "tree2", text: "tree, any masses" },
    Listed { term: Term::of(Base::OneLoopTree), id: "loop1_tree", text: "one loop, n_light flavours and the top; any masses and scale" },
    Listed { term: Term::of(Base::OneLoopTree).light(1), id: "loop1_tree_nl1", text: "one loop, one light flavour; any masses and scale" },
    Listed { term: Term::of(Base::OneLoopSquared), id: "loop1_loop1", text: "one loop squared; any masses and scale" },
    Listed { term: Term::of(Base::OneLoopSquared).light(2), id: "loop1_loop1_nl2", text: "one loop squared, coefficient of nl^2; any masses and scale" },
    Listed { term: TWO.poles(), id: "loop2_tree_poles", text: "the four poles; gg renormalised: any masses" },
    Listed { term: TWO.light(1).poles(), id: "loop2_tree_nl1_poles", text: "the four poles, coefficient of nl^1; renormalised: any masses" },
    Listed { term: TWO.light(2), id: "loop2_tree_nl2", text: "two light-quark loops, coefficient of nl^2; any masses and scale" },
    Listed { term: TWO.light(1), id: "loop2_tree_nl1", text: "one light-quark loop, coefficient of nl^1, top loops included" },
    Listed { term: TWO.light(1).heavy(0), id: "loop2_tree_nl1_nh0", text: "one light-quark loop and no top loop" },
    Listed { term: TWO.light(1).heavy(1), id: "loop2_tree_nl1_nh1", text: "one light-quark loop and one top loop" },
    Listed { term: TWO.light(0), id: "loop2_tree_nl0", text: "all without a light-quark loop" },
    Listed { term: TWO.light(0).heavy(0), id: "loop2_tree_nl0_nh0", text: "no closed quark loop; by powers of N with N^c in the bracket" },
    Listed { term: TWO.light(0).heavy(1), id: "loop2_tree_nl0_nh1", text: "one closed top loop" },
    Listed { term: TWO.light(0).heavy(2), id: "loop2_tree_nl0_nh2", text: "two closed top loops" },
    Listed { term: TWO, id: "loop2_tree", text: "the complete two-loop interference with n_light flavours" },
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_and_identifiers_give_back_their_terms() {
        for x in &ALL {
            assert_eq!(Term::parse(&x.term.name()).unwrap(), x.term);
            assert_eq!(Term::parse(x.id).unwrap(), x.term);
            assert_eq!(Term::parse(&x.term.name().to_uppercase().replace(' ', "  ")).unwrap(), x.term);
        }
        let t = Term::parse("2Re(2loop tree*)[nl^0 nh^0 N^-2]").unwrap();
        assert_eq!((t.light, t.heavy, t.colours), (Some(0), Some(0), Some(-2)));
        assert_eq!(t.name(), "2Re(2loop tree*)[nl^0 nh^0 N^-2]");
        for bad in ["", "tree", "2Re(3loop tree*)", "|tree|^2[nl^1]", "2Re(2loop tree*)[", "2Re(2loop tree*)[]", "2Re(2loop tree*)[nl^]", "2Re(2loop tree*)[nl^3]", "2Re(2loop tree*)[nl^1 nl^1]", "2Re(2loop tree*)[x^1]", "2Re(1loop tree*)[nl^0]"] {
            assert!(matches!(Term::parse(bad), Err(Error::InvalidInput(_))), "{bad}");
        }
    }

    #[test]
    fn channels() {
        for (text, channel) in [("gg", Channel::Gluons), ("g g > t t~ h", Channel::Gluons), ("qqbar", Channel::Quarks), ("qq~", Channel::Quarks), ("u u~ > t t~ H", Channel::Quarks), ("d~ d", Channel::QuarksExchanged)] {
            assert_eq!(Channel::parse(text).unwrap(), channel, "{text}");
        }
        for bad in ["", "qg", "q q", "u d~", "g g > t t~", "t t~"] {
            assert!(Channel::parse(bad).is_err(), "{bad}");
        }
    }
}
