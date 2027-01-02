//! `charts/PART.json`: the charts of a part, their numerators and lines, and where their
//! integrals stand.
use crate::error::{Result, at, data};
use crate::place;
use crate::system::Index;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::Path;

pub const FORMAT: &str = "pp_tth-charts-1";

/// A system of differential equations together with the exchange of the external momenta at
/// which it is used. A chart takes its integrals from one way or from several.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Way {
    pub system: String,
    pub placement: Placement,
}

/// Exchange of the external momenta.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Placement {
    Identity,
    Beams,
    Tops,
    BeamsAndTops,
}

impl Placement {
    pub const ALL: [Self; 4] = [Self::Identity, Self::Beams, Self::Tops, Self::BeamsAndTops];

    /// The name in the files.
    pub fn name(self) -> &'static str {
        match self {
            Self::Identity => "identity",
            Self::Beams => "beams",
            Self::Tops => "tops",
            Self::BeamsAndTops => "beams_and_tops",
        }
    }

    /// Number of the plain invariant (`s12, t13, t14, t23, t24`) that
    /// stands at each place of the invariants as the system sees them.
    pub fn order(self) -> [usize; 5] {
        match self {
            Self::Identity => [0, 1, 2, 3, 4],
            Self::Beams => [0, 3, 4, 1, 2],
            Self::Tops => [0, 2, 1, 4, 3],
            Self::BeamsAndTops => [0, 4, 3, 2, 1],
        }
    }
}

/// One number that a chart gives.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Line {
    pub graph: String,
    /// `two_loop_tree`: interference of two loops with the Born amplitude.
    pub kind: String,
    pub power_of_n: i32,
    /// Closed top loops.
    pub heavy_loops: u8,
    /// Closed loops of massless quarks; the value is for one flavour in each.
    pub light_loops: u8,
    /// Gluons: colour order of the Born amplitude it is closed with, `T1T2` or `T2T1`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub born_order: Option<String>,
    /// Number of the numerator, and its factor.
    pub terms: Vec<(usize, String)>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Chart {
    pub name: String,
    /// `gg` or `qqbar`.
    pub channel: String,
    pub placement: Placement,
    /// Names of the sets of eps, one or two.
    pub eps: Vec<String>,
    /// Masters of the coefficients.
    pub masters: Vec<Index>,
    pub ways: Vec<Way>,
    /// For each set of eps and each master: number of the way in `ways`, number of the
    /// integral in the masters of the system. `None`: no coefficient needs it.
    pub integrals: Vec<Vec<Option<(usize, usize)>>>,
    /// The ways carry these masters (numbers in `masters`) with numerators of their own:
    /// lines 9 to 11 of the system, not of the chart. They must be rewritten.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub other_numerators: Vec<usize>,
    /// Files of the numerators, without folder and ending.
    pub numerators: Vec<String>,
    pub lines: Vec<Line>,
}

impl Chart {
    /// File of the equations of the coefficients.
    pub fn equations(&self) -> String {
        format!("coefficients/{}/{}.system.zst", self.channel, self.name)
    }

    pub fn numerator(&self, number: usize) -> String {
        format!("numerators/{}/{}/{}.bin.zst", self.channel, self.name, self.numerators[number])
    }
}

pub const REDUCTIONS: &str = "pp_tth-reductions-1";

/// A recorded reduction and the exchange from the chart to the one that was recorded. It is
/// not the placement of a transport.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Reduction {
    /// File below `reductions/`.
    pub record: String,
    pub placement: Placement,
}

/// `reductions/CHANNEL.json`: the recorded reductions of a channel by the name of the chart.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Reductions {
    pub format: String,
    pub charts: BTreeMap<String, Reduction>,
}

impl Reductions {
    /// `None` if this part is not installed.
    pub fn open(directory: &Path, channel: &str) -> Result<Option<Self>> {
        let path = directory.join("reductions").join(format!("{channel}.json"));
        if !path.exists() {
            return Ok(None);
        }
        let list: Self = serde_json::from_slice(&place::read(&path)?).map_err(|e| data(format!("{}: {e}", path.display())))?;
        if list.format != REDUCTIONS {
            return Err(data(format!("{}: unknown format {:?}", path.display(), list.format)));
        }
        list.charts.values().try_for_each(|r| place::inside(&r.record))?;
        Ok(Some(list))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Charts {
    pub format: String,
    pub mh2_over_mt2: String,
    /// The sets of eps by name, eight fractions each.
    pub eps: BTreeMap<String, Vec<String>>,
    pub charts: Vec<Chart>,
}

impl Charts {
    /// The charts of all installed parts together.
    pub fn open(directory: &Path) -> Result<Self> {
        let folder = directory.join("charts");
        let list = std::fs::read_dir(&folder).map_err(at(&folder))?;
        let mut files: Vec<_> = list.flatten().map(|f| f.path()).filter(|p| p.to_string_lossy().ends_with(".json.zst")).collect();
        files.sort();
        let mut all: Option<Self> = None;
        for path in files {
            let part = Self::from_bytes(&place::read(&path)?)?;
            let Some(sum) = &mut all else {
                all = Some(part);
                continue;
            };
            let same_eps = part.eps.iter().all(|(n, e)| sum.eps.get(n).is_none_or(|f| f == e));
            if part.mh2_over_mt2 != sum.mh2_over_mt2 || !same_eps {
                return Err(data(format!("{}: made for other masses or values of eps", path.display())));
            }
            sum.eps.extend(part.eps);
            sum.charts.extend(part.charts);
        }
        all.ok_or_else(|| data(format!("{}: no list of charts", folder.display())))
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let charts: Self = serde_json::from_slice(bytes).map_err(|e| data(format!("list of the charts: {e}")))?;
        for c in &charts.charts {
            let good = charts.format == FORMAT
                && c.integrals.len() == c.eps.len()
                && c.eps.iter().all(|e| charts.eps.contains_key(e))
                && c.integrals.iter().all(|i| i.len() == c.masters.len() && i.iter().flatten().all(|(w, _)| *w < c.ways.len()))
                && c.lines.iter().flat_map(|l| &l.terms).all(|(n, _)| *n < c.numerators.len());
            if !good {
                return Err(data(format!("list of the charts: {} does not fit", c.name)));
            }
        }
        Ok(charts)
    }
}
