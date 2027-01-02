//! Charts from the data folder of `pp_tth data` (crate [`twoloop_data`], `FORMAT.md` there).
//!
//! [`Library::open`] reads the list of the charts and the heads of the stored points.
//! [`Library::chart`] gives a [`Chart`] with everything it needs. The data hold equations;
//! the recorded eliminations that follow from them are made when they are first needed and
//! kept in a folder of this machine. Several programs can do that at the same time.
use crate::calculator::TransportKey;
use crate::chart::{Channel, Chart, Description};
use crate::coefficients::{CoefficientSource, Recorded};
use crate::common::{fraction, parallel};
use crate::equations::{Family, Index, sector};
use crate::error::{Error, Result};
use crate::grid::{self, Limits, NEAREST, Starts};
use crate::integrals::{guard, Along, Carry, ChartIntegrals, IntegralSource, Integrals, MISSING, NodeValues, Transport, TransportReport};
use crate::kinematics::{Event, Placement, higgs_mass_squared, stays_physical};
use crate::loops::Factors;
use crate::needs;
use crate::numerators::Numerator;
use crate::replayed::Replayed;
use crate::rewriting::Rewriting;
use rug::{Complex, Rational};
use rustflow::linear_source::{RecordOptions, SystemSource};
use serde::{Serialize, de::DeserializeOwned};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};
use twoloop_data::charts::{self, Charts, Reductions};
use twoloop_data::compared::{Data, Version};
use twoloop_data::install::Release;
use twoloop_data::node::{Entry, LANES, Node};
use twoloop_data::verdicts::{Chains, Link, Word};
use twoloop_data::{place, system};

/// Part of the name of every record: changes when the equations are written in another way.
const RECORDS: &str = "pp_tth-record-1";

/// An event at which the integrals of the numerators are listed. Every integral that occurs
/// anywhere occurs here.
const SAMPLE: [&str; 5] =
    ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"];

impl From<twoloop_data::Error> for Error {
    fn from(error: twoloop_data::Error) -> Self {
        Self::Data(error.to_string())
    }
}

impl From<charts::Placement> for Placement {
    fn from(placement: charts::Placement) -> Self {
        match placement {
            charts::Placement::Identity => Self::Identity,
            charts::Placement::Beams => Self::Beams,
            charts::Placement::Tops => Self::Tops,
            charts::Placement::BeamsAndTops => Self::BeamsAndTops,
        }
    }
}

/// A system of differential equations with its record.
pub(crate) struct WaySystem {
    pub(crate) family: Family,
    transport: Transport,
}

type Slot = Arc<OnceLock<Result<Arc<WaySystem>>>>;

/// What the charts share.
pub(crate) struct Shared {
    pub(crate) data: Data,
    records: PathBuf,
    /// Values of eps by the name of the set.
    pub(crate) eps: BTreeMap<String, Vec<String>>,
    pub(crate) nodes: Vec<Node>,
    chains: Chains,
    starts: Starts,
    systems: Mutex<HashMap<String, Slot>>,
    /// Digests of the equations by the name of the system.
    digests: Mutex<HashMap<String, String>>,
}

/// The data folder, open. A copy shares what was read.
#[derive(Clone)]
pub struct Library {
    pub(crate) shared: Arc<Shared>,
    charts: Vec<charts::Chart>,
}

impl Library {
    /// `directory` is the data folder, see [`twoloop_data::place::directory`]. Records are
    /// kept in `records`; the folder is made when it is needed. Every file is compared with the
    /// index of the installation when it is read, and refused by name if it differs.
    pub fn open(directory: &Path, records: &Path) -> Result<Self> {
        Self::with(Data::open(directory, &Release::known()?)?, records)
    }

    /// The same for a folder with own files that no index knows: nothing is compared, and
    /// [`Library::version`] says so.
    pub fn open_own(directory: &Path, records: &Path) -> Result<Self> {
        Self::with(Data::own(directory), records)
    }

    fn with(mut data: Data, records: &Path) -> Result<Self> {
        let directory = data.directory().to_owned();
        let list = Charts::open(&data)?;
        if fraction(&list.mh2_over_mt2)? != higgs_mass_squared() {
            return Err(Error::Data("the data belong to another ratio of the masses".into()));
        }
        let (mut nodes, mut chains): (Vec<Node>, Chains) = Default::default();
        for path in twoloop_data::install::nodes(&directory) {
            let node = Node::open(&path)?;
            if fraction(&node.head.mh2_over_mt2)? != higgs_mass_squared() {
                return Err(Error::Data(format!("{}: made for another ratio of the masses", path.display())));
            }
            if nodes.iter().any(|n| n.head.name == node.head.name) {
                return Err(Error::Data(format!("{}: a second point with the name {}", path.display(), node.head.name)));
            }
            // The blocks have digests of their own. What is known of their ways has none: if a part
            // has the file, it must be that one.
            let inside = |path: &Path| path.strip_prefix(&directory).unwrap_or(path).to_string_lossy().into_owned();
            data.in_index(&inside(&path));
            if let Some(ways) = data.read_if_there(&inside(&twoloop_data::verdicts::path(&path)))? {
                chains.take(&node, &ways);
            }
            nodes.push(node);
        }
        let starts = Starts::new(&nodes)?;
        let shared = Shared { data, records: records.into(), eps: list.eps, nodes, chains, starts, systems: Mutex::default(), digests: Mutex::default() };
        Ok(Self { shared: Arc::new(shared), charts: list.charts })
    }

    /// Takes one set of eight values of eps for every chart: the smaller values, or with `larger`
    /// the larger ones where a chart has both. Half the transports; the fit then has no order
    /// to spare, and [`Chart`] estimates what it leaves out.
    pub fn one_set(&mut self, larger: bool) -> Result<()> {
        for chart in &mut self.charts {
            let mut sizes = vec![];
            for (number, set) in chart.eps.iter().enumerate() {
                sizes.push((fraction(&self.shared.eps[set][0])?.abs(), number));
            }
            let chosen = if larger { sizes.into_iter().max() } else { sizes.into_iter().min() };
            let Some((_, number)) = chosen else { continue };
            chart.eps = vec![chart.eps.swap_remove(number)];
            chart.integrals = vec![chart.integrals.swap_remove(number)];
        }
        Ok(())
    }

    /// The chart `name` with all its values of eps, if they are more than `count`.
    pub(crate) fn fuller(&self, channel: Channel, name: &str, count: usize) -> Result<Option<Chart>> {
        let channel = match channel {
            Channel::Gluons => "gg",
            Channel::Quarks => "qqbar",
        };
        let all = self.entry(channel, name)?.eps.iter().map(|set| self.shared.eps[set].len()).sum::<usize>();
        if all > count { self.chart(channel, name).map(Some) } else { Ok(None) }
    }

    /// Channel (`gg`, `qqbar`) and name of every chart.
    pub fn names(&self) -> impl Iterator<Item = (&str, &str)> {
        self.charts.iter().map(|c| (c.channel.as_str(), c.name.as_str()))
    }

    /// Reads every number of every stored point and compares it with its digest: some seconds
    /// before a long calculation, in place of an error in the middle of it.
    pub fn check_nodes(&self) -> Result<()> {
        std::thread::scope(|scope| {
            let checks = self.shared.nodes.iter().map(|n| scope.spawn(|| n.check())).collect::<Vec<_>>();
            for check in checks {
                check.join().map_err(|_| Error::Internal("the check of a stored point broke off".into()))??;
            }
            Ok(())
        })
    }

    /// Which data these are, and whether they are compared with the index.
    pub fn version(&self) -> &Version {
        self.shared.data.version()
    }

    /// Names of the stored points with the digest of their content ([`Node::digest`]).
    pub fn node_digests(&self) -> impl Iterator<Item = (&str, String)> {
        self.shared.nodes.iter().map(|n| (n.head.name.as_str(), n.digest()))
    }

    /// Names and invariants (not exchanged) of the stored points.
    pub fn nodes(&self) -> impl Iterator<Item = (&str, &[String; 5])> {
        self.shared.nodes.iter().map(|n| (n.head.name.as_str(), &n.head.invariants))
    }

    /// The products of loops and insertions of a channel, closed loops included.
    pub fn factors(&self, channel: Channel) -> Result<Factors> {
        let names = match channel {
            Channel::Gluons => ["loops/factors-gg", "loops/factors-gg-light"],
            Channel::Quarks => ["loops/factors-qq", "loops/factors-qq-top"],
        };
        Factors::of_data(&self.shared.data, &names)
    }

    /// The entry of a chart in the list.
    pub fn entry(&self, channel: &str, name: &str) -> Result<&charts::Chart> {
        let found = self.charts.iter().find(|c| c.channel == channel && c.name == name);
        found.ok_or_else(|| Error::Data(format!("no chart {channel}/{name} in the data")))
    }

    /// The equations of the coefficients of a chart.
    pub fn equations(&self, channel: &str, name: &str) -> Result<Family> {
        Ok(family(&self.shared.system_file(&self.entry(channel, name)?.equations())?.0))
    }

    /// The numerators of a chart, in the order that its lines refer to.
    pub fn numerators(&self, channel: &str, name: &str) -> Result<Vec<Numerator>> {
        let chart = self.entry(channel, name)?;
        let files = (0..chart.numerators.len()).map(|n| chart.numerator(n));
        files.map(|f| Numerator::from_bytes(&self.shared.data.read(&f)?)).collect()
    }

    /// A chart whose coefficients come from the recorded reduction in the data, or, if the data
    /// have none, from one that is made here from the equations.
    pub fn chart(&self, channel: &str, name: &str) -> Result<Chart> {
        match self.replayed(channel, name)? {
            Some(source) => self.with_digests(channel, name, Box::new(source)),
            None => self.with_digests(channel, name, Box::new(self.recorded(channel, name)?)),
        }
    }

    /// With the digests of the files that decide the coefficients, so that its results can be saved.
    fn with_digests(&self, channel: &str, name: &str, coefficients: Box<dyn CoefficientSource>) -> Result<Chart> {
        let chart = self.entry(channel, name)?;
        let mut files = vec![chart.equations()];
        files.extend((0..chart.numerators.len()).map(|n| chart.numerator(n)));
        if let Some(found) = Reductions::open(&self.shared.data, channel)?.and_then(|l| l.charts.get(name).map(|c| c.record.clone())) {
            files.push(format!("reductions/{found}"));
        }
        let digest = |file: String| {
            let bytes = self.shared.data.read(&file)?;
            Ok((file, blake3::hash(&bytes).to_hex().to_string()))
        };
        let files = files.into_iter().map(digest).collect::<Result<_>>()?;
        self.made(channel, name, coefficients, files)
    }

    /// The recorded reduction of a chart, if the data have it.
    pub fn replayed(&self, channel: &str, name: &str) -> Result<Option<Replayed>> {
        let list = Reductions::open(&self.shared.data, channel)?;
        let Some(found) = list.as_ref().and_then(|l| l.charts.get(name)) else { return Ok(None) };
        let packed = self.shared.data.read(&format!("reductions/{}", found.record))?;
        let masters = &self.entry(channel, name)?.masters;
        Ok(Some(Replayed::new(self.numerators(channel, name)?, &packed, found.placement.into(), masters)?))
    }

    /// A chart with another source of the coefficients; they must be in the order of
    /// `masters` and `numerators` of [`Library::entry`].
    pub fn chart_with(&self, channel: &str, name: &str, coefficients: Box<dyn CoefficientSource>) -> Result<Chart> {
        self.made(channel, name, coefficients, BTreeMap::new())
    }

    fn made(&self, channel: &str, name: &str, coefficients: Box<dyn CoefficientSource>, files: BTreeMap<String, String>) -> Result<Chart> {
        let chart = self.entry(channel, name)?.clone();
        let parsed = |value: serde_json::Result<serde_json::Value>| value.map_err(|e| Error::Data(format!("chart {name}: {e}")));
        let equations = self.equations(channel, name)?;
        let description = Description {
            name: chart.name.clone(),
            channel: from_json(name, parsed(serde_json::to_value(&chart.channel))?)?,
            placement: chart.placement.into(),
            masters: chart.masters.clone(),
            transport_functions: vec![],
            reduction_unknowns: vec![],
            sectors: equations.sectors.clone(),
            eps: chart.eps.iter().flat_map(|e| self.shared.eps[e].iter().cloned()).collect(),
            numerators: chart.numerators.clone(),
            lines: from_json(name, parsed(serde_json::to_value(&chart.lines))?)?,
            nodes: vec![],
            files,
        };
        if equations.masters != chart.masters {
            return Err(Error::Data(format!("chart {name}: the equations of the coefficients have other masters")));
        }
        let rewriting = if chart.other_numerators.is_empty() { None } else { Some(self.rewriting(&chart, equations)?) };
        let integrals = StoredIntegrals { shared: self.shared.clone(), chart, rewriting };
        Chart::from_parts(description, coefficients, Box::new(integrals))
    }

    /// The recorded elimination for the coefficients of a chart.
    pub fn recorded(&self, channel: &str, name: &str) -> Result<Recorded> {
        let chart = self.entry(channel, name)?;
        let (system, digest) = self.shared.system_file(&chart.equations())?;
        let family = family(&system);
        let numerators = self.numerators(channel, name)?;
        // The record depends on the numerators only through the integrals in them.
        let sample = sample()?;
        let mut integrals = BTreeSet::new();
        for numerator in &numerators {
            integrals.extend(numerator.at(&sample)?.into_iter().map(|r| r.0));
        }
        let record = self.shared.words(&format!("{channel}-{name}"), &digest, &family, integrals)?;
        Ok(Recorded {
            numerators,
            record: record.0,
            unknowns: record.1.into_iter().collect(),
            sectors: family.sectors,
            masters: family.masters,
        })
    }

    fn rewriting(&self, chart: &charts::Chart, equations: Family) -> Result<Rewriting> {
        let mut lines = vec![];
        for way in &chart.ways {
            let (system, _) = self.shared.system_file(&way_file(&way.system))?;
            lines.push(exchanged(&family(&system).lines, way.placement.into()));
        }
        let wanted = Rewriting::integrals(&equations, &chart.other_numerators, &lines, &sample()?)?;
        let digest = self.shared.system_file(&chart.equations())?.1;
        let (record, unknowns) =
            self.shared.words(&format!("{}-{}-rewriting", chart.channel, chart.name), &digest, &equations, wanted)?;
        Rewriting::new(equations, chart.other_numerators.clone(), lines, record, unknowns.into_iter().collect())
    }
}

fn from_json<T: DeserializeOwned>(name: &str, value: serde_json::Value) -> Result<T> {
    serde_json::from_value(value).map_err(|e| Error::Data(format!("chart {name}: {e}")))
}

fn sample() -> Result<Event> {
    let [a, b, c, d, e] = SAMPLE.map(fraction);
    Event::new([a?, b?, c?, d?, e?], Rational::from(1))
}

fn way_file(system: &str) -> String {
    format!("systems/{system}.system.zst")
}

fn family(system: &system::System) -> Family {
    Family {
        lines: system.lines.iter().map(|(massive, c)| (*massive, c.map(i64::from))).collect(),
        sectors: system.sectors.iter().map(|s| *s as usize).collect(),
        masters: system.masters.clone(),
        equations: system.equations.iter().map(|(seed, operator)| (*seed, *operator as usize)).collect(),
    }
}

/// Lines of a system at a placement, written with the momenta of the event.
fn exchanged(lines: &[(bool, [i64; 6])], placement: Placement) -> Vec<(bool, [i64; 6])> {
    let beams = matches!(placement, Placement::Beams | Placement::BeamsAndTops);
    let tops = matches!(placement, Placement::Tops | Placement::BeamsAndTops);
    let exchange = |(massive, mut c): (bool, [i64; 6])| {
        if beams {
            c.swap(2, 3);
        }
        if tops {
            c.swap(4, 5);
        }
        (massive, c)
    };
    lines.iter().copied().map(exchange).collect()
}

impl Shared {
    /// A file with equations and its digest.
    fn system_file(&self, file: &str) -> Result<(system::System, String)> {
        let bytes = self.data.read(file)?;
        let system = system::System::from_bytes(&bytes)?;
        if fraction(&system.mh2_over_mt2)? != higgs_mass_squared() {
            return Err(Error::Data(format!("{file}: made for another ratio of the masses")));
        }
        Ok((system, blake3::hash(&bytes).to_hex().to_string()))
    }

    /// The record `NAME-KEY.record.zst` with the numbers of its unknowns, or a new one from
    /// `make`. `key` must hold all that decides the record. A damaged file is made again.
    fn record<T: Serialize + DeserializeOwned>(&self, name: &str, key: &[u8], make: impl FnOnce() -> Result<(SystemSource, T)>) -> Result<(SystemSource, T)> {
        let key = blake3::hash(&[RECORDS.as_bytes(), b"\n", key].concat()).to_hex().to_string();
        let path = self.records.join(format!("{name}-{}.record.zst", &key[..16]));
        // One line of JSON, the digest of the rest in front of it, then the record.
        let read = || -> Option<(SystemSource, T)> {
            let bytes = place::read(&path).ok()?;
            let (digest, rest) = bytes.split_at_checked(64)?;
            if blake3::hash(rest).to_hex().as_bytes() != digest {
                return None;
            }
            let end = rest.iter().position(|b| *b == b'\n')?;
            Some((SystemSource::from_bytes(&rest[end + 1..]).ok()?, serde_json::from_slice(&rest[..end]).ok()?))
        };
        if let Some(found) = read() {
            return Ok(found);
        }
        let (record, numbers) = make()?;
        let mut rest = serde_json::to_vec(&numbers).map_err(|e| Error::Internal(e.to_string()))?;
        rest.push(b'\n');
        rest.extend(record.to_bytes()?);
        let digest = blake3::hash(&rest).to_hex().to_string();
        place::write(&path, &[digest.as_bytes(), &rest].concat())?;
        Ok((record, numbers))
    }

    /// A record that reduces `integrals` to the masters of `family`, with the numbers of all
    /// of them.
    fn words(&self, name: &str, digest: &str, family: &Family, integrals: BTreeSet<Index>) -> Result<(SystemSource, Vec<(Index, u32)>)> {
        let integrals: Vec<Index> = integrals.into_iter().filter(|i| family.sectors.contains(&sector(i))).collect();
        let list: Vec<u8> = integrals.iter().flatten().map(|x| *x as u8).collect();
        let key = [digest.as_bytes(), blake3::hash(&list).as_bytes()].concat();
        self.record(name, &key, || {
            let mut system = family.system()?;
            let mut numbers: HashMap<Index, u32> = system.unknowns.iter().enumerate().map(|(i, x)| (*x, i as u32)).collect();
            let mut asked: BTreeMap<Index, u32> = family.masters.iter().copied().zip(system.system.free.iter().copied()).collect();
            for index in integrals {
                let next = system.system.order.len() as u32;
                let number = *numbers.entry(index).or_insert(next);
                if number == next {
                    system.system.order.push(number);
                }
                asked.insert(index, number);
            }
            let words: BTreeSet<u32> = asked.values().copied().collect();
            // The equations chosen for the numerators need not reduce the derivatives, and
            // coefficients do not need them.
            for row in &mut system.system.derivatives.rows {
                row.clear();
            }
            let options = RecordOptions { words: words.into_iter().collect(), ..Default::default() };
            Ok((SystemSource::record(&system.system, &options)?, asked.into_iter().collect()))
        })
    }

    pub(crate) fn system(&self, name: &str) -> Result<Arc<WaySystem>> {
        let slot = self.systems.lock().expect("no panic with the list of systems").entry(name.into()).or_default().clone();
        let make = || {
            let (system, digest) = self.system_file(&way_file(name))?;
            let family = family(&system);
            let (record, functions) = self.record(name, digest.as_bytes(), || {
                let system = family.system()?;
                Ok((SystemSource::record(&system.system, &RecordOptions::default())?, system.system.free))
            })?;
            Ok(Arc::new(WaySystem { family, transport: Transport { system: name.into(), record, functions } }))
        };
        slot.get_or_init(make).clone()
    }

    pub(crate) fn limits(&self, name: &str) -> Result<Arc<Limits>> {
        self.starts.limits(name, || Ok(self.system_file(&way_file(name))?.0))
    }

    /// Digest of the equations of a system, without its record.
    fn digest(&self, name: &str) -> Result<String> {
        if let Some(found) = self.digests.lock().expect("no panic with the list of digests").get(name) {
            return Ok(found.clone());
        }
        let bytes = self.data.read(&way_file(name))?;
        let digest = blake3::hash(&bytes).to_hex().to_string();
        self.digests.lock().expect("no panic with the list of digests").insert(name.into(), digest.clone());
        Ok(digest)
    }

    /// The ways on which a block came to its node, the last one first.
    pub(crate) fn ways(&self, node: &Node, entry: &Entry) -> Vec<Link> {
        self.chains.of(&self.nodes, node, entry)
    }

    /// The integrals of a block with what is known of its ways.
    fn values(&self, node: &Node, entry: &Entry, masters: &[Index]) -> Result<NodeValues> {
        stored_values(node, entry, masters, self.ways(node, entry))
    }

    fn node(&self, name: &str) -> Result<&Node> {
        let found = self.nodes.iter().find(|n| n.head.name == name);
        found.ok_or_else(|| Error::Data(format!("no stored point {name:?}")))
    }
}

/// The integrals of a chart from the blocks of a stored point.
struct StoredIntegrals {
    shared: Arc<Shared>,
    chart: charts::Chart,
    rewriting: Option<Rewriting>,
}

impl StoredIntegrals {
    /// The sets of eps and ways from which a coefficient needs something.
    fn needed(&self) -> BTreeSet<(usize, usize)> {
        let sets = self.chart.integrals.iter().enumerate();
        sets.flat_map(|(set, list)| list.iter().flatten().map(move |(way, _)| (set, *way))).collect()
    }

    /// The stored point and the exchange of momenta that a name means for a way.
    fn start(&self, name: &str, way: &charts::Way, eps: &[String], target: &[Rational; 5], digits: u32) -> Result<(String, charts::Placement)> {
        if !grid::is_choice(name) {
            return Ok((name.to_owned(), way.placement));
        }
        let start = self.shared.starts.choose(name, &*self.shared.limits(&way.system)?, eps, target, digits)?;
        Ok((start.node, start.placement))
    }

    /// The same for a second way beside one from `first`: from another stored event, or from the same
    /// one if no other can serve.
    fn second(&self, name: &str, first: &str, way: &charts::Way, eps: &[String], target: &[Rational; 5], digits: u32) -> Result<(String, charts::Placement)> {
        let place = |(name, placement): &(String, charts::Placement)| -> Result<[Rational; 5]> {
            let [a, b, c, d, e] = placement.order().map(|i| fraction(&self.shared.node(name)?.head.invariants[i]));
            Ok([a?, b?, c?, d?, e?])
        };
        let first = self.start(first, way, eps, target, digits)?;
        let from = place(&first)?;
        if !grid::is_choice(name) {
            let second = self.start(name, way, eps, target, digits)?;
            // One event can be stored under two names, or two almost at the same place.
            if second.0 != first.0 && !self.shared.limits(&way.system)?.alike(&from, &place(&second)?) {
                return Ok(second);
            }
        }
        let other = self.shared.starts.beside(&first.0, &from, &*self.shared.limits(&way.system)?, eps, target, digits);
        Ok(other.map_or(first, |s| (s.node, s.placement)))
    }

    /// Where the integrals of a way stand in the node, and the key of their transport. If the
    /// node is a choice, the integrals may stand there with another exchange of momenta.
    fn key(&self, set: usize, way: usize, ask: &Carry) -> Result<(&Node, &Entry, TransportKey)> {
        let (way, set) = (&self.chart.ways[way], &self.chart.eps[set]);
        let eps = &self.shared.eps[set];
        let target = ask.event.placed(way.placement.into());
        let digits = needs::digits(&way.system, ask.digits);
        let (name, placement) = match ask.beside {
            None => self.start(ask.node, way, eps, &target, digits)?,
            Some(first) => self.second(ask.node, first, way, eps, &target, digits)?,
        };
        let node = self.shared.node(&name)?;
        let Some(entry) = node.find(&way.system, placement, set) else {
            let masters = self.shared.system_file(&way_file(&way.system))?.0.masters;
            return Err(node.missing(&way.system, placement, set, &masters).into());
        };
        if node.head.eps.get(set) != Some(eps) {
            return Err(Error::Data(format!("the stored point {name} has other values of eps for {set}")));
        }
        let key = TransportKey {
            system: way.system.clone(),
            equations: self.shared.digest(&way.system)?,
            node: entry.blake3.clone(),
            target,
            eps: eps.clone(),
            digits,
            guard: guard(&self.shared.ways(node, entry)),
            check: ask.check,
            functions: entry.masters,
        };
        Ok((node, entry, key))
    }

    /// All integrals of a way for one set of eps.
    fn way(&self, set: usize, way: usize, threads: usize, ask: &Carry) -> Result<Arc<Integrals>> {
        let (node, entry, key) = self.key(set, way, ask)?;
        let way = &self.chart.ways[way];
        let (target, eps, digits) = (key.target.clone(), key.eps.clone(), key.digits);
        ask.cache.get(key, || {
            ask.context.cancellation.check()?;
            if target == standing_at(node, entry)? {
                // No transport, so no record of the equations: that would take a second or more.
                let masters = self.shared.system_file(&way_file(&way.system))?.0.masters;
                return standing(&self.shared.values(node, entry, &masters)?);
            }
            let system = self.shared.system(&way.system)?;
            let values = self.shared.values(node, entry, &system.family.masters)?;
            let eps = eps.iter().map(|e| fraction(e)).collect::<Result<Vec<_>>>()?;
            let found = system.transport.carry(&values, &target, &eps, digits, ask.check, threads, ask.context)?;
            let from = standing_at(node, entry)?;
            let free = self.shared.limits(&way.system)?.samples(&from, &target, digits).is_some();
            Ok(if free && stays_physical(&from, &target) { found.inside() } else { found.outside() })
        })
    }
}

/// Invariants of a stored point as the system of an entry sees them.
pub(crate) fn standing_at(node: &Node, entry: &Entry) -> Result<[Rational; 5]> {
    let [a, b, c, d, e] = entry.placement.order().map(|i| fraction(&node.head.invariants[i]));
    Ok([a?, b?, c?, d?, e?])
}

fn stored_values(node: &Node, entry: &Entry, masters: &[Index], ways: Vec<Link>) -> Result<NodeValues> {
    let stored = node.values(entry, masters)?;
    let text = |[re, im]: &[twoloop_data::node::Number; 2]| [re.to_hexadecimal(), im.to_hexadecimal()];
    Ok(NodeValues {
        event: format!("{} {} {:?} {}", node.head.name, entry.system, entry.placement, entry.eps),
        invariants: entry.placement.order().map(|i| node.head.invariants[i].clone()),
        values: stored.numbers.iter().map(|m| m.iter().map(text).collect()).collect(),
        relative_errors: stored.relative_errors.iter().map(|m| m.iter().map(|e| f64::from(*e)).collect()).collect(),
        ways,
    })
}

/// The event is the stored point itself: nothing has to be carried.
fn standing(node: &NodeValues) -> Result<Integrals> {
    use crate::common::{WORKING_BITS, hexadecimal, modulus};
    let mut values = vec![];
    let mut errors = vec![];
    for (master, relative) in node.values.iter().zip(&node.relative_errors) {
        let numbers = master.iter().map(|[re, im]| Ok(Complex::with_val(WORKING_BITS, (hexadecimal(re)?, hexadecimal(im)?))));
        let numbers = numbers.collect::<Result<Vec<_>>>()?;
        errors.push(numbers.iter().zip(relative).map(|(x, e)| modulus(x) * e).collect());
        values.push(numbers);
    }
    let worst = errors.iter().flatten().fold(0.0, |a: f64, b: &f64| a.max(*b));
    let report = TransportReport {
        start: node.event.clone(),
        seconds: 0.0,
        cpu_seconds: 0.0,
        samples: 0,
        cells: 0,
        steps: 0,
        own_error: 0.0,
        inherited_error: worst,
        close_poles: "nothing carried".into(),
        error_growth: "nothing carried".into(),
        way: Word::OwnFlow,
        convergence: None,
        outside: false,
        two_starts: None,
        difference: None,
        start_ways: node.ways.clone(),
        start_guarded: node.is_good(),
        guarded: node.is_good(),
        saved: false,
    };
    Ok(Integrals { values, errors, report })
}

/// Digits that the way to the end of a line gets beyond those of the way across, which takes
/// over its errors.
const MORE_DIGITS: u32 = 10;

impl StoredIntegrals {
    /// One way for one set of eps at all events of a line: from a stored point to one end, then
    /// once across. Every result is stored under the key that [`StoredIntegrals::way`] looks for.
    fn way_along(&self, set: usize, way: usize, line: &Along) -> Result<usize> {
        let last = line.chord.places.len() - 1;
        let asked: Vec<_> = (0..=last).map(|place| self.key(set, way, &line.ask(place))).collect::<Result<_>>()?;
        if asked.iter().all(|(.., key)| line.cache.has(key)) {
            return Ok(0);
        }
        let limits = self.shared.limits(&self.chart.ways[way].system)?;
        let mut single = vec![];
        for (node, entry, key) in &asked {
            // A threshold between: the way to that event will refuse, with its own words.
            let Some(samples) = limits.samples(&standing_at(node, entry)?, &key.target, key.digits) else { return Ok(0) };
            single.push(samples);
        }
        let Some(across) = limits.samples(&asked[0].2.target, &asked[last].2.target, asked[0].2.digits) else { return Ok(0) };
        let (near, far) = if single[0] <= single[last] { (0, last) } else { (last, 0) };
        let (together, separate) = (single[near] + across, single.iter().sum::<usize>());
        if together >= separate {
            return Ok(0);
        }
        let (node, entry, first) = &asked[near];
        let mut saved = 0;
        let digits = first.digits;
        line.cache.get(first.clone(), || {
            line.context.cancellation.check()?;
            let system = self.shared.system(&first.system)?;
            let eps = first.eps.iter().map(|e| fraction(e)).collect::<Result<Vec<_>>>()?;
            let stored = self.shared.values(node, entry, &system.family.masters)?;
            // No threshold lies between any two of these points, or the forecast would be missing.
            let judged = |found: Integrals, from, to| if stays_physical(from, to) { found.inside() } else { found.outside() };
            let start = standing_at(node, entry)?;
            let carry = |digits| {
                let found = system.transport.carry(&stored, &first.target, &eps, digits, line.check, line.threads, line.context)?;
                Ok::<_, Error>(judged(found, &start, &first.target))
            };
            let others: Vec<usize> = (0..=last).filter(|place| *place != near && single[*place] > 0).collect();
            let across = || {
                let (end, begin) = if single[near] == 0 {
                    (standing(&stored)?, None)
                } else {
                    let end = carry(digits + MORE_DIGITS)?;
                    let begin = end.as_start(&format!("{}, line", stored.event), &first.target);
                    (end, Some(begin))
                };
                let places = others.iter().map(|place| {
                    let x = &line.chord.places[*place].1;
                    if near == 0 { x.clone() } else { Rational::from(1 - x) }
                });
                let places: Vec<Rational> = places.collect();
                let from = begin.as_ref().unwrap_or(&stored);
                let found = system.transport.carry_line(from, &asked[far].2.target, &places, &eps, digits, line.check, line.threads, line.context)?;
                Ok((end, found))
            };
            match across() {
                Ok((end, found)) => {
                    for (place, integrals) in others.iter().zip(found) {
                        let mut integrals = judged(integrals, &first.target, &asked[far].2.target);
                        integrals.report.steps = end.report.steps + 1;
                        line.cache.get(asked[*place].2.clone(), || Ok(integrals))?;
                    }
                    saved = separate - together;
                    Ok(end)
                }
                Err(Error::Interrupted) => Err(Error::Interrupted),
                // One event can spoil a line, for example on a pole of the equations at its end:
                // then every event goes its own way.
                Err(_) if single[near] == 0 => standing(&stored),
                Err(_) => carry(digits),
            }
        })?;
        Ok(saved)
    }
}

impl IntegralSource for StoredIntegrals {
    fn nodes(&self) -> Vec<String> {
        let needed = self.needed();
        let has = |node: &&Node| {
            needed.iter().all(|(set, way)| {
                let way = &self.chart.ways[*way];
                node.find(&way.system, way.placement, &self.chart.eps[*set]).is_some()
            })
        };
        let names = self.shared.nodes.iter().filter(has).map(|n| n.head.name.clone());
        let choice = (!self.shared.nodes.is_empty()).then(|| NEAREST.to_owned());
        choice.into_iter().chain(names).collect()
    }

    fn transports(&self, ask: &Carry) -> Result<Vec<TransportKey>> {
        self.needed().into_iter().map(|(set, way)| Ok(self.key(set, way, ask)?.2)).collect()
    }

    fn carry(&self, key: &TransportKey, ask: &Carry) -> Result<()> {
        for (set, way) in self.needed() {
            if self.key(set, way, ask)?.2 == *key {
                return self.way(set, way, ask.threads, ask).map(drop);
            }
        }
        Err(Error::Internal(format!("chart {} does not need this transport of {}", self.chart.name, key.system)))
    }

    fn at(&self, ask: &Carry) -> Result<ChartIntegrals> {
        let needed: Vec<(usize, usize)> = self.needed().into_iter().collect();
        let threads = ask.threads.max(1);
        let at_once = threads.min(needed.len()).max(1);
        let carried = parallel(at_once, needed.len(), |i| self.way(needed[i].0, needed[i].1, threads / at_once, ask));
        let carried = carried.into_iter().collect::<Result<Vec<_>>>()?;
        let found: HashMap<(usize, usize), &Integrals> = needed.iter().copied().zip(carried.iter().map(Arc::as_ref)).collect();

        let masters = self.chart.masters.len();
        let bits = crate::common::WORKING_BITS;
        // An integral that is calculated from others needs the digits of all of them.
        let digits = |way: usize| needs::digits(&self.chart.ways[way].system, ask.digits);
        let most = needed.iter().map(|(_, way)| digits(*way)).max().unwrap_or(ask.digits);
        let of = |master: usize| self.chart.integrals.iter().filter_map(|list| list[master].map(|(way, _)| digits(way))).max();
        let mut out = ChartIntegrals {
            values: vec![vec![Complex::new(bits); LANES * self.chart.eps.len()]; masters],
            errors: vec![vec![MISSING; LANES * self.chart.eps.len()]; masters],
            digits: (0..masters).map(|master| of(master).unwrap_or(most)).collect(),
            reports: carried.iter().map(|c| c.report.clone()).collect(),
        };
        for (set, list) in self.chart.integrals.iter().enumerate() {
            for (master, place) in list.iter().enumerate() {
                let Some((way, integral)) = place else { continue };
                let from = found[&(set, *way)];
                for lane in 0..LANES {
                    out.values[master][LANES * set + lane] = from.values[*integral][lane].clone();
                    out.errors[master][LANES * set + lane] = from.errors[*integral][lane];
                }
            }
            if let Some(rewriting) = &self.rewriting {
                let eps = self.shared.eps[&self.chart.eps[set]].iter().map(|e| fraction(e)).collect::<Result<Vec<_>>>()?;
                let ways: Vec<Option<usize>> = list.iter().map(|p| p.map(|(way, _)| way)).collect();
                rewriting.apply(ask.event, &eps, &ways, LANES * set, &mut out)?;
            }
        }
        Ok(out)
    }

    fn along(&self, line: &Along) -> Result<usize> {
        self.needed().into_iter().map(|(set, way)| self.way_along(set, way, line)).sum()
    }
}
