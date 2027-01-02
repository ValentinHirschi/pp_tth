//! Version 2 of a node: every different integral once.
//!
//! Many systems hold the same integral. A *slot* is one integral as a function of the five
//! invariants in the order of the event. The index ([`Slots`]), one file for all nodes, says
//! which slot stands at each place of each way. The node holds for every slot one value, its
//! stated error and its spread: how far the other copies of the same integral were from it.
//! The layout is in `FORMAT.md`. Only [`crate::node`] uses this module to read and write.
use crate::charts::Placement;
use crate::error::{Error, Result, at, data};
use crate::node::{Head, LANES, Number, Values, digits, error_bytes, upwards};
use crate::system::{Index, digest_of_masters};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

pub const FORMAT: &str = "pp_tth-node-2";
pub const SLOTS: &str = "pp_tth-slots-1";
pub(crate) const MAGIC: &[u8; 8] = b"PPTTHND2";
/// Folder of the indices in the data folder.
pub const FOLDER: &str = "slots";
const LARGEST_SLOTS: usize = 1 << 26;
const LARGEST_BLOCK: usize = 1 << 28;
/// Two copies further apart than this, and than a thousand times their stated errors, are not
/// the same integral: the index is wrong, or a value is.
const OTHER_INTEGRAL: f64 = 1e-12;
/// Stated errors may be this much too small before the writer speaks of it.
const ALLOWED: f64 = 3.0;

/// The index: the slot of every integral of every way.
#[derive(Debug, Clone, PartialEq)]
pub struct Slots {
    pub mh2_over_mt2: String,
    /// Number of slots.
    pub slots: usize,
    /// Digest of the lists of integrals, and the slots in their order.
    ways: BTreeMap<(String, Placement), (String, Vec<u16>)>,
    /// BLAKE3 of the unpacked file, which a node names.
    pub digest: String,
}

#[derive(Serialize, Deserialize)]
struct SlotsHead {
    format: String,
    mh2_over_mt2: String,
    slots: usize,
    ways: Vec<SlotsWay>,
}

#[derive(Serialize, Deserialize)]
struct SlotsWay {
    system: String,
    placement: Placement,
    masters: usize,
    functions: String,
}

impl Slots {
    /// From the lists of integrals of the ways with the slot of each integral.
    pub fn new(mh2_over_mt2: &str, ways: &[(&str, Placement, &[Index], Vec<u16>)]) -> Result<Self> {
        let mut all = Self { mh2_over_mt2: mh2_over_mt2.into(), slots: 0, ways: BTreeMap::new(), digest: String::new() };
        for (system, placement, masters, slots) in ways {
            if masters.len() != slots.len() {
                return Err(Error::Input(format!("index: {system} has not one slot for each integral")));
            }
            all.slots = slots.iter().map(|s| usize::from(*s) + 1).fold(all.slots, usize::max);
            if all.ways.insert(((*system).to_owned(), *placement), (digest_of_masters(masters), slots.clone())).is_some() {
                return Err(Error::Input(format!("index: {system} is there twice")));
            }
        }
        Self::from_bytes(&all.to_bytes())
    }

    /// From the unpacked file.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let end = bytes.iter().position(|b| *b == b'\n').ok_or_else(|| data("index: no head"))?;
        let head: SlotsHead = serde_json::from_slice(&bytes[..end]).map_err(|e| data(format!("index: {e}")))?;
        let (pairs, rest) = bytes[end + 1..].as_chunks::<2>();
        let all: Vec<u16> = pairs.iter().map(|b| u16::from_le_bytes(*b)).collect();
        let places = head.ways.iter().try_fold(0usize, |n, w| n.checked_add(w.masters));
        if head.format != SLOTS || !rest.is_empty() || places != Some(all.len()) || all.iter().any(|s| usize::from(*s) >= head.slots) {
            return Err(data("index: other format or cut short"));
        }
        let (mut ways, mut start) = (BTreeMap::new(), 0);
        for w in head.ways {
            let slots = all[start..start + w.masters].to_vec();
            start += w.masters;
            if ways.insert((w.system, w.placement), (w.functions, slots)).is_some() {
                return Err(data("index: a way is there twice"));
            }
        }
        Ok(Self { mh2_over_mt2: head.mh2_over_mt2, slots: head.slots, ways, digest: blake3::hash(bytes).to_hex().to_string() })
    }

    /// The ways stand in the order of their names, so the same index has the same digest.
    fn to_bytes(&self) -> Vec<u8> {
        let mut ways: Vec<_> = self.ways.iter().collect();
        ways.sort_by_key(|((system, placement), _)| (system, placement.name()));
        let way = |((system, placement), (functions, slots)): &(&(String, Placement), &(String, Vec<u16>))| SlotsWay {
            system: system.clone(),
            placement: *placement,
            masters: slots.len(),
            functions: functions.clone(),
        };
        let head = SlotsHead { format: SLOTS.into(), mh2_over_mt2: self.mh2_over_mt2.clone(), slots: self.slots, ways: ways.iter().map(way).collect() };
        let mut bytes = serde_json::to_vec(&head).expect("plain data");
        bytes.push(b'\n');
        bytes.extend(ways.iter().flat_map(|(_, (_, s))| s).flat_map(|s| s.to_le_bytes()));
        bytes
    }

    /// Reads a packed file.
    pub fn read(path: &Path) -> Result<Self> {
        let damaged = |why: String| data(format!("{}: {why}", path.display()));
        let packed = std::fs::read(path).map_err(at(path))?;
        let bytes = zstd::bulk::decompress(&packed, LARGEST_SLOTS).map_err(|e| damaged(format!("does not unpack: {e}")))?;
        Self::from_bytes(&bytes).map_err(|e| damaged(e.to_string()))
    }

    /// Writes the index into the data folder, under the name that nodes look for.
    pub fn write(&self, directory: &Path) -> Result<PathBuf> {
        let bytes = self.to_bytes();
        let digest = blake3::hash(&bytes).to_hex().to_string();
        let path = directory.join(FOLDER).join(file_name(&digest));
        crate::place::write_whole(&path, &zstd::bulk::compress(&bytes, 19).map_err(at(&path))?)?;
        Ok(path)
    }

    /// The slots of a way, if it is in the index with this list of integrals.
    pub fn way(&self, system: &str, placement: Placement, functions: &str) -> Option<&[u16]> {
        let (there, slots) = self.ways.get(&(system.to_owned(), placement))?;
        (there == functions).then_some(slots)
    }

    /// All indices of the data folder in which a node stands or will stand.
    pub fn near(node: &Path) -> Result<Vec<Self>> {
        let Some(folder) = folders(node).find(|f| f.is_dir()) else { return Ok(vec![]) };
        let list = std::fs::read_dir(&folder).map_err(at(&folder))?;
        let mut files: Vec<PathBuf> = list.flatten().map(|f| f.path()).collect();
        files.retain(|p| p.file_name().is_some_and(|n| n.to_str().is_some_and(|n| n.ends_with(".slots.zst") && !n.starts_with('.'))));
        files.sort();
        files.iter().map(|p| Self::read(p)).collect()
    }

    /// The index that a node names.
    fn of(node: &Path, digest: &str) -> Result<Self> {
        if digest.len() != 64 || !digest.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(data(format!("{}: names no index", node.display())));
        }
        let name = file_name(digest);
        let Some(path) = folders(node).map(|f| f.join(&name)).find(|p| p.is_file()) else {
            return Err(data(format!("{}: its index {FOLDER}/{name} is not in the data folder", node.display())));
        };
        let found = Self::read(&path)?;
        if found.digest != digest {
            return Err(data(format!("{}: is not the index that {} names", path.display(), node.display())));
        }
        Ok(found)
    }
}

fn file_name(digest: &str) -> String {
    format!("{}.slots.zst", &digest[..16])
}

/// `slots/` beside `nodes/`: a node lies in `nodes/`, in `nodes/grown/`, or in a folder of an
/// unfinished installation in one of them.
fn folders(node: &Path) -> impl Iterator<Item = PathBuf> {
    let whole = std::path::absolute(node).unwrap_or_else(|_| node.to_owned());
    whole.ancestors().skip(1).take(4).map(|a| a.join(FOLDER)).collect::<Vec<_>>().into_iter()
}

/// The data folder in which a node stands or will stand, if it has an index.
pub fn data_folder(node: &Path) -> Option<PathBuf> {
    folders(node).find(|f| f.is_dir())?.parent().map(Path::to_owned)
}

/// A transport whose results were offered to the writer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct Source {
    system: String,
    placement: Placement,
    eps: String,
    from: Option<String>,
    hops: u32,
}

/// A way that can be read: all its integrals are there.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct Way {
    system: String,
    placement: Placement,
    eps: String,
    from: Option<String>,
    hops: u32,
    digits: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct Block {
    eps: String,
    slots: usize,
    offset: u64,
    bytes: u64,
    blake3: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct HeadOnce {
    format: String,
    name: String,
    invariants: [String; 5],
    mh2_over_mt2: String,
    #[serde(rename = "energy_GeV")]
    energy_gev: f64,
    bits: usize,
    eps: BTreeMap<String, Vec<String>>,
    made_by: String,
    index: String,
    sources: Vec<Source>,
    ways: Vec<Way>,
    blocks: Vec<Block>,
}

/// A block, unpacked. It stays in memory once it was read.
#[derive(Debug)]
struct Table {
    size: usize,
    slots: Vec<u16>,
    bytes: Vec<u8>,
}

/// One slot in a block.
struct Row<'a> {
    source: usize,
    numbers: &'a [u8],
    stated: [f32; LANES],
    spread: f32,
}

impl Table {
    /// Bytes of a slot: number, source, copies, values, stated errors, spread.
    fn row(size: usize) -> usize {
        3 * 2 + 2 * LANES * size + 4 * LANES + 4
    }

    fn new(packed: &[u8], count: usize, bits: usize, sources: usize) -> Result<Self> {
        let size = bits / 8 + 3;
        let whole = count.checked_mul(Self::row(size)).filter(|n| *n <= LARGEST_BLOCK).ok_or_else(|| data("a block is too long"))?;
        let bytes = zstd::bulk::decompress(packed, whole).map_err(|e| data(format!("a block does not unpack: {e}")))?;
        if bytes.len() != whole {
            return Err(data("a block has the wrong length"));
        }
        let slots: Vec<u16> = bytes[..2 * count].chunks_exact(2).map(|b| u16::from_le_bytes([b[0], b[1]])).collect();
        let table = Self { size, slots, bytes };
        let good = table.slots.is_sorted_by(|a, b| a < b) && (0..count).map(|i| table.at(i)).all(|r| r.source < sources && r.stated.iter().chain([&r.spread]).all(|e| e.is_finite() && *e >= 0.0));
        if good { Ok(table) } else { Err(data("a block is damaged")) }
    }

    fn at(&self, i: usize) -> Row<'_> {
        let (n, b) = (self.slots.len(), &self.bytes);
        let (values, size) = (6 * n, 2 * LANES * self.size);
        let errors = values + n * size;
        let float = |k: usize| f32::from_le_bytes([b[k], b[k + 1], b[k + 2], b[k + 3]]);
        Row {
            source: u16::from_le_bytes([b[2 * (n + i)], b[2 * (n + i) + 1]]).into(),
            numbers: &b[values + i * size..values + (i + 1) * size],
            stated: std::array::from_fn(|l| float(errors + 4 * (LANES * i + l))),
            spread: float(errors + 4 * (LANES * n + i)),
        }
    }

    fn find(&self, slot: u16) -> Option<Row<'_>> {
        self.slots.binary_search(&slot).ok().map(|i| self.at(i))
    }
}

impl Row<'_> {
    /// What a chart receives: never below the stated error of the value, never below the spread.
    fn errors(&self) -> [f32; LANES] {
        self.stated.map(|e| e.max(self.spread))
    }
}

/// What a node of version 2 has besides its head in the form that all versions share.
#[derive(Debug)]
pub(crate) struct Once {
    index: Slots,
    bits: usize,
    sources: Vec<Source>,
    blocks: Vec<Block>,
    kept: Vec<OnceLock<std::result::Result<Arc<Table>, String>>>,
}

impl Once {
    /// From the text of the head. `size` is that of all blocks together.
    pub fn open(path: &Path, text: &[u8], size: u64) -> Result<(Head, Self)> {
        let damaged = |why: &str| data(format!("{}: {why}", path.display()));
        let head: HeadOnce = serde_json::from_slice(text).map_err(|e| damaged(&e.to_string()))?;
        let index = Slots::of(path, &head.index)?;
        let fits = head.format == FORMAT
            && index.mh2_over_mt2 == head.mh2_over_mt2
            && head.blocks.iter().enumerate().all(|(i, b)| {
                head.eps.contains_key(&b.eps)
                    && b.slots <= index.slots
                    && b.offset.checked_add(b.bytes).is_some_and(|e| e <= size)
                    && head.blocks[..i].iter().all(|c| c.eps != b.eps)
            });
        if !fits {
            return Err(damaged("the head does not fit the file"));
        }
        let mut ways = vec![];
        for w in head.ways {
            let block = head.blocks.iter().find(|b| b.eps == w.eps).ok_or_else(|| damaged("a way without its block"))?;
            let key = (w.system, w.placement);
            let Some((functions, slots)) = index.ways.get(&key) else { return Err(damaged(&format!("the way {} is not in the index", key.0))) };
            // A way has no block of its own. This names its values as the digest of a block does.
            let own = blake3::hash(format!("{} {} {} {:?}", block.blake3, index.digest, key.0, key.1).as_bytes()).to_hex().to_string();
            let (functions, masters) = (functions.clone(), slots.len());
            let (from, hops, digits, offset, bytes) = (w.from, w.hops, w.digits, block.offset, block.bytes);
            ways.push(crate::node::Entry { system: key.0, placement: key.1, eps: w.eps, masters, functions, from, hops, digits, offset, bytes, blake3: own });
        }
        let once = Self { index, bits: head.bits, sources: head.sources, kept: head.blocks.iter().map(|_| OnceLock::new()).collect(), blocks: head.blocks };
        let HeadOnce { format, name, invariants, mh2_over_mt2, energy_gev, bits, eps, made_by, .. } = head;
        Ok((Head { format, name, invariants, mh2_over_mt2, energy_gev, bits, eps, made_by, ways }, once))
    }

    fn table(&self, eps: &str, read: impl Fn(u64, u64) -> Result<Vec<u8>>) -> Result<Option<Arc<Table>>> {
        let Some(i) = self.blocks.iter().position(|b| b.eps == eps) else { return Ok(None) };
        let block = &self.blocks[i];
        let load = || {
            let packed = read(block.offset, block.bytes)?;
            if blake3::hash(&packed).to_hex().as_str() != block.blake3 {
                return Err(data(format!("the block {eps} is damaged")));
            }
            Table::new(&packed, block.slots, self.bits, self.sources.len()).map(Arc::new)
        };
        self.kept[i].get_or_init(|| load().map_err(|e| e.to_string())).clone().map(Some).map_err(data)
    }

    /// The integrals of a way in the order of `masters`, or an error that names the first one
    /// that is not there.
    pub fn values(&self, (system, placement, eps): (&str, Placement, &str), masters: &[Index], read: impl Fn(u64, u64) -> Result<Vec<u8>>) -> Result<Values> {
        let slots = self.index.way(system, placement, &digest_of_masters(masters)).ok_or_else(|| data(format!("{system} is not in the index with these integrals")))?;
        let table = self.table(eps, read)?;
        let mut out = Values { numbers: vec![], relative_errors: vec![] };
        for (slot, master) in slots.iter().zip(masters) {
            let row = table.as_ref().and_then(|t| t.find(*slot));
            let row = row.ok_or_else(|| data(format!("the integral {master:?} of {system} ({placement:?}, {eps}) is not in this stored point")))?;
            let size = self.bits / 8 + 3;
            let numbers = row.numbers.chunks_exact(size).map(Number::read).collect::<Result<Vec<_>>>()?;
            let mut numbers = numbers.into_iter();
            let mut next = || numbers.next().expect("sixteen numbers in a row");
            out.numbers.push(std::array::from_fn(|_| [next(), next()]));
            out.relative_errors.push(row.errors());
        }
        Ok(out)
    }

    /// Every block and every way: digests, form, and that the head says of it what is there.
    pub fn check(&self, head: &Head, read: impl Fn(u64, u64) -> Result<Vec<u8>>) -> Result<()> {
        for block in &self.blocks {
            let table = self.table(&block.eps, &read)?.expect("one of the blocks");
            let size = self.bits / 8 + 3;
            for i in 0..table.slots.len() {
                table.at(i).numbers.chunks_exact(size).try_for_each(|n| Number::read(n).map(drop))?;
            }
        }
        for w in &head.ways {
            let table = self.table(&w.eps, &read)?;
            let slots = self.index.way(&w.system, w.placement, &w.functions).expect("taken from the index");
            let rows: Option<Vec<Row<'_>>> = slots.iter().map(|s| table.as_ref()?.find(*s)).collect();
            let Some(rows) = rows else { return Err(data(format!("the way {} ({}) is not complete", w.system, w.eps))) };
            let (hops, worst) = summary(rows.iter().map(|r| (&self.sources[r.source], r.errors())));
            if digits(worst) != w.digits || hops.map_or(0, |s| s.hops) != w.hops {
                return Err(data(format!("the head states other errors for {} ({})", w.system, w.eps)));
            }
        }
        Ok(())
    }
}

/// The source that was carried most often, and the largest error.
fn summary<'a>(rows: impl Iterator<Item = (&'a Source, [f32; LANES])>) -> (Option<&'a Source>, f32) {
    rows.fold((None, 0f32), |(most, worst), (source, errors)| {
        let more = most.is_none_or(|m: &Source| source.hops > m.hops);
        (if more { Some(source) } else { most }, errors.into_iter().fold(worst, f32::max))
    })
}

/// One way as it was given to the writer.
pub(crate) struct Offered {
    pub system: String,
    pub placement: Placement,
    pub eps: String,
    pub masters: Vec<Index>,
    pub from: Option<String>,
    pub hops: u32,
    /// Numbers and errors as in a block of version 1.
    pub bytes: Vec<u8>,
}

/// Integrals of one way that are further from the copies taken than both stated errors allow.
#[derive(Debug, Clone, PartialEq)]
pub struct Disagreement {
    /// System, placement and set of eps.
    pub way: String,
    /// How many of its integrals.
    pub integrals: usize,
    /// In how many of them at least two families of systems agree against it.
    pub outvoted: usize,
    /// The worst of them: the integral here, the way whose copy was taken, the integral there.
    pub integral: Index,
    pub other: String,
    pub other_integral: Index,
    /// Relative distance of the two, and the sum of their stated errors.
    pub distance: f64,
    pub stated: f64,
}

/// What the writer saw when it compared the copies. To print it is the test of a new point.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Report {
    /// Integrals of all ways together.
    pub places: usize,
    /// Different ones, for each set of eps.
    pub integrals: usize,
    /// Of these, with copies from at least two ways.
    pub compared: usize,
    /// Of these, with a copy that is further from the one taken than three times both errors.
    pub disagree: usize,
    /// Largest relative distance between two copies.
    pub largest: f64,
    /// By way, the most integrals first.
    pub disagreements: Vec<Disagreement>,
    /// Every one of the integrals that disagree, in words, by set of eps and slot.
    pub disputed: Vec<String>,
}

impl std::fmt::Display for Report {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "{} places hold {} different integrals; {} of them come from two or more ways.", self.places, self.integrals, self.compared)?;
        writeln!(f, "Largest relative distance between two copies: {:.1e}.", self.largest)?;
        if self.disagree == 0 {
            return write!(f, "All copies agree within three times their stated errors.");
        }
        writeln!(f, "{} integrals do NOT agree within three times their stated errors. The systems that differ from the copy taken:", self.disagree)?;
        writeln!(f, "  {:<20} {:>4} {:>9} {:>8} {:>10} {:>10}  worst case", "system", "ways", "integrals", "outvoted", "distance", "stated")?;
        let mut systems: BTreeMap<&str, Vec<&Disagreement>> = BTreeMap::new();
        for d in &self.disagreements {
            systems.entry(d.way.split(' ').next().unwrap_or_default()).or_default().push(d);
        }
        let worst = |all: &[&Disagreement]| all.iter().copied().cloned().max_by(|a, b| a.distance.total_cmp(&b.distance)).expect("one or more");
        let mut lines: Vec<_> = systems.into_iter().map(|(name, all)| (name, worst(&all), all)).collect();
        lines.sort_by(|a, b| b.1.distance.total_cmp(&a.1.distance));
        for (name, d, all) in lines {
            let (integrals, outvoted) = all.iter().fold((0, 0), |(a, b), d| (a + d.integrals, b + d.outvoted));
            writeln!(f, "  {name:<20} {:>4} {integrals:>9} {outvoted:>8} {:>10.1e} {:>10.1e}  {} {:?} against {} {:?}", all.len(), d.distance, d.stated, d.way, d.integral, d.other, d.other_integral)?;
        }
        write!(f, "outvoted: at least two other families agree against it. Else only two families have the integral, and either can be wrong.\nEvery chart receives an error that covers these distances.")
    }
}

const WORDS: usize = 6;

/// `|x|` in units of `2^(top + 1)` as a binary fraction of 384 bits.
fn fixed(x: &Number, top: i32) -> [u64; WORDS] {
    let mut out = [0; WORDS];
    if x.is_zero() {
        return out;
    }
    let shift = (top + 1 - i32::from(x.exponent)) as usize;
    let lowest = (64 * WORDS) as i64 - shift as i64 - 8 * x.mantissa.len() as i64;
    for (i, byte) in x.mantissa.iter().enumerate() {
        let place = lowest + 8 * i as i64;
        for (bit, set) in (0..8).map(|b| (place + b, byte >> b & 1 == 1)) {
            if set && bit >= 0 {
                out[bit as usize / 64] |= 1 << (bit % 64);
            }
        }
    }
    out
}

fn to_f64(x: &[u64; WORDS]) -> f64 {
    x.iter().fold(0.0, |sum, w| (sum + *w as f64) / 2f64.powi(64))
}

/// A complex number on a scale that it shares with the others it is compared with.
type Scaled = [(bool, [u64; WORDS], f64); 2];

/// Different copies of one number, in units of `2^(top + 1)` of the largest part of all.
fn scaled(copies: &[&[Number; 2]]) -> Vec<Scaled> {
    let all = copies.iter().copied().flatten();
    let top = all.filter(|x| !x.is_zero()).map(|x| i32::from(x.exponent)).max().unwrap_or(0);
    let part = |x: &Number| {
        let words = fixed(x, top);
        (x.negative, words, to_f64(&words))
    };
    copies.iter().map(|c| c.each_ref().map(part)).collect()
}

fn difference((minus, a, _): &(bool, [u64; WORDS], f64), (other, b, _): &(bool, [u64; WORDS], f64)) -> f64 {
    let (mut x, mut y) = (*a, *b);
    if minus != other {
        let mut carry = false;
        for (x, y) in x.iter_mut().zip(y) {
            let (s, c) = x.overflowing_add(y);
            let (s, d) = s.overflowing_add(carry as u64);
            (*x, carry) = (s, c || d);
        }
        return to_f64(&x);
    }
    if x.iter().rev().lt(y.iter().rev()) {
        std::mem::swap(&mut x, &mut y);
    }
    let mut borrow = false;
    for (x, y) in x.iter_mut().zip(y) {
        let (s, c) = x.overflowing_sub(y);
        let (s, d) = s.overflowing_sub(borrow as u64);
        (*x, borrow) = (s, c || d);
    }
    to_f64(&x)
}

/// Relative distance of two complex numbers: the larger of real and imaginary part, over the
/// largest part of both.
fn distance(a: &Scaled, b: &Scaled) -> f64 {
    let size = a.iter().chain(b).map(|x| x.2).fold(0.0, f64::max);
    if size == 0.0 { 0.0 } else { difference(&a[0], &b[0]).max(difference(&a[1], &b[1])) / size }
}

/// Relative distance of two complex numbers, exact far below their last digits.
pub fn relative_distance(a: &[Number; 2], b: &[Number; 2]) -> f64 {
    let both = scaled(&[a, b]);
    distance(&both[0], &both[1])
}

/// A copy of an integral.
struct Copy<'a> {
    way: usize,
    place: usize,
    bytes: &'a [u8],
    numbers: Vec<[Number; 2]>,
    stated: [f32; LANES],
}

/// Systems of one family start from the same calculation and are no independent witnesses.
fn family(system: &str) -> &str {
    system.split(['.', '-']).next().unwrap_or(system)
}

fn largest(x: &[f32; LANES]) -> f64 {
    x.iter().copied().fold(0f32, f32::max).into()
}

/// The copy to take. Families of systems vote: for every copy each other family gives the
/// smallest distance to one of its copies beyond the stated error of that one, the own family
/// gives nothing; the middle vote counts, or the stated error if it is larger. So neither a
/// stated error that is far too small nor one bad copy decides.
fn taken(copies: &[Copy], ways: &[Offered], apart: &[Vec<[f64; LANES]>]) -> usize {
    let mut families: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (j, c) in copies.iter().enumerate() {
        families.entry(family(&ways[c.way].system)).or_default().push(j);
    }
    let judged = |i: usize| {
        let worst = (0..LANES).map(|l| {
            let vote = |members: &Vec<usize>| {
                let beyond = members.iter().map(|j| (apart[i][*j][l] - f64::from(copies[*j].stated[l])).max(0.0));
                if members.contains(&i) { 0.0 } else { beyond.fold(f64::INFINITY, f64::min) }
            };
            let mut votes: Vec<f64> = families.values().map(vote).collect();
            votes.sort_by(f64::total_cmp);
            votes[votes.len() / 2].max(copies[i].stated[l].into())
        });
        (worst.fold(0.0, f64::max), largest(&copies[i].stated))
    };
    let judged: Vec<(f64, f64)> = (0..copies.len()).map(judged).collect();
    let order = |a: &usize, b: &usize| judged[*a].0.total_cmp(&judged[*b].0).then(judged[*a].1.total_cmp(&judged[*b].1)).then(a.cmp(b));
    (0..copies.len()).min_by(order).expect("at least one copy")
}

/// The whole file of version 2 from the ways of a node, and what the copies said of each other.
pub(crate) fn file(head: &Head, ways: &[Offered], index: &Slots, level: i32) -> Result<(Vec<u8>, Report)> {
    let bad = |why: String| Error::Input(format!("node {}: {why}", head.name));
    if index.mh2_over_mt2 != head.mh2_over_mt2 {
        return Err(bad("the index belongs to another ratio of the masses".into()));
    }
    if ways.len() > usize::from(u16::MAX) {
        return Err(bad("too many ways".into()));
    }
    let size = head.bits / 8 + 3;
    let row = 2 * LANES * size;
    let label = |w: &Offered| format!("{} {:?} {}", w.system, w.placement, w.eps);
    // Where the copies of every slot stand, for each set of eps.
    let mut places: BTreeMap<&str, BTreeMap<u16, Vec<(usize, usize)>>> = BTreeMap::new();
    for (n, w) in ways.iter().enumerate() {
        let slots = index.way(&w.system, w.placement, &digest_of_masters(&w.masters)).ok_or_else(|| bad(format!("the index has not {} with these integrals", w.system)))?;
        for (i, slot) in slots.iter().enumerate() {
            places.entry(&w.eps).or_default().entry(*slot).or_default().push((n, i));
        }
    }
    let sources: Vec<Source> = ways.iter().map(|w| Source { system: w.system.clone(), placement: w.placement, eps: w.eps.clone(), from: w.from.clone(), hops: w.hops }).collect();
    let mut report = Report { places: ways.iter().map(|w| w.masters.len()).sum(), ..Default::default() };
    let mut told: HashMap<usize, Disagreement> = HashMap::new();
    let (mut blocks, mut list, mut entries) = (vec![], vec![], vec![]);
    for (eps, slots) in &places {
        let n = slots.len();
        let (mut numbers, mut origin, mut count, mut values, mut stated, mut spreads) = (vec![], vec![], vec![], vec![], vec![], vec![]);
        let mut errors: HashMap<u16, (usize, [f32; LANES])> = HashMap::new();
        for (slot, all) in slots {
            let copy = |(way, place): &(usize, usize)| -> Result<Copy> {
                let w = &ways[*way];
                let bytes = &w.bytes[place * row..(place + 1) * row];
                let parts = bytes.chunks_exact(size).map(Number::read).collect::<Result<Vec<_>>>()?;
                let at = w.masters.len() * row + 4 * LANES * place;
                let stated = error_bytes(&w.bytes[at..at + 4 * LANES]);
                Ok(Copy { way: *way, place: *place, bytes, numbers: parts.chunks_exact(2).map(|p| [p[0].clone(), p[1].clone()]).collect(), stated })
            };
            let copies = all.iter().map(copy).collect::<Result<Vec<_>>>()?;
            let scaled: [Vec<Scaled>; LANES] = std::array::from_fn(|l| scaled(&copies.iter().map(|c| &c.numbers[l]).collect::<Vec<_>>()));
            let apart = |i: usize, j: usize| -> [f64; LANES] {
                if copies[i].bytes == copies[j].bytes { [0.0; LANES] } else { std::array::from_fn(|l| distance(&scaled[l][i], &scaled[l][j])) }
            };
            let mut table = vec![vec![[0.0; LANES]; copies.len()]; copies.len()];
            for i in 0..copies.len() {
                for j in 0..i {
                    table[i][j] = apart(i, j);
                    table[j][i] = table[i][j];
                    for (l, d) in table[i][j].into_iter().enumerate() {
                        let (a, b) = (&copies[i], &copies[j]);
                        if d > OTHER_INTEGRAL && d > 1e3 * f64::from(a.stated[l] + b.stated[l]) {
                            let (v, w) = (&ways[a.way], &ways[b.way]);
                            return Err(bad(format!(
                                "{} {:?} and {} {:?} should be the same integral, but are {d:.1e} apart. The index or a value is wrong; nothing was written",
                                label(v), v.masters[a.place], label(w), w.masters[b.place]
                            )));
                        }
                    }
                }
            }
            let best = taken(&copies, ways, &table);
            let chosen = &copies[best];
            // Between any two copies, also those that were outvoted: votes choose the value only.
            let spread = table.iter().flatten().flatten().copied().fold(0.0, f64::max);
            report.integrals += 1;
            report.compared += (copies.len() > 1) as usize;
            report.largest = report.largest.max(spread);
            // Who is further away than the errors allow, and how many families are not.
            let beyond = |j: usize| {
                let over = |l: usize| table[best][j][l] > ALLOWED * f64::from(chosen.stated[l] + copies[j].stated[l]);
                (0..LANES).filter(|l| over(*l)).max_by(|a, b| table[best][j][*a].total_cmp(&table[best][j][*b]))
            };
            let far: Vec<(usize, usize)> = (0..copies.len()).filter_map(|j| Some((j, beyond(j)?))).collect();
            report.disagree += !far.is_empty() as usize;
            if !far.is_empty() {
                let name = |c: &Copy| format!("{} {:?}", label(&ways[c.way]), ways[c.way].masters[c.place]);
                let others: Vec<String> = far.iter().map(|(j, l)| format!("{} ({:.1e})", name(&copies[*j]), table[best][*j][*l])).collect();
                report.disputed.push(format!("slot {slot}, error {spread:.1e}: {} taken, not {}", name(chosen), others.join(", ")));
            }
            let near: BTreeSet<&str> = (0..copies.len()).filter(|j| far.iter().all(|f| f.0 != *j)).map(|j| family(&ways[copies[j].way].system)).collect();
            for (j, l) in far {
                let (w, t) = (&ways[copies[j].way], &ways[chosen.way]);
                let d = table[best][j][l];
                let entry = told.entry(copies[j].way).or_insert_with(|| Disagreement {
                    way: label(w), integrals: 0, outvoted: 0, integral: [0; 11], other: String::new(), other_integral: [0; 11], distance: 0.0, stated: 0.0,
                });
                entry.integrals += 1;
                entry.outvoted += (near.len() > 1) as usize;
                if d > entry.distance {
                    (entry.distance, entry.stated) = (d, (chosen.stated[l] + copies[j].stated[l]).into());
                    (entry.integral, entry.other, entry.other_integral) = (w.masters[copies[j].place], label(t), t.masters[chosen.place]);
                }
            }
            let spread = upwards(spread);
            numbers.extend(slot.to_le_bytes());
            origin.extend((chosen.way as u16).to_le_bytes());
            count.extend((copies.len() as u16).to_le_bytes());
            values.extend(chosen.bytes);
            stated.extend(chosen.stated.iter().flat_map(|e| e.to_le_bytes()));
            spreads.extend(spread.to_le_bytes());
            errors.insert(*slot, (chosen.way, chosen.stated.map(|e| e.max(spread))));
        }
        let packed = zstd::bulk::compress(&[numbers, origin, count, values, stated, spreads].concat(), level).map_err(|e| bad(e.to_string()))?;
        list.push(Block { eps: (*eps).into(), slots: n, offset: blocks.len() as u64, bytes: packed.len() as u64, blake3: blake3::hash(&packed).to_hex().to_string() });
        blocks.extend(packed);
        // Every way that is complete can be read, also one that was not given.
        for ((system, placement), (_, slots)) in &index.ways {
            let rows: Option<Vec<_>> = slots.iter().map(|s| errors.get(s).map(|(way, e)| (&sources[*way], *e))).collect();
            let Some(rows) = rows else { continue };
            let (most, worst) = summary(rows.into_iter());
            let (from, hops) = most.map_or((None, 0), |s| (s.from.clone(), s.hops));
            entries.push(Way { system: system.clone(), placement: *placement, eps: (*eps).into(), from, hops, digits: digits(worst) });
        }
    }
    report.disagreements = told.into_values().collect();
    report.disagreements.sort_by(|a, b| b.integrals.cmp(&a.integrals).then_with(|| a.way.cmp(&b.way)));
    let head = HeadOnce {
        format: FORMAT.into(),
        name: head.name.clone(),
        invariants: head.invariants.clone(),
        mh2_over_mt2: head.mh2_over_mt2.clone(),
        energy_gev: head.energy_gev,
        bits: head.bits,
        eps: head.eps.clone(),
        made_by: head.made_by.clone(),
        index: index.digest.clone(),
        sources,
        ways: entries,
        blocks: list,
    };
    let text = serde_json::to_vec(&head).map_err(|e| bad(e.to_string()))?;
    Ok((crate::node::whole(MAGIC, &text, &blocks)?, report))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distance_of_numbers() {
        let x = |t: &str| Number::from_hexadecimal(t, 168).unwrap();
        let far = |a: [&str; 2], b: [&str; 2]| relative_distance(&a.map(x), &b.map(x));
        assert_eq!(far(["1", "0"], ["1", "0"]), 0.0);
        assert_eq!(far(["0", "0"], ["0", "0"]), 0.0);
        assert_eq!(far(["4", "0"], ["3", "0"]), 0.25);
        assert_eq!(far(["4", "0"], ["-4", "0"]), 2.0);
        assert_eq!(far(["4", "1"], ["4", "0"]), 0.25);
        assert_eq!(far(["1@90", "0"], ["1.0000000000000000000000001@90", "0"]), 16f64.powi(-25));
        // Borrow through all words, and numbers of very different size.
        assert_eq!(far(["1", "0"], ["0.ffffffffffffffffffffffffffffffffffffffffff", "0"]), 2f64.powi(-168));
        assert_eq!(far(["1", "0"], ["1@-200", "0"]), 1.0);
        // A third copy far larger than both changes nothing.
        let three = scaled(&[&["1@30", "0"].map(x), &["4", "0"].map(x), &["3", "0"].map(x)]);
        assert_eq!(distance(&three[1], &three[2]), 0.25);
    }
}
