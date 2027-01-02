//! `NAME.node`: the integrals of many ways at one point of phase space.
//!
//! Layout: `PPTTHND1`, length of the head (u32), head (JSON), BLAKE3 of the head (32
//! bytes), then one block (a zstd frame) for each way and set of eps. All numbers are
//! little-endian. An unpacked block holds `masters x 8` complex numbers and then
//! `masters x 8` relative errors (f32). A real number is an exponent (i16), a sign (0, 1)
//! and a mantissa `m` of `bits` bits: `+-m * 2^(exponent - bits)`, highest bit set, or all
//! bytes zero for zero.
//!
//! This is version 1. Version 2 ([`crate::once`]) holds every different integral once. Here
//! both are read and written; nothing outside sees which one a file has.
use crate::charts::Placement;
use crate::error::{Error, Result, at, data};
use crate::once::{self, Offered, Once, Report, Slots};
use crate::place::write_whole;
use crate::system::{Index, digest_of_masters};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

pub const FORMAT: &str = "pp_tth-node-1";
/// Values of eps in a set.
pub const LANES: usize = 8;
const MAGIC: &[u8; 8] = b"PPTTHND1";
const LARGEST_HEAD: usize = 1 << 26;
const LARGEST_BLOCK: usize = 1 << 28;

/// A real binary number with the precision of its node.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Number {
    pub negative: bool,
    /// The modulus is below `2^exponent` and not below half of it.
    pub exponent: i16,
    /// Little-endian, highest bit set; empty for zero.
    pub mantissa: Vec<u8>,
}

impl Number {
    pub const ZERO: Self = Self { negative: false, exponent: 0, mantissa: vec![] };

    pub fn is_zero(&self) -> bool {
        self.mantissa.is_empty()
    }

    /// Reads a hexadecimal number such as `-3d47.93a@-60` (the exponent after `@` is decimal
    /// and counts hexadecimal places) and rounds it to the nearest with `bits` bits.
    pub fn from_hexadecimal(text: &str, bits: usize) -> Result<Self> {
        let bad = || data(format!("{text:?} is no hexadecimal number"));
        let (negative, rest) = text.strip_prefix('-').map_or((false, text), |r| (true, r));
        let (digits, power) = match rest.split_once('@') {
            Some((d, p)) => (d, p.parse::<i64>().map_err(|_| bad())?),
            None => (rest, 0),
        };
        let (whole, part) = digits.split_once('.').unwrap_or((digits, ""));
        if whole.len() + part.len() == 0 {
            return Err(bad());
        }
        let nibbles = whole.chars().chain(part.chars()).map(|c| c.to_digit(16).map(|d| d as u8).ok_or_else(bad));
        let nibbles = nibbles.collect::<Result<Vec<u8>>>()?;
        let Some(first) = nibbles.iter().position(|n| *n != 0) else { return Ok(Self::ZERO) };
        let lead = nibbles[first].leading_zeros() as i64 - 4;
        let exponent = 4 * (whole.len() as i64 + power - first as i64) - lead;
        // Bit `i` after the leading one.
        let bit = |i: usize| {
            let place = 4 * first + lead as usize + i;
            nibbles.get(place / 4).is_some_and(|n| n >> (3 - place % 4) & 1 == 1)
        };
        let mut mantissa = vec![0u8; bits / 8];
        for i in 0..bits {
            if bit(i) {
                let place = bits - 1 - i;
                mantissa[place / 8] |= 1 << (place % 8);
            }
        }
        let end = 4 * nibbles.len() - 4 * first - lead as usize;
        let up = bit(bits) && (mantissa[0] & 1 == 1 || (bits + 1..end).any(bit));
        Self::rounded(negative, exponent, mantissa, up).ok_or_else(bad)
    }

    fn rounded(negative: bool, mut exponent: i64, mut mantissa: Vec<u8>, up: bool) -> Option<Self> {
        if up {
            let mut carried = true;
            for byte in &mut mantissa {
                if carried {
                    (*byte, carried) = byte.overflowing_add(1);
                }
            }
            if carried {
                *mantissa.last_mut()? = 0x80;
                exponent += 1;
            }
        }
        Some(Self { negative, exponent: exponent.try_into().ok()?, mantissa })
    }

    /// Exact, in the form that MPFR reads with base 16: `-0.8a3...@5` has the exponent in
    /// hexadecimal places.
    pub fn to_hexadecimal(&self) -> String {
        if self.is_zero() {
            return "0".into();
        }
        // m * 2^(exponent - bits) with the exponent made a multiple of four.
        let low = i64::from(self.exponent) - 8 * self.mantissa.len() as i64;
        let shift = low.rem_euclid(4) as u32;
        let mut digits = String::new();
        let mut carried = 0u16;
        for byte in &self.mantissa {
            let x = (u16::from(*byte) << shift) | carried;
            digits.insert_str(0, &format!("{:02x}", x & 0xff));
            carried = x >> 8;
        }
        digits.insert_str(0, &format!("{carried:x}"));
        let digits = digits.trim_start_matches('0');
        format!("{}{digits}@{}", if self.negative { "-" } else { "" }, (low - i64::from(shift)) / 4)
    }

    /// Nearest double up to one unit in the last place; infinity or zero outside its range.
    pub fn to_f64(&self) -> f64 {
        let mut x = 0.0;
        for byte in self.mantissa.iter().rev().take(8).rev() {
            x = x / 256.0 + f64::from(*byte) / 256.0;
        }
        let half = i32::from(self.exponent) / 2;
        let x = x * 2f64.powi(half) * 2f64.powi(i32::from(self.exponent) - half);
        if self.negative { -x } else { x }
    }

    fn write(&self, bits: usize, out: &mut Vec<u8>) -> Result<()> {
        let size = bits / 8;
        if self.is_zero() {
            out.resize(out.len() + size + 3, 0);
            return Ok(());
        }
        if self.mantissa.len() != size || self.mantissa[size - 1] < 0x80 {
            return Err(Error::Input(format!("a number of the node does not have {bits} bits")));
        }
        out.extend(self.exponent.to_le_bytes());
        out.push(self.negative as u8);
        out.extend(&self.mantissa);
        Ok(())
    }

    pub(crate) fn read(bytes: &[u8]) -> Result<Self> {
        let mantissa = &bytes[3..];
        if bytes.iter().all(|b| *b == 0) {
            return Ok(Self::ZERO);
        }
        if bytes[2] > 1 || mantissa.last().is_none_or(|b| *b < 0x80) {
            return Err(data("node: a number is damaged"));
        }
        Ok(Self { negative: bytes[2] == 1, exponent: i16::from_le_bytes([bytes[0], bytes[1]]), mantissa: mantissa.to_vec() })
    }
}

/// The integrals of one way at one set of eps.
#[derive(Debug, Clone, PartialEq)]
pub struct Values {
    /// `numbers[master][eps]`, real and imaginary part.
    pub numbers: Vec<[[Number; 2]; LANES]>,
    /// `relative_errors[master][eps]`; only an integral that is exactly zero has 0.
    pub relative_errors: Vec<[f32; LANES]>,
}

/// The smallest `f32` that is not below `x`, never zero for `x > 0`.
pub fn upwards(x: f64) -> f32 {
    let y = x as f32;
    if f64::from(y) < x { y.next_up() } else { y }
}

/// What the head says of a block.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Entry {
    pub system: String,
    pub placement: Placement,
    /// Name of the set of eps.
    pub eps: String,
    pub masters: usize,
    /// [`digest_of_masters`] of the system.
    pub functions: String,
    /// Node from which the values were carried here; `None`: not carried from a node.
    pub from: Option<String>,
    /// Number of transports since a node that was not carried from another one.
    pub hops: u32,
    /// Stated digits of the worst integral, rounded down to 0.1.
    pub digits: f64,
    /// From the end of the digest of the head.
    pub offset: u64,
    pub bytes: u64,
    /// Of the packed block. In version 2, where ways share a block, a digest of the same use:
    /// it names the values of this way.
    pub blake3: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Head {
    pub format: String,
    pub name: String,
    /// `s12, t13, t14, t23, t24` in units of `m_t^2`, not exchanged: a way sees them in the
    /// order of its placement.
    pub invariants: [String; 5],
    pub mh2_over_mt2: String,
    #[serde(rename = "energy_GeV")]
    pub energy_gev: f64,
    pub bits: usize,
    /// The sets of eps by name.
    pub eps: BTreeMap<String, Vec<String>>,
    pub made_by: String,
    pub ways: Vec<Entry>,
}

/// An open node. Blocks are read one by one; the head is checked at once, a block when it
/// is read.
#[derive(Debug)]
pub struct Node {
    pub head: Head,
    path: PathBuf,
    file: File,
    start: u64,
    /// BLAKE3 of the head, which holds the digests of all blocks.
    digest: String,
    /// Version 2 only.
    once: Option<Once>,
}

impl Node {
    pub fn open(path: &Path) -> Result<Self> {
        let damaged = |why: &str| data(format!("{}: {why}", path.display()));
        let file = File::open(path).map_err(at(path))?;
        let size = file.metadata().map_err(at(path))?.len();
        let mut first = [0; 12];
        file.read_exact_at(&mut first, 0).map_err(at(path))?;
        let length = u32::from_le_bytes([first[8], first[9], first[10], first[11]]) as usize;
        let version_2 = &first[..8] == once::MAGIC;
        if !(version_2 || &first[..8] == MAGIC) || length > LARGEST_HEAD || (length as u64) + 44 > size {
            return Err(damaged("no node of this format"));
        }
        let mut text = vec![0; length + 32];
        file.read_exact_at(&mut text, 12).map_err(at(path))?;
        let digest = text.split_off(length);
        if blake3::hash(&text).as_bytes()[..] != digest[..] {
            return Err(damaged("the head is damaged"));
        }
        let start = length as u64 + 44;
        let (head, once) = if version_2 {
            let (head, once) = Once::open(path, &text, size - start)?;
            (head, Some(once))
        } else {
            (serde_json::from_slice::<Head>(&text).map_err(|e| damaged(&e.to_string()))?, None)
        };
        let fits = head.format == if version_2 { once::FORMAT } else { FORMAT }
            && head.bits % 8 == 0
            && (64..=256).contains(&head.bits)
            && head.eps.values().all(|e| e.len() == LANES)
            && head.ways.iter().all(|w| head.eps.contains_key(&w.eps) && w.offset.checked_add(w.bytes).is_some_and(|e| e <= size - start));
        if !fits {
            return Err(damaged("the head does not fit the file"));
        }
        Ok(Self { head, path: path.to_owned(), file, start, digest: blake3::hash(&text).to_hex().to_string(), once })
    }

    /// One digest for the whole content.
    pub fn digest(&self) -> String {
        self.digest.clone()
    }

    /// Version 2: every different integral once.
    pub(crate) fn is_once(&self) -> bool {
        self.once.is_some()
    }

    /// The block of a system at a placement and set of eps, if the node has it.
    pub fn find(&self, system: &str, placement: Placement, eps: &str) -> Option<&Entry> {
        self.head.ways.iter().find(|w| w.system == system && w.placement == placement && w.eps == eps)
    }

    /// Bytes of the file behind the head.
    fn bytes(&self, offset: u64, bytes: u64) -> Result<Vec<u8>> {
        if bytes > LARGEST_BLOCK as u64 {
            return Err(data("a block is too long"));
        }
        let mut block = vec![0; bytes as usize];
        self.file.read_exact_at(&mut block, self.start + offset).map_err(at(&self.path))?;
        Ok(block)
    }

    /// The packed block of version 1, checked against its digest.
    fn packed(&self, entry: &Entry) -> Result<Vec<u8>> {
        let block = self.bytes(entry.offset, entry.bytes)?;
        if blake3::hash(&block).to_hex().as_str() != entry.blake3 {
            return Err(data(format!("the block {} is damaged", entry.system)));
        }
        Ok(block)
    }

    /// An error of this file.
    fn of_file<T>(&self, result: Result<T>) -> Result<T> {
        result.map_err(|e| match e {
            Error::Data(why) => data(format!("{}: {why}", self.path.display())),
            other => other,
        })
    }

    /// The integrals. `masters` are those of the system; another list is refused. An integral
    /// that the node has not is an error with its name, never a zero.
    pub fn values(&self, entry: &Entry, masters: &[Index]) -> Result<Values> {
        if masters.len() != entry.masters || digest_of_masters(masters) != entry.functions {
            return Err(data(format!("{}: {} has other integrals", self.path.display(), entry.system)));
        }
        self.of_file(match &self.once {
            Some(once) => once.values((&entry.system, entry.placement, &entry.eps), masters, |o, n| self.bytes(o, n)),
            None => self.packed(entry).and_then(|b| unpack(&b, entry.masters, self.head.bits)),
        })
    }

    /// Why [`Node::find`] found nothing, for the user: which integrals of the system are missing.
    pub fn missing(&self, system: &str, placement: Placement, eps: &str, masters: &[Index]) -> Error {
        let whole = || data(format!("the stored point {} has no integrals of {system} for {eps}", self.head.name));
        let Some(once) = &self.once else { return whole() };
        match once.values((system, placement, eps), masters, |o, n| self.bytes(o, n)) {
            Err(Error::Data(why)) => data(format!("the stored point {} does not serve {system} for {eps}: {why}", self.head.name)),
            _ => whole(),
        }
    }

    /// Reads every block and compares it with its digest and its form.
    pub fn check(&self) -> Result<()> {
        self.of_file(match &self.once {
            Some(once) => once.check(&self.head, |o, n| self.bytes(o, n)),
            None => self.head.ways.iter().try_for_each(|w| unpack(&self.packed(w)?, w.masters, self.head.bits).map(drop)),
        })
    }
}

/// The errors of one integral.
pub(crate) fn error_bytes(bytes: &[u8]) -> [f32; LANES] {
    std::array::from_fn(|l| f32::from_le_bytes([bytes[4 * l], bytes[4 * l + 1], bytes[4 * l + 2], bytes[4 * l + 3]]))
}

/// Digits of the largest relative error, rounded down to 0.1.
pub(crate) fn digits(worst: f32) -> f64 {
    if worst == 0.0 { 99.0 } else { (-10.0 * f64::from(worst).log10()).floor() / 10.0 }
}

/// A whole file: the digest of the head stands between head and blocks.
pub(crate) fn whole(magic: &[u8; 8], head: &[u8], blocks: &[u8]) -> Result<Vec<u8>> {
    let length = u32::try_from(head.len()).ok().filter(|n| *n as usize <= LARGEST_HEAD);
    let length = length.ok_or_else(|| Error::Input("the head is too long".into()))?;
    Ok([magic, &length.to_le_bytes()[..], head, blake3::hash(head).as_bytes(), blocks].concat())
}

fn unpack(block: &[u8], masters: usize, bits: usize) -> Result<Values> {
    let size = bits / 8 + 3;
    let lanes = masters.checked_mul(LANES).filter(|n| *n < LARGEST_BLOCK / size).ok_or_else(|| data("node: a block is too long"))?;
    let all = lanes * (2 * size + 4);
    let bytes = zstd::bulk::decompress(block, all).map_err(|e| data(format!("node: a block does not unpack: {e}")))?;
    if bytes.len() != all {
        return Err(data("node: a block has the wrong length"));
    }
    let (numbers, errors) = bytes.split_at(2 * lanes * size);
    let numbers = numbers.chunks_exact(size).map(Number::read).collect::<Result<Vec<_>>>()?;
    let errors: Vec<[f32; LANES]> = errors.chunks_exact(4 * LANES).map(error_bytes).collect();
    if errors.iter().flatten().any(|e| !(*e >= 0.0 && e.is_finite())) {
        return Err(data("node: an error is no number"));
    }
    Ok(Values {
        numbers: numbers.chunks_exact(2 * LANES).map(|m| std::array::from_fn(|l| [m[2 * l].clone(), m[2 * l + 1].clone()])).collect(),
        relative_errors: errors,
    })
}

/// Collects the ways of a new node.
pub struct Writer {
    head: Head,
    ways: Vec<Offered>,
    level: i32,
}

/// One block for the [`Writer`].
pub struct Block<'a> {
    pub system: &'a str,
    pub placement: Placement,
    pub eps: &'a str,
    pub masters: &'a [Index],
    pub values: &'a Values,
    pub from: Option<&'a str>,
    pub hops: u32,
}

impl Writer {
    /// `head.ways` must be empty. `level` is that of zstd, 1 to 22.
    pub fn new(mut head: Head, level: i32) -> Result<Self> {
        let invariants = head.invariants.iter().chain([&head.mh2_over_mt2]);
        let fractions = invariants.chain(head.eps.values().flatten()).all(|t| {
            let (a, b) = t.split_once('/').unwrap_or((t, "1"));
            let digits = |t: &str| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit());
            digits(a.strip_prefix('-').unwrap_or(a)) && digits(b)
        });
        let plain = !head.name.is_empty() && head.name.bytes().all(|c| c.is_ascii_alphanumeric() || b"-_".contains(&c));
        if !fractions || !plain || !head.ways.is_empty() || head.bits % 8 != 0 || !(64..=256).contains(&head.bits) || head.eps.values().any(|e| e.len() != LANES) {
            return Err(Error::Input("the head of a node is not complete".into()));
        }
        head.format = FORMAT.into();
        Ok(Self { head, ways: vec![], level })
    }

    pub fn add(&mut self, block: &Block) -> Result<()> {
        let bad = |why: &str| Error::Input(format!("node, {}: {why}", block.system));
        let Block { system, placement, eps, masters, values, from, hops } = *block;
        if values.numbers.len() != masters.len() || values.relative_errors.len() != masters.len() || !self.head.eps.contains_key(eps) {
            return Err(bad("sizes or eps do not fit"));
        }
        if self.ways.iter().any(|w| w.system == system && w.placement == placement && w.eps == eps) {
            return Err(bad("is there already"));
        }
        let mut bytes = vec![];
        for x in values.numbers.iter().flatten().flatten() {
            x.write(self.head.bits, &mut bytes)?;
        }
        for (numbers, errors) in values.numbers.iter().zip(&values.relative_errors) {
            for ([re, im], error) in numbers.iter().zip(errors) {
                let zero = re.is_zero() && im.is_zero();
                if !(error.is_finite() && *error >= 0.0) || (*error == 0.0) != zero {
                    return Err(bad("an error is no number, or 0 for a value that is not 0"));
                }
                bytes.extend(error.to_le_bytes());
            }
        }
        self.ways.push(Offered { system: system.into(), placement, eps: eps.into(), masters: masters.to_vec(), from: from.map(str::to_owned), hops, bytes });
        Ok(())
    }

    /// The file, whole or not at all. If the data folder in which `path` lies has an index with
    /// all ways of this node, every integral is written once; else the ways stand one by one.
    pub fn finish(self, path: &Path) -> Result<Head> {
        self.finish_and_tell(path).map(|(head, _)| head)
    }

    /// [`Writer::finish`], with what the copies of the integrals said of each other.
    pub fn finish_and_tell(self, path: &Path) -> Result<(Head, Option<Report>)> {
        let knows = |index: &Slots| self.ways.iter().all(|w| index.way(&w.system, w.placement, &digest_of_masters(&w.masters)).is_some());
        let fit = Slots::near(path)?.into_iter().filter(|i| i.mh2_over_mt2 == self.head.mh2_over_mt2 && knows(i));
        match fit.max_by(|a, b| a.slots.cmp(&b.slots).then_with(|| a.digest.cmp(&b.digest))) {
            Some(index) => self.finish_once(path, &index).map(|(head, report)| (head, Some(report))),
            None => self.finish_by_ways(path).map(|head| (head, None)),
        }
    }

    /// Version 2. Copies of an integral that do not agree within their errors are in the report;
    /// two numbers that cannot be the same integral are an error.
    pub fn finish_once(self, path: &Path, index: &Slots) -> Result<(Head, Report)> {
        if !Slots::near(path)?.contains(index) {
            return Err(Error::Input(format!("{}: the index is not in the data folder of this place", path.display())));
        }
        let (bytes, report) = once::file(&self.head, &self.ways, index, self.level)?;
        write_whole(path, &bytes)?;
        Ok((Node::open(path)?.head, report))
    }

    /// Version 1.
    pub fn finish_by_ways(mut self, path: &Path) -> Result<Head> {
        let mut blocks = vec![];
        for w in self.ways {
            let packed = zstd::bulk::compress(&w.bytes, self.level).map_err(|e| Error::Input(format!("node, {}: {e}", w.system)))?;
            let errors = &w.bytes[w.bytes.len() - 4 * LANES * w.masters.len()..];
            let worst = errors.chunks_exact(4 * LANES).flat_map(error_bytes).fold(0f32, f32::max);
            self.head.ways.push(Entry {
                masters: w.masters.len(),
                functions: digest_of_masters(&w.masters),
                system: w.system,
                placement: w.placement,
                eps: w.eps,
                from: w.from,
                hops: w.hops,
                digits: digits(worst),
                offset: blocks.len() as u64,
                bytes: packed.len() as u64,
                blake3: blake3::hash(&packed).to_hex().to_string(),
            });
            blocks.extend(packed);
        }
        let text = serde_json::to_vec(&self.head).map_err(|e| Error::Input(e.to_string()))?;
        write_whole(path, &whole(MAGIC, &text, &blocks)?)?;
        Ok(self.head)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hexadecimal_there_and_back() {
        for (text, value) in [("1", 1.0), ("-8", -8.0), ("ff.8", 255.5), ("-3.0@-1", -0.1875), ("0.00a@2", 0.625), ("7@3", 28672.0)] {
            let x = Number::from_hexadecimal(text, 64).unwrap();
            assert_eq!(x.to_f64(), value, "{text}");
            assert_eq!(Number::from_hexadecimal(&x.to_hexadecimal(), 64).unwrap(), x, "{text}");
        }
        assert_eq!(Number::from_hexadecimal("-0.000@7", 64).unwrap(), Number::ZERO);
        for text in ["", "-", "@1", "1g", "1@x", "1@99999", "nan"] {
            assert!(Number::from_hexadecimal(text, 64).is_err(), "{text}");
        }
    }

    #[test]
    fn rounds_to_the_nearest() {
        let x = |t: &str| Number::from_hexadecimal(t, 64).unwrap();
        assert_eq!(x("ffffffffffffffff.8"), x("10000000000000000"));
        assert_eq!(x("8000000000000000.8"), x("8000000000000000"));
        assert_eq!(x("8000000000000001.8"), x("8000000000000002"));
        assert_eq!(x("8000000000000000.8001"), x("8000000000000001"));
        assert_eq!(x("8000000000000000.7fff"), x("8000000000000000"));
    }

    #[test]
    fn errors_go_upwards() {
        for x in [1.0, 0.1, 3e-27, 1.0000000000000352e-38, 1e-41, 1e-60] {
            let y = upwards(x);
            assert!(f64::from(y) >= x && y > 0.0);
        }
        assert_eq!(upwards(0.0), 0.0);
    }
}
