//! `NAME.node`: the integrals of many ways at one point of phase space.
//!
//! Layout: `PPTTHND1`, length of the head (u32), head (JSON), BLAKE3 of the head (32
//! bytes), then one block (a zstd frame) for each way and set of eps. All numbers are
//! little-endian. An unpacked block holds `masters x 8` complex numbers and then
//! `masters x 8` relative errors (f32). A real number is an exponent (i16), a sign (0, 1)
//! and a mantissa `m` of `bits` bits: `+-m * 2^(exponent - bits)`, highest bit set, or all
//! bytes zero for zero.
use crate::charts::Placement;
use crate::error::{Error, Result, at, data};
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

    fn read(bytes: &[u8]) -> Result<Self> {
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
    /// Of the packed block.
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
}

impl Node {
    pub fn open(path: &Path) -> Result<Self> {
        let damaged = |why: &str| data(format!("{}: {why}", path.display()));
        let file = File::open(path).map_err(at(path))?;
        let size = file.metadata().map_err(at(path))?.len();
        let mut first = [0; 12];
        file.read_exact_at(&mut first, 0).map_err(at(path))?;
        let length = u32::from_le_bytes([first[8], first[9], first[10], first[11]]) as usize;
        if &first[..8] != MAGIC || length > LARGEST_HEAD || (length as u64) + 44 > size {
            return Err(damaged("no node of this format"));
        }
        let mut text = vec![0; length + 32];
        file.read_exact_at(&mut text, 12).map_err(at(path))?;
        let digest = text.split_off(length);
        if blake3::hash(&text).as_bytes()[..] != digest[..] {
            return Err(damaged("the head is damaged"));
        }
        let head: Head = serde_json::from_slice(&text).map_err(|e| damaged(&e.to_string()))?;
        let start = length as u64 + 44;
        let fits = head.format == FORMAT
            && head.bits % 8 == 0
            && (64..=256).contains(&head.bits)
            && head.eps.values().all(|e| e.len() == LANES)
            && head.ways.iter().all(|w| head.eps.contains_key(&w.eps) && w.offset.checked_add(w.bytes).is_some_and(|e| e <= size - start));
        if !fits {
            return Err(damaged("the head does not fit the file"));
        }
        Ok(Self { head, path: path.to_owned(), file, start })
    }

    /// The block of a system at a placement and set of eps, if the node has it.
    pub fn find(&self, system: &str, placement: Placement, eps: &str) -> Option<&Entry> {
        self.head.ways.iter().find(|w| w.system == system && w.placement == placement && w.eps == eps)
    }

    /// The packed block, checked against its digest.
    pub fn packed(&self, entry: &Entry) -> Result<Vec<u8>> {
        if entry.bytes > LARGEST_BLOCK as u64 {
            return Err(data(format!("{}: a block is too long", self.path.display())));
        }
        let mut block = vec![0; entry.bytes as usize];
        self.file.read_exact_at(&mut block, self.start + entry.offset).map_err(at(&self.path))?;
        if blake3::hash(&block).to_hex().as_str() != entry.blake3 {
            return Err(data(format!("{}: the block {} is damaged", self.path.display(), entry.system)));
        }
        Ok(block)
    }

    /// The integrals. `masters` are those of the system; another list is refused.
    pub fn values(&self, entry: &Entry, masters: &[Index]) -> Result<Values> {
        if masters.len() != entry.masters || digest_of_masters(masters) != entry.functions {
            return Err(data(format!("{}: {} has other integrals", self.path.display(), entry.system)));
        }
        unpack(&self.packed(entry)?, entry.masters, self.head.bits)
    }

    /// Reads every block and compares it with its digest and its form.
    pub fn check(&self) -> Result<()> {
        self.head.ways.iter().try_for_each(|w| unpack(&self.packed(w)?, w.masters, self.head.bits).map(drop))
    }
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
    let errors: Vec<f32> = errors.chunks_exact(4).map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]])).collect();
    if errors.iter().any(|e| !(*e >= 0.0 && e.is_finite())) {
        return Err(data("node: an error is no number"));
    }
    Ok(Values {
        numbers: numbers.chunks_exact(2 * LANES).map(|m| std::array::from_fn(|l| [m[2 * l].clone(), m[2 * l + 1].clone()])).collect(),
        relative_errors: errors.chunks_exact(LANES).map(|m| std::array::from_fn(|l| m[l])).collect(),
    })
}

/// Collects the blocks of a new node.
pub struct Writer {
    head: Head,
    blocks: Vec<u8>,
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
        Ok(Self { head, blocks: vec![], level })
    }

    pub fn add(&mut self, block: &Block) -> Result<()> {
        let bad = |why: &str| Error::Input(format!("node, {}: {why}", block.system));
        let Block { system, placement, eps, masters, values, from, hops } = *block;
        if values.numbers.len() != masters.len() || values.relative_errors.len() != masters.len() || !self.head.eps.contains_key(eps) {
            return Err(bad("sizes or eps do not fit"));
        }
        if self.head.ways.iter().any(|w| w.system == system && w.placement == placement && w.eps == eps) {
            return Err(bad("is there already"));
        }
        let mut bytes = vec![];
        for x in values.numbers.iter().flatten().flatten() {
            x.write(self.head.bits, &mut bytes)?;
        }
        let mut worst = 0f32;
        for (numbers, errors) in values.numbers.iter().zip(&values.relative_errors) {
            for ([re, im], error) in numbers.iter().zip(errors) {
                let zero = re.is_zero() && im.is_zero();
                if !(error.is_finite() && *error >= 0.0) || (*error == 0.0) != zero {
                    return Err(bad("an error is no number, or 0 for a value that is not 0"));
                }
                worst = worst.max(*error);
                bytes.extend(error.to_le_bytes());
            }
        }
        let packed = zstd::bulk::compress(&bytes, self.level).map_err(|e| bad(&e.to_string()))?;
        let digits = if worst == 0.0 { 99.0 } else { (-10.0 * f64::from(worst).log10()).floor() / 10.0 };
        self.head.ways.push(Entry {
            system: system.into(),
            placement,
            eps: eps.into(),
            masters: masters.len(),
            functions: digest_of_masters(masters),
            from: from.map(str::to_owned),
            hops,
            digits,
            offset: self.blocks.len() as u64,
            bytes: packed.len() as u64,
            blake3: blake3::hash(&packed).to_hex().to_string(),
        });
        self.blocks.extend(packed);
        Ok(())
    }

    /// The file, whole or not at all.
    pub fn finish(self, path: &Path) -> Result<Head> {
        let text = serde_json::to_vec(&self.head).map_err(|e| Error::Input(e.to_string()))?;
        let mut bytes = MAGIC.to_vec();
        bytes.extend(u32::try_from(text.len()).map_err(|_| Error::Input("the head is too long".into()))?.to_le_bytes());
        bytes.extend(&text);
        bytes.extend(blake3::hash(&text).as_bytes());
        bytes.extend(&self.blocks);
        write_whole(path, &bytes)?;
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
