//! `NAME.system`: which equations between integrals determine the coefficients or the
//! differential equations of a family.
use crate::error::{Result, data};
use serde::{Deserialize, Serialize};

/// Powers of the eleven lines of an integral.
pub type Index = [i8; 11];

pub const FORMAT: &str = "pp_tth-system-1";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct Head {
    format: String,
    name: String,
    mh2_over_mt2: String,
    lines: Vec<(u8, [i8; 6])>,
    sectors: Vec<u16>,
    masters: Vec<Index>,
    rows: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct System {
    pub name: String,
    pub mh2_over_mt2: String,
    /// Top line or not, and the momentum in `k1, k2, p1, p2, p3, p4`.
    pub lines: Vec<(bool, [i8; 6])>,
    /// Sectors that do not vanish, as bit patterns of the lines.
    pub sectors: Vec<u16>,
    pub masters: Vec<Index>,
    /// Seed and number of the operator.
    pub equations: Vec<(Index, u8)>,
}

impl System {
    pub fn to_bytes(&self) -> Vec<u8> {
        let head = Head {
            format: FORMAT.into(),
            name: self.name.clone(),
            mh2_over_mt2: self.mh2_over_mt2.clone(),
            lines: self.lines.iter().map(|(m, c)| (*m as u8, *c)).collect(),
            sectors: self.sectors.clone(),
            masters: self.masters.clone(),
            rows: self.equations.len(),
        };
        let mut out = serde_json::to_vec(&head).expect("plain data");
        out.push(b'\n');
        for (seed, operator) in &self.equations {
            out.extend(seed.iter().map(|x| *x as u8));
            out.push(*operator);
        }
        out
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let end = bytes.iter().position(|b| *b == b'\n').ok_or_else(|| data("system: no head"))?;
        let head: Head = serde_json::from_slice(&bytes[..end]).map_err(|e| data(format!("system: {e}")))?;
        let rows = &bytes[end + 1..];
        if head.format != FORMAT || head.lines.len() != 11 || head.rows.checked_mul(12) != Some(rows.len()) {
            return Err(data(format!("system {}: other format or cut short", head.name)));
        }
        let equations = rows.chunks_exact(12).map(|r| (std::array::from_fn(|i| r[i] as i8), r[11])).collect();
        Ok(Self {
            name: head.name,
            mh2_over_mt2: head.mh2_over_mt2,
            lines: head.lines.into_iter().map(|(m, c)| (m != 0, c)).collect(),
            sectors: head.sectors,
            masters: head.masters,
            equations,
        })
    }
}

/// First 16 hexadecimal digits of the BLAKE3 digest of the masters, 11 signed bytes each.
/// A node names it, so that values never meet another list of integrals.
pub fn digest_of_masters(masters: &[Index]) -> String {
    let bytes: Vec<u8> = masters.iter().flatten().map(|x| *x as u8).collect();
    blake3::hash(&bytes).to_hex()[..16].to_owned()
}
