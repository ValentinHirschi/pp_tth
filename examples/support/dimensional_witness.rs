//! Common input and external wavefunctions for independent D9 loop-tensor checks.
use super::controls::Result;
use pp_tth::{amplitude::C64, kinematics::PhaseSpacePoint};
use serde::Deserialize;
use std::array;

pub const ZERO: C64 = C64 { re: 0., im: 0. };
pub type Current = [C64; 9];
pub type Spinor = [C64; 4];

pub fn slash(p: [f64; 4], v: &Spinor) -> Spinor {
    let [e, x, y, z] = p;
    let xy = C64::new(x, y);
    [
        v[2] * (e - z) - xy.conj() * v[3],
        -xy * v[2] + v[3] * (e + z),
        v[0] * (e + z) + xy.conj() * v[1],
        xy * v[0] + v[1] * (e - z),
    ]
}
pub fn vector(ubar: &Spinor, v: &Spinor) -> Current {
    let mut j = [ZERO; 9];
    for mu in 0..4 {
        let mut basis = [0.; 4];
        basis[mu] = if mu == 0 { 1. } else { -1. };
        j[mu] = slash(basis, v)
            .iter()
            .zip(ubar)
            .fold(ZERO, |r, (x, y)| r + *x * *y);
    }
    j
}
pub fn dot(v: &Current, w: &Current) -> C64 {
    (1..9).fold(v[0] * w[0], |s, i| s - v[i] * w[i])
}
#[derive(Deserialize)]
pub struct Witness {
    pub coordinates: [f64; 11],
    pub helicity_index: usize,
    pub colour_index: usize,
    pub directly_contracted: C64,
    pub rotated_directly_contracted: C64,
}
#[derive(Deserialize)]
#[allow(dead_code)]
pub struct Edge {
    pub edge: usize,
    pub loops: [i32; 2],
    pub source: Option<usize>,
    pub target: Option<usize>,
    pub shift: [i32; 4],
}
#[derive(Deserialize)]
pub struct Graph {
    pub id: String,
    pub edges: Vec<Edge>,
}
#[derive(Deserialize)]
pub struct Check {
    pub witnesses: Vec<Witness>,
}
#[derive(Deserialize)]
pub struct Record {
    pub native_graph: Graph,
    pub check: Check,
    pub held_out_spin_dimension: usize,
}
#[derive(Deserialize)]
struct Report {
    rows: Vec<Record>,
}
pub fn load(id: &str) -> Result<Record> {
    let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("benchmarks/two-loop-native-numerators.json");
    let reference: Report = serde_json::from_reader(std::fs::File::open(file)?)?;
    let row = reference
        .rows
        .into_iter()
        .find(|r| r.native_graph.id == id)
        .ok_or("missing native D9 graph witness")?;
    if row.held_out_spin_dimension != 9 || row.check.witnesses.len() != 2 {
        return Err("expected two native D9 witnesses".into());
    }
    Ok(row)
}

pub fn unit_point(event: &PhaseSpacePoint) -> Result<PhaseSpacePoint> {
    let m = event.top_mass();
    Ok(PhaseSpacePoint::new(
        event.momenta().map(|p| p.map(|q| q / m)),
        1.,
        event.higgs_mass() / m,
    )?)
}

impl Witness {
    pub fn helicities(&self) -> [i8; 4] {
        array::from_fn(|i| {
            if (self.helicity_index >> (3 - i)) & 1 == 1 {
                1
            } else {
                -1
            }
        })
    }

    pub fn loop_momenta(&self, rotated: bool) -> [[f64; 9]; 2] {
        let x = self.coordinates;
        let mut k = [0.; 9];
        let mut l = [0.; 9];
        k[..4].copy_from_slice(&x[..4]);
        l[..4].copy_from_slice(&x[4..8]);
        k[4] = x[8].sqrt();
        l[4] = x[9] / k[4];
        l[5] = (x[10] - l[4] * l[4]).sqrt();
        if rotated {
            // This orthonormal transverse pair differs from the generator's.
            for a in [&mut k, &mut l] {
                let (b, c) = (a[4], a[5]);
                a[4] = 0.;
                a[5] = 0.;
                a[7] = 0.8 * b - 0.6 * c;
                a[8] = 0.6 * b + 0.8 * c;
            }
        }
        [k, l]
    }
}

impl Edge {
    pub fn momentum(&self, p: &[[f64; 4]; 5], [k, l]: &[[f64; 9]; 2]) -> Current {
        array::from_fn(|mu| {
            let shift = if mu < 4 {
                self.shift
                    .iter()
                    .zip(p)
                    .map(|(n, p)| f64::from(*n) * p[mu])
                    .sum()
            } else {
                0.
            };
            C64::new(
                shift + f64::from(self.loops[0]) * k[mu] + f64::from(self.loops[1]) * l[mu],
                0.,
            )
        })
    }
}
impl Graph {
    pub fn edge(&self, id: usize) -> Result<&Edge> {
        self.edges
            .iter()
            .find(|e| e.edge == id)
            .ok_or_else(|| format!("missing native edge {id}").into())
    }
}
