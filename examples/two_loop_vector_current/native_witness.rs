//! Directly contract the unreduced four-quark trace onto both external
//! currents at the Cartesian and transverse loop momenta used by HEPKit.
//! This check retains the actual SU(3) colour of the alternating vertex.
use super::{C64, Result, Value, json};
use pp_tth::{amplitude::ExternalStates, families::Channel, kinematics::PhaseSpacePoint};
use serde::Deserialize;
use std::array;

const ZERO: C64 = C64 { re: 0., im: 0. };
type Current = [C64; 9];
type Spinor = [C64; 4];

fn slash(p: [f64; 4], v: &Spinor) -> Spinor {
    let [e, x, y, z] = p;
    let xy = C64::new(x, y);
    [
        v[2] * (e - z) - xy.conj() * v[3],
        -xy * v[2] + v[3] * (e + z),
        v[0] * (e + z) + xy.conj() * v[1],
        xy * v[0] + v[1] * (e - z),
    ]
}
fn vector(ubar: &Spinor, v: &Spinor) -> Current {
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
fn dot(v: &Current, w: &Current) -> C64 {
    (1..9).fold(v[0] * w[0], |s, i| s - v[i] * w[i])
}
// tr(1)=4 in every spin dimension. Anticommuting the first slash
// through the others yields the independent pair-contraction recursion.
fn trace8(v: [&Current; 8]) -> C64 {
    let g = array::from_fn(|i| array::from_fn(|j| dot(v[i], v[j])));
    fn recurse(mask: u16, g: &[[C64; 8]; 8]) -> C64 {
        if mask == 0 {
            return C64::new(4., 0.);
        }
        let i = mask.trailing_zeros() as usize;
        let rest = mask ^ (1 << i);
        let mut remaining = rest;
        let mut value = ZERO;
        let mut sign = 1.;
        while remaining != 0 {
            let j = remaining.trailing_zeros() as usize;
            value += g[i][j] * recurse(rest ^ (1 << j), g) * sign;
            remaining ^= 1 << j;
            sign = -sign;
        }
        value
    }
    recurse(255, &g)
}
#[derive(Deserialize)]
struct Witness {
    coordinates: [f64; 11],
    helicity_index: usize,
    colour_index: usize,
    directly_contracted: C64,
    rotated_directly_contracted: C64,
}
#[derive(Deserialize)]
struct Edge {
    edge: usize,
    loops: [i32; 2],
    shift: [i32; 4],
}
#[derive(Deserialize)]
struct Graph {
    id: String,
    edges: Vec<Edge>,
}
#[derive(Deserialize)]
struct Check {
    witnesses: Vec<Witness>,
}
#[derive(Deserialize)]
struct Record {
    native_graph: Graph,
    check: Check,
    held_out_spin_dimension: usize,
}
#[derive(Deserialize)]
struct Report {
    rows: Vec<Record>,
}
pub(super) fn compare(event: &PhaseSpacePoint) -> Result<Value> {
    let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("benchmarks/two-loop-native-numerators.json");
    let reference: Report = serde_json::from_reader(std::fs::File::open(file)?)?;
    let row = reference
        .rows
        .into_iter()
        .find(|r| r.native_graph.id == "cd515a2b764694bf161e389525c7cc96")
        .ok_or("missing native D101 vertex witness")?;
    if row.held_out_spin_dimension != 9 || row.check.witnesses.len() != 2 {
        return Err("expected two native D9 witnesses".into());
    }
    let m = event.top_mass();
    let p = event.momenta().map(|p| p.map(|q| q / m));
    let unit = PhaseSpacePoint::new(p, 1., event.higgs_mass() / m)?;
    let states = ExternalStates::from_point(Channel::Qqbar, &unit)?;
    let mut results = Vec::new();
    for w in &row.check.witnesses {
        if w.colour_index != 0 || w.helicity_index >= 16 {
            return Err("expected a physical qq octet witness".into());
        }
        let helicity = array::from_fn(|i| {
            if (w.helicity_index >> (3 - i)) & 1 == 1 {
                1
            } else {
                -1
            }
        });
        let [u, vbar, tbar, v] = states.helicity(helicity)?;
        let j = vector(vbar, u);
        let kv = slash(p[4], v);
        let anti = array::from_fn(|i| v[i] * 2. - kv[i]);
        let h = vector(tbar, &anti);
        let x = w.coordinates;
        let mut k = [0.; 9];
        let mut l = [0.; 9];
        k[..4].copy_from_slice(&x[..4]);
        l[..4].copy_from_slice(&x[4..8]);
        k[4] = x[8].sqrt();
        l[4] = x[9] / k[4];
        l[5] = (x[10] - l[4] * l[4]).sqrt();
        let mut data = Vec::new();
        for (rotated, expected) in [
            (false, w.directly_contracted),
            (true, w.rotated_directly_contracted),
        ] {
            if rotated {
                // Rotate to another orthonormal transverse pair. The native
                // witness performs its own different transverse rotation.
                for a in [&mut k, &mut l] {
                    let b = a[4];
                    let c = a[5];
                    a[4] = 0.;
                    a[5] = 0.;
                    a[7] = 0.8 * b - 0.6 * c;
                    a[8] = 0.6 * b + 0.8 * c;
                }
            }
            let edge = |id| -> Result<Current> {
                let edge = row
                    .native_graph
                    .edges
                    .iter()
                    .find(|e| e.edge == id)
                    .ok_or("missing native vertex edge")?;
                Ok(array::from_fn(|mu| {
                    let shift = if mu < 4 {
                        edge.shift
                            .iter()
                            .zip(p)
                            .map(|(n, p)| f64::from(*n) * p[mu])
                            .sum()
                    } else {
                        0.
                    };
                    C64::new(
                        shift + f64::from(edge.loops[0]) * k[mu] + f64::from(edge.loops[1]) * l[mu],
                        0.,
                    )
                }))
            };
            let [a, b, c, d] = [edge(7)?, edge(11)?, edge(12)?, edge(8)?];
            let mut trace = ZERO;
            for mu in 0..9 {
                let mut basis = [ZERO; 9];
                basis[mu] = C64::new(1., 0.);
                trace += trace8([&j, &a, &basis, &b, &h, &c, &basis, &d])
                    * if mu == 0 { 1. } else { -1. };
            }
            let e5 = edge(5)?;
            let e6 = edge(6)?;
            let e9 = edge(9)?;
            let den = (dot(&e5, &e5).re - 1.) * dot(&e6, &e6).re * dot(&e9, &e9).re;
            // The alternating colour is T_F(C_F−C_A/2)=−1/12.
            // The native, unintegrated open qq tree carries −i.
            let calculated = trace * C64::new(0., 1. / (12. * den));
            let residual = (calculated - expected).norm_squared().sqrt();
            if !residual.is_finite() || residual > 2e-12 * (1. + expected.norm_squared().sqrt()) {
                return Err(format!(
                    "native D101 complex {expected:?}, explicit current {calculated:?}"
                )
                .into());
            }
            data.push(json!({"rotated":rotated,"calculated":calculated,"native":expected,"absolute_difference":residual}));
        }
        results.push(json!({"helicity":helicity,"coordinates":x,"values":data}));
    }
    Ok(
        json!({"native_id":row.native_graph.id,"spin_dimension":9,"colour":"actual alternating octet, T_F(C_F−C_A/2)","comparisons":results}),
    )
}
