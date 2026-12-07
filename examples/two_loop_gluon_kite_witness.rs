//! Independent unreduced gg → ttH pure-gluon propagator check in nine spin
//! dimensions. Each Lorentz component comes from the cubic Yang–Mills rule.
#[allow(dead_code)]
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "support/dimensional_witness.rs"]
mod dimensional_witness;

use controls::{Result, events};
use dimensional_witness::{Current, Graph, Record, ZERO, dot, load, slash, unit_point, vector};
use pp_tth::amplitude::{C64, ExternalStates, colour_generator};
use pp_tth::{families::Channel, kinematics::PhaseSpacePoint};
use serde_json::{Value, json};
use std::array;

const D: usize = 9;
type Cubic = [[[f64; D]; D]; D];

fn metric(i: usize) -> f64 {
    if i == 0 { 1. } else { -1. }
}

/// V_{ijk}(p,q,r)=g_{ij}(p−q)_k + g_{jk}(q−r)_i + g_{ki}(r−p)_j.
/// Momenta enter the vertex and the three slots follow the same order as f.
fn cubic(
    graph: &Graph,
    vertex: usize,
    slots: [usize; 3],
    p: &[[f64; 4]; 5],
    loops: &[[f64; D]; 2],
) -> Result<Cubic> {
    let mut m = [[0.; D]; 3];
    for (n, edge) in slots.into_iter().enumerate() {
        let e = graph.edge(edge)?;
        let direction = if e.target == Some(vertex) {
            1.
        } else if e.source == Some(vertex) {
            -1.
        } else {
            return Err(format!("edge {edge} is absent at vertex {vertex}").into());
        };
        let q = e.momentum(p, loops);
        m[n] = array::from_fn(|i| direction * metric(i) * q[i].re);
    }
    for i in 0..D {
        if (m[0][i] + m[1][i] + m[2][i]).abs() > 2e-13 {
            return Err(format!("momentum conservation at Yang–Mills vertex {vertex}").into());
        }
    }
    Ok(array::from_fn(|i| {
        array::from_fn(|j| {
            array::from_fn(|k| {
                let mut v = 0.;
                if i == j {
                    v += metric(i) * (m[0][k] - m[1][k]);
                }
                if j == k {
                    v += metric(j) * (m[1][i] - m[2][i]);
                }
                if k == i {
                    v += metric(k) * (m[2][j] - m[0][j]);
                }
                v
            })
        })
    }))
}

/// Compute f^{ijk} f^{imn} f^{ajm} f^{bkn} for *each* external colour
/// pair using f^{abc} = −2i tr([Tᵃ,Tᵇ] Tᶜ).
fn adjoint_colour() -> Result<f64> {
    let f: [[[f64; 8]; 8]; 8] = array::from_fn(|a| {
        array::from_fn(|b| {
            array::from_fn(|c| {
                let mut t = ZERO;
                for i in 0..3 {
                    for j in 0..3 {
                        for k in 0..3 {
                            t += (colour_generator(a, i, j) * colour_generator(b, j, k)
                                - colour_generator(b, i, j) * colour_generator(a, j, k))
                                * colour_generator(c, k, i);
                        }
                    }
                }
                2. * t.im
            })
        })
    });
    let mut factor = 0.;
    for a in 0..8 {
        for b in 0..8 {
            let mut value = 0.;
            for i in 0..8 {
                for j in 0..8 {
                    for k in 0..8 {
                        if f[i][j][k] == 0. {
                            continue;
                        }
                        for m in 0..8 {
                            for n in 0..8 {
                                value += f[i][j][k] * f[i][m][n] * f[a][j][m] * f[b][k][n];
                            }
                        }
                    }
                }
            }
            let expected = if a == b { 4.5 } else { 0. };
            if (value - expected).abs() > 2e-13 {
                return Err(format!("adjoint colour ({a},{b}) gives {value}").into());
            }
            if a == 0 && b == 0 {
                factor = value;
            }
        }
    }
    Ok(factor)
}

fn contract([a, b, c, e]: &[Cubic; 4], j: &Current, h: &Current) -> C64 {
    let left: [[C64; D]; D] =
        array::from_fn(|k| array::from_fn(|m| (0..D).fold(ZERO, |s, x| s + j[x] * c[x][k][m])));
    let right: [[C64; D]; D] =
        array::from_fn(|l| array::from_fn(|n| (0..D).fold(ZERO, |s, x| s + h[x] * e[x][l][n])));
    let mut value = ZERO;
    for i in 0..D {
        for k in 0..D {
            for l in 0..D {
                if a[i][k][l] == 0. {
                    continue;
                }
                for m in 0..D {
                    for n in 0..D {
                        let v = a[i][k][l] * b[i][m][n];
                        let g = metric(i) * metric(k) * metric(l) * metric(m) * metric(n);
                        value += left[k][m] * right[l][n] * (g * v);
                    }
                }
            }
        }
    }
    value
}

#[derive(Clone, Copy, PartialEq)]
enum Kite {
    Gluon,
    Ghost,
}

struct ExternalCurrents {
    beam: Current,
    top: Current,
    denominator: f64,
    s: f64,
}

fn external_currents(
    kite: Kite,
    graph: &Graph,
    p: &[[f64; 4]; 5],
    states: &ExternalStates,
    helicity: [i8; 4],
) -> Result<ExternalCurrents> {
    let zero = [[0.; D]; 2];
    let [e1, e2, ubar, v] = states.helicity(helicity)?;
    let kv = slash(p[4], v);
    let mut h = vector(ubar, &array::from_fn(|i| v[i] * 2. - kv[i]));
    if kite == Kite::Ghost {
        // Here H radiates off the top: (2+H/) γ^μ = γ^μ(2−H/) + 2 H^μ.
        let scalar = ubar.iter().zip(v).fold(ZERO, |z, (a, b)| z + *a * *b);
        for i in 0..4 {
            h[i] += scalar * (2. * p[4][i]);
        }
    }
    let mut a = [ZERO; D];
    let mut b = [ZERO; D];
    a[..4].copy_from_slice(e1);
    b[..4].copy_from_slice(e2);
    let (external_vertex, gluon_bridge) = match kite {
        Kite::Gluon => (2, 7),
        Kite::Ghost => (6, 9),
    };
    let tree = cubic(graph, external_vertex, [0, 1, gluon_bridge], p, &zero)?;
    let j: Current = array::from_fn(|i| {
        let mut x = ZERO;
        for u in 0..4 {
            for v in 0..4 {
                x += a[u] * b[v] * tree[u][v][i];
            }
        }
        x * metric(i)
    });
    let edge = |i| -> Result<Current> {
        let native = graph.edge(i)?;
        if native.loops != [0, 0] {
            return Err("expected a tree bridge".into());
        }
        Ok(native.momentum(p, &zero))
    };
    let bridges = [5, 6, gluon_bridge].map(edge);
    let [top, g1, g2] = bridges;
    let (top, g1, g2) = (top?, g1?, g2?);
    let denominator = (dot(&top, &top).re - 1.) * dot(&g1, &g1).re * dot(&g2, &g2).re;
    let s = dot(&g1, &g1).re;
    let ward = dot(&j, &g1);
    if ward.norm_squared().sqrt() > 2e-13 * (1. + s) {
        return Err("three-gluon tree source must be transverse to q".into());
    }
    Ok(ExternalCurrents {
        beam: j,
        top: h,
        denominator,
        s,
    })
}

fn check(kite: Kite, row: &Record, point: &PhaseSpacePoint, colour: f64) -> Result<Value> {
    let p = point.momenta();
    let graph = &row.native_graph;
    let states = ExternalStates::from_point(Channel::Gg, point)?;
    let graph_factor = if kite == Kite::Ghost { -1. } else { 0.5 };
    let mut multipliers = Vec::new();
    for i in 0..16 {
        let helicity = array::from_fn(|j| if i & (1 << (3 - j)) == 0 { -1 } else { 1 });
        let ext = external_currents(kite, graph, p, &states, helicity)?;
        let ordered = dot(&ext.beam, &ext.top)
            * C64::new(0., colour * graph_factor * ext.s / ext.denominator);
        multipliers.push(
            json!({"helicity":helicity,"ordered_native_raw_multiplier":[ordered,-ordered,ZERO]}),
        );
    }
    let mut cases = Vec::new();
    for w in &row.check.witnesses {
        if w.helicity_index >= 16 || w.colour_index >= 2 {
            return Err("expected an ordered gluon colour".into());
        }
        let helicity = w.helicities();
        let ext = external_currents(kite, graph, p, &states, helicity)?;
        let (j, h) = (&ext.beam, &ext.top);
        let mut checks = Vec::new();
        for (rotated, expected) in [
            (false, w.directly_contracted),
            (true, w.rotated_directly_contracted),
        ] {
            let loops = w.loop_momenta(rotated);
            let edge = |i| -> Result<Current> { Ok(graph.edge(i)?.momentum(p, &loops)) };
            let numerator = match kite {
                Kite::Gluon => {
                    let inner = [
                        cubic(graph, 3, [8, 9, 10], p, &loops)?,
                        cubic(graph, 4, [8, 11, 12], p, &loops)?,
                        cubic(graph, 5, [7, 9, 11], p, &loops)?,
                        cubic(graph, 6, [6, 10, 12], p, &loops)?,
                    ];
                    contract(&inner, j, h)
                }
                Kite::Ghost => {
                    // Each ghost–gluon vertex supplies the differentiated
                    // antighost momentum. Its half-edge is the source of
                    // the directed ghost edge in this native routing.
                    dot(j, &edge(7)?) * dot(h, &edge(12)?) * dot(&edge(11)?, &edge(8)?)
                }
            };
            // Six additional propagators relative to the native −i s tree
            // give (−i)^6=−1. Four ghost replacements multiply by (−1)^4,
            // while a closed ghost circuit contributes one additional minus.
            let orientation = if w.colour_index == 0 { 1. } else { -1. };
            let value =
                numerator * C64::new(0., orientation * colour * graph_factor / ext.denominator);
            let residual = (value - expected).norm_squared().sqrt();
            if !residual.is_finite() || residual > 2e-12 * (1. + expected.norm_squared().sqrt()) {
                return Err(format!(
                    "{} {helicity:?}/{} native {expected:?}, explicit {value:?}",
                    graph.id, w.colour_index
                )
                .into());
            }
            checks.push(json!({"rotated":rotated,"native":expected,"explicit":value,"absolute_difference":residual}));
        }
        cases.push(json!({"helicity":helicity,"ordered_colour_index":w.colour_index,"cartesian_and_mu":w.coordinates,"values":checks}));
    }
    Ok(
        json!({"graph":graph.id,"dimension":9,"adjoint_factor":colour,"external_colour_pairs_checked":64,"W_T_multipliers_at_archived_mt_1":multipliers,"witnesses":cases}),
    )
}

fn main() -> Result<()> {
    let event = events()?
        .into_iter()
        .find(|e| e.name == "archived")
        .ok_or("missing archived momenta")?;
    let point = unit_point(&event.point)?;
    let colour = adjoint_colour()?;
    let mut gluon = check(
        Kite::Gluon,
        &load("2ac4f3a1d55ebb01a1e2c504525a9d54")?,
        &point,
        colour,
    )?;
    gluon["topology"] =
        json!("D0453 pure Yang–Mills propagator kite, H emitted by the outgoing antitop");
    gluon["automorphism_factor"] = json!("1/2");
    gluon["independent_expression"] = json!(
        "four cubic Yang–Mills tensors in Feynman gauge, two tree currents and three tree bridges"
    );
    gluon["scope"] = json!("unintegrated signed graph numerators");
    let ghost = if let Some(path) = std::env::args_os().nth(1) {
        serde_json::from_reader(std::fs::File::open(path)?)?
    } else {
        load("4dbcab2dd46b31f984a78fa2171fabd0")?
    };
    if ghost.native_graph.id != "4dbcab2dd46b31f984a78fa2171fabd0"
        || ghost.held_out_spin_dimension != 9
    {
        return Err("expected native D9 ghost graph D0042".into());
    }
    let mut ghost = check(Kite::Ghost, &ghost, &point, colour)?;
    ghost["topology"] =
        json!("D0042 Faddeev–Popov ghost propagator kite, H emitted by the outgoing top");
    ghost["automorphism_factor"] = json!("1");
    ghost["closed_ghost_sign"] = json!(-1);
    ghost["independent_expression"] = json!(
        "four differentiated ghost momenta with one gluon metric, times the external tree currents"
    );
    gluon["ghost_kite"] = ghost;
    println!("{}", serde_json::to_string_pretty(&gluon)?);
    Ok(())
}
