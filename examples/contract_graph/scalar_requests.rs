//! Full eight-line residue at fixed external helicity, in a supplied three-ISP completion.
use super::*;
use pp_tth::contraction::TwoLoopGraphInfo;
use serde::Deserialize;
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufRead, BufReader},
};
use symbolica::domains::float::{DoubleFloat as F, FloatLike, RealLike};
type P = BTreeMap<[u8; 3], F>;
const ONE: [u8; 3] = [0; 3];

#[derive(Deserialize)]
struct Completion {
    edge_order: [usize; 8],
    /// Linear forms on [k²,l²,k·l,2k·p1,…,2k·ptbar,2l·p1,…,2l·ptbar].
    isp_forms: [[f64; 11]; 3],
    #[serde(default)]
    isp_constants: [f64; 3],
    #[serde(default)]
    chart_coordinates: Option<[String; 6]>,
    helicity: usize,
    colour: usize,
}
fn add(p: &mut P, q: &P, f: F) {
    for (&n, &v) in q {
        *p.entry(n).or_default() += v * f;
    }
}
fn mul(a: &P, b: &P) -> P {
    let mut r = P::new();
    for (&i, &x) in a {
        for (&j, &y) in b {
            let n = std::array::from_fn(|k| i[k] + j[k]);
            *r.entry(n).or_default() += x * y;
        }
    }
    r
}
fn evaluate(p: &P, u: [F; 3]) -> F {
    p.iter().fold(F::default(), |r, (key, v)| {
        r + *v * (0..3).fold(F::from(1.), |c, i| c * u[i].pow(u64::from(key[i])))
    })
}
fn solve(mut a: Vec<Vec<F>>, n: usize) -> Result<Vec<Vec<F>>, String> {
    let m = a.first().ok_or("empty chart")?.len();
    for i in 0..n {
        let k = (i..n)
            .max_by(|&j, &k| a[j][i].to_f64().abs().total_cmp(&a[k][i].to_f64().abs()))
            .unwrap();
        a.swap(i, k);
        let v = a[i][i];
        if v.to_f64().abs() < 1e-24 {
            return Err("singular native scalar completion".into());
        }
        for x in &mut a[i][i..m] {
            *x /= v;
        }
        let pivot = a[i].clone();
        for j in 0..n {
            if j != i {
                let c = a[j][i];
                for k in i..m {
                    a[j][k] -= c * pivot[k];
                }
            }
        }
    }
    Ok(a)
}
fn monomial<'a>(key: [u8; 11], variables: &[P; 11], cache: &'a mut BTreeMap<[u8; 11], P>) -> &'a P {
    if !cache.contains_key(&key) {
        let i = key.iter().position(|&x| x > 0).unwrap();
        let mut low = key;
        low[i] -= 1;
        let p = mul(monomial(low, variables, cache), &variables[i]);
        cache.insert(key, p);
    }
    &cache[&key]
}
pub(super) fn run(
    point: &PhaseSpacePoint,
    source: &str,
    weights: &str,
    completion: &str,
) -> Result<(), String> {
    let spec: Completion =
        serde_json::from_reader(File::open(completion).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    if spec.helicity >= 16 || spec.colour >= 3 {
        return Err("helicity/colour outside the gluon basis".into());
    }
    let line = BufReader::new(File::open(source).map_err(|e| e.to_string())?)
        .lines()
        .find_map(|l| {
            l.ok()
                .and_then(|s| serde_json::from_str::<serde_json::Value>(&s).ok())
        })
        .ok_or("missing native graph source row")?;
    let g: TwoLoopGraphInfo =
        serde_json::from_value(line["native_graph"].clone()).map_err(|e| e.to_string())?;
    let p: [[F; 4]; 4] =
        std::array::from_fn(|i| point.momenta()[i].map(|v| F::from(v / point.top_mass())));
    let dot = |v: [F; 4], w: [F; 4]| v[0] * w[0] - v[1] * w[1] - v[2] * w[2] - v[3] * w[3];
    let physical_gram: [[F; 4]; 4] =
        std::array::from_fn(|i| std::array::from_fn(|j| dot(p[i], p[j])));
    let gram = if let Some(coords) = &spec.chart_coordinates {
        fn integer(s: &str) -> Result<F, String> {
            let digits = s.strip_prefix('-').unwrap_or(s);
            if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
                return Err("invalid rational chart integer".into());
            }
            let x = digits.bytes().fold(F::default(), |v, b| {
                v * F::from(10.) + F::from(f64::from(b - b'0'))
            });
            Ok(if s.starts_with('-') { -x } else { x })
        }
        let q = coords
            .iter()
            .map(|s| {
                let (n, d) = s.split_once('/').unwrap_or((s, "1"));
                let den = integer(d)?;
                if den == F::default() {
                    return Err("zero chart denominator".into());
                }
                Ok(integer(n)? / den)
            })
            .collect::<Result<Vec<_>, String>>()?;
        let one = F::from(1.);
        let half = F::from(0.5);
        let mut g = [[F::default(); 4]; 4];
        g[2][2] = one;
        g[3][3] = one;
        g[0][1] = q[1] * half;
        g[0][2] = (one - q[2]) * half;
        g[0][3] = (one - q[3]) * half;
        g[1][2] = (one - q[4]) * half;
        g[1][3] = (one - q[5]) * half;
        g[2][3] = (q[0] - q[1]) * half - one + g[0][2] + g[0][3] + g[1][2] + g[1][3];
        for i in 0..4 {
            for j in i + 1..4 {
                g[j][i] = g[i][j];
            }
        }
        if (0..4).any(|i| {
            (0..4).any(|j| {
                (g[i][j] - physical_gram[i][j]).to_f64().abs()
                    > 1e-10 * (1. + g[i][j].to_f64().abs())
            })
        }) {
            return Err("invariant chart differs from physical wavefunction momenta".into());
        }
        g
    } else {
        physical_gram
    };
    let mut aug = vec![vec![F::default(); 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            aug[i][j] = gram[i][j];
        }
        aug[i][4 + i] = F::from(1.);
    }
    let gram_inverse = solve(aug, 4)?;
    let mut a = vec![vec![F::default(); 15]; 11];
    let u = [1., 1., 1.];
    for (i, id) in spec.edge_order.iter().enumerate() {
        let e = g
            .edges
            .iter()
            .find(|e| e.edge == *id && e.loops != [0; 2])
            .ok_or("invalid physical edge order")?;
        let [x, y] = e.loops.map(|v| F::from(f64::from(v)));
        a[i][0] = x * x;
        a[i][1] = y * y;
        a[i][2] = F::from(2.) * x * y;
        for j in 0..4 {
            let r = F::from(f64::from(e.shift[j]));
            a[i][3 + j] = x * r;
            a[i][7 + j] = y * r;
        }
        let mut shift_square = F::default();
        for j in 0..4 {
            for k in 0..4 {
                shift_square += gram[j][k] * F::from(f64::from(e.shift[j]) * f64::from(e.shift[k]));
            }
        }
        let mass = if e.massless {
            F::default()
        } else if e.pdg.abs() == 6 {
            F::from(1.)
        } else {
            return Err("unsupported mass in gg eight-line chart".into());
        };
        a[i][11] = mass * mass - shift_square;
    }
    for i in 0..3 {
        for j in 0..11 {
            a[8 + i][j] = F::from(spec.isp_forms[i][j]);
        }
        a[8 + i][11] = F::from(-spec.isp_constants[i]);
        a[8 + i][12 + i] = F::from(u[i]);
    }
    let sol = solve(a, 11)?;
    let y: Vec<P> = sol
        .iter()
        .map(|row| {
            let mut p = P::from([(ONE, row[11])]);
            for i in 0..3 {
                let mut n = ONE;
                n[i] = 1;
                p.insert(n, row[12 + i]);
            }
            p
        })
        .collect();
    let mut cart = vec![vec![F::default(); 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            cart[i][j] = p[i][j] * F::from(if j == 0 { 2. } else { -2. });
        }
        cart[i][4 + i] = F::from(1.);
    }
    let inv = solve(cart, 4)?;
    let mut variables: [P; 11] = std::array::from_fn(|_| P::new());
    for ell in 0..2 {
        for mu in 0..4 {
            for j in 0..4 {
                add(
                    &mut variables[4 * ell + mu],
                    &y[3 + 4 * ell + j],
                    inv[mu][4 + j],
                );
            }
        }
    }
    for (m, (l, r)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
        let mut pol = P::new();
        for i in 0..4 {
            for j in 0..4 {
                add(
                    &mut pol,
                    &mul(&y[3 + 4 * l + i], &y[3 + 4 * r + j]),
                    gram_inverse[i][4 + j] * F::from(0.25),
                );
            }
        }
        add(&mut pol, &y[[0, 2, 1][m]], F::from(-1.));
        variables[8 + m] = pol;
    }
    let check_u = [[0.31, -0.47, 0.91], [-1.05, 0.72, -0.14]].map(|u| u.map(F::from));
    let native_x = check_u.map(|u| variables.each_ref().map(|v| evaluate(v, u)));
    let mut cache = BTreeMap::from([([0u8; 11], P::from([(ONE, F::from(1.))]))]);
    let mut projected: [P; 6] = std::array::from_fn(|_| P::new());
    let mut direct = [[F::default(); 6]; 2];
    let mut monomials = 0;
    for line in BufReader::new(File::open(weights).map_err(|e| e.to_string())?).lines() {
        let row: serde_json::Value =
            serde_json::from_str(&line.map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        let key: [u8; 11] =
            serde_json::from_value(row["powers"].clone()).map_err(|e| e.to_string())?;
        let mapped = monomial(key, &variables, &mut cache);
        let direct_m =
            native_x.map(|v| (0..11).fold(F::from(1.), |c, i| c * v[i].pow(u64::from(key[i]))));
        for eps in 0..3 {
            let cell = &row["epsilon_coefficients"][eps][spec.helicity][spec.colour];
            for (i, part) in ["re", "im"].into_iter().enumerate() {
                let v = F::from(cell[part].as_f64().ok_or("missing complex coefficient")?);
                add(&mut projected[eps * 2 + i], mapped, v);
                for j in 0..2 {
                    direct[j][eps * 2 + i] += v * direct_m[j];
                }
            }
        }
        monomials += 1;
    }
    let mut keys = projected[0].keys().copied().collect::<Vec<_>>();
    keys.sort_by(|a, b| {
        let norm = |k: &[u8; 3]| projected[0][k].to_f64().hypot(projected[1][k].to_f64());
        norm(b).total_cmp(&norm(a))
    });
    let requests = keys
        .into_iter()
        .map(|key| {
            let mut powers = vec![1_i16; 8];
            powers.extend(key.map(|v| -i16::from(v)));
            let w = std::array::from_fn::<_, 3, _>(|eps| {
                [
                    projected[eps * 2][&key].to_f64(),
                    projected[eps * 2 + 1][&key].to_f64(),
                ]
            });
            json!({"powers":powers,"isp_monomial":key,"epsilon_coefficients":w})
        })
        .collect::<Vec<_>>();
    let mut residual = 0_f64;
    for j in 0..2 {
        for c in 0..6 {
            let x = evaluate(&projected[c], check_u[j]);
            residual = residual
                .max((x - direct[j][c]).to_f64().abs() / (1. + direct[j][c].to_f64().abs()));
        }
    }
    println!(
        "{}",
        json!({"native_id":g.id,"channel":"gg","basis":"k^2,l^2,k.l,2k.p1,2k.p2,2k.pt,2k.ptbar,2l.p1,2l.p2,2l.pt,2l.ptbar","physical_edge_order":spec.edge_order,"exact_kinematic_chart":spec.chart_coordinates,"isp_forms":spec.isp_forms,"isp_constants":spec.isp_constants,"helicity_index":spec.helicity,"ordered_colour_index":spec.colour,"cartesian_monomials":monomials,"full_cut_heldout_scaled_error":residual,"rows":requests})
    );
    if residual > 1e-16 {
        return Err("full-cut scalar conversion disagrees with Cartesian evaluation".into());
    }
    Ok(())
}
