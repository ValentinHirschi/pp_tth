//! Integrated outer reductions after replacing the massless subloop by its fractional q² power.
mod reconstruction;
use super::pentagon::{PentagonRoute, external_gram};
use super::{GeneratedRows, Powers, Row, Zp, image};
use crate::routed::ROUTED_VARS;
pub use reconstruction::fit;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;
use symbolica::tensors::matrix::Matrix;

fn corner(c: i16) -> Powers {
    [c, 1, 1, 1, 1]
}
fn signed(f: &Zp64, c: i16) -> Zp {
    if c < 0 {
        f.neg(&f.to_element(c.unsigned_abs().into()))
    } else {
        f.to_element(c as u64)
    }
}
fn dot(c: i16, i: usize) -> Powers {
    let mut n = corner(c);
    n[i] += 1;
    n
}
fn targets(floor: i16) -> Vec<Powers> {
    target_range(floor, 2)
}
fn target_range(floor: i16, highest_seed: i16) -> Vec<Powers> {
    (1..=highest_seed + 1)
        .map(corner)
        .chain((floor..-1).map(corner))
        .chain((floor..=highest_seed).flat_map(|c| (1..5).map(move |i| dot(c, i))))
        .collect()
}
fn add(f: &Zp64, r: &mut Row, n: Powers, v: Zp) {
    f.add_assign(r.entry(n).or_insert_with(|| f.zero()), &v);
}
fn add_row(f: &Zp64, r: &mut Row, s: &Row, v: Zp) {
    for (&n, w) in s {
        add(f, r, n, f.mul(&v, w));
    }
}
fn compact(f: &Zp64, r: &mut Row) {
    r.retain(|_, a| !f.is_zero(a));
}
fn unit(f: &Zp64, n: Powers) -> Row {
    Row::from([(n, f.one())])
}
fn source(route: PentagonRoute) -> String {
    route.source().replace("loops(k,q)","loops(q)").replace("prop(A,k^2,1),prop(B,(k-q)^2,1),","").replace("prop(Z1,2*sp(k,p1),0),prop(Z2,2*sp(k,p2),0),prop(Z3,2*sp(k,t),0),prop(Z4,2*sp(k,tb),0),","")
}

struct Chords<'a> {
    f: &'a Zp64,
    d: Zp,
    beta: Zp,
    y: [[Zp; 5]; 5],
    inverse: [[Zp; 4]; 4],
}
impl<'a> Chords<'a> {
    fn new(f: &'a Zp64, point: [Zp; 7], route: PentagonRoute) -> Result<Self, String> {
        let d = point[0];
        let beta = f.sub(&f.to_element(2), &f.div(&d, &f.to_element(2)));
        let g = external_gram(f, point);
        let mut r = [[0i16; 4]; 5];
        let mut mass = [0u64; 5];
        for (i, (shift, pdg)) in route.lines().into_iter().enumerate() {
            r[i + 1] = shift;
            mass[i + 1] = u64::from(pdg == 6);
        }
        let y = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let v: [i16; 4] = std::array::from_fn(|h| r[i][h] - r[j][h]);
                let mut result = f.to_element(mass[i] + mass[j]);
                for a in 0..4 {
                    for b in 0..4 {
                        let c = v[a] * v[b];
                        let w = f.to_element(c.unsigned_abs().into());
                        if c > 0 {
                            f.sub_mul_assign(&mut result, &w, &g[a][b]);
                        } else if c < 0 {
                            f.add_mul_assign(&mut result, &w, &g[a][b]);
                        }
                    }
                }
                result
            })
        });
        let mut mat = Matrix::new(4, 8, f.clone());
        for i in 0..4 {
            for j in 0..4 {
                mat[(i, j)] = y[i as usize + 1][j as usize + 1];
            }
            mat[(i, i + 4)] = f.one();
        }
        if mat.row_reduce(4) != 4 {
            return Err("singular four-spectator modified Cayley matrix".into());
        }
        let inverse =
            std::array::from_fn(|i| std::array::from_fn(|j| mat[(i as u32, j as u32 + 4)]));
        Ok(Self {
            f,
            d,
            beta,
            y,
            inverse,
        })
    }
    fn alpha(&self, c: i16) -> Zp {
        self.f.add(&self.beta, &signed(self.f, c))
    }
    // Four shifted-vector IBPs for the ordinary spectator dots, leaving U_c and U_(c+1).
    fn dots(&self, c: i16) -> [Row; 4] {
        let f = self.f;
        let a = self.alpha(c);
        let mut rhs: [Row; 4] = std::array::from_fn(|_| Row::new());
        for j in 1..5 {
            let row = &mut rhs[j - 1];
            add(
                f,
                row,
                corner(c),
                f.sub(&f.sub(&self.d, &a), &f.to_element(5)),
            );
            add(f, row, corner(c + 1), f.neg(&f.mul(&a, &self.y[0][j])));
            let mut n = corner(c + 1);
            n[j] = 0;
            add(f, row, n, f.neg(&a));
            for i in 1..5 {
                if i != j {
                    let mut t = dot(c, i);
                    t[j] = 0;
                    add(f, row, t, f.neg(&f.one()));
                }
            }
        }
        std::array::from_fn(|i| {
            let mut row = Row::new();
            for j in 0..4 {
                add_row(f, &mut row, &rhs[j], self.inverse[i][j]);
            }
            compact(f, &mut row);
            row
        })
    }
    fn solve(&self, floor: i16) -> Result<Vec<Row>, String> {
        let f = self.f;
        let dots: BTreeMap<_, _> = (floor..=2).map(|c| (c, self.dots(c))).collect();
        let mut routine = BTreeMap::from([
            (corner(0), unit(f, corner(0))),
            (corner(-1), unit(f, corner(-1))),
        ]);
        let pivots = (0..=2)
            .map(|c| (c, c + 1))
            .chain((floor..-1).rev().map(|target| (target + 1, target)));
        for (c, target) in pivots {
            let a = self.alpha(c);
            let mut equation = Row::new();
            add(
                f,
                &mut equation,
                corner(c),
                f.sub(
                    &f.sub(&self.d, &f.mul(&f.to_element(2), &a)),
                    &f.to_element(4),
                ),
            );
            for i in 1..5 {
                add_row(f, &mut equation, &dots[&c][i - 1], f.neg(&self.y[i][0]));
                add_row(f, &mut equation, &dots[&(c - 1)][i - 1], f.neg(&f.one()));
            }
            let v = equation
                .remove(&corner(target))
                .filter(|v| !f.is_zero(v))
                .ok_or("central-power recurrence has an exceptional pivot")?;
            let inv = f.neg(&f.inv(&v));
            let mut solved = Row::new();
            for (t, c) in equation {
                let w = f.mul(&inv, &c);
                if let Some(previous) = routine.get(&t) {
                    add_row(f, &mut solved, previous, w);
                } else {
                    add(f, &mut solved, t, w);
                }
            }
            compact(f, &mut solved);
            routine.insert(corner(target), solved);
        }
        for c in floor..=2i16 {
            for i in 1..5 {
                let mut solved = Row::new();
                for (&n, &v) in &dots[&c][i - 1] {
                    if let Some(previous) = routine.get(&n) {
                        add_row(f, &mut solved, previous, v);
                    } else {
                        add(f, &mut solved, n, v);
                    }
                }
                compact(f, &mut solved);
                routine.insert(dot(c, i), solved);
            }
        }
        targets(floor)
            .iter()
            .map(|n| routine.get(n).cloned().ok_or("outer target missing".into()))
            .collect()
    }
}

fn native(
    f: &Zp64,
    point: [Zp; 7],
    templates: &GeneratedRows<5>,
    beta: Zp,
    reverse: bool,
    floor: i16,
) -> Result<(Vec<Row>, Value), String> {
    native_range(f, point, templates, beta, reverse, floor, 2)
}
fn native_range(
    f: &Zp64,
    point: [Zp; 7],
    templates: &GeneratedRows<5>,
    beta: Zp,
    reverse: bool,
    floor: i16,
    highest_seed: i16,
) -> Result<(Vec<Row>, Value), String> {
    let inputs = target_range(floor, highest_seed);
    let mut rows = vec![];
    for c in floor..=highest_seed {
        let n = corner(c);
        let mut vals = n.map(|v| signed(f, v));
        vals[0] = f.add(&vals[0], &beta);
        for op in 0..5 {
            rows.push(templates.row_at(f, &point, n, vals, &[(op, 1)])?);
        }
    }
    if reverse {
        rows.reverse();
    }
    let all: BTreeSet<_> = rows.iter().flat_map(|r| r.keys().copied()).collect();
    let boundary = |n: &Powers| n[1..].contains(&0) || n == &corner(0) || n == &corner(-1);
    let mut nuisance: Vec<_> = all
        .iter()
        .copied()
        .filter(|n| !boundary(n) && !inputs.contains(n))
        .collect();
    let mut boundary: Vec<_> = all.iter().copied().filter(boundary).collect();
    if reverse {
        nuisance.reverse();
        boundary.reverse();
    }
    let mut cols = nuisance.clone();
    cols.extend(&inputs);
    cols.extend(&boundary);
    let mut m = Matrix::new(rows.len() as u32, cols.len() as u32, f.clone());
    for (i, r) in rows.iter().enumerate() {
        for (j, n) in cols.iter().enumerate() {
            if let Some(v) = r.get(n) {
                m[(i as u32, j as u32)] = *v;
            }
        }
    }
    let rank = m.row_reduce((nuisance.len() + inputs.len()) as u32);
    let mut result = vec![];
    let unknown = nuisance.len() + inputs.len();
    for (j, t) in inputs.iter().enumerate() {
        let col = nuisance.len() + j;
        let i = (0..rows.len())
            .find(|i| {
                (0..unknown).all(|k| {
                    if k == col {
                        m[(*i as u32, k as u32)] == f.one()
                    } else {
                        f.is_zero(&m[(*i as u32, k as u32)])
                    }
                })
            })
            .ok_or_else(|| format!("unresolved native outer target {t:?}, rank={rank}"))?;
        let r = boundary
            .iter()
            .enumerate()
            .filter_map(|(k, &n)| {
                let v = m[(i as u32, (unknown + k) as u32)];
                (!f.is_zero(&v)).then_some((n, f.neg(&v)))
            })
            .collect();
        result.push(r);
    }
    let terms: usize = rows.iter().map(Row::len).sum();
    Ok((
        result,
        json!({"rows":rows.len(),"terms":terms,"columns":cols.len(),"rank_on_top_unknowns":rank,"nuisance_top_columns":nuisance.len(),"ordered_boundary_columns":boundary.len()}),
    ))
}

pub fn measure(route: PentagonRoute, events: &[(String, [Rational; 6])]) -> Result<Value, String> {
    measure_range(route, events, -1)
}
pub fn measure_range(
    route: PentagonRoute,
    events: &[(String, [Rational; 6])],
    floor: i16,
) -> Result<Value, String> {
    if floor > -1 || floor == i16::MIN {
        return Err("outer seed floor must include c=-1 and a predecessor".into());
    }
    if events.len() < 2 {
        return Err("two physical points are required".into());
    }
    let source = source(route);
    let start = Instant::now();
    let generated = GeneratedRows::compile(&source, &ROUTED_VARS, 5)?;
    let setup = start.elapsed().as_secs_f64();
    let mut samples = vec![];
    for (event, chart) in events {
        for dim in ["7/2", "23/5"] {
            for p in [2147483647, 1000000007] {
                let f = Zp64::new(p);
                let d = Rational::from(dim.parse::<rug::Rational>().map_err(|e| e.to_string())?);
                let mut point = [f.zero(); 7];
                point[0] = image(&f, &d)?;
                for (k, v) in chart.iter().enumerate() {
                    point[k + 1] = image(&f, v)?;
                }
                let timer = Instant::now();
                let chords = Chords::new(&f, point, route)?;
                let analytic = chords.solve(floor)?;
                let index_seconds = timer.elapsed().as_secs_f64();
                let timer = Instant::now();
                let (laporta, stats) = native(&f, point, &generated, chords.beta, false, floor)?;
                let laporta_seconds = timer.elapsed().as_secs_f64();
                let timer = Instant::now();
                let (independent, _) = native(&f, point, &generated, chords.beta, true, floor)?;
                let alternate_seconds = timer.elapsed().as_secs_f64();
                for (k, (ibp, rule)) in laporta.iter().zip(&analytic).enumerate() {
                    if ibp != rule || ibp != &independent[k] {
                        return Err(format!(
                            "integrated outer reduction mismatch for {:?}, {event}, d={dim}, prime={p}",
                            targets(floor)[k]
                        ));
                    }
                }
                let labels: Vec<_> = analytic
                    .iter()
                    .flat_map(|r| r.keys().copied())
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .collect();
                let vals: Vec<Vec<_>> = laporta
                    .iter()
                    .map(|r| {
                        labels
                            .iter()
                            .map(|n| r.get(n).map_or(0, |v| f.from_element(v)))
                            .collect()
                    })
                    .collect();
                samples.push(json!({"event":event,"chart":chart.iter().map(ToString::to_string).collect::<Vec<_>>(),"d":dim,"prime":p,"labels":labels,"target_coefficients":vals,"laporta":stats,"index_seconds":index_seconds,"laporta_seconds":laporta_seconds,"reverse_reselection_seconds":alternate_seconds}));
            }
        }
    }
    Ok(
        json!({"schema":"pp-tth-two-loop-integrated-fractional-outer-v1","sector":route.name(),"source":source,"first_integer_label":"c in I(A,B,X^c,T1^a1,...,T4^a4); after integrating k, the outer X exponent is c+2-d/2.","undotted_top_basis":[corner(-1),corner(0)],"all_proper_spectator_pinches_retained":true,"targets":targets(floor),"setup_seconds":setup,"samples":samples,"total_seconds":start.elapsed().as_secs_f64()}),
    )
}

/// Fresh ordinary fractional-index rows for the full-spectator S95 corner range.
pub fn s95_native_corners(
    prime: u64,
    dimension: &rug::Rational,
    chart: &[rug::Rational; 6],
    floor: i16,
    highest: i16,
) -> Result<(BTreeMap<i16, BTreeMap<[i16; 5], u64>>, Value), String> {
    if floor > -1 || floor == i16::MIN || highest < 1 {
        return Err("S95 verification needs both adjacent pivot directions and a representable lower neighbour".into());
    }
    let at = Instant::now();
    let ops = GeneratedRows::<5>::compile(&source(PentagonRoute::D0409Paper95), &ROUTED_VARS, 5)?;
    let f = Zp64::new(prime);
    let mut pt = [f.zero(); 7];
    for (dst, src) in pt.iter_mut().zip(std::iter::once(dimension).chain(chart)) {
        *dst = image(&f, &Rational::from(src.clone()))?;
    }
    let beta = f.sub(&f.to_element(2), &f.div(&pt[0], &f.to_element(2)));
    let setup = at.elapsed().as_secs_f64();
    let at = Instant::now();
    let (direct, stats) = native_range(&f, pt, &ops, beta, false, floor, highest - 1)?;
    let forward = at.elapsed().as_secs_f64();
    let at = Instant::now();
    let (reverse, _) = native_range(&f, pt, &ops, beta, true, floor, highest - 1)?;
    if direct != reverse {
        return Err("S95 independently selected outer IBP rows disagree".into());
    }
    let result = target_range(floor, highest - 1)
        .into_iter()
        .zip(direct)
        .filter(|(n, _)| n[1..] == [1; 4])
        .map(|(n, r)| {
            (
                n[0],
                r.into_iter()
                    .map(|(k, v)| (k, f.from_element(&v)))
                    .collect(),
            )
        })
        .collect();
    Ok((
        result,
        json!({"rank_and_shape":stats,"template_seconds":setup,"first_elimination_seconds":forward,"fresh_reverse_elimination_seconds":at.elapsed().as_secs_f64()}),
    ))
}
