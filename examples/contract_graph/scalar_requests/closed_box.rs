//! Independent double-double gamma trace for the D0937 closed light box.
use super::*;
use pp_tth::amplitude::ExternalStates;
use symbolica::domains::float::Complex;
use symbolica::prelude::Real;
type W = Complex<F>;
type Four = [W; 4];
type Rank = [u8; 3];
fn real(x: f64) -> W {
    W::new(F::from(x), F::default())
}
fn rwide(x: F) -> W {
    W::new(x, F::default())
}
fn widen(x: C64) -> W {
    W::new(F::from(x.re), F::from(x.im))
}
fn narrow(x: W) -> C64 {
    C64::new(x.re.to_f64(), x.im.to_f64())
}

#[derive(Clone, Copy, Default)]
struct V {
    bar: Four,
    extra: [i8; 2],
}
impl V {
    fn four(bar: Four) -> Self {
        Self { bar, extra: [0, 0] }
    }
    fn plus(self, b: Self) -> Self {
        Self {
            bar: std::array::from_fn(|i| self.bar[i] + b.bar[i]),
            extra: std::array::from_fn(|i| self.extra[i] + b.extra[i]),
        }
    }
    fn neg(self) -> Self {
        Self {
            bar: self.bar.map(|x| -x),
            extra: self.extra.map(|x| -x),
        }
    }
}
fn transverse(a: V, b: V, mu: [F; 3]) -> W {
    -rwide(
        F::from(f64::from(a.extra[0] * b.extra[0])) * mu[0]
            + F::from(f64::from(a.extra[0] * b.extra[1] + a.extra[1] * b.extra[0])) * mu[1]
            + F::from(f64::from(a.extra[1] * b.extra[1])) * mu[2],
    )
}
fn dot(a: V, b: V, mu: [F; 3]) -> W {
    a.bar[0] * b.bar[0] - a.bar[1] * b.bar[1] - a.bar[2] * b.bar[2] - a.bar[3] * b.bar[3]
        + transverse(a, b, mu)
}
fn slash(a: Four, s: Four) -> Four {
    let [t, x, y, z] = a;
    let i = W::new(F::default(), F::from(1.));
    [
        (t - z) * s[2] + (-x + i * y) * s[3],
        (-x - i * y) * s[2] + (t + z) * s[3],
        (t + z) * s[0] + (x - i * y) * s[1],
        (x + i * y) * s[0] + (t - z) * s[1],
    ]
}
struct Waves {
    external: [V; 4],
    e1: V,
    e2: V,
    top: Four,
    anti: Four,
}
impl Waves {
    fn new(point: &PhaseSpacePoint, h: usize) -> Result<Self, String> {
        let p = point.momenta().map(|row| row.map(|x| x / point.top_mass()));
        let unit = PhaseSpacePoint::new(p, 1., point.higgs_mass() / point.top_mass())
            .map_err(|e| e.to_string())?;
        let e = ExternalStates::from_point(Channel::Gg, &unit)?;
        let hs = std::array::from_fn(|i| if (h >> (3 - i)) & 1 == 0 { -1 } else { 1 });
        let [e1, e2, top, anti] = e.helicity(hs)?;
        Ok(Self {
            external: std::array::from_fn(|i| V::four(p[i].map(real))),
            e1: V::four(e1.map(widen)),
            e2: V::four(e2.map(widen)),
            top: top.map(widen),
            anti: anti.map(widen),
        })
    }
    /// Normalized trace in the external spectator-spin space. Moving the
    /// transverse gammas to the right gives the crossing sign. Their trace
    /// reduces to full transverse Gram entries without taking square roots.
    fn open(&self, vectors: &[V], mu: [F; 3]) -> W {
        let mut value = W::default();
        for mask in 0..(1_u32 << vectors.len()) {
            let count = mask.count_ones();
            if count % 2 != 0 {
                continue;
            }
            let mut extra = [V::default(); 4];
            let mut used = 0;
            let mut swaps = 0;
            for (i, &v) in vectors.iter().enumerate() {
                if mask >> i & 1 != 0 {
                    extra[used] = v;
                    used += 1;
                } else {
                    swaps += used;
                }
            }
            let gram = match count {
                0 => real(1.),
                2 => transverse(extra[0], extra[1], mu),
                4 => {
                    transverse(extra[0], extra[1], mu) * transverse(extra[2], extra[3], mu)
                        - transverse(extra[0], extra[2], mu) * transverse(extra[1], extra[3], mu)
                        + transverse(extra[0], extra[3], mu) * transverse(extra[1], extra[2], mu)
                }
                _ => unreachable!("at most four open gamma matrices"),
            };
            if gram == W::default() {
                continue;
            }
            let mut spin = self.anti;
            for (i, &v) in vectors.iter().enumerate().rev() {
                if mask >> i & 1 == 0 {
                    spin = slash(v.bar, spin);
                }
            }
            let t = (0..4).fold(W::default(), |a, j| a + self.top[j] * spin[j]) * gram;
            value += if swaps % 2 == 0 { t } else { -t };
        }
        value
    }
}
/// Wick pairings for Tr(gamma_1 ... gamma_8)/4.
fn pairings(labels: &[usize]) -> Vec<(i8, Vec<(usize, usize)>)> {
    let Some((&head, tail)) = labels.split_first() else {
        return vec![(1, vec![])];
    };
    let mut out = Vec::new();
    for (j, &b) in tail.iter().enumerate() {
        let mut rest = tail.to_vec();
        rest.remove(j);
        for (sign, mut pairs) in pairings(&rest) {
            pairs.push((head, b));
            out.push((if j % 2 == 0 { sign } else { -sign }, pairs));
        }
    }
    out
}
struct BoxTrace {
    waves: Waves,
    pairings: Vec<(i8, Vec<(usize, usize)>)>,
}
impl BoxTrace {
    fn at(&self, x: [F; 11], d: f64) -> W {
        let k = V {
            bar: std::array::from_fn(|i| rwide(x[i])),
            extra: [1, 0],
        };
        let l = V {
            bar: std::array::from_fn(|i| rwide(x[4 + i])),
            extra: [0, 1],
        };
        let mu = [x[8], x[9], x[10]];
        let w = &self.waves;
        let [p1, p2, pt, ptb] = w.external;
        // Counter-oriented heavy propagators carry 1-Q_e slash.
        let top6 = k.plus(p1).plus(p2).plus(pt.neg()).neg();
        let top5 = k.plus(ptb).neg();
        let r9 = k.neg().plus(l).plus(p1.neg()).plus(p2.neg());
        let r10 = k.neg().plus(l).plus(p1.neg());
        let r11 = l;
        let r12 = l.plus(p1.neg());
        let v = [V::default(), r9, w.e2, r10, V::default(), r12, w.e1, r11];
        let open = |v: &[V]| w.open(v, mu);
        let eye = open(&[]);
        // gamma^mu (1+q6/) (1+q5/) gamma_mu.
        let metric = (real(d) + real(4.) * dot(top6, top5, mu)) * eye
            + real(2. - d) * (open(&[top6]) + open(&[top5]))
            + real(d - 4.) * open(&[top6, top5]);
        let mut hv = [[None; 8]; 8];
        let mut sum = W::default();
        for (sign, pairs) in &self.pairings {
            let mut a = None;
            let mut b = None;
            let mut weight = real(f64::from(*sign));
            for &(i, j) in pairs {
                match (i, j) {
                    (0, 4) | (4, 0) => (),
                    (0, q) | (q, 0) => a = Some(q),
                    (4, q) | (q, 4) => b = Some(q),
                    _ => weight *= dot(v[i], v[j], mu),
                }
            }
            if weight == W::default() {
                continue;
            }
            let heavy = if let (Some(i), Some(j)) = (a, b) {
                *hv[i][j].get_or_insert_with(|| {
                    open(&[v[i], v[j]])
                        + open(&[v[i], top6, v[j]])
                        + open(&[v[i], top5, v[j]])
                        + open(&[v[i], top6, top5, v[j]])
                })
            } else {
                metric
            };
            sum += weight * heavy;
        }
        // -i from the six quark-gluon and one Yukawa vertices, propagators
        // and the closed-fermion sign. The colour singlet is 1/(8 N_c^2).
        sum * W::new(F::default(), F::from(-1.) / F::from(18.))
    }
}
const NODES: [f64; 7] = [0., 1., -1., 2., -2., 3., -3.];
fn coefficients(samples: &[W], to_power: bool) -> Vec<W> {
    let n = samples.len();
    let mut newton = samples.to_vec();
    if !to_power {
        for j in 1..n {
            for k in (j..n).rev() {
                newton[k] = (newton[k] - newton[k - 1]) / real(NODES[k] - NODES[k - j]);
            }
        }
        return newton;
    }
    let mut mono = vec![W::default(); n];
    let mut basis = vec![real(1.)];
    for i in 0..n {
        for (j, &x) in basis.iter().enumerate() {
            mono[j] += x * newton[i];
        }
        let mut next = vec![W::default(); basis.len() + 1];
        for (j, &x) in basis.iter().enumerate() {
            next[j] -= x * real(NODES[i]);
            next[j + 1] += x;
        }
        basis = next;
    }
    mono
}
fn projection_num(s: &str) -> Result<F, String> {
    let q = s.parse::<rug::Rational>().map_err(|e| e.to_string())?;
    let p = symbolica::prelude::Rational::from(q);
    Ok(F::from(&p))
}
/// Realize the archival exact invariant chart in the same beam frame and fix
/// the incoming azimuth with the original measured top transverse direction.
/// Project both external heavy spinors back onto this on-shell point.
fn consistent_frame(
    w: &mut Waves,
    chart: &[String; 6],
    variables: &[Polynomial<4>; 11],
) -> Result<([Polynomial<4>; 11], f64), String> {
    let v = chart
        .iter()
        .map(|s| projection_num(s))
        .collect::<Result<Vec<_>, _>>()?;
    let (h, s, t13, t14, t23, t24) = (v[0], v[1], v[2], v[3], v[4], v[5]);
    let one = F::from(1.);
    let half = F::from(0.5);
    let zero = F::default();
    let root = s.sqrt();
    let beam = root * half;
    let old = w.external.map(|x| x.bar.map(|a| a.re));
    let transverse = |p: [F; 4]| (p[1] * p[1] + p[2] * p[2]).sqrt();
    let beam_frame = [[beam, zero, zero, beam], [beam, zero, zero, -beam]];
    let scale = 1. + beam.to_f64().abs();
    if !scale.is_finite()
        || old[..2].iter().zip(beam_frame).any(|(momentum, expected)| {
            momentum
                .iter()
                .zip(expected)
                .any(|(&a, b)| (a - b).to_f64().abs() > 1e-11 * scale)
        })
    {
        return Err("the D0937 analytic azimuth reconstruction needs COM beams along the positive and negative z-axis".into());
    }
    let transverse_top = transverse(old[2]);
    if transverse_top.to_f64() <= 1e-12 * scale {
        return Err("the D0937 azimuth is undefined for a beam-collinear outgoing top".into());
    }
    let direction = [old[2][1] / transverse_top, old[2][2] / transverse_top];
    let e0 = |a: F, b: F| (F::from(2.) - a - b) * half / root;
    let z0 = |a: F, b: F| (a - b) * half / root;
    let (e, z) = (e0(t13, t23), z0(t13, t23));
    let (f, u) = (e0(t14, t24), z0(t14, t24));
    let length = (e * e - z * z - one).sqrt();
    let pq = (h - s) * half - one + (F::from(4.) - t13 - t14 - t23 - t24) * half;
    let par = (e * f - z * u - pq) / length;
    let positive = old[2][1] * old[3][2] - old[2][2] * old[3][1] >= zero;
    let perp = (f * f - u * u - one - par * par).sqrt() * F::from(if positive { 1. } else { -1. });
    let p = [
        beam_frame[0],
        beam_frame[1],
        [e, length * direction[0], length * direction[1], z],
        [
            f,
            par * direction[0] - perp * direction[1],
            par * direction[1] + perp * direction[0],
            u,
        ],
    ];
    let mut movement = 0_f64;
    for (candidate, measured) in p.iter().zip(old) {
        for (&a, b) in candidate.iter().zip(measured) {
            let shift = (a - b).to_f64().abs();
            if !shift.is_finite() || shift > 1e-10 * scale {
                return Err("the exact D0937 invariant chart and the supplied external state define different Cartesian events".into());
            }
            movement = movement.max(shift);
        }
    }
    let mut matrix = vec![vec![zero; 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let sign = if j == 0 { one } else { -one };
            matrix[i][j] = p[i][j] * sign;
            matrix[i][j + 4] = old[i][j] * sign;
        }
    }
    let change = solve(matrix, 4)?;
    let mut vars = variables.clone();
    for start in [0, 4] {
        for i in 0..4 {
            vars[start + i].clear();
            for j in 0..4 {
                add(
                    &mut vars[start + i],
                    &variables[start + j],
                    change[i][4 + j],
                );
            }
        }
    }
    w.external = p.map(|v| V::four(v.map(rwide)));
    let original_top = w.top;
    let ptop = w.external[2].bar;
    let panti = w.external[3].bar;
    w.top = std::array::from_fn(|i| {
        let mut unit = [W::default(); 4];
        unit[i] = real(1.);
        let left = slash(ptop, unit);
        (original_top[i] + (0..4).fold(W::default(), |v, j| v + original_top[j] * left[j])) * half
    });
    let right = slash(panti, w.anti);
    w.anti = std::array::from_fn(|i| (w.anti[i] - right[i]) * half);
    Ok((vars, movement))
}

fn four_dimensional_witnesses(
    variables: &[Polynomial<4>; 11],
    source: &BTreeMap<Rank, W>,
) -> Result<Vec<serde_json::Value>, String> {
    let polynomial = |p: &Polynomial<4>, x: W, y: W, z: W| {
        p.iter()
            .filter(|(n, _)| n[3] == 0)
            .fold(W::default(), |s, (n, w)| {
                s + rwide(*w)
                    * x.pow(u64::from(n[0]))
                    * y.pow(u64::from(n[1]))
                    * z.pow(u64::from(n[2]))
            })
    };
    let zero = W::default();
    let one = real(1.);
    let two = real(2.);
    let roots = |f0: W, f1: W, fm: W| -> Result<[W; 2], String> {
        let a = (f1 + fm) / two - f0;
        let b = (f1 - fm) / two;
        if norm(narrow(a)) < 1e-16 {
            return Err("degenerate quadratic in D0937 four-dimensional cut".into());
        }
        let disc = (b * b - real(4.) * a * f0).sqrt();
        Ok([(-b + disc) / (two * a), (-b - disc) / (two * a)])
    };
    let f = |z| polynomial(&variables[8], zero, zero, z);
    let mut output = Vec::new();
    for z in roots(f(zero), f(one), f(-one))? {
        let mixed = |x, y| polynomial(&variables[9], x, y, z);
        let g0 = mixed(zero, zero);
        let a = mixed(one, zero) - g0;
        let b = mixed(zero, one) - g0;
        if norm(narrow(a)) < 1e-16 {
            return Err("singular D0937 mixed Gram equation".into());
        }
        let x = |y: W| -(g0 + b * y) / a;
        let h = |y| polynomial(&variables[10], x(y), y, z);
        for y in roots(h(zero), h(one), h(-one))? {
            let x = x(y);
            let c = variables.each_ref().map(|p| polynomial(p, x, y, z));
            let gram_residual = c[8..].iter().map(|v| norm(narrow(*v))).fold(0., f64::max);
            if gram_residual > 1e-19 {
                return Err(format!(
                    "D0937 four-dimensional cut has nonzero transverse Gram: {gram_residual}"
                ));
            }
            let mut value = W::default();
            let mut abssum = 0_f64;
            for (n, w) in source {
                let term =
                    *w * x.pow(u64::from(n[0])) * y.pow(u64::from(n[1])) * z.pow(u64::from(n[2]));
                value += term;
                abssum += norm(narrow(term));
            }
            output.push(json!({"X_Y_Z":[narrow(x),narrow(y),narrow(z)],"loop_momenta":[c[..4].iter().copied().map(narrow).collect::<Vec<_>>(),c[4..8].iter().copied().map(narrow).collect::<Vec<_>>()],"mu_gram_absolute":gram_residual,"analytic_numerator":narrow(value),"absolute_scalar_terms":abssum}));
        }
    }
    Ok(output)
}

pub(super) fn verify(
    point: &PhaseSpacePoint,
    spec: &Completion,
    variables: &[Polynomial<4>; 11],
    functional: &str,
    raw: &serde_json::Value,
) -> Result<serde_json::Value, String> {
    if raw["native_id"] != "9c3ea7907140e0a1bf78134d2919657a"
        || spec.colour != 2
        || spec.retained_physical_slot.is_some()
    {
        return Err(
            "the analytic box control requires D0937 on its eight-line cut in the singlet channel"
                .into(),
        );
    }
    let expected_forms =
        std::array::from_fn(|i| std::array::from_fn(|j| if j == [9, 10, 4][i] { 0.5 } else { 0. }));
    if spec.edge_order != [7, 8, 9, 10, 12, 11, 5, 6]
        || spec.isp_forms != expected_forms
        || spec.isp_constants != [0., 0., 0.5 * point.invariants().s12]
    {
        return Err("the D0937 response requires its ordered physical sector and X,Y,Z=k_can.pt,k_can.ptbar,l_can.p2".into());
    }
    let function: serde_json::Value =
        serde_json::from_reader(File::open(functional).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    if function["chart"] != json!(spec.chart_coordinates) {
        return Err("D4 homogeneous functional belongs to a different normalization point".into());
    }
    let start = Instant::now();
    let mut waves = Waves::new(point, spec.helicity)?;
    let (accurate_variables, frame_movement) = if spec.d4_box_native_cartesian_frame {
        (variables.clone(), 0.)
    } else {
        consistent_frame(
            &mut waves,
            spec.chart_coordinates
                .as_ref()
                .ok_or("exact invariant chart is required for the D4 trace")?,
            variables,
        )?
    };
    let variables = &accurate_variables;
    let trace = BoxTrace {
        waves,
        pairings: pairings(&(0..8).collect::<Vec<_>>()),
    };
    let mut values = BTreeMap::new();
    for a in 0..7 {
        for b in 0..(7 - a) {
            for c in 0..(7 - a - b) {
                let u = [NODES[a], NODES[b], NODES[c], 0.].map(F::from);
                let x = variables.each_ref().map(|p| evaluate(p, u));
                values.insert([a as u8, b as u8, c as u8], trace.at(x, 4.));
            }
        }
    }
    let axes = values.keys().copied().collect::<Vec<_>>();
    for to_power in [false, true] {
        for i in 0..3 {
            for &base in axes.iter().filter(|k| k[i] == 0) {
                let degree = 6 - base.iter().sum::<u8>();
                let keys = (0..=degree)
                    .map(|j| {
                        let mut k = base;
                        k[i] = j;
                        k
                    })
                    .collect::<Vec<_>>();
                let v = keys.iter().map(|k| values[k]).collect::<Vec<_>>();
                for (k, c) in keys.into_iter().zip(coefficients(&v, to_power)) {
                    values.insert(k, c);
                }
            }
        }
    }
    let mut master = [W::default(); 3];
    let mut absolute = [0_f64; 3];
    let rows = function["coefficients"]
        .as_array()
        .ok_or("missing D4 test weights")?;
    if rows.len() != 84 {
        return Err("D4 homogeneous functional must contain all 84 powers".into());
    }
    let mut seen = std::collections::BTreeSet::new();
    for row in rows {
        let powers: Rank = serde_json::from_value(row[0].clone()).map_err(|e| e.to_string())?;
        if !values.contains_key(&powers) || !seen.insert(powers) {
            return Err("unknown or duplicate scalar power in D4 response".into());
        }
        for (i, w) in master.iter_mut().enumerate() {
            let factor = projection_num(row[1][i].as_str().ok_or("nonnumeric D4 weight")?)?;
            let term = values[&powers] * factor;
            *w += term;
            absolute[i] += norm(narrow(term));
        }
    }
    let mut coefficient_discrepancy = 0_f64;
    let mut coefficient_scale = 0_f64;
    let mut source_comparisons = Vec::new();
    for row in raw["rows"].as_array().ok_or("missing native cut rows")? {
        let key: Rank =
            serde_json::from_value(row["isp_monomial"].clone()).map_err(|e| e.to_string())?;
        let [r, i]: [f64; 2] = serde_json::from_value(row["epsilon_coefficients"][0].clone())
            .map_err(|e| e.to_string())?;
        let analytic = narrow(values[&key]);
        let native = C64::new(r, i);
        coefficient_discrepancy = coefficient_discrepancy.max(norm(analytic - native));
        coefficient_scale = coefficient_scale.max(norm(native));
        if source_comparisons.len() < 4 {
            source_comparisons.push(json!({"powers":key,"native":native,"analytic":analytic}));
        }
    }
    let direct=raw["witnesses"].as_array().ok_or("missing witness rows")?.iter().map(|w|{
        let x:[f64;11]=serde_json::from_value(w["cartesian_and_mu"].clone()).map_err(|e|e.to_string())?;
        let c:[[f64;2];3]=serde_json::from_value(w["epsilon_coefficients"].clone()).map_err(|e|e.to_string())?;
        let expected=c.into_iter().rev().fold(C64::default(),|v,[r,i]|v*(-2.5)+C64::new(r,i));
        let native=narrow(trace.at(x.map(F::from),9.));
        Ok::<_,String>(json!({"scalar_coordinates":w["scalar_coordinates"],"analytic_D9":native,"native_numerator_D9":expected,"scaled_difference":norm(native-expected)/(1.+norm(expected))}))
    }).collect::<Result<Vec<_>,_>>()?;
    let native_relative = coefficient_discrepancy / (1. + coefficient_scale);
    if !native_relative.is_finite()
        || native_relative > 1e-8
        || direct.iter().any(|r| {
            r["scaled_difference"]
                .as_f64()
                .is_none_or(|v| !v.is_finite() || v > 1e-8)
        })
    {
        return Err(format!(
            "analytic closed-box trace disagrees with the native signed tensor; largest coefficient discrepancy {native_relative}"
        ));
    }
    Ok(
        json!({"method":"Normalized closed eight-gamma pairings and external spectator-spin trace in 106-bit arithmetic on the exact eight-line scalar chart; 84 independent simplex samples and univariate Newton transformation. Independent rational homogeneous quotient functional at D=4.",
     "external_frame": if spec.d4_box_native_cartesian_frame { "archived binary64 Cartesian components" } else { "on-shell realization of the exact invariant chart" },
     "exact_chart_external_cartesian_maximum_shift":frame_movement,"four_dimensional_maximal_cut":four_dimensional_witnesses(variables,&values)?,"dimension":4,"phase_times_closed_dirac_trace_and_colour":"-i/18","coefficient_discrepancy_norm_over_source_max":native_relative,"maximum_coefficient_discrepancy":coefficient_discrepancy,"maximum_native_coefficient":coefficient_scale,
     "source_comparisons":source_comparisons,"comparison_with_D9_evaluated_native_polynomial":direct,
     "homogeneous_master_weights":master.map(narrow),"absolute_term_sums":absolute,"relative_to_absolute_term_sums":std::array::from_fn::<_,3,_>(|i|norm(narrow(master[i]))/absolute[i]),
     "analytic_epsilon_zero_source":values.iter().map(|(p,w)|json!({"powers":p,"real_imaginary":narrow(*w),"real_imaginary_low":narrow(*w-widen(narrow(*w)))})).collect::<Vec<_>>(),"seconds":start.elapsed().as_secs_f64()}),
    )
}
