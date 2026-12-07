//! Massive closed-top non-Abelian control for gg → tt̄H with H attached
//! to the open top line. The generic ttH bank transports A0, B0(s) and
//! C0(0,0,s) in units of mt². Run `gg_open_top_probe BOUNDARY_CACHE
//! [PUBLISHED_AMFLOW_DIRECTORY]`. The optional input checks the authors'
//! Laurent coefficients at their independent 1 TeV point. The fast
//! `--graphs-only` run checks the complete six-graph reduction matrix.
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "gg_open_top_probe/generated_graphs.rs"]
mod generated_graphs;
#[path = "support/closed_top_integrals.rs"]
mod parameter_integrals;

use controls::{Result, check, events, read_csv};
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product},
    families::{Family, Mass, Propagator, ScalarSector},
    master_bank::{BankPoint, PhysicalConnection, PreparedBank, PublishedBoundary, SectorCatalog},
    transport::ClosedTopPoint,
};
use serde_json::{Value, json};
use std::{
    array,
    f64::consts::PI,
    path::{Path, PathBuf},
    time::Instant,
};
use symbolica::prelude::{Rational, RealLike};
use symbolica_amflow::{FlowOptions, Precision, RunContext};

const LOOP: f64 = 0.5 / (16.0 * PI * PI);
const EULER: f64 = 0.577_215_664_901_532_9;

fn family(shifts: &[[i16; 4]]) -> Family {
    Family {
        propagators: shifts
            .iter()
            .map(|&shift| Propagator {
                mass: Mass::Top,
                shift,
            })
            .collect(),
    }
}

// D0=k²−1, D1=(k+p1)²−1, D2=(k+p1+p2)²−1. Project the massive three-gluon
// quark trace transversely along r=p1−p2. With (a,b,c)=(D0,D1,D2), its
// numerator over s D0 D1 D2 is
// 4 b[b−(a+c)/2+s] − 16/(d−2) [b−(a+c)/2+s/2][1+b+(b−a)(b−c)/s].
// After the contraction the signed pinches reduce to A0 and B(s), e.g.
// b³/(abc) → −s d/[2(d−1)] A0 + [d s²/4−s]/(d−1) B(s).
// Adding the transverse massive vacuum polarization gives scalar weights
// 12(d−2)/[(d−1)s], 2(d−4)/[(d−2)(d−1)]−24/[(d−1)s], −8/(d−2).
fn dimensional_weights(s: f64) -> [[f64; 3]; 5] {
    let inverse = |n: usize| (2.0_f64 / 3.0).powi(n as i32) / 3.0;
    array::from_fn(|n| {
        let x = inverse(n);
        let d2_over_d1 = if n == 0 { 2.0 * x } else { -x };
        let massless = -2.0 * (0..n).map(inverse).sum::<f64>();
        [12.0 * d2_over_d1 / s, massless - 24.0 * x / s, -4.0]
    })
}
fn weights(dimensional: &[[f64; 3]; 5], scale: f64) -> [[f64; 3]; 5] {
    let mut exponential = [LOOP; 5];
    for n in 1..5 {
        exponential[n] = exponential[n - 1] * (EULER + scale.ln()) / n as f64;
    }
    array::from_fn(|n| {
        array::from_fn(|j| {
            (0..=n)
                .map(|k| exponential[n - k] * dimensional[k][j])
                .sum()
        })
    })
}

// Integrate the second Feynman parameter of C0(0,0,s) first. With
// F=1−s x(1−x)−i0 this gives −Γ(1+ε)/(sε) ∫dx [F^{−ε}−1]/x.
// The same one-dimensional contour independently integrates B0(s).
fn one_parameter(s: f64, n: usize) -> [[C64; 3]; 5] {
    let z2 = PI * PI / 12.;
    let z3 = 1.202_056_903_159_594_2;
    let mut m = [[C64::default(); 3]; 5];
    for (t, w) in parameter_integrals::gauss_rule(n) {
        let (x, dx, _, l) = parameter_integrals::deform(t, -s, s, s);
        let log = C64::new(-EULER, 0.) - l;
        let b = dx * w;
        let c = b / (x * s);
        m[2][1] += b * l;
        m[3][1] += b * (l * l * 0.5 + z2);
        m[4][1] += b * (l * l * l / 6. + l * z2 - z3 / 3.);
        m[2][2] += c * log;
        m[3][2] += c * (-log * EULER - log * log / 2.);
        m[4][2] +=
            c * (log * (EULER * EULER / 2. + z2) + log * log * (EULER / 2.) + log * log * log / 6.);
    }
    let f = 1. - EULER;
    let g = f + EULER * EULER / 2. + z2;
    for (n, v) in [0., 1., f, g, g - EULER.powi(3) / 6. - EULER * z2 - z3 / 3.]
        .into_iter()
        .enumerate()
    {
        m[n][0] = C64::new(v, 0.);
    }
    m[1][1] = C64::new(1., 0.);
    m
}

// Independent two-particle cut. Evaluate the massive on-shell Dirac traces
// before any tensor reduction, with incoming polarizations X and r=p1−p2.
// The cut normalization is Im B0(s)=πβ. The two azimuths integrate the
// quadratic transverse polarization dependence exactly.
fn unitarity(s: f64) -> C64 {
    type V = [f64; 4];
    fn dot(a: V, b: V) -> f64 {
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    }
    fn tr4(a: V, b: V, c: V, d: V) -> f64 {
        4. * (dot(a, b) * dot(c, d) - dot(a, c) * dot(b, d) + dot(a, d) * dot(b, c))
    }
    fn tr6(a: V, b: V, c: V, d: V, e: V, f: V) -> f64 {
        dot(a, b) * tr4(c, d, e, f) - dot(a, c) * tr4(b, d, e, f) + dot(a, d) * tr4(b, c, e, f)
            - dot(a, e) * tr4(b, c, d, f)
            + dot(a, f) * tr4(b, c, d, e)
    }
    let beta = (1. - 4. / s).sqrt();
    let energy = s.sqrt() / 2.;
    let x = [0., 1., 0., 0.];
    let z = [0., 0., 0., 1.];
    let r = [0., 0., 0., 2. * energy];
    let mut cut = 0.;
    let rule = parameter_integrals::gauss_rule(96);
    for &(t, w) in &rule {
        let cos = 2. * t - 1.;
        let transverse = energy * beta * (1. - cos * cos).sqrt();
        for (kx, ky) in [(transverse, 0.), (0., transverse)] {
            let a = [-energy, -kx, -ky, -energy * beta * cos];
            let b = [0., -kx, -ky, energy + a[3]];
            let c = [energy, -kx, -ky, a[3]];
            let vacuum = (tr4(z, a, z, c) + 4. * dot(z, z)) / s;
            let triangle =
                (tr6(r, a, x, b, x, c) + tr4(r, a, x, x) + tr4(r, x, b, x) + tr4(r, x, x, c))
                    / (s * (dot(b, b) - 1.));
            cut += w * (vacuum + triangle) / 2.;
        }
    }
    // The angular cut integrates to Im W/π=(1−β²)[atanh(β)*2−2β].
    // A once-subtracted dispersion relation with decoupling W(0)=0 fixes
    // the real part. Subtract the moving pole inside the principal value;
    // t=1−y⁴ smooths the logarithmic high-energy endpoint.
    let density = |t: f64, gap: f64| gap * (1. + t) * (((1. + t) / gap).ln() - 2. * t);
    let rho = density(beta, 1. - beta);
    let mut real = rho * ((1. - beta * beta) / (beta * beta)).ln();
    for (y, w) in rule {
        let gap = y.powi(4);
        let t = 1. - gap;
        let quotient = if (t - beta).abs() < 1e-10 {
            2. * beta * (3. * beta - ((1. + beta) / (1. - beta)).ln())
        } else {
            2. * t * (density(t, gap) - rho) / ((t - beta) * (t + beta))
        };
        real += w * 4. * y.powi(3) * quotient;
    }
    C64::new(real, PI * beta * cut) * LOOP
}

fn published(
    dir: &Path,
    bank: &PreparedBank,
    columns: [usize; 3],
    warm: &FlowOptions,
    ctx: &RunContext,
) -> Result<Value> {
    let point = PublishedBoundary::point();
    let o = [0, 0, 0, 0];
    let q = [1, 1, 0, 0];
    let t = [0, 0, 1, 1];
    let keys = [
        family(&[o]),
        family(&[o, q]),
        family(&[o, [1, 0, 0, 0], q]),
        family(&[o, t]),
        family(&[q, t]),
        family(&[o, q, t]),
    ]
    .map(|f| ScalarSector::from_family(&f));
    let authors = PublishedBoundary::load(dir, &keys, 2)?;
    let s = point.coordinates[0].clone();
    let top = ClosedTopPoint {
        s: s.clone(),
        u: point
            .coordinates
            .iter()
            .fold(&point.higgs_mass_squared + &Rational::from(4), |x, y| x - y),
        h: point.higgs_mass_squared,
    };
    let mut target = bank.connection.anchor.clone();
    target.coordinates[0] = s;
    let native = bank.evaluate_at(&target, warm, ctx)?;
    let fine = parameter_integrals::closed_top_parameter_spectra(&top, 768);
    let coarse = parameter_integrals::closed_top_parameter_spectra(&top, 384);
    // The contour orders its five masters as C(s,u,h), B(s), B(u), B(h), A.
    let mut report = Vec::new();
    let comparison_precision = Precision::decimal(80)?;
    for (j, label) in ["A", "B(s)", "C(0,0,s)", "B(u)", "B(h)", "C(s,u,h)"]
        .into_iter()
        .enumerate()
    {
        for (n, power) in (-2..=2).enumerate() {
            let public = &authors.ordered[j].coefficients[&power];
            let expected = C64::new(public.re.to_f64(), public.im.to_f64());
            let public_error = authors.ordered[j].comparison_errors[&power].to_f64();
            let (calculated, own_error, diff, roundoff, source) = if j < 3 {
                let value = &native.coefficients[n][columns[j]];
                (
                    C64::new(value.re.to_f64(), value.im.to_f64()),
                    native.errors[n][columns[j]].to_f64(),
                    comparison_precision
                        .norm(&comparison_precision.sub(value, public))
                        .to_f64(),
                    8. * 2.0_f64.powi(-(native.working_bits as i32)),
                    "native differential equation",
                )
            } else {
                let k = [2, 3, 0][j - 3];
                let value = fine[k][n];
                (
                    value,
                    (value - coarse[k][n]).norm_squared().sqrt(),
                    (value - expected).norm_squared().sqrt(),
                    2e-12,
                    "timelike Feynman parameters",
                )
            };
            let tolerance = 3. * public_error
                + 3. * own_error
                + roundoff * (1. + calculated.norm_squared().sqrt());
            if diff > tolerance || !diff.is_finite() {
                return Err(format!("{label} at public invariant ε^{power}: difference {diff:e}, bound {tolerance:e}").into());
            }
            report.push(json!({"master":label,"power":power,"independent_source":source,
                "public":expected,"calculated":calculated,"difference":diff,"public_error":public_error,"independent_error":own_error}));
        }
    }
    Ok(json!({"s":top.s.to_string(),"u":top.u.to_string(),"h":top.h.to_string(),"entries":report}))
}

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let directory = PathBuf::from(args.next().ok_or("provide a boundary-cache directory")?);
    let public_directory = args.next().map(PathBuf::from);
    let events = events()?;
    let graphs = generated_graphs::Graphs::new()?;
    let mut graph_checks = std::collections::BTreeMap::new();
    for e in &events {
        let b = GgBorn::from_point(&e.point)?;
        let s = b.s_hat / b.top_mass.powi(2);
        graph_checks.insert(
            e.name.clone(),
            graphs.check(&e.point, &b, &dimensional_weights(s))?,
        );
    }
    if directory.as_os_str() == "--graphs-only" {
        println!("{}", serde_json::to_string_pretty(&graph_checks)?);
        return Ok(());
    }
    let light_madloop = read_csv("oracle/gg_light.csv")?;
    let heavy_madloop = read_csv("oracle/gg_open_heavy.csv")?;
    let ctx = RunContext::default();
    let source_opt = FlowOptions {
        digits: 18,
        workers: 1,
        ..Default::default()
    };
    let warm = FlowOptions {
        digits: 10,
        guard_digits: 5,
        workers: 1,
        ..Default::default()
    };
    let origin = [0, 0, 0, 0];
    let p1 = [1, 0, 0, 0];
    let q = [1, 1, 0, 0];
    let tri = family(&[origin, p1, q]);
    let sectors = [family(&[origin]), family(&[origin, q]), tri.clone()]
        .map(|f| ScalarSector::from_family(&f));
    let catalog = SectorCatalog::from_families([tri]);
    // All Feynman polynomials in this subspace depend on s alone.
    let mut anchor = BankPoint::from_point(&events[0].point)?;
    anchor.coordinates[0] = Rational::from(16);
    let start = Instant::now();
    let connection = PhysicalConnection::new(
        &catalog,
        anchor.clone(),
        vec![[1, 0, 0, 0, 0].map(Rational::from)],
    )?;
    if connection.masters.len() != 3 {
        return Err("all-heavy on-shell gluon triangle requires three masters".into());
    }
    let columns = sectors.map(|k| connection.masters.iter().position(|m| m == &k));
    let [Some(a), Some(b), Some(c)] = columns else {
        return Err("mismatched A0/B0/C0 ordered sectors".into());
    };
    let (prepared, hit) = connection.prepare_cached(&directory, 2, &source_opt, &ctx)?;
    let preparation = json!({"seconds":start.elapsed().as_secs_f64(),"disk_hit":hit,
        "native_amf_seconds":prepared.preparation().amf.as_secs_f64(),"source_verified_digits":prepared.preparation().source_verified_digits});
    let mut points = Vec::new();
    for e in events {
        let start = Instant::now();
        let born = GgBorn::from_point(&e.point)?;
        let born_s = start.elapsed().as_secs_f64();
        let s = born.s_hat / born.top_mass.powi(2);
        let mut target = anchor.clone();
        target.coordinates[0] = Rational::try_from(s)?;
        let start = Instant::now();
        let solution = prepared.evaluate_at(&target, &warm, &ctx)?;
        let master_s = start.elapsed().as_secs_f64();
        let masters: [[C64; 3]; 5] = array::from_fn(|n| {
            [a, b, c].map(|i| {
                let v = &solution.coefficients[n][i];
                C64::new(v.re.to_f64(), v.im.to_f64())
            })
        });
        // A0/(exp(−γ ε)) and B0 on the physical top-pair cut, plus its
        // scalar triangle obtained from the massive on-shell Feynman parameters.
        let beta = (1.0 - 4.0 / s).sqrt();
        let log = C64::new(((1.0 + beta) / (1.0 - beta)).ln(), -PI);
        let bs = C64::new(2., 0.) - log * beta;
        let cs = log * log / (2. * s);
        let analytic = [C64::new(1. - EULER, 0.), bs - EULER, cs];
        let mut maximum = 0.0_f64;
        for j in 0..3 {
            maximum = maximum.max(check(
                "finite master Re",
                masters[2][j].re,
                analytic[j].re,
                3e-11,
                5e-11,
            )?);
            maximum = maximum.max(check(
                "finite master Im",
                masters[2][j].im,
                analytic[j].im,
                3e-11,
                5e-11,
            )?);
        }
        let fine = one_parameter(s, 384);
        let coarse = one_parameter(s, 192);
        let mut max_contour_difference = 0.0_f64;
        for n in 0..5 {
            for j in 0..3 {
                let delta = (masters[n][j] - fine[n][j]).norm_squared().sqrt();
                let quadrature_error = (fine[n][j] - coarse[n][j]).norm_squared().sqrt();
                let bound = 3. * solution.errors[n][[a, b, c][j]].to_f64()
                    + 3. * quadrature_error
                    + 3e-12 * (1. + fine[n][j].norm_squared().sqrt());
                if !delta.is_finite() || delta > bound {
                    return Err(format!("complete one-dimensional master {j} at ε^{} differs by {delta:e}, bound {bound:e}",n as i32-2).into());
                }
                max_contour_difference = max_contour_difference.max(delta);
            }
        }
        let start = Instant::now();
        let dimensional = dimensional_weights(s);
        let prefactors = weights(&dimensional, e.mu_squared / born.top_mass.powi(2));
        let weight: [C64; 5] = array::from_fn(|n| {
            (0..=n).fold(C64::default(), |sum, j| {
                (0..3).fold(sum, |value, k| value + masters[n - j][k] * prefactors[j][k])
            })
        });
        let weight_s = start.elapsed().as_secs_f64();
        let finite = (C64::new(-2. / 3., 0.) - bs * (8. / s) - cs * 4.) * LOOP;
        for pole in &weight[..2] {
            check("bare massive commutator pole Re", pole.re, 0., 1e-12, 0.)?;
            check("bare massive commutator pole Im", pole.im, 0., 1e-12, 0.)?;
        }
        check(
            "finite commutator Re",
            weight[2].re,
            finite.re,
            2e-13,
            5e-11,
        )?;
        check(
            "finite commutator Im",
            weight[2].im,
            finite.im,
            2e-13,
            5e-11,
        )?;
        let unitarity_weight = unitarity(s);
        let unitarity_difference = (unitarity_weight - weight[2]).norm_squared().sqrt();
        if !unitarity_difference.is_finite() || unitarity_difference > 1e-12 {
            return Err(format!(
                "massive unitarity and dispersion at s={s} differ by {unitarity_difference:e}"
            )
            .into());
        }
        let start = Instant::now();
        let mut sum = [C64::default(); 5];
        let mut projections = [[C64::default(); 5]; 16];
        for (i, h) in born.helicities.iter().enumerate() {
            let tree = [h.amplitudes[0], h.amplitudes[1], C64::default()];
            let commutator = [
                h.light_quark_current,
                -h.light_quark_current,
                C64::default(),
            ];
            let overlap = colour_inner_product(&tree, &GG_COLOUR_GRAM, &commutator) * 2.;
            let projected = weight.map(|x| overlap * x);
            projections[i] = projected;
            if h.helicities[0] != h.helicities[1] {
                check(
                    "unlike gluon helicities Re",
                    projected[2].re,
                    0.,
                    1e-13 * h.colour_sum,
                    0.,
                )?;
                check(
                    "unlike gluon helicities Im",
                    projected[2].im,
                    0.,
                    1e-13 * h.colour_sum,
                    0.,
                )?;
            }
            for (v, p) in sum.iter_mut().zip(&projected) {
                *v += p;
            }
        }
        let projection_s = start.elapsed().as_secs_f64();
        let helicities = born
            .helicities
            .iter()
            .zip(projections)
            .map(|(h, v)| json!({"helicities":h.helicities,"finite":v[2]}))
            .collect::<Vec<_>>();
        // MadLoop's measured massless triangle and bubble sum isolates the
        // identical colour commutator with known finite weight −2 T_F/(3·16π²).
        // This checks the signed external-state overlap independently of the
        // mass dependence in the three scalar masters above.
        let mut matrix_rows = 0;
        let mut maximum_oracle_residual = 0.0_f64;
        let mut direct_maximum = 0.0_f64;
        let mut direct_relative = 0.0_f64;
        for row in light_madloop.iter().filter(|r| r["point"] == e.name) {
            let h = &row["helicity"];
            let computed = if h == "sum" {
                sum
            } else {
                projections[h.bytes().fold(0, |i, c| 2 * i + usize::from(c == b'+'))]
            };
            let reference = C64::new(
                row["light_bare_re_eps_0"].parse()?,
                row["light_bare_im_eps_0"].parse()?,
            ) * finite
                / (-2. * LOOP / 3.);
            let norm: f64 = row["born"].parse()?;
            let difference = (computed[2] - reference).norm_squared().sqrt();
            if difference > 3e-12 * norm + 5e-10 * reference.norm_squared().sqrt() {
                return Err(format!(
                    "MadLoop commutator {} {h}: difference {difference:e}",
                    e.name
                )
                .into());
            }
            if norm > 0. {
                maximum_oracle_residual = maximum_oracle_residual.max(difference / norm);
            }
            let massive = heavy_madloop
                .iter()
                .find(|r| r["point"] == e.name && &r["helicity"] == h)
                .ok_or("missing massive-spectator oracle row")?;
            for (n, power) in ["m2", "m1", "0"].into_iter().enumerate() {
                let reference = C64::new(
                    massive[&format!("open_heavy_bare_re_eps_{power}")].parse()?,
                    massive[&format!("open_heavy_bare_im_eps_{power}")].parse()?,
                );
                let delta = (computed[n] - reference).norm_squared().sqrt();
                let magnitude = reference.norm_squared().sqrt();
                if !delta.is_finite() || delta > 3e-12 * norm + 5e-10 * magnitude {
                    return Err(format!(
                        "massive MadLoop {} {h} ε^{power} differs by {delta:e}",
                        e.name
                    )
                    .into());
                }
                if norm > 0. {
                    direct_maximum = direct_maximum.max(delta / norm);
                }
                if magnitude > 1e-10 * norm {
                    direct_relative = direct_relative.max(delta / magnitude);
                }
            }
            matrix_rows += 1;
        }
        if e.paper.is_none() && matrix_rows != 17 {
            return Err("missing MadLoop commutator rows".into());
        }
        points.push(json!({"point":e.name,"published_amplitude_point":e.paper.is_some(),"s_over_mt_squared":s,"scalar_weight":weight,
            "generated_graphs":graph_checks[&e.name],
            "complex_interference":sum,"helicities":helicities,"master_finite_max_absolute_difference":maximum,
            "master_contour_through_eps_2_max_difference":max_contour_difference,
            "independent_cut_and_dispersion_finite":unitarity_weight,"unitarity_difference":unitarity_difference,
            "external_commutator_vs_MadLoop_light":{"rows":matrix_rows,"max_abs_over_born":maximum_oracle_residual},
            "direct_massive_MadLoop":{"rows":matrix_rows,"max_abs_over_born":direct_maximum,"max_relative_above_1e-10_born":direct_relative},
            "charts":solution.diagnostics.steps,"verified_digits":solution.verified_digits,
            "seconds":{"physical_transport":master_s,"born_and_currents":born_s,"master_weights":weight_s,"all_helicity_colour_projection":projection_s}}));
    }
    let public = public_directory
        .as_deref()
        .map(|dir| published(dir, &prepared, [a, b, c], &warm, &ctx))
        .transpose()?;
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"scope":"gg closed top, Higgs on open quark line, vacuum polarization and three-gluon triangles",
        "normalization":"unit strong and Yukawa coupling, one T_F/(16 pi²), 2<Born|loop>, spin and colour summed, bare and decoupled UV coincide",
        "epsilon_powers":[-2,-1,0,1,2],"source":preparation,"points":points,"independent_published_masters":public})
        )?
    );
    Ok(())
}
