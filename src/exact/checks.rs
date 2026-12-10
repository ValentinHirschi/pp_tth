//! Checks of the exact tables that do not reuse their construction.
//!
//! C1 evaluates the native network directly at random integer loop momenta
//! in random spin dimension 6…9 (9 is never used by the construction; the
//! first sample of every graph is forced to D_s = 9) and
//! compares with the reconstructed rational table, mod a prime that was not
//! used to build it. C2 compares with the binary64 helicity-amplitude path
//! (`TwoLoopNumerator::direct_at_transverse_grams` and the hand-coded Born).
use crate::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, QQBAR_COLOUR_GRAM, QqBorn},
    contraction::{ColourHelicities, ExactBinding, SPIN_DIMENSIONS, TwoLoopNumerator},
    exact::{
        born::{BornKinematics, gg_ward},
        driver::{Exact3, Job, PointRings, image},
        family::{Chart, ChartData, evaluate_requests, evaluate_words},
        field::{HighPrecision, Ring},
        point::{ExactPoint, minkowski},
    },
    families::Channel,
    kinematics::PhaseSpacePoint,
};
use rug::Rational;
use serde::Serialize;
use std::collections::BTreeMap;

/// SplitMix64.
pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// Uniform integer in [−n, n].
    pub fn int(&mut self, n: i64) -> i64 {
        (self.next() % (2 * n as u64 + 1)) as i64 - n
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

fn random_vector<R: Ring>(r: &R, rng: &mut Rng, d: usize, scale: i64, den: i64) -> Result<Vec<R::E>, String> {
    (0..d)
        .map(|_| r.rational(&Rational::from((rng.int(scale), den))))
        .collect()
}

fn eps_of<R: Ring>(r: &R, d: usize) -> Result<R::E, String> {
    r.rational(&Rational::from((4 - d as i64, 2)))
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct ExactCheck {
    pub samples: usize,
    pub mismatches: usize,
    pub spin_dimensions: Vec<usize>,
}

impl ExactCheck {
    pub fn passed(&self) -> bool {
        self.samples > 0 && self.mismatches == 0
    }
}

/// C1 for one graph: network value against the reconstructed ρ polynomial.
pub fn c1_graph<R: Ring>(
    r: &R,
    job: &Job,
    rings: &PointRings<R>,
    words: &BTreeMap<[u8; 11], Exact3>,
    samples: usize,
    rng: &mut Rng,
) -> Result<ExactCheck, String> {
    let bind = ExactBinding::new(&job.graph, r, rings.data(job.channel))?;
    let chart = rings.chart(job.map.chart);
    let img = image(r, words)?;
    let mh2 = &rings.data(job.channel).mh2;
    let mut out = ExactCheck::default();
    for s in 0..samples {
        // The first sample always holds out D_s = 9, which the construction
        // never uses; the rest are drawn uniformly from 6…9.
        let dim = if s == 0 {
            SPIN_DIMENSIONS.len() - 1
        } else {
            rng.below(SPIN_DIMENSIONS.len())
        };
        let d = SPIN_DIMENSIONS[dim];
        let kt = random_vector(r, rng, d, 50, 1)?;
        let lt = random_vector(r, rng, d, 50, 1)?;
        let rho = chart.rho(r, &kt, &lt, mh2);
        let (k, l) = chart.native(r, &job.map, &kt, &lt);
        let direct = bind.value(dim, &k, &l)?;
        let table = evaluate_words(r, &img, &rho, &eps_of(r, d)?);
        out.samples += 1;
        out.spin_dimensions.push(d);
        if direct != table {
            out.mismatches += 1;
        }
    }
    Ok(out)
}

/// C1 for a family sum: Σ_G N_G / Π ρ^n_G against Σ_a C_a Π ρ^(−a), with
/// the network evaluated once per graph at the common T1 loop momenta. The
/// members are the jobs of the given cell (None: every cell) in the chart.
pub fn c1_family<R: Ring>(
    r: &R,
    jobs: &[&Job],
    rings: &PointRings<R>,
    (cell, chart): (Option<&str>, Chart),
    table: &BTreeMap<[i32; 11], [R::E; 3]>,
    samples: usize,
    rng: &mut Rng,
) -> Result<ExactCheck, String> {
    let members: Vec<&&Job> = jobs
        .iter()
        .filter(|j| j.map.chart == chart && cell.is_none_or(|c| j.entry.cell == c))
        .collect();
    let binds = members
        .iter()
        .map(|j| ExactBinding::new(&j.graph, r, rings.data(j.channel)))
        .collect::<Result<Vec<_>, _>>()?;
    let cd: &ChartData<R::E> = rings.chart(chart);
    let mh2 = &rings.data(Channel::Gg).mh2;
    let mut out = ExactCheck::default();
    for _ in 0..samples {
        let dim = rng.below(SPIN_DIMENSIONS.len());
        let d = SPIN_DIMENSIONS[dim];
        let kt = random_vector(r, rng, d, 50, 1)?;
        let lt = random_vector(r, rng, d, 50, 1)?;
        let rho = cd.rho(r, &kt, &lt, mh2);
        let inv: Vec<R::E> = rho.iter().map(|x| r.inv(x)).collect::<Result<_, _>>()?;
        let mut direct = r.zero();
        for (job, bind) in members.iter().zip(&binds) {
            let (k, l) = cd.native(r, &job.map, &kt, &lt);
            let mut v = bind.value(dim, &k, &l)?;
            for (j, &n) in job.map.powers.iter().enumerate() {
                v = r.mul(&v, &r.pow(&inv[j], n as u32));
            }
            direct = r.add(&direct, &v);
        }
        let from_table = evaluate_requests(r, table, &rho, &eps_of(r, d)?)?;
        out.samples += 1;
        out.spin_dimensions.push(d);
        if direct != from_table {
            out.mismatches += 1;
        }
    }
    Ok(out)
}

/// Σ_h Σ_ij G_ij conj(B_i(h)) A_j(h) of a binary64 colour/helicity row.
pub fn born_projection(
    channel: Channel,
    point: &PhaseSpacePoint,
    rows: &ColourHelicities,
) -> Result<C64, String> {
    let mut out = C64::default();
    match channel {
        Channel::Gg => {
            let born = GgBorn::from_point(point)?;
            for (h, row) in born.helicities.iter().zip(rows) {
                let [a, b] = h.amplitudes;
                let bv = [a, b, C64::default()];
                for i in 0..3 {
                    for j in 0..3 {
                        out += bv[i].conj() * row[j] * GG_COLOUR_GRAM[i][j];
                    }
                }
            }
        }
        Channel::Qqbar => {
            let born = QqBorn::from_point(point)?;
            for (h, row) in born.helicities.iter().zip(rows) {
                let bv = [h.amplitude, C64::default()];
                for i in 0..2 {
                    for j in 0..2 {
                        out += bv[i].conj() * row[j] * QQBAR_COLOUR_GRAM[i][j];
                    }
                }
            }
        }
    }
    Ok(out)
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct FloatCheck {
    pub samples: usize,
    pub max_scaled_error: f64,
    pub largest_value: f64,
}

pub fn abs(z: C64) -> f64 {
    z.re.hypot(z.im)
}

/// C2 for one graph: the table (evaluated in 320-bit arithmetic at real
/// loop momenta) against the binary64 helicity path at the same momenta.
pub fn c2_graph(
    job: &Job,
    point: &ExactPoint,
    words: &BTreeMap<[u8; 11], Exact3>,
    samples: usize,
    rng: &mut Rng,
) -> Result<FloatCheck, String> {
    let hp = HighPrecision::default();
    let rings = PointRings::new(&hp, point, &Default::default())?;
    let chart = rings.chart(job.map.chart);
    let img = image(&hp, words)?;
    let mh2 = &rings.data(job.channel).mh2;
    let fp = point.f64_point()?;
    let mut out = FloatCheck::default();
    for _ in 0..samples {
        let d = SPIN_DIMENSIONS[rng.below(SPIN_DIMENSIONS.len())];
        let kt = random_vector(&hp, rng, d, 64, 32)?;
        let lt = random_vector(&hp, rng, d, 64, 32)?;
        let rho = chart.rho(&hp, &kt, &lt, mh2);
        let (k, l) = chart.native(&hp, &job.map, &kt, &lt);
        let f = |z: &rug::Complex| z.real().to_f64();
        let transverse = |a: &[rug::Complex], b: &[rug::Complex]| -> f64 {
            (4..d).map(|i| f(&a[i]) * f(&b[i])).sum()
        };
        let mut x = [0.; 11];
        for i in 0..4 {
            x[i] = f(&k[i]);
            x[4 + i] = f(&l[i]);
        }
        x[8] = transverse(&k, &k);
        x[9] = transverse(&k, &l);
        x[10] = transverse(&l, &l);
        let rows = TwoLoopNumerator::direct_at_transverse_grams(&job.diagram, job.channel, &fp, d, &[x])?;
        let direct = born_projection(job.channel, &fp, &rows[0])?;
        let t = evaluate_words(&hp, &img, &rho, &eps_of(&hp, d)?);
        let (re, im) = HighPrecision::to_f64(&t);
        let table = C64::new(re, im);
        let scale = abs(direct).max(abs(table)).max(1e-300);
        out.samples += 1;
        out.max_scaled_error = out.max_scaled_error.max(abs(direct - table) / scale);
        out.largest_value = out.largest_value.max(abs(direct));
    }
    Ok(out)
}

/// Born Ward identities with on-shell heavy quarks, exactly (see
/// `born::gg_ward`): (checked, nonzero, nonzero physical controls).
pub fn born_ward<R: Ring>(r: &R, point: &ExactPoint) -> Result<(usize, usize, usize), String> {
    let kin = BornKinematics {
        p: point.momenta(r)?,
        mh2: r.rational(&point.higgs_mass_squared)?,
    };
    gg_ward(r, &kin)
}

/// Error statistics of one ε power over a set of coefficients.
#[derive(Clone, Debug, Default, Serialize)]
pub struct ErrorStats {
    /// max |exact| over the coefficients of this order (the scale).
    pub scale: f64,
    pub coefficients: usize,
    pub max_abs_error: f64,
    /// |fitted − exact| / scale.
    pub max_scaled_error: f64,
    pub median_scaled_error: f64,
    pub p90_scaled_error: f64,
    /// Coefficients that vanish exactly but are nonzero in the fit.
    pub noise_coefficients: usize,
    pub max_scaled_noise: f64,
    /// Coefficients that are nonzero exactly.
    pub exact_nonzero: usize,
    /// max |fitted − exact| / |exact| over exact-nonzero coefficients above
    /// 1e-6 of the scale.
    pub max_relative_error_of_large: f64,
}

fn stats(pairs: &[(C64, C64)]) -> ErrorStats {
    let scale = pairs.iter().map(|(_, e)| abs(*e)).fold(0., f64::max);
    let mut scaled: Vec<f64> = Vec::with_capacity(pairs.len());
    let mut out = ErrorStats {
        scale,
        coefficients: pairs.len(),
        ..Default::default()
    };
    for (f, e) in pairs {
        let err = abs(*f - *e);
        out.max_abs_error = out.max_abs_error.max(err);
        let s = if scale > 0. { err / scale } else { err };
        scaled.push(s);
        if abs(*e) <= 1e-60 * scale.max(1e-300) {
            if abs(*f) > 0. {
                out.noise_coefficients += 1;
                out.max_scaled_noise = out.max_scaled_noise.max(s);
            }
        } else {
            out.exact_nonzero += 1;
            if abs(*e) >= 1e-6 * scale {
                out.max_relative_error_of_large = out.max_relative_error_of_large.max(err / abs(*e));
            }
        }
    }
    scaled.sort_by(f64::total_cmp);
    if let Some(&m) = scaled.last() {
        out.max_scaled_error = m;
        out.median_scaled_error = scaled[scaled.len() / 2];
        out.p90_scaled_error = scaled[(scaled.len() * 9) / 10];
    }
    out
}

#[derive(Clone, Debug, Serialize)]
pub struct FitReport {
    pub fit_seconds: f64,
    pub comparison_seconds: f64,
    /// Native Cartesian/μ coefficients of the binary64 fit, per ε power.
    pub cartesian: [ErrorStats; 3],
    /// The fit re-expanded in the chart's ρ words, per ε power.
    pub words: [ErrorStats; 3],
}

fn hp_c64(z: &rug::Complex) -> C64 {
    let (re, im) = HighPrecision::to_f64(z);
    C64::new(re, im)
}

/// C3: the binary64 fit of `TwoLoopNumerator` (Born-projected) against the
/// exact table, on the fit's own Cartesian/μ monomials and on ρ words.
pub fn fit_comparison(
    job: &Job,
    point: &ExactPoint,
    words: &BTreeMap<[u8; 11], Exact3>,
) -> Result<FitReport, String> {
    use crate::contraction::{NodeTable, interpolate_lower_set};
    use crate::exact::family::{evaluate_polynomial, rho_node, rho_sites};
    let fp = point.f64_point()?;
    let t = std::time::Instant::now();
    let fit = TwoLoopNumerator::from_diagram(&job.diagram, job.channel, &fp, 1 << 20)?;
    let fit_seconds = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let fitted: BTreeMap<[u8; 11], [C64; 3]> = fit
        .coefficients
        .iter()
        .map(|(k, c)| -> Result<_, String> {
            Ok((
                *k,
                [
                    born_projection(job.channel, &fp, &c[0])?,
                    born_projection(job.channel, &fp, &c[1])?,
                    born_projection(job.channel, &fp, &c[2])?,
                ],
            ))
        })
        .collect::<Result<_, _>>()?;
    let hp = HighPrecision::default();
    let rings = PointRings::new(&hp, point, &Default::default())?;
    let chart = rings.chart(job.map.chart);
    let mh2 = rings.data(job.channel).mh2.clone();
    let img = image(&hp, words)?;
    let d = 6;
    // Exact table on the fit's Cartesian lower set.
    let sites = job.graph.sites();
    let nodes = NodeTable::new(&hp, &sites)?;
    let mut per_eps: Vec<BTreeMap<[u8; 11], rug::Complex>> = vec![BTreeMap::new(); 3];
    for key in &sites {
        let x: [rug::Complex; 11] = std::array::from_fn(|i| nodes.value(i, key[i]).clone());
        let mut k = vec![hp.zero(); d];
        let mut l = vec![hp.zero(); d];
        k[..4].clone_from_slice(&x[..4]);
        l[..4].clone_from_slice(&x[4..8]);
        let a = hp.sqrt_real(&x[8])?;
        let b = hp.div(&x[9], &a)?;
        let c = hp.sqrt_real(&hp.sub(&x[10], &hp.mul(&b, &b)))?;
        k[4] = a;
        l[4] = b;
        l[5] = c;
        let (kt, lt) = chart.t1_from_native(&hp, &job.map, &k, &l)?;
        let rho = chart.rho(&hp, &kt, &lt, &mh2);
        for (e, v) in evaluate_polynomial(&hp, &img, &rho).into_iter().enumerate() {
            per_eps[e].insert(*key, v);
        }
    }
    for m in per_eps.iter_mut() {
        interpolate_lower_set(&hp, m, &sites, &nodes);
    }
    let zero = C64::default();
    let cartesian: [ErrorStats; 3] = std::array::from_fn(|e| {
        let pairs: Vec<(C64, C64)> = sites
            .iter()
            .map(|k| {
                (
                    fitted.get(k).map_or(zero, |c| c[e]),
                    hp_c64(&per_eps[e][k]),
                )
            })
            .collect();
        stats(&pairs)
    });
    // The fit re-expanded in ρ words (as a chart map of fitted numerators does).
    let ranks = crate::exact::family::t1_ranks(&job.graph, &job.map)?;
    let rsites = rho_sites(&chart.groups, ranks);
    let rnodes = NodeTable::with_nodes(&hp, &rsites, rho_node)?;
    let poly: BTreeMap<[u8; 11], [rug::Complex; 3]> = fitted
        .iter()
        .map(|(k, c)| (*k, c.map(|z| hp.complex(z.re, z.im))))
        .collect();
    let mut fit_words: Vec<BTreeMap<[u8; 11], rug::Complex>> = vec![BTreeMap::new(); 3];
    for w in &rsites {
        let rho: [rug::Complex; 11] = std::array::from_fn(|i| rnodes.value(i, w[i]).clone());
        let (kt, lt) = chart.t1_momenta(&hp, &rho, d)?;
        let (k, l) = chart.native(&hp, &job.map, &kt, &lt);
        let tr = |a: &[rug::Complex], b: &[rug::Complex]| {
            (4..d).fold(hp.zero(), |acc, i| hp.mul_add(&acc, &a[i], &b[i]))
        };
        let x: [rug::Complex; 11] = std::array::from_fn(|i| match i {
            0..4 => k[i].clone(),
            4..8 => l[i - 4].clone(),
            8 => tr(&k, &k),
            9 => tr(&k, &l),
            _ => tr(&l, &l),
        });
        for (e, v) in evaluate_polynomial(&hp, &poly, &x).into_iter().enumerate() {
            fit_words[e].insert(*w, v);
        }
    }
    for m in fit_words.iter_mut() {
        interpolate_lower_set(&hp, m, &rsites, &rnodes);
    }
    let words: [ErrorStats; 3] = std::array::from_fn(|e| {
        let pairs: Vec<(C64, C64)> = rsites
            .iter()
            .map(|w| {
                (
                    hp_c64(&fit_words[e][w]),
                    img.get(w).map_or(zero, |c| hp_c64(&c[e])),
                )
            })
            .collect();
        stats(&pairs)
    });
    Ok(FitReport {
        fit_seconds,
        comparison_seconds: t.elapsed().as_secs_f64(),
        cartesian,
        words,
    })
}

/// C4 for one one-loop graph at an exact point, at D_s = 6, 7, 8.
#[derive(Clone, Debug, Default, Serialize)]
pub struct OneLoopControl {
    pub graph: String,
    pub rank: usize,
    pub closed_fermion: bool,
    pub scalar_targets: usize,
    pub samples: usize,
    /// |exact − Σ_targets c·ΠX| / max(Σ|c·ΠX|, |exact|) (numerator.rs route).
    pub targets_max_scaled_error: f64,
    /// |exact − GraphContraction| / |exact| at the same canonical K.
    pub native_max_scaled_error: f64,
    pub largest_value: f64,
    /// Largest |target term| and |binary64 GraphContraction| value (absolute
    /// scales, for graphs whose exact value vanishes).
    pub largest_target_term: f64,
    pub largest_native_value: f64,
}

/// C4: the exact Born-density network of a one-loop graph (evaluated in
/// 320-bit arithmetic at rational loop momenta) against the covariant scalar
/// targets of `numerator::LoopNumerator` contracted by `WeightContraction`
/// and against the binary64 helicity route `GraphContraction`. The target
/// polynomial is compared pointwise: after the Born contraction the
/// numerator depends on the (D_s−4)-dimensional part of K only through its
/// square, so the HV tensor reduction is exact at D = D_s.
pub fn c4_one_loop(
    diagram: &feynkit_graph::FeynmanDiagram,
    channel: Channel,
    point: &ExactPoint,
    samples: usize,
    rng: &mut Rng,
) -> Result<OneLoopControl, String> {
    use crate::{
        contraction::{ExactOneLoop, ExactPointData, GraphContraction, WeightContraction},
        families::Mass,
        numerator::{Coordinate, LoopNumerator, ProjectionFrame},
    };
    use symbolica::atom::Atom;
    let hp = HighPrecision::default();
    let data = ExactPointData::new(&hp, point, channel)?;
    let exact = ExactOneLoop::new(diagram, channel)?;
    let numerator = LoopNumerator::from_diagram(diagram)?;
    let invariants = point.named_invariants().map(|q| {
        Atom::parse(&format!("({})/({})", q.numer(), q.denom()), "pp_tth", Default::default())
            .expect("integer ratio")
    });
    let frame = ProjectionFrame::new(&numerator.route.family, invariants)?;
    if frame.family != exact.family {
        return Err("C4 routings disagree on the canonical family".into());
    }
    let weights = numerator.targets(&frame)?;
    let fp = point.f64_point()?;
    let mut powers: Vec<i16> = exact.powers.iter().map(|&n| n as i16).collect();
    powers.resize(frame.slots(), 0);
    let mut out = OneLoopControl {
        graph: diagram.name().to_owned(),
        rank: exact.rank(),
        closed_fermion: exact.closed_fermion,
        scalar_targets: weights.terms.len(),
        ..Default::default()
    };
    let f = |z: &rug::Complex| {
        let (re, im) = HighPrecision::to_f64(z);
        C64::new(re, im)
    };
    for (dim, &d) in SPIN_DIMENSIONS[..3].iter().enumerate() {
        let contracted = WeightContraction::new(&weights, channel, d, exact.closed_fermion)?
            .evaluate(&fp)?
            .into_iter()
            .map(|(key, rows)| Ok((key, born_projection(channel, &fp, &rows)?)))
            .collect::<Result<BTreeMap<_, _>, String>>()?;
        let native = GraphContraction::new(diagram, channel, d)?;
        for _ in 0..samples.div_ceil(3) {
            let k = random_vector(&hp, rng, d, 64, 16)?;
            let value = exact.value(&hp, &data, dim, &k)?;
            let x = frame.coordinates.map(|c| match c {
                Coordinate::Isp(0) => minkowski(&hp, &k, &k),
                Coordinate::Isp(i) => hp.scale_i64(&minkowski(&hp, &k[..4], &data.momenta[i - 1]), 2),
                Coordinate::Propagator(j) => {
                    let pr = &frame.family.propagators[j];
                    let mut q = k.clone();
                    for (mu, v) in q.iter_mut().enumerate().take(4) {
                        for (t, &c) in pr.shift.iter().enumerate() {
                            *v = hp.add(v, &hp.scale_i64(&data.momenta[t][mu], i64::from(c)));
                        }
                    }
                    let m2 = match pr.mass {
                        Mass::Zero => hp.zero(),
                        Mass::Top => hp.one(),
                        Mass::Higgs => data.mh2.clone(),
                    };
                    hp.sub(&minkowski(&hp, &q, &q), &m2)
                }
            });
            let x = x.map(|v| f(&v));
            let (mut total, mut size) = (C64::default(), 0f64);
            for (key, c) in &contracted {
                let mut term = *c;
                for (i, &slot) in frame.coordinate_slots.iter().enumerate() {
                    for _ in 0..(powers[slot] - key[slot]) {
                        term *= x[i];
                    }
                }
                total += term;
                size = size.max(abs(term));
            }
            let exact_value = f(&value);
            let scale = size.max(abs(exact_value)).max(1e-300);
            out.targets_max_scaled_error =
                out.targets_max_scaled_error.max(abs(exact_value - total) / scale);
            let kf: Vec<f64> = k.iter().map(|z| f(z).re).collect();
            let direct = born_projection(channel, &fp, &native.evaluate(&fp, &kf)?)?;
            out.native_max_scaled_error = out
                .native_max_scaled_error
                .max(abs(exact_value - direct) / abs(exact_value).max(1e-300));
            out.largest_value = out.largest_value.max(abs(exact_value));
            out.largest_target_term = out.largest_target_term.max(size);
            out.largest_native_value = out.largest_native_value.max(abs(direct));
            out.samples += 1;
        }
    }
    Ok(out)
}
