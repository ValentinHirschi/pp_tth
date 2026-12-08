//! Physical D=6 pentagons. Integrate a massless propagator parameter
//! analytically in Cheng–Wu gauge, leaving a three-dimensional simplex.
//! With that parameter z and the remaining parameters summing to one,
//! U=1+z and F=A+Bz. The scalar is minus the integral of
//! Γ(2+ε) U^(-1+2ε) (F−i0)^(-2−ε), in the raw one-loop measure.
use pp_tth::{
    amplitude::C64,
    families::{Inventory, Mass, ScalarSector},
    master_bank::{BankPoint, DimensionalBank, SectorCatalog},
    ordered_solution::OrderedPhysicalSolution,
    two_loop::bubble_insertion::physical_pentagon::gauss_legendre,
};
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
    time::Instant,
};
use symbolica::prelude::*;
use symbolica_amflow::Precision;
#[path = "projective_logarithm.rs"]
mod logarithm;

fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
fn log_lower(z: C64) -> C64 {
    let arg = if z.im == 0. && z.re < 0. {
        -std::f64::consts::PI
    } else {
        z.im.atan2(z.re)
    };
    C64::new(norm(z).ln(), arg)
}

// ∫₀∞ dz / [(1+z)(A+Bz)²]. Use a convergent series near A=B.
fn massless_parameter(a: C64, b: C64) -> C64 {
    let difference = a - b;
    if norm(difference) < 0.125 * norm(b) {
        let z = difference / b;
        let mut sum = C64::new(0., 0.);
        for k in (0..22).rev() {
            sum = C64::new((k + 1) as f64 / (k + 2) as f64, 0.) - z * sum;
        }
        return sum / (b * b);
    }
    (log_lower(a) - log_lower(b)) / (difference * difference) - C64::new(1., 0.) / (a * difference)
}

struct Shape {
    cayley: [[f64; 4]; 4],
    linear: [f64; 4],
    scale: f64,
    max_a: f64,
    max_b: f64,
}

#[derive(Copy, Clone)]
enum Moment {
    Finite,
    First,
    DottedBubbleFirst,
}

impl Shape {
    fn new(key: &ScalarSector, point: &BankPoint, light: usize) -> Result<Self, String> {
        if key.masses.len() != 5 || key.masses[light] != Mass::Zero {
            return Err("the analytically integrated pentagon line must be massless".into());
        }
        let q = std::iter::once(Rational::from(1))
            .chain(std::iter::once(point.higgs_mass_squared.clone()))
            .chain(point.coordinates.clone())
            .collect::<Vec<_>>();
        let mass = |m: &Mass| match m {
            Mass::Zero => 0.,
            Mass::Top => 1.,
            Mass::Higgs => point.higgs_mass_squared.to_f64(),
        };
        let mut full = [[0f64; 5]; 5];
        let mut intervals = key.intervals.iter();
        for i in 0..5 {
            for j in i..5 {
                let invariant = if i == j {
                    0.
                } else {
                    intervals
                        .next()
                        .ok_or("missing pentagon chord")?
                        .iter()
                        .zip(&q)
                        .fold(Rational::from(0), |s, (&c, x)| {
                            s + x * &Rational::from(i64::from(c))
                        })
                        .to_f64()
                };
                let y = mass(&key.masses[i]) + mass(&key.masses[j]) - invariant;
                full[i][j] = y;
                full[j][i] = y;
            }
        }
        let scale = full.iter().flatten().fold(0f64, |s, &x| s.max(x.abs()));
        if scale == 0. {
            return Err("vanishing pentagon scale".into());
        }
        let other = (0..5).filter(|&i| i != light).collect::<Vec<_>>();
        let cayley =
            std::array::from_fn(|i| std::array::from_fn(|j| full[other[i]][other[j]] / scale));
        let linear = std::array::from_fn(|i| full[light][other[i]] / scale);
        let max_a = cayley.iter().flatten().fold(0f64, |s, &x| s.max(x.abs()));
        let max_b = linear.iter().fold(0f64, |s, &x| s.max(x.abs()));
        Ok(Self {
            cayley,
            linear,
            scale,
            max_a,
            max_b,
        })
    }

    fn integrand(&self, x: [f64; 4], lambda: f64, moment: Moment) -> Result<C64, String> {
        let a: [f64; 4] = self
            .cayley
            .map(|row| row.iter().zip(x).map(|(y, x)| y * x).sum());
        let a_mean: f64 = a.iter().zip(x).map(|(a, x)| a * x).sum();
        let b_mean: f64 = self.linear.iter().zip(x).map(|(b, x)| b * x).sum();
        let ga = a.map(|a| a - a_mean);
        let gb = self.linear.map(|b| b - b_mean);
        // Deform the simplex using the covariance-weighted combination of
        // both gradients. Cauchy-Schwarz makes cov(a,g) and cov(b,g)
        // nonnegative. Since A is quadratic and B is linear, their
        // imaginary parts are exactly −λ times these covariances.
        let sigma = |g: &[f64; 4]| g.iter().zip(x).map(|(g, x)| x * g * g).sum::<f64>().sqrt();
        let sa = sigma(&ga);
        let sb = sigma(&gb);
        let u = sb * self.max_a + sa * self.max_b;
        let (wa, wb) = if sb == 0. {
            (1. / self.max_a, 0.)
        } else {
            (sb / u, sa / u)
        };
        let g: [f64; 4] = std::array::from_fn(|i| wa * ga[i] + wb * gb[i]);
        let z: [C64; 4] = std::array::from_fn(|i| C64::new(x[i], -lambda * x[i] * g[i]));
        let mut jac = [[C64::new(0., 0.); 3]; 3];
        for j in 0..3 {
            let da: [f64; 4] = std::array::from_fn(|i| self.cayley[i][j] - self.cayley[i][3]);
            let dsa = if sa == 0. {
                0.
            } else {
                ((ga[j] * ga[j] - ga[3] * ga[3]) * 0.5
                    + x.iter()
                        .enumerate()
                        .map(|(i, &xi)| xi * ga[i] * da[i])
                        .sum::<f64>())
                    / sa
            };
            let dsb = if sb == 0. {
                0.
            } else {
                (gb[j] * gb[j] - gb[3] * gb[3]) / (2. * sb)
            };
            let du = dsb * self.max_a + dsa * self.max_b;
            let (dwa, dwb) = if sb == 0. {
                (0., 0.)
            } else {
                ((dsb - wa * du) / u, (dsa - wb * du) / u)
            };
            for i in 0..3 {
                let delta = f64::from(i == j);
                let dg = dwa * ga[i] + dwb * gb[i] + wa * (da[i] - 2. * (a[j] - a[3]))
                    - wb * (self.linear[j] - self.linear[3]);
                jac[i][j] = C64::new(delta, -lambda * (delta * g[i] + x[i] * dg));
            }
        }
        let det = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1])
            - jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0])
            + jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
        let mut f = C64::new(0., 0.);
        let mut b = C64::new(0., 0.);
        for i in 0..4 {
            b += z[i] * self.linear[i];
            for j in 0..4 {
                f += z[i] * z[j] * (0.5 * self.cayley[i][j]);
            }
        }
        if f.im > 32. * f64::EPSILON || b.im > 32. * f64::EPSILON {
            return Err("the deformed Symanzik factor left its physical lower half plane".into());
        }
        if f.im > 0. {
            f.im = 0.;
        }
        if b.im > 0. {
            b.im = 0.;
        }
        let base = massless_parameter(f, b);
        let value = match moment {
            Moment::Finite => base,
            Moment::First => logarithm::first_order(f, b, base, self.scale.ln()),
            Moment::DottedBubbleFirst => {
                -(logarithm::first_order(f, b, base, self.scale.ln()) * 2.
                    + logarithm::log_massless_fraction(f, b))
            }
        };
        Ok(det * value * (-1. / (self.scale * self.scale)))
    }

    fn integrate(
        &self,
        order: usize,
        lambda: f64,
        power: i32,
        moment: Moment,
    ) -> Result<C64, String> {
        let nodes = gauss_legendre(order)
            .into_iter()
            .map(|(x, w)| (x.powi(power), f64::from(power) * w * x.powi(power - 1)))
            .collect::<Vec<_>>();
        let mut value = C64::new(0., 0.);
        let mut compensation = C64::new(0., 0.);
        for lead in 0..4 {
            let other = (0..4).filter(|&i| i != lead).collect::<Vec<_>>();
            for &(u, wu) in &nodes {
                for &(v, wv) in &nodes {
                    for &(w, ww) in &nodes {
                        let k = 1. / (1. + u + v + w);
                        let mut x = [k; 4];
                        for (j, t) in other.iter().zip([u, v, w]) {
                            x[*j] = k * t;
                        }
                        let term = self.integrand(x, lambda, moment)? * (wu * wv * ww * k.powi(4));
                        let corrected = term - compensation;
                        let next = value + corrected;
                        compensation = (next - value) - corrected;
                        value = next;
                    }
                }
            }
        }
        if !norm(value).is_finite() {
            return Err("non-finite projective D=6 pentagon".into());
        }
        Ok(value)
    }
}

/// Raw epsilon coefficient of T2's mu11 integral with the bubble line rho5
/// dotted. The analytically eliminated outer line carries power 1+epsilon.
pub(crate) fn dotted_bubble_first(
    key: &ScalarSector,
    point: &BankPoint,
    light: usize,
    order: usize,
    strength: f64,
    endpoint: i32,
) -> Result<C64, String> {
    Shape::new(key, point, light)?.integrate(order, strength, endpoint, Moment::DottedBubbleFirst)
}

pub fn run(
    path: &Path,
    order: usize,
    lambda: f64,
    power: i32,
    epsilon_power: usize,
) -> Result<Value, String> {
    if !(4..=256).contains(&order)
        || !lambda.is_finite()
        || lambda <= 0.
        || !(1..=6).contains(&power)
        || epsilon_power > 1
    {
        return Err(
            "expected order 4–256, positive contour strength, endpoint power 1–6 and epsilon power 0 or 1".into(),
        );
    }
    let event = OrderedPhysicalSolution::load(path)?;
    let mut values = Vec::new();
    for (i, key) in event
        .masters
        .iter()
        .enumerate()
        .filter(|(_, k)| k.masses.len() == 5)
    {
        let light = key
            .masses
            .iter()
            .position(|m| *m == Mass::Zero)
            .ok_or("pentagon has no massless parameter to integrate")?;
        let shape = Shape::new(key, &event.point, light)?;
        let start = Instant::now();
        let moment = if epsilon_power == 0 {
            Moment::Finite
        } else {
            Moment::First
        };
        let z = shape.integrate(order, lambda, power, moment)?;
        values.push(json!({"column":i,"light_slot":light,"re":z.re,"im":z.im,"seconds":start.elapsed().as_secs_f64()}));
    }
    Ok(
        json!({"event":event.event,"order":order,"contour_strength":lambda,"endpoint_power":power,"dimension":6,"epsilon_power":epsilon_power,"values":values}),
    )
}

/// Reconstruct the native D=6 coefficients from the positive D=4 series.
/// Every term of the exact dimension shift and each grid remains inspectable.
pub fn check(path: &Path, files: &[PathBuf]) -> Result<Value, String> {
    let event = OrderedPhysicalSolution::load(path)?;
    if files.len() < 2 {
        return Err(
            "supply the positive scalar series and at least two independent projective grids"
                .into(),
        );
    }
    let first: Value =
        serde_json::from_reader(std::fs::File::open(&files[0]).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let epsilon = first["epsilon_power"].as_u64().unwrap_or(0);
    if epsilon > 1 {
        return Err("unsupported D=6 epsilon power".into());
    }
    let raw_power = epsilon as i32 + 1;
    let input_index = usize::try_from(raw_power - event.first_power)
        .map_err(|_| "input lacks the required positive scalar order")?;
    if event.last_power < raw_power {
        return Err("input lacks the required positive scalar order".into());
    }
    let input: Value =
        serde_json::from_str(include_str!("../../benchmarks/one-loop-families.json"))
            .map_err(|e| e.to_string())?;
    let inventory: Inventory = serde_json::from_value(
        input["channels"][event.channel.as_deref().ok_or("missing channel")?]["inventory"].clone(),
    )
    .map_err(|e| e.to_string())?;
    let catalogue = SectorCatalog::new(&inventory);
    let mut bank = DimensionalBank::at_point(&catalogue, &event.point, &event.masters)
        .map_err(|e| e.to_string())?;
    let eps = Atom::var(DimensionalBank::epsilon()).to_rational_polynomial(&Q, &Z, None);
    let p = Precision::decimal(90).map_err(|e| e.to_string())?;
    let mut equivalent = BTreeMap::new();
    for (column, key) in event
        .masters
        .iter()
        .enumerate()
        .filter(|(_, s)| s.masses.len() == 5)
    {
        let mut value = p.i(0);
        let mut error = p.real(0);
        let mut weights = Vec::new();
        for (j, coefficient) in bank.dimension_shifted_corner(key, 1)? {
            let expr = (&coefficient * &eps).to_expression();
            let q = Rational::try_from(expr.as_view())
                .map_err(|_| format!("epsilon-dependent pentagon shift coefficient {expr}"))?;
            let w = p.rational(&q);
            value = p.add(&value, &p.mul(&w, &event.coefficients[input_index][j]));
            error += p.norm(&w) * &event.errors[input_index][j];
            weights.push(json!({"column":j,"epsilon":raw_power,"weight":q.to_string()}));
        }
        equivalent.insert(column, (value, error, weights));
    }
    let mut reports = Vec::new();
    let mut setups = std::collections::BTreeSet::new();
    for file in files {
        let raw = std::fs::read(file).map_err(|e| e.to_string())?;
        let data: Value = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
        if data["event"].as_str() != event.event.as_deref()
            || data["dimension"] != 6
            || data["epsilon_power"].as_u64().unwrap_or(0) != epsilon
        {
            return Err("projective grid has different event, dimension or Laurent power".into());
        }
        let setup = (
            data["order"].as_u64().ok_or("missing grid order")?,
            data["contour_strength"]
                .as_f64()
                .ok_or("missing contour strength")?
                .to_bits(),
            data["endpoint_power"]
                .as_i64()
                .ok_or("missing endpoint map")?,
        );
        if !setups.insert(setup) {
            return Err("repeated projective grid settings".into());
        }
        let mut seen = std::collections::BTreeSet::new();
        let mut rows = Vec::new();
        let mut max_relative = 0f64;
        let mut seconds = 0f64;
        for cell in data["values"]
            .as_array()
            .ok_or("missing projective pentagons")?
        {
            let column = cell["column"].as_u64().ok_or("lacking scalar column")? as usize;
            let (v, e, _) = equivalent
                .get(&column)
                .ok_or("unexpected pentagon column")?;
            if !seen.insert(column) {
                return Err("repeated projective pentagon".into());
            }
            let re = cell["re"].as_f64().ok_or("invalid projective real part")?;
            let im = cell["im"]
                .as_f64()
                .ok_or("invalid projective imaginary part")?;
            let delta = (re - v.re.to_f64()).hypot(im - v.im.to_f64());
            let relative = delta / p.norm(v).to_f64();
            if !relative.is_finite() {
                return Err("nonfinite independent pentagon comparison".into());
            }
            max_relative = max_relative.max(relative);
            seconds += cell["seconds"].as_f64().ok_or("invalid grid timing")?;
            rows.push(json!({"column":column,"re":re,"im":im,"absolute_difference":delta,"relative_difference":relative,"native_absolute_error":e.to_string()}));
        }
        if !seen.iter().eq(equivalent.keys()) {
            return Err("incomplete independent pentagon coverage".into());
        }
        reports.push(json!({"order":setup.0,"contour_strength":f64::from_bits(setup.1),"endpoint_power":setup.2,
            "maximum_relative_difference":max_relative,"quadrature_seconds":seconds,"rows":rows}));
    }
    let native = equivalent
        .into_iter()
        .map(|(i, (v, e, w))| {
            json!({
                "column":i,"re":v.re.to_string(),"im":v.im.to_string(),"total_error":e.to_string(),
                "epsilon_times_dimension_shift":w
            })
        })
        .collect::<Vec<_>>();
    Ok(json!({
        "event":event.event,"channel":event.channel,"dimension":6,"epsilon_power":epsilon,
        "coordinates":event.point.coordinates.map(|q|q.to_string()),"h":event.point.higgs_mass_squared.to_string(),
        "ordered_source_blake3":blake3::hash(&std::fs::read(path).map_err(|e|e.to_string())?).to_hex().to_string(),
        "measure":"d^(6-2epsilon)k/(i pi^(3-epsilon)), unit top mass, +i0",
        "method":"Integrate a massless parameter z analytically in Cheng-Wu gauge. Integrate the remaining simplex in four primary sectors with Gauss-Legendre rules.",
        "physical_sheet":"For A=x^T Y x/2 and B=b.x, the simplex deformation uses the weighted variances of their real gradients. Cauchy-Schwarz keeps both imaginary parts nonpositive.",
        "native":native,"quadrature_grids":reports,
    }))
}
