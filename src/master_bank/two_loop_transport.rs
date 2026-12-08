//! Physical transport of the complete T1 penta-box, T2 and crossed ZT2
//! penta-bubble, and the one-loop T0 control of Febres Cordero et al.,
//! arXiv:2312.08131. The caller supplies the authors' ancillary data.
//! The seven dimensional invariants are in units of the paper's fixed
//! renormalization scale squared. The full penta-box uses the published
//! auxiliary equations and rotates its two exceptional integrals at each endpoint.
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
    sync::Arc,
    time::{Duration, Instant},
};
use symbolica::prelude::*;
use symbolica_amflow::{
    ComplexFloat, Error, FlowOptions, Precision, Result, RunContext,
    algebraic::{
        CanonicalAlgebraicSystem, CanonicalKernel, KernelRequest, KernelSolution, SquareRoot,
    },
    transport_cache::{RootGerm, RootSheet},
};
mod auxiliary;
mod input;
pub use input::measured_values;

const NAMESPACE: &str = "pp_tth_penta_bubble";
const VARIABLES: [&str; 7] = ["v12", "v23", "v34", "v45", "v15", "mTsq", "qsq"];
pub type Coordinates = [Rational; 7];

fn cayley_factors(x: &Coordinates) -> (Rational, Rational) {
    let [a, b, _, s, _, m, q] = x;
    let first = (q + a) * (q + b) - q * s;
    let second = &first + &((m * s) * Rational::from(4));
    (first, second)
}

// The ancillary product of two principal real-axis square roots equals
// minus the principal root of their product precisely on this sign chamber.
fn product_root_sheet(a: &Rational, b: &Rational) -> RootSheet {
    if a < &Rational::from(0) && b < &Rational::from(0) {
        RootSheet::Opposite
    } else {
        RootSheet::Principal
    }
}

/// Convert from the process's ordered (s,t13,t14,t23,t24)/mt² chart.
/// Published incoming momenta (p1,p2,p3,p4,p5) are
/// (−pt,−pH,−ptbar,pbeam1,pbeam2). The dimensionful invariant mt²/μ²
/// fixes the overall scale of these canonical two-loop integrals.
pub fn from_bank_point(
    point: &super::BankPoint,
    mt_sq_over_mu_sq: &Rational,
) -> Result<Coordinates> {
    if mt_sq_over_mu_sq <= &Rational::from(0) {
        return Err(bad("mt²/μ² must be positive"));
    }
    let [s, a, b, c, d] = &point.coordinates;
    let h = &point.higgs_mass_squared;
    let mt = Rational::from(1);
    Ok([
        s + b + d - &mt - &mt - h,
        s + a + c - &mt - &mt - h,
        b - &mt,
        s.clone(),
        c - &mt,
        mt,
        h.clone(),
    ]
    .map(|v| v * mt_sq_over_mu_sq))
}

pub fn to_bank_point(x: &Coordinates) -> Result<super::BankPoint> {
    let [a, b, c, s, e, mt, h] = x;
    if mt <= &Rational::from(0) || h <= &Rational::from(0) {
        return Err(bad("positive physical masses are required"));
    }
    let end = [
        s.clone(),
        mt + b - s - e + h,
        mt + c,
        mt + e,
        mt + a - c - s + h,
    ]
    .map(|v| v / mt);
    Ok(super::BankPoint {
        coordinates: end,
        higgs_mass_squared: h / mt,
    })
}

fn bad(message: impl Into<String>) -> Error {
    Error::InvalidInput(message.into())
}

/// The prepared physical endpoint fixes the branch of every radical needed by
/// the equations. Check the transported germ before using its boundary basis.
fn require_endpoint_sheets(expected: &RootGerm, arrived: Option<&RootGerm>) -> Result<()> {
    if expected.sheets.is_empty() && arrived.is_none_or(|g| g.sheets.is_empty()) {
        return Ok(());
    }
    let arrived = arrived
        .ok_or_else(|| bad("transport did not return the physical endpoint radical sheets"))?;
    for (label, sheet) in &expected.sheets {
        if arrived.sheets.get(label) != Some(sheet) {
            return Err(bad(format!(
                "physical endpoint radical {label} arrived on {:?}, expected {sheet:?}",
                arrived.sheets.get(label)
            )));
        }
    }
    if arrived.sheets.len() != expected.sheets.len() {
        return Err(bad(
            "transport returned unknown physical endpoint radical sheets",
        ));
    }
    Ok(())
}

/// Values are ordered by weight zero through four, then by published master.
pub struct CanonicalValues {
    pub coefficients: Vec<Vec<ComplexFloat>>,
    pub errors: Vec<Vec<Float>>,
    pub verified_digits: u32,
}

/// Prepare the same exact seven-scale canonical equations on a rational line.
/// All arithmetic in the differential equation is symbolic until RustFlow's
/// kernel chooses numerical integration charts.
enum RayKernel {
    Dlog(Arc<CanonicalKernel>),
    Auxiliary(Box<auxiliary::Auxiliary>),
}

pub struct CanonicalMasterRay {
    kernel: RayKernel,
    parameter: Symbol,
    germ: RootGerm,
    physical_destination_germ: RootGerm,
    pub nonzero_letters: usize,
    pub square_roots: Vec<String>,
    pub preparation: Duration,
    pub master_rows: Vec<usize>,
    pub highest_sector_rows: Vec<usize>,
    pub family: &'static str,
}

/// An exact published sector and its top-level integral rows. The dependency
/// closure is derived from all 152 coefficient matrices before projection.
pub fn selection(name: &str) -> Result<(&'static str, usize, Vec<usize>)> {
    match name {
        "T0" => Ok(("T0", 18, vec![18])),
        "T2" => Ok(("T2", 19, vec![18, 19])),
        "ZT2" => Ok(("ZT2", 19, vec![18, 19])),
        "T1-251" => Ok(("T1", 111, (99..=101).collect())),
        "T1-253" => Ok(("T1", 111, (102..=104).collect())),
        "T1-95-215" => Ok(("T1", 111, vec![78, 79, 85, 86])),
        // Sector 127 has no independent top corner; the highest masters of
        // its six-line daughters are the two pairs in sectors 95 and 126.
        "T1-127" => Ok(("T1", 111, vec![78, 79, 80, 81])),
        "T1" | "T1-255" | "T1-aux" | "T1-255-canonical" => Ok(("T1", 111, (109..=111).collect())),
        _ => Err(bad(
            "expected T0, T1, T2, ZT2, T1-95-215, T1-127, T1-251, T1-253, T1-255, T1-aux, or T1-255-canonical",
        )),
    }
}

/// AMFlow source in the authors' (v12,v23,v34,v45,v15,mt²,q²) order.
pub fn amflow_anchor() -> Coordinates {
    [
        (562, 11),
        (89, 11),
        (-36, 13),
        (305, 3),
        (-52, 21),
        (9, 56),
        (360, 197),
    ]
    .map(Rational::from)
}

pub fn benchmark_points(directory: &Path) -> Result<Vec<Coordinates>> {
    input::points(&std::fs::read_to_string(directory.join("points.m"))?)
}

/// Principal four-momentum Gram square root of the published five-point
/// basis. At a real physical event its imaginary part is positive.
pub fn pentagon_gram_root(directory: &Path, x: &Coordinates, p: Precision) -> Result<ComplexFloat> {
    ordinary_root(directory, "sqrtD5", x, p)
}

/// Evaluate one published ordinary radical at a real endpoint. C2 carries
/// the product of the principal roots of its two individual Cayley factors.
pub fn ordinary_root(
    directory: &Path,
    name: &str,
    x: &Coordinates,
    p: Precision,
) -> Result<ComplexFloat> {
    let principal = |v: Rational| {
        if v < Rational::from(0) {
            ComplexFloat::new(p.real(0), p.rational(&(-v)).re.sqrt())
        } else {
            ComplexFloat::new(p.rational(&v).re.sqrt(), p.real(0))
        }
    };
    if name == "sqrtC2" {
        let (a, b) = cayley_factors(x);
        return Ok(p.mul(&principal(a), &principal(b)));
    }
    let definitions = input::roots(&std::fs::read_to_string(directory.join("roots.m"))?)?;
    let formula = definitions
        .get(name)
        .ok_or_else(|| bad(format!("missing published ordinary radical {name}")))?;
    if formula.contains("sqrt") {
        return Err(bad(format!(
            "nested radical {name} is not an ordinary square root"
        )));
    }
    Ok(principal(auxiliary::numerator_root(formula, x)?))
}

fn variable(name: &str) -> Result<Symbol> {
    let atom = Atom::parse(name, NAMESPACE, Default::default()).map_err(bad)?;
    match atom.as_view() {
        AtomView::Var(v) => Ok(v.get_symbol()),
        _ => Err(bad("expected a single symbol")),
    }
}

/// Tokenize the restricted ancillary arithmetic and make implicit scalar
/// products explicit. Each invariant is replaced by its exact affine
/// polynomial. Square-root symbols retain their independent sheet labels.
fn on_line(
    expr: &str,
    vars: &BTreeMap<&str, String>,
    roots: &mut BTreeSet<String>,
) -> Result<Atom> {
    let b = expr.as_bytes();
    let mut out = String::new();
    let mut ended = false;
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        if c.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if c.is_ascii_alphanumeric() {
            let start = i;
            let identifier = c.is_ascii_alphabetic();
            i += 1;
            while i < b.len()
                && if identifier {
                    b[i].is_ascii_alphanumeric()
                } else {
                    b[i].is_ascii_digit()
                }
            {
                i += 1
            }
            let word = &expr[start..i];
            if ended {
                out.push('*')
            }
            if !identifier {
                out.push_str(word)
            } else if let Some(v) = vars.get(word) {
                out.push_str(v)
            } else if word.starts_with("sqrt") {
                roots.insert(word.to_owned());
                out.push_str(word)
            } else {
                return Err(bad(format!("unsupported name {word} in canonical letter")));
            }
            ended = true;
        } else {
            if c == b'(' && ended {
                out.push('*')
            } else if !b"+-*/^()".contains(&c) {
                return Err(bad(format!(
                    "unsupported canonical arithmetic token {}",
                    char::from(c)
                )));
            }
            out.push(char::from(c));
            ended = c == b')';
            i += 1;
        }
    }
    Atom::parse(out, NAMESPACE, Default::default()).map_err(bad)
}

impl CanonicalMasterRay {
    pub fn prepare(
        directory: &Path,
        family: &str,
        start: &Coordinates,
        end: &Coordinates,
    ) -> Result<Self> {
        Self::prepare_with_prescription(directory, family, start, end, Rational::from(0))
    }

    /// Approach the Higgs threshold q²−4mt² on its positive-imaginary side.
    /// The canonical dlog adapter lifts q² by +i*height*t*(1−t).
    /// The auxiliary T1 adapter continues the exact affine parameter through
    /// a complex midpoint with Im(q²−4mt²)=height/4. Both endpoints remain real.
    /// In the auxiliary representation all seven imaginary displacements are
    /// proportional to the same affine direction. A path crossing additional
    /// physical thresholds may need separate legs with verified endpoint sheets.
    pub fn prepare_with_prescription(
        directory: &Path,
        family: &str,
        start: &Coordinates,
        end: &Coordinates,
        height: Rational,
    ) -> Result<Self> {
        let timer = Instant::now();
        if height < Rational::from(0) {
            return Err(bad(
                "the Feynman threshold lift requires nonnegative height",
            ));
        }
        if matches!(family, "T1" | "T1-255" | "T1-aux") {
            return auxiliary::prepare(directory, start, end, &height);
        }
        let all_127_daughters = family == "T1-127";
        let (family, rank, highest_sector_rows) = selection(family)?;
        let initial = if all_127_daughters {
            t1_propagator_sectors(directory)?
                .into_iter()
                .enumerate()
                .filter_map(|(i, mask)| (mask & !127 == 0).then_some(i + 1))
                .collect()
        } else if rank <= 19 {
            (1..=rank).collect::<Vec<_>>()
        } else {
            highest_sector_rows.clone()
        };
        let (master_rows, supplied) = input::letters(
            &std::fs::read_to_string(directory.join(family).join("M_alpha.m"))?,
            &std::fs::read_to_string(directory.join("oneForms.m"))?,
            rank,
            &initial,
        )?;
        let root_definitions = input::roots(&std::fs::read_to_string(directory.join("roots.m"))?)?;
        let mut vars = VARIABLES
            .into_iter()
            .enumerate()
            .map(|(i, name)| {
                (
                    name,
                    format!("(({})+({})*t)", start[i], &end[i] - &start[i]),
                )
            })
            .collect::<BTreeMap<_, _>>();
        let lifted = height != Rational::from(0);
        if lifted {
            vars.insert(
                "qsq",
                format!("({}+({height})*paperImaginaryUnit*t*(1-t))", vars["qsq"]),
            );
        }
        let imaginary = variable("paperImaginaryUnit")?;
        let resolve = |x: Atom| {
            if lifted {
                x.replace(imaginary).with(Atom::i())
            } else {
                x
            }
        };
        let mut used = BTreeSet::new();
        let mut letters = Vec::new();
        let mut matrices = Vec::new();
        for (formula, m) in supplied {
            letters.push(resolve(on_line(&formula, &vars, &mut used)?));
            matrices.push(m);
        }
        let mut roots = Vec::new();
        let mut sheets = BTreeMap::new();
        let mut destination_sheets = BTreeMap::new();
        for name in &used {
            let raw = root_definitions
                .get(name)
                .ok_or_else(|| bad(format!("missing root {name}")))?;
            let mut dependency = BTreeSet::new();
            let radicand = resolve(on_line(raw, &vars, &mut dependency)?);
            if !dependency.is_empty() {
                return Err(Error::Unsupported(format!(
                    "nested root {name} in {family}"
                )));
            }
            let symbol = variable(name)?;
            roots.push(SquareRoot { symbol, radicand });
            // The published source takes the product of the principal roots
            // of the two Cayley factors in C2. When both are negative this
            // equals minus the principal root of their positive product.
            let sheet = |x: &Coordinates| {
                if name == "sqrtC2" {
                    let (a, b) = cayley_factors(x);
                    product_root_sheet(&a, &b)
                } else {
                    RootSheet::Principal
                }
            };
            sheets.insert(symbol, sheet(start));
            destination_sheets.insert(symbol, sheet(end));
        }
        let parameter = variable("t")?;
        let canonical = CanonicalAlgebraicSystem::new(
            variable("epsilon")?,
            &[parameter],
            &letters,
            &matrices,
            roots,
        )?;
        let kernel = canonical.kernel()?;
        Ok(Self {
            kernel: RayKernel::Dlog(kernel),
            parameter,
            germ: RootGerm { sheets },
            physical_destination_germ: RootGerm {
                sheets: destination_sheets,
            },
            nonzero_letters: letters.len(),
            square_roots: used.into_iter().collect(),
            preparation: timer.elapsed(),
            master_rows,
            highest_sector_rows,
            family,
        })
    }

    /// Sheet of every named radical at the start, for checking continuity
    /// when the result of a previous ray supplies the boundary.
    pub fn source_germ(&self) -> &RootGerm {
        &self.germ
    }

    /// Physical root assignments at the prepared real endpoint. A transport
    /// path can be checked against these even at points without a reference table.
    pub fn physical_destination_germ(&self) -> &RootGerm {
        &self.physical_destination_germ
    }

    /// Exact intermediate affine parameters used by the auxiliary T1 adapter.
    pub fn parameter_waypoints(&self) -> Vec<Atom> {
        match &self.kernel {
            RayKernel::Dlog(_) => Vec::new(),
            RayKernel::Auxiliary(aux) => aux
                .waypoints
                .iter()
                .map(|p| p[&self.parameter].clone())
                .collect(),
        }
    }

    pub fn evaluate(
        &self,
        parameter: Rational,
        source: &CanonicalValues,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        let start = BTreeMap::from([(self.parameter, Atom::zero())]);
        let at_endpoint = parameter == Rational::from(1);
        if matches!(&self.kernel, RayKernel::Auxiliary(_)) && !at_endpoint {
            return Err(bad(
                "the auxiliary change of basis is bound at the prepared endpoint t=1",
            ));
        }
        let end = BTreeMap::from([(self.parameter, Atom::num(parameter))]);
        let required = self.master_rows.last().copied().unwrap_or(0);
        if source.coefficients.len() != source.errors.len()
            || source.coefficients.is_empty()
            || source.coefficients.iter().any(|v| v.len() < required)
            || source.errors.iter().any(|v| v.len() < required)
        {
            return Err(bad(
                "source table omits a published master in the derivative closure",
            ));
        }
        let mut values = source
            .coefficients
            .iter()
            .map(|row| {
                self.master_rows
                    .iter()
                    .map(|&r| row[r - 1].clone())
                    .collect()
            })
            .collect::<Vec<_>>();
        let mut errors = source
            .errors
            .iter()
            .map(|row| {
                self.master_rows
                    .iter()
                    .map(|&r| row[r - 1].clone())
                    .collect()
            })
            .collect::<Vec<_>>();
        if let RayKernel::Auxiliary(aux) = &self.kernel {
            aux.prepare_source(&mut values, &mut errors)
        }
        let mut req = KernelRequest::new(
            &start,
            &end,
            (!self.germ.sheets.is_empty()).then_some(&self.germ),
            &values,
            &errors,
            source.verified_digits,
        );
        req.errors_are_complete = true;
        let mut solution = match &self.kernel {
            RayKernel::Dlog(k) => k.transport(&req, options, context)?,
            RayKernel::Auxiliary(aux) => {
                aux.kernel
                    .transport_path(&req, &aux.waypoints, options, context)?
            }
        };
        if at_endpoint {
            require_endpoint_sheets(&self.physical_destination_germ, solution.germ.as_ref())?;
        }
        if let RayKernel::Auxiliary(aux) = &self.kernel {
            aux.canonical_end(&mut solution);
            if solution.verified_digits < options.digits {
                return Err(Error::Numerical(
                    "canonical penta-box endpoint rotation lost the requested precision".into(),
                ));
            }
        }
        Ok(solution)
    }
}

/// Ordered sector mask of each of the 111 T1 basis integrals, as read from
/// the propagator powers in the original basis.m definitions.
pub fn t1_propagator_sectors(directory: &Path) -> Result<Vec<u8>> {
    input::t1_sector_masks(&std::fs::read_to_string(directory.join("T1/basis.m"))?)
}

#[cfg(test)]
mod endpoint_tests {
    use super::*;

    #[test]
    fn physical_solver_rejects_a_contour_arriving_below_the_square_root_cut() {
        let t = variable("test_wrong_endpoint_parameter").unwrap();
        let root = variable("test_wrong_endpoint_root").unwrap();
        let z = Atom::var(t);
        let below = Atom::one() - &z * 2 - Atom::i() * &z * (Atom::one() - &z);
        let eps = variable("test_wrong_endpoint_epsilon").unwrap();
        let system = CanonicalAlgebraicSystem::new(
            eps,
            &[t],
            &[Atom::var(root) + 3],
            &[vec![vec![Atom::one()]]],
            vec![SquareRoot {
                symbol: root,
                radicand: below,
            }],
        )
        .unwrap();
        let physical = RootGerm {
            sheets: BTreeMap::from([(root, RootSheet::Principal)]),
        };
        let ray = CanonicalMasterRay {
            kernel: RayKernel::Dlog(system.kernel().unwrap()),
            parameter: t,
            germ: physical.clone(),
            physical_destination_germ: physical,
            nonzero_letters: 1,
            square_roots: vec!["test_wrong_endpoint_root".into()],
            preparation: Duration::ZERO,
            master_rows: vec![1],
            highest_sector_rows: vec![1],
            family: "toy_square_root",
        };
        let p = Precision::decimal(50).unwrap();
        let source = CanonicalValues {
            coefficients: (0..5).map(|w| vec![p.i(i64::from(w == 0))]).collect(),
            errors: vec![vec![p.real(0)]; 5],
            verified_digits: 40,
        };
        let options = FlowOptions {
            digits: 7,
            guard_digits: 10,
            workers: 1,
            ..Default::default()
        };
        let err = ray
            .evaluate(1.into(), &source, &options, &RunContext::default())
            .err()
            .expect("path arriving on the opposite physical sheet must fail");
        assert!(
            err.to_string().contains("physical endpoint radical"),
            "{err}"
        );
    }
    #[test]
    fn endpoint_rejects_an_opposite_omitted_or_extra_physical_radical() {
        let s = variable("test_endpoint_sheet").unwrap();
        let extra = variable("test_endpoint_extra").unwrap();
        let expected = RootGerm {
            sheets: BTreeMap::from([(s, RootSheet::Opposite)]),
        };
        assert!(require_endpoint_sheets(&expected, Some(&expected)).is_ok());
        assert!(require_endpoint_sheets(&expected, None).is_err());
        for sheets in [
            BTreeMap::new(),
            BTreeMap::from([(s, RootSheet::Principal)]),
            BTreeMap::from([(s, RootSheet::Opposite), (extra, RootSheet::Principal)]),
        ] {
            assert!(require_endpoint_sheets(&expected, Some(&RootGerm { sheets })).is_err());
        }
    }
}
