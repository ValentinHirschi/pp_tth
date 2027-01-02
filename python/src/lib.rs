//! The calls for one event. In the Python package `pp_tth` they are the module `_one_event`, which the package exports again;
//! the calculator for all terms is the crate in `evaluation/python`.
use core_calculation::amplitude::C64;
use core_calculation::calculator::{
    ComplexWaypoint, FULL_VIRTUAL_COUPLING_SCHEME, FULL_VIRTUAL_N_LIGHT,
    FullVirtualCalculator as NativeFullVirtual, FullVirtualEvaluation, FullVirtualOptions,
    FullVirtualSource, LightQuarkCalculator,
};
use core_calculation::two_loop_ir::full_gluon::{
    SuppliedGluonHard, full_gluon_poles_at_event, full_gluon_poles_from_virtual,
};
use core_calculation::{
    contraction::PointReductionTable, families::Channel, kinematics::PhaseSpacePoint,
    renormalization, two_loop_ir,
};
use pyo3::exceptions::{PyOverflowError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyBytes, PyDict, PyFloat, PyString};
use std::path::{Path, PathBuf};

fn channel_named(name: &str) -> PyResult<Channel> {
    match name {
        "qqbar" => Ok(Channel::Qqbar),
        "gg" => Ok(Channel::Gg),
        _ => Err(PyValueError::new_err("channel must be qqbar or gg")),
    }
}

fn as_python<'py>(py: Python<'py>, data: &impl serde::Serialize) -> PyResult<Bound<'py, PyAny>> {
    let bytes = serde_json::to_vec(data).map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    py.import("json")?
        .call_method1("loads", (PyBytes::new(py, &bytes),))
}

/// A number, a text or nested lists of them for a request with digits. Floats stay doubles; all other numbers go as text.
fn exact(x: &Bound<'_, PyAny>) -> PyResult<serde_json::Value> {
    if x.is_instance_of::<PyFloat>() {
        return serde_json::Number::from_f64(x.extract()?)
            .map(serde_json::Value::Number)
            .ok_or_else(|| PyValueError::new_err("numbers must be finite"));
    }
    if !x.is_instance_of::<PyString>() {
        if let Ok(items) = x.try_iter() {
            return items.map(|i| exact(&i?)).collect::<PyResult<Vec<_>>>().map(Into::into);
        }
    }
    Ok(x.str()?.to_string().into())
}

/// A whole number. Python would also take True as 1.
fn whole(name: &str, x: &Bound<'_, PyAny>) -> PyResult<i64> {
    if x.is_instance_of::<PyBool>() {
        return Err(PyTypeError::new_err(format!("{name} must be a whole number, not True or False")));
    }
    x.extract()
}

fn answer_with_digits<'py>(py: Python<'py>, request: &serde_json::Value) -> PyResult<Bound<'py, PyAny>> {
    let request = request.to_string();
    let (text, reached) = py
        .detach(|| core_calculation::live::with_digits(&request))
        .map_err(PyValueError::new_err)?;
    if !reached {
        py.import("warnings")?.call_method1("warn", ("the digits asked for were not reached",))?;
    }
    py.import("json")?.call_method1("loads", (text,))
}

/// One event with digits; the numbers may be float, str, Fraction or Decimal.
#[allow(clippy::too_many_arguments)]
fn one_with_digits<'py>(
    contribution: &str,
    channel: &str,
    [momenta, top_mass, higgs_mass, mu_squared]: [&Bound<'py, PyAny>; 4],
    n_light: u32,
    last_epsilon_power: Option<i32>,
    digits: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyAny>> {
    let digits = whole("digits", digits)?;
    channel_named(channel)?;
    let mut request = serde_json::json!({
        "contribution": contribution, "channel": channel, "n_light": n_light, "digits": digits, "points": [exact(momenta)?],
        "top_mass": exact(top_mass)?, "higgs_mass": exact(higgs_mass)?, "mu_squared": exact(mu_squared)?,
    });
    if let Some(last) = last_epsilon_power {
        request["last_epsilon_power"] = last.into();
    }
    answer_with_digits(momenta.py(), &request)?.get_item(0)
}

/// The same four arguments as doubles, for a call without digits.
fn doubles(x: [&Bound<'_, PyAny>; 4]) -> PyResult<([[f64; 4]; 5], [f64; 3])> {
    let named = |i: usize, e: PyErr| {
        let py = x[i].py();
        if e.is_instance_of::<PyTypeError>(py) {
            let name = ["momenta", "top_mass", "higgs_mass", "mu_squared"][i];
            PyTypeError::new_err(format!("argument '{name}': {}", e.value(py)))
        } else {
            e
        }
    };
    let number = |i: usize| x[i].extract::<f64>().map_err(|e| named(i, e));
    let momenta = x[0].extract().map_err(|e| named(0, e))?;
    Ok((momenta, [number(1)?, number(2)?, number(3)?]))
}

/// Requests with digits, as the program reads them: a dict with channel, top_mass, higgs_mass, mu_squared, n_light, digits, points
/// and one contribution of: full_virtual, one_loop_squared, light_squared_double_virtual, full_gluon_poles, two_loop_light_poles,
/// born_and_poles, light_quark, two_loop_light_finite. The last one takes no n_light other than 1, and digits can be left out.
/// Returns one dict per point.
#[pyfunction]
fn with_digits<'py>(py: Python<'py>, request: &Bound<'py, PyDict>) -> PyResult<Bound<'py, PyAny>> {
    let mut wire = serde_json::Map::new();
    for (key, x) in request {
        let key: String = key.extract()?;
        let value = match key.as_str() {
            "top_mass" | "higgs_mass" | "mu_squared" => exact(&x)?,
            "points" => x.try_iter()?.map(|p| exact(&p?)).collect::<PyResult<Vec<_>>>()?.into(),
            "channel" | "contribution" => x.extract::<String>()?.into(),
            "tree_poles_only" | "native_cdr" => x.extract::<bool>()?.into(),
            name => whole(name, &x).map_err(|e| {
                if e.is_instance_of::<PyOverflowError>(py) {
                    PyOverflowError::new_err(format!("entry {name}: the whole number does not fit into 64 bits"))
                } else {
                    PyTypeError::new_err(format!("entry {name}: a whole number expected ({})", e.value(py)))
                }
            })?.into(),
        };
        wire.insert(key, value);
    }
    answer_with_digits(py, &wire.into())
}

/// One-loop amplitudes at any event, computed directly without an anchor or stored integrals.
/// digits=N asks for N correct digits. Numbers can then also be str ("173.3", "1733/10"), Fraction or Decimal of any length,
/// momenta can be an event line "NL1v1 ...", and last_epsilon_power can be 2. The strings are in result["digits"];
/// a warning is given, and result["status"] is "digits_not_reached", if there are fewer.
#[pyfunction]
#[pyo3(signature=(channel,momenta,top_mass,higgs_mass,mu_squared,*,n_light=5,last_epsilon_power=0,digits=None))]
#[allow(clippy::too_many_arguments)]
fn full_virtual<'py>(
    py: Python<'py>,
    channel: &str,
    momenta: &Bound<'py, PyAny>,
    top_mass: &Bound<'py, PyAny>,
    higgs_mass: &Bound<'py, PyAny>,
    mu_squared: &Bound<'py, PyAny>,
    n_light: u32,
    last_epsilon_power: i32,
    digits: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let event = [momenta, top_mass, higgs_mass, mu_squared];
    if let Some(digits) = digits {
        return one_with_digits("full_virtual", channel, event, n_light, Some(last_epsilon_power), &digits);
    }
    let (momenta, [top_mass, higgs_mass, mu_squared]) = doubles(event)?;
    let channel = channel_named(channel)?;
    let result = py
        .detach(|| {
            core_calculation::live::full_virtual(
                channel,
                &momenta,
                top_mass,
                higgs_mass,
                mu_squared,
                n_light,
                last_epsilon_power,
            )
        })
        .map_err(PyValueError::new_err)?;
    as_python(py, &result)
}

/// The finite n_l^1 part of the two-loop amplitude for q qbar -> t tbar H, with the squared one-loop term linear in n_l.
/// Only channel "qqbar", top_mass 173.3, higgs_mass 125 and mu_squared 173.3**2. digits=N, 1 to 64:
/// 64 is the most that can be asked for. A request that is not reached gives no number and says how far it got; tried up to 64 digits
/// at one event (checked there to 50) and up to 40 at several. result["digits"] is there also without it. Definition: quark_nl1/README.md.
#[pyfunction]
#[pyo3(signature=(channel,momenta,top_mass,higgs_mass,mu_squared,*,digits=None))]
fn two_loop_light_finite<'py>(
    channel: &str,
    momenta: &Bound<'py, PyAny>,
    top_mass: &Bound<'py, PyAny>,
    higgs_mass: &Bound<'py, PyAny>,
    mu_squared: &Bound<'py, PyAny>,
    digits: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let digits = digits.map(|d| whole("digits", &d)).transpose()?;
    let request = serde_json::json!({
        "contribution": "two_loop_light_finite", "channel": channel, "digits": digits, "points": [exact(momenta)?],
        "top_mass": exact(top_mass)?, "higgs_mass": exact(higgs_mass)?, "mu_squared": exact(mu_squared)?,
    });
    answer_with_digits(momenta.py(), &request)?.get_item(0)
}

/// Full Born, UV counterterms and signed universal infrared poles, resolved by helicity.
/// digits=N: as in full_virtual.
#[pyfunction]
#[pyo3(signature=(channel,momenta,top_mass,higgs_mass,mu_squared,n_light,*,digits=None))]
#[allow(clippy::too_many_arguments)]
fn born_and_poles<'py>(
    py: Python<'py>,
    channel: &str,
    momenta: &Bound<'py, PyAny>,
    top_mass: &Bound<'py, PyAny>,
    higgs_mass: &Bound<'py, PyAny>,
    mu_squared: &Bound<'py, PyAny>,
    n_light: u32,
    digits: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let event = [momenta, top_mass, higgs_mass, mu_squared];
    if let Some(digits) = digits {
        return one_with_digits("born_and_poles", channel, event, n_light, None, &digits);
    }
    let (momenta, [top_mass, higgs_mass, mu_squared]) = doubles(event)?;
    let partons = channel_named(channel)?;
    let point = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let result = py
        .detach(|| renormalization::born_and_poles(partons, &point, mu_squared, n_light))
        .map_err(PyValueError::new_err)?;
    as_python(py, &result)
}

/// UV-renormalized two-loop poles linear in the number of light flavours.
/// Uses five-flavour MS-bar alpha_s(mu) with a decoupled massive top at the
/// supplied mu_squared. n_light scales the single-light coefficient.
/// Returns the signed Born–two-loop interference at all qq poles and the
/// gg poles through ε⁻². FullVirtualCalculator.two_loop_light_poles includes
/// the gluon-channel single pole from the native one-loop hard amplitude.
/// digits=N: as in full_virtual; the gluon-channel single pole is then complete.
#[pyfunction]
#[pyo3(signature=(channel,momenta,top_mass,higgs_mass,mu_squared,n_light=1,*,digits=None))]
#[allow(clippy::too_many_arguments)]
fn two_loop_light_poles<'py>(
    py: Python<'py>,
    channel: &str,
    momenta: &Bound<'py, PyAny>,
    top_mass: &Bound<'py, PyAny>,
    higgs_mass: &Bound<'py, PyAny>,
    mu_squared: &Bound<'py, PyAny>,
    n_light: u32,
    digits: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let event = [momenta, top_mass, higgs_mass, mu_squared];
    if let Some(digits) = digits {
        return one_with_digits("two_loop_light_poles", channel, event, n_light, None, &digits);
    }
    let (momenta, [top_mass, higgs_mass, mu_squared]) = doubles(event)?;
    let channel = channel_named(channel)?;
    let p = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let result = py
        .detach(|| two_loop_ir::light_poles_for_flavours(channel, &p, mu_squared, n_light, None))
        .map_err(PyValueError::new_err)?;
    as_python(py, &result)
}

/// Full five-flavour gg two-loop poles. External momenta are in GeV and
/// mu_squared in GeV². The one-loop input is computed at the event, which gives all four poles in
/// the 't Hooft-Veltman scheme; ValueError if there is no reliable one-loop answer.
/// tree_poles_only=True returns only ε⁻⁴ and ε⁻³, which need no loop.
/// A supplied one_loop_hard is used instead of the computed input.
/// Ordered colour_amplitudes or phase-invariant colour_bilinears through epsilon_one determine the HV single.
/// cdr_hard_epsilon_one=(real,imag) is the inclusive CDR hard projection 2<B|H1>[+1].
/// digits=N: as in full_virtual, always with the computed input and in the 't Hooft-Veltman scheme.
#[pyfunction]
#[pyo3(signature=(momenta,top_mass,higgs_mass,mu_squared,*,one_loop_hard=None,cdr_hard_epsilon_one=None,tree_poles_only=false,digits=None))]
#[allow(clippy::too_many_arguments)]
fn full_gluon_poles<'py>(
    py: Python<'py>,
    momenta: &Bound<'py, PyAny>,
    top_mass: &Bound<'py, PyAny>,
    higgs_mass: &Bound<'py, PyAny>,
    mu_squared: &Bound<'py, PyAny>,
    one_loop_hard: Option<&Bound<'py, PyAny>>,
    cdr_hard_epsilon_one: Option<[f64; 2]>,
    tree_poles_only: bool,
    digits: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let event = [momenta, top_mass, higgs_mass, mu_squared];
    if let Some(digits) = digits {
        if one_loop_hard.is_some() || cdr_hard_epsilon_one.is_some() || tree_poles_only {
            return Err(PyValueError::new_err(
                "one_loop_hard, cdr_hard_epsilon_one and tree_poles_only are not available with digits",
            ));
        }
        return one_with_digits("full_gluon_poles", "gg", event, 5, None, &digits);
    }
    let (momenta, [top_mass, higgs_mass, mu_squared]) = doubles(event)?;
    let p = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let hard = one_loop_hard
        .map(|h| -> PyResult<SuppliedGluonHard> {
            let wire: String = py.import("json")?.call_method1("dumps", (h,))?.extract()?;
            serde_json::from_str(&wire)
                .map_err(|e| PyValueError::new_err(format!("invalid one_loop_hard: {e}")))
        })
        .transpose()?;
    let cdr = cdr_hard_epsilon_one.map(|[r, i]| C64::new(r, i));
    let result = py
        .detach(|| full_gluon_poles_at_event(&p, mu_squared, hard.as_ref(), cdr, tree_poles_only))
        .map_err(PyValueError::new_err)?;
    as_python(py, &result)
}

/// Prepared q qbar and gg closed massless-quark contributions to t tbar H.
#[pyclass(name = "LightQuarkCalculator", module = "pp_tth")]
struct Calculator(LightQuarkCalculator);

#[pymethods]
impl Calculator {
    #[new]
    #[pyo3(signature = (boundary_cache=None))]
    fn new(py: Python<'_>, boundary_cache: Option<std::path::PathBuf>) -> PyResult<Self> {
        py.detach(|| match boundary_cache {
            Some(directory) => LightQuarkCalculator::with_cache(&directory),
            None => LightQuarkCalculator::new(),
        })
        .map(Self)
        .map_err(PyRuntimeError::new_err)
    }

    #[getter]
    fn reused_boundary(&self) -> bool {
        self.0.reused_boundary()
    }

    /// Momenta in GeV are ordered quark, antiquark, top, antitop, Higgs.
    #[pyo3(signature = (momenta, top_mass, higgs_mass, mu_squared, n_light, *, channel="qqbar"))]
    fn evaluate<'py>(
        &self,
        py: Python<'py>,
        momenta: [[f64; 4]; 5],
        top_mass: f64,
        higgs_mass: f64,
        mu_squared: f64,
        n_light: u32,
        channel: &str,
    ) -> PyResult<Bound<'py, PyAny>> {
        let point = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        match channel_named(channel)? {
            Channel::Qqbar => as_python(
                py,
                &py.detach(|| self.0.evaluate(&point, mu_squared, n_light))
                    .map_err(PyRuntimeError::new_err)?,
            ),
            Channel::Gg => as_python(
                py,
                &py.detach(|| self.0.evaluate_gg(&point, mu_squared, n_light))
                    .map_err(PyRuntimeError::new_err)?,
            ),
        }
    }
}

fn read_table(path: Option<&Path>) -> Result<Option<PointReductionTable>, String> {
    path.map(|p| PointReductionTable::open(p).map_err(|e| format!("{}: {e}", p.display())))
        .transpose()
}

/// Reusable five-flavour, full one-loop calculation in one partonic channel.
/// Anchor and event momenta use (E,px,py,pz), ordered beams, top, antitop, Higgs.
#[pyclass(name = "FullVirtualCalculator", module = "pp_tth")]
struct FullCalculator(NativeFullVirtual);

/// Physical event representing the exact Buccioni ancillary scalar source.
#[pyfunction]
fn published_anchor<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
    let p = core_calculation::calculator::published_anchor().map_err(PyValueError::new_err)?;
    as_python(
        py,
        &serde_json::json!({"momenta":p.momenta(),"top_mass":p.top_mass(),"higgs_mass":p.higgs_mass(),"invariants":p.invariants()}),
    )
}

#[pymethods]
impl FullCalculator {
    #[classattr]
    fn n_light() -> u32 {
        FULL_VIRTUAL_N_LIGHT
    }
    #[classattr]
    fn coupling_scheme() -> &'static str {
        FULL_VIRTUAL_COUPLING_SCHEME
    }

    #[new]
    #[pyo3(signature = (channel, anchor, top_mass, higgs_mass, *, last_epsilon_power=0, source_digits=None, warm_digits=None, boundary_cache=None, anchor_reduction_table=None, published_boundary=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        channel: &str,
        anchor: [[f64; 4]; 5],
        top_mass: f64,
        higgs_mass: f64,
        last_epsilon_power: i32,
        source_digits: Option<u32>,
        warm_digits: Option<u32>,
        boundary_cache: Option<PathBuf>,
        anchor_reduction_table: Option<PathBuf>,
        published_boundary: Option<PathBuf>,
    ) -> PyResult<Self> {
        let channel = channel_named(channel)?;
        let anchor = PhaseSpacePoint::new(anchor, top_mass, higgs_mass)
            .map_err(|e| PyValueError::new_err(format!("anchor: {e}")))?;
        let options = FullVirtualOptions::for_source(
            last_epsilon_power,
            source_digits,
            warm_digits,
            published_boundary.is_some(),
        );
        options.validate().map_err(PyValueError::new_err)?;
        py.detach(move || {
            let source = FullVirtualSource::from_paths(
                boundary_cache.as_deref(),
                published_boundary.as_deref(),
            );
            let table = read_table(anchor_reduction_table.as_deref())?;
            NativeFullVirtual::prepare_with_source(
                channel,
                &anchor,
                options,
                source,
                table.as_ref(),
            )
        })
        .map(Self)
        .map_err(PyRuntimeError::new_err)
    }

    /// Common source depth, precision, cache hit and measured preparation times.
    #[getter]
    fn preparation<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        as_python(py, self.0.preparation())
    }

    /// Full five-flavour gg two-loop poles from the prepared native one-loop
    /// colours. Prepare through epsilon^1 for the HV simple pole. The CDR
    /// simple pole can use native_cdr=True or a supplied inclusive hard projection.
    #[pyo3(signature=(momenta,top_mass,higgs_mass,mu_squared,*,waypoints=None,reduction_table=None,warm_digits=None,causal_height=None,cdr_hard_epsilon_one=None,native_cdr=false))]
    #[allow(clippy::too_many_arguments)]
    fn full_gluon_poles<'py>(
        &self,
        py: Python<'py>,
        momenta: [[f64; 4]; 5],
        top_mass: f64,
        higgs_mass: f64,
        mu_squared: f64,
        waypoints: Option<Vec<ComplexWaypoint>>,
        reduction_table: Option<PathBuf>,
        warm_digits: Option<u32>,
        causal_height: Option<f64>,
        cdr_hard_epsilon_one: Option<[f64; 2]>,
        native_cdr: bool,
    ) -> PyResult<Bound<'py, PyAny>> {
        let p = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        if self.0.preparation().channel != Channel::Gg
            || self.0.preparation().last_epsilon_power < 0
        {
            return Err(PyValueError::new_err(
                "full_gluon_poles requires a gg calculator prepared through at least the one-loop finite order",
            ));
        }
        let cdr = cdr_hard_epsilon_one.map(|[r, i]| C64::new(r, i));
        if native_cdr && cdr.is_some() {
            return Err(PyValueError::new_err(
                "choose native_cdr or supplied cdr_hard_epsilon_one",
            ));
        }
        let result = py
            .detach(|| {
                let table = read_table(reduction_table.as_deref())?;
                let event = FullVirtualEvaluation {
                    waypoints: waypoints.as_deref().unwrap_or(&[]),
                    causal_height,
                    reduction_table: table.as_ref(),
                    warm_digits,
                };
                if native_cdr {
                    return self.0.full_gluon_poles_with_cdr(&p, mu_squared, event);
                }
                let full = self.0.evaluate_with(&p, mu_squared, event)?;
                full_gluon_poles_from_virtual(&p, &full, cdr)
            })
            .map_err(PyRuntimeError::new_err)?;
        as_python(py, &result)
    }

    /// Evaluate every two-loop gluon-channel light-flavour pole in the
    /// five-flavour decoupled-top MS-bar scheme at mu_squared, using the
    /// prepared full one-loop amplitude's finite hard term at this event.
    #[pyo3(signature=(momenta,top_mass,higgs_mass,mu_squared,n_light=1,*,waypoints=None,reduction_table=None,warm_digits=None,causal_height=None))]
    #[allow(clippy::too_many_arguments)]
    fn two_loop_light_poles<'py>(
        &self,
        py: Python<'py>,
        momenta: [[f64; 4]; 5],
        top_mass: f64,
        higgs_mass: f64,
        mu_squared: f64,
        n_light: u32,
        waypoints: Option<Vec<ComplexWaypoint>>,
        reduction_table: Option<PathBuf>,
        warm_digits: Option<u32>,
        causal_height: Option<f64>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let event = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        if self.0.preparation().channel != Channel::Gg
            || self.0.preparation().last_epsilon_power < 0
        {
            return Err(PyValueError::new_err(
                "the prepared two-loop pole method requires a gg calculator through the one-loop finite order",
            ));
        }
        let result = py
            .detach(|| {
                let table = read_table(reduction_table.as_deref())?;
                let full = self.0.evaluate_with(
                    &event,
                    mu_squared,
                    FullVirtualEvaluation {
                        waypoints: waypoints.as_deref().unwrap_or(&[]),
                        causal_height,
                        reduction_table: table.as_ref(),
                        warm_digits,
                    },
                )?;
                two_loop_ir::light_poles_from_full(&event, &full, n_light)
            })
            .map_err(PyRuntimeError::new_err)?;
        as_python(py, &result)
    }

    /// All colour and helicity amplitudes from ε⁻² through the prepared output order.
    /// Optional waypoints give absolute dimensionless (s12,t13,t14,t23,t24)
    /// coordinates as [real, imaginary] pairs. A modular table is point-specific.
    #[pyo3(signature = (momenta, top_mass, higgs_mass, mu_squared, *, waypoints=None, reduction_table=None, warm_digits=None, causal_height=None))]
    #[allow(clippy::too_many_arguments)]
    fn evaluate<'py>(
        &self,
        py: Python<'py>,
        momenta: [[f64; 4]; 5],
        top_mass: f64,
        higgs_mass: f64,
        mu_squared: f64,
        waypoints: Option<Vec<ComplexWaypoint>>,
        reduction_table: Option<PathBuf>,
        warm_digits: Option<u32>,
        causal_height: Option<f64>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let event = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let result = py
            .detach(|| {
                let table = read_table(reduction_table.as_deref())?;
                self.0.evaluate_with(
                    &event,
                    mu_squared,
                    FullVirtualEvaluation {
                        waypoints: waypoints.as_deref().unwrap_or(&[]),
                        causal_height,
                        reduction_table: table.as_ref(),
                        warm_digits,
                    },
                )
            })
            .map_err(PyRuntimeError::new_err)?;
        as_python(py, &result)
    }
}

/// The calls for one event.
fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<Calculator>()?;
    module.add_class::<FullCalculator>()?;
    module.add_function(wrap_pyfunction!(published_anchor, module)?)?;
    module.add_function(wrap_pyfunction!(full_virtual, module)?)?;
    module.add_function(wrap_pyfunction!(with_digits, module)?)?;
    module.add_function(wrap_pyfunction!(two_loop_light_finite, module)?)?;
    module.add_function(wrap_pyfunction!(full_gluon_poles, module)?)?;
    module.add_function(wrap_pyfunction!(two_loop_light_poles, module)?)?;
    module.add_function(wrap_pyfunction!(born_and_poles, module)?)
}

/// The library itself as a module, as scripts load it that take `libpp_tth.so` by its path.
#[pymodule]
fn pp_tth(module: &Bound<'_, PyModule>) -> PyResult<()> {
    register(module)
}

/// The module inside the package.
#[pymodule]
fn _one_event(module: &Bound<'_, PyModule>) -> PyResult<()> {
    register(module)
}
