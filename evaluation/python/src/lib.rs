//! The extension module of the calculator; users import the Python package `pp_tth` (`python/` of the repository), which wraps it.
//!
//! `Parameters`, `Calculator`, `terms` and the exceptions: a thin layer over the crate `evaluation`.
//!
//! A call works on threads of its own. The calling thread waits for it without the interpreter lock and looks ten times a second
//! for signals, so that Ctrl-C and the interrupt button of a notebook stop the work, and feeds the progress display.
use evaluation::{
    Availability, Calculator as Core, Channel, Error, Evaluation, Monitor, Normalization, Number, Parameters as Inputs, Points, Rational,
    Request, Scheme, SecondSet, Settings, Snapshot, Term, exact, nearest, shortest, terms::{ALL, long}, two_loop::Field,
};
use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyKeyboardInterrupt, PyRuntimeError, PyTypeError, PyUserWarning, PyValueError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBool, PyBytes, PyDict, PyFloat, PyList, PyString, PyTuple, PyType};
use std::path::PathBuf;
use std::time::Duration;

create_exception!(pp_tth, PpTthError, PyException, "A calculation of pp_tth failed. Base of the exceptions below; KinematicsError is a ValueError as in pp_hj.");
create_exception!(pp_tth, KinematicsError, PyValueError, "A phase-space point is outside the physical region, off its mass shells or numerically degenerate.");
create_exception!(pp_tth, AccuracyError, PpTthError, "There is no reliable number, or a coefficient has no correct digit.");
create_exception!(pp_tth, UnsupportedError, PpTthError, "The term, channel, scheme, scale or mass is not there (yet); the message says what is.");
create_exception!(pp_tth, BudgetError, PpTthError, "A budget of time or work was used up before the point was reached.");
create_exception!(pp_tth, MissingDataError, PpTthError, "A data file that a term needs is not installed or is damaged.");
create_exception!(
    pp_tth,
    PrecisionWarning,
    PyUserWarning,
    "Coefficients of a plain evaluation miss the relative precision asked for; they are returned. detailed=True marks them one by one."
);

/// Subclass of `UnsupportedError` and `RuntimeError`, made when the module is loaded.
static LICENCE_ERROR: PyOnceLock<Py<PyType>> = PyOnceLock::new();

fn licence_error(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    LICENCE_ERROR
        .get_or_try_init(py, || {
            let bases = PyTuple::new(py, [py.get_type::<UnsupportedError>().into_any(), py.get_type::<PyRuntimeError>().into_any()])?;
            let space = PyDict::new(py);
            space.set_item("__doc__", "Symbolica's licence does not allow the work; see licence_status().")?;
            space.set_item("__module__", "pp_tth")?;
            Ok(py.import("builtins")?.getattr("type")?.call1(("LicenceError", bases, space))?.cast_into::<PyType>()?.unbind())
        })
        .map(|x| x.bind(py))
}

fn raise(py: Python<'_>, e: Error) -> PyErr {
    let text = e.message().to_string();
    match e {
        Error::InvalidInput(_) => PyValueError::new_err(text),
        Error::Kinematics(_) => KinematicsError::new_err(text),
        Error::Accuracy(_) => AccuracyError::new_err(text),
        Error::Unsupported(_) => UnsupportedError::new_err(text),
        Error::Licence(_) => licence_error(py).map_or_else(|e| e, |c| PyErr::from_type(c.clone(), text)),
        Error::Budget(_) => BudgetError::new_err(text),
        Error::MissingData(_) => MissingDataError::new_err(text),
        Error::Cancelled => PyKeyboardInterrupt::new_err(text),
        Error::Internal(_) => PpTthError::new_err(format!("internal error: {text}")),
    }
}

/// An array as nested lists; what is no array stays as it is.
fn lists<'py>(x: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    if x.hasattr("tolist")? { x.call_method0("tolist") } else { Ok(x.clone()) }
}

fn is_list(x: &Bound<'_, PyAny>) -> bool {
    !x.is_instance_of::<PyString>() && x.try_iter().is_ok()
}

fn items<'py>(x: &Bound<'py, PyAny>) -> PyResult<Vec<Bound<'py, PyAny>>> {
    x.try_iter()?.map(|i| lists(&i?)).collect()
}

/// A double as the shortest decimal number that gives it back (173.3 is 1733/10); int, Fraction, Decimal and str exactly.
fn rational(x: &Bound<'_, PyAny>, name: &str) -> PyResult<Rational> {
    if x.is_instance_of::<PyBool>() || x.is_none() || is_list(x) {
        return Err(PyTypeError::new_err(format!("{name}: a number, a text, a Fraction or a Decimal expected, not {}", x.repr()?)));
    }
    let number = if x.is_instance_of::<PyFloat>() { shortest(x.extract()?) } else { exact(&x.str()?.to_string()) };
    number.map_err(|e| PyValueError::new_err(format!("{name}: {}", e.message())))
}

/// A component of a momentum: a double exactly, with its rounding as input error; text as it stands.
fn component(x: &Bound<'_, PyAny>) -> PyResult<Number> {
    if x.is_instance_of::<PyBool>() || x.is_none() || is_list(x) {
        return Err(PyTypeError::new_err(format!("momenta: a number, a text, a Fraction or a Decimal expected, not {}", x.repr()?)));
    }
    if x.is_instance_of::<PyFloat>() {
        let x: f64 = x.extract()?;
        return if x.is_finite() { Ok(Number::double(x)) } else { Err(PyValueError::new_err("momenta: numbers must be finite")) };
    }
    Number::parse(&x.str()?.to_string()).map_err(|e| PyValueError::new_err(format!("momenta: {e}")))
}

/// Shape (n, 5, 4), or (5, 4) for one point.
fn momenta(x: &Bound<'_, PyAny>) -> PyResult<Points> {
    const SHAPE: &str = "momenta must have the shape (n, 5, 4) or (5, 4): (E, px, py, pz) in GeV of beam, beam, top, antitop, Higgs";
    let bad = || PyValueError::new_err(SHAPE);
    let point = |p: &Bound<'_, PyAny>| -> PyResult<[[Number; 4]; 5]> {
        let rows = items(p)?;
        rows.iter().map(|v| {
            if !is_list(v) { return Err(bad()); }
            items(v)?.iter().map(component).collect::<PyResult<Vec<_>>>()?.try_into().map_err(|_| bad())
        }).collect::<PyResult<Vec<[Number; 4]>>>()?.try_into().map_err(|_| bad())
    };
    let x = lists(x)?;
    if !is_list(&x) { return Err(bad()); }
    let outer = items(&x)?;
    let depth = |x: &Bound<'_, PyAny>| -> PyResult<usize> {
        let (mut x, mut n) = (x.clone(), 0);
        while is_list(&x) {
            n += 1;
            match items(&x)?.into_iter().next() { Some(first) => x = first, None => break }
        }
        Ok(n)
    };
    match outer.first().map(depth).transpose()? {
        Some(1) => Ok(Points::Momenta(vec![point(&x)?])),
        Some(2) => Ok(Points::Momenta(outer.iter().map(point).collect::<PyResult<_>>()?)),
        _ => Err(bad()),
    }
}

/// Shape (n, 5), or (5,) for one point.
fn invariants(x: &Bound<'_, PyAny>) -> PyResult<Points> {
    let bad = || PyValueError::new_err("invariants must have the shape (n, 5) or (5,): s12, t13, t14, t23, t24 in units of m_t^2");
    let x = lists(x)?;
    if !is_list(&x) { return Err(bad()); }
    let outer = items(&x)?;
    let point = |p: &[Bound<'_, PyAny>]| -> PyResult<[Rational; 5]> {
        p.iter().map(|v| rational(v, "invariants")).collect::<PyResult<Vec<_>>>()?.try_into().map_err(|_| bad())
    };
    match outer.first() {
        Some(first) if is_list(first) => outer.iter().map(|p| if is_list(p) { point(&items(p)?) } else { Err(bad()) }).collect::<PyResult<_>>().map(Points::Invariants),
        Some(_) => Ok(Points::Invariants(vec![point(&outer)?])),
        None => Err(bad()),
    }
}

/// Masses, couplings and the number of light flavours. Numbers can be float, int, str ("173.3", "1733/10"), Fraction or Decimal;
/// a float means the shortest decimal number that gives it back. alpha_s and gf matter only for normalization="matrix-element".
#[pyclass(frozen, eq, from_py_object, name = "Parameters", module = "pp_tth")]
#[derive(Clone, PartialEq)]
struct Parameters(Inputs);

#[pymethods]
impl Parameters {
    #[new]
    #[pyo3(signature = (mt=None, mh=None, *, alpha_s=None, gf=None, n_light=5))]
    fn new(
        py: Python<'_>,
        mt: Option<&Bound<'_, PyAny>>,
        mh: Option<&Bound<'_, PyAny>>,
        alpha_s: Option<&Bound<'_, PyAny>>,
        gf: Option<&Bound<'_, PyAny>>,
        n_light: u32,
    ) -> PyResult<Self> {
        let mut p = Inputs { n_light, ..Inputs::default() };
        for (slot, x, name) in [(&mut p.mt, mt, "mt"), (&mut p.mh, mh, "mh"), (&mut p.alpha_s, alpha_s, "alpha_s"), (&mut p.gf, gf, "gf")] {
            if let Some(x) = x { *slot = rational(x, name)?; }
        }
        p.validate().map_err(|e| raise(py, e))?;
        Ok(Self(p))
    }
    /// Top mass in GeV, on shell.
    #[getter]
    fn mt(&self) -> f64 { nearest(&self.0.mt) }
    /// Higgs mass in GeV.
    #[getter]
    fn mh(&self) -> f64 { nearest(&self.0.mh) }
    /// Strong coupling with five light flavours, the top decoupled.
    #[getter]
    fn alpha_s(&self) -> f64 { nearest(&self.0.alpha_s) }
    /// Fermi constant in GeV^-2.
    #[getter]
    fn gf(&self) -> f64 { nearest(&self.0.gf) }
    /// Number of massless flavours in the loops.
    #[getter]
    fn n_light(&self) -> u32 { self.0.n_light }
    /// Vacuum expectation value of the Higgs field in GeV.
    #[getter]
    fn vev(&self) -> f64 { self.0.vev() }
    /// The inputs as exact text.
    fn inputs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (name, x) in self.0.inputs() { d.set_item(name, x)?; }
        Ok(d)
    }
    fn __repr__(&self) -> String {
        format!("Parameters({})", self.0.inputs().map(|(n, x)| if x.contains('/') { format!("{n}='{x}'") } else { format!("{n}={x}") }).join(", "))
    }
    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<(Bound<'py, PyAny>, ())> {
        let inputs = slf.get().inputs(slf.py())?;
        inputs.set_item("n_light", slf.get().0.n_light)?;
        Ok((slf.py().import("functools")?.getattr("partial")?.call((slf.get_type(),), Some(&inputs))?, ()))
    }
}

/// How often the waiting thread looks for signals and feeds the display.
const POLL: Duration = Duration::from_millis(100);

/// The display of one call: a callable that takes the state, and the title of the call.
struct Report<'py> {
    display: Option<Bound<'py, PyAny>>,
    title: String,
}

impl<'py> Report<'py> {
    fn of(py: Python<'py>, progress: Option<&Bound<'py, PyAny>>, title: String) -> PyResult<Self> {
        let display = match progress {
            None => None,
            Some(x) if x.is_none() => None,
            Some(x) if x.is_instance_of::<PyBool>() => {
                if x.extract()? { Some(py.import("pp_tth.progress")?.call_method1("default_display", (&title,))?).filter(|d| !d.is_none()) } else { None }
            }
            Some(x) if x.is_callable() => Some(x.clone()),
            Some(_) => return Err(PyTypeError::new_err("progress must be None, True, False or a callable that takes the state of the calculation (a dict)")),
        };
        Ok(Self { display, title })
    }
    fn feed(&self, py: Python<'py>, s: &Snapshot, status: &str) -> PyResult<()> {
        let Some(display) = &self.display else { return Ok(()) };
        let d = PyDict::new(py);
        d.set_item("title", &self.title)?;
        d.set_item("status", status)?;
        d.set_item("finished", !matches!(status, "running" | "cancelling"))?;
        d.set_item("stage", "evaluation")?;
        d.set_item("detail", &s.detail)?;
        d.set_item("points_total", s.points)?;
        d.set_item("calculations_done", s.done)?;
        d.set_item("calculations_total", s.total)?;
        d.set_item("cancelled", s.cancelled)?;
        d.set_item("elapsed", s.elapsed)?;
        d.set_item("left", s.left)?;
        d.set_item("fraction", s.fraction())?;
        display.call1((d,)).map(|_| ())
    }
}

/// A plain line on Python's standard error, which a notebook shows too.
fn say(py: Python<'_>, line: &str) -> PyResult<()> {
    let keywords = PyDict::new(py);
    keywords.set_item("file", py.import("sys")?.getattr("stderr")?)?;
    keywords.set_item("flush", true)?;
    py.import("builtins")?.getattr("print")?.call((format!("pp_tth: {line}"),), Some(&keywords)).map(|_| ())
}

/// `work` on a thread of its own, this one waiting. An interrupt, or any exception of a signal handler or of the display, stops
/// the work and is raised when it has stopped.
fn waiting<T: Send>(py: Python<'_>, report: &Report<'_>, monitor: &Monitor, work: impl FnOnce() -> evaluation::Result<T> + Send) -> PyResult<T> {
    let caller = std::thread::current();
    let (result, pending) = std::thread::scope(|scope| {
        let worker = std::thread::Builder::new().name("pp_tth".into()).spawn_scoped(scope, move || {
            let result = work();
            caller.unpark();
            result
        })?;
        let mut pending: Option<PyErr> = None;
        while !worker.is_finished() {
            py.detach(|| std::thread::park_timeout(POLL));
            let lines = monitor.lines().into_iter().try_for_each(|line| say(py, &line));
            if worker.is_finished() { break; }
            let status = if pending.is_some() { "cancelling" } else { "running" };
            // Further interrupts while the work stops are absorbed.
            if let Err(e) = py.check_signals().and(lines).and_then(|()| report.feed(py, &monitor.snapshot(), status)) {
                monitor.cancel();
                pending.get_or_insert(e);
            }
        }
        let result = worker.join().unwrap_or_else(|_| Err(Error::Internal("the calculation ended without a result".into())));
        PyResult::Ok((result, pending))
    })?;
    let status = match (&pending, &result) {
        (Some(_), _) | (None, Err(Error::Cancelled)) => "cancelled",
        (None, Ok(_)) => "done",
        (None, Err(_)) => "failed",
    };
    for line in monitor.lines() { say(py, &line)?; }
    let closing = report.feed(py, &monitor.snapshot(), status);
    if let Some(e) = pending { return Err(e); }
    let value = result.map_err(|e| raise(py, e))?;
    if let Err(e) = closing {
        // The result is complete: only an interrupt is raised.
        if e.is_instance_of::<PyKeyboardInterrupt>(py) { return Err(e); }
        e.write_unraisable(py, report.display.as_ref());
    }
    Ok(value)
}

/// Doubles as a numpy array of this shape.
fn array<'py>(py: Python<'py>, data: impl Iterator<Item = f64>, shape: &[usize]) -> PyResult<Bound<'py, PyAny>> {
    let bytes: Vec<u8> = data.flat_map(f64::to_ne_bytes).collect();
    py.import("numpy")?.call_method1("frombuffer", (PyBytes::new(py, &bytes),))?.call_method1("reshape", (PyTuple::new(py, shape)?,))?.call_method0("copy")
}

/// The calculator: parameters, the relative precision asked for and the number of threads.
#[pyclass(frozen, subclass, name = "Calculator", module = "pp_tth")]
struct Calculator {
    core: Core,
    progress: Option<Py<PyAny>>,
}

#[pymethods]
impl Calculator {
    #[new]
    #[pyo3(signature = (parameters=None, *, precision=1e-5, threads=1, memory=32.0, save=None, data=None, start=None, second_start=false, second_set="auto", all_sets=false, require_guarded=false, unguarded=false, progress=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        parameters: Option<&Bound<'_, Parameters>>,
        precision: f64,
        threads: usize,
        memory: f64,
        save: Option<PathBuf>,
        data: Option<PathBuf>,
        start: Option<String>,
        second_start: bool,
        second_set: &str,
        all_sets: bool,
        require_guarded: bool,
        unguarded: bool,
        progress: Option<Py<PyAny>>,
    ) -> PyResult<Self> {
        let parameters = parameters.map_or_else(Inputs::default, |p| p.get().0.clone());
        // A wrong `progress` is refused here and not in the first call.
        if let Some(x) = &progress {
            let x = x.bind(py);
            if !(x.is_none() || x.is_callable() || x.is_instance_of::<PyBool>()) { Report::of(py, Some(x), String::new())?; }
        }
        let second_set = SecondSet::parse(second_set).map_err(|e| raise(py, e))?;
        let core = Core::new(parameters, precision, threads).map_err(|e| raise(py, e))?;
        Ok(Self { core: Core { settings: Settings { data, save, memory, start, second_start, all_sets, second_set, require_guarded, unguarded }, ..core }, progress })
    }
    #[getter]
    fn parameters(&self) -> Parameters { Parameters(self.core.parameters.clone()) }
    /// Relative precision asked for, for every coefficient.
    #[getter]
    fn precision(&self) -> f64 { self.core.precision }
    #[getter]
    fn threads(&self) -> usize { self.core.threads }
    /// GiB that the parts of the complete two-loop part running side by side may need together.
    #[getter]
    fn memory(&self) -> f64 { self.core.settings.memory }
    fn __repr__(&self) -> String {
        format!("Calculator({}, precision={:e}, threads={})", Parameters(self.core.parameters.clone()).__repr__(), self.core.precision, self.core.threads)
    }

    /// The raw result of `evaluate`; the package wraps it. Returns (data, meta).
    #[pyo3(signature = (momenta, invariants, channel, terms, scheme, mu_r, normalization, detailed, progress))]
    #[allow(clippy::too_many_arguments)]
    fn _evaluate<'py>(
        &self,
        py: Python<'py>,
        momenta: Option<&Bound<'py, PyAny>>,
        invariants: Option<&Bound<'py, PyAny>>,
        channel: &str,
        terms: Vec<String>,
        scheme: &str,
        mu_r: Option<&Bound<'py, PyAny>>,
        normalization: &str,
        detailed: bool,
        progress: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<(Bound<'py, PyDict>, Bound<'py, PyDict>)> {
        let fail = |e: Error| raise(py, e);
        let channel = Channel::parse(channel).map_err(fail)?;
        let points = match (momenta, invariants) {
            (Some(p), None) => self::momenta(p)?,
            (None, Some(x)) => self::invariants(x)?,
            _ => return Err(PyTypeError::new_err("give either momenta or invariants")),
        };
        let mu_r = match mu_r.map(lists).transpose()? {
            None => vec![],
            Some(x) if is_list(&x) => {
                let x = items(&x)?.iter().map(|v| rational(v, "mu_r")).collect::<PyResult<Vec<_>>>()?;
                if x.len() != points.len() { return Err(PyValueError::new_err(format!("mu_r has {} values for {} points", x.len(), points.len()))); }
                x
            }
            Some(x) => vec![rational(&x, "mu_r")?],
        };
        let request = Request {
            points,
            channel,
            terms: terms.iter().map(|t| Term::parse(t)).collect::<evaluation::Result<_>>().map_err(fail)?,
            scheme: Scheme::parse(scheme).map_err(fail)?,
            mu_r,
            normalization: Normalization::parse(normalization).map_err(fail)?,
        };
        let n = request.points.len();
        let title = format!("{} · {} · {n} point{}", channel.process(), terms.join(", "), if n == 1 { "" } else { "s" });
        let chosen = progress.filter(|x| !x.is_none()).or_else(|| self.progress.as_ref().map(|x| x.bind(py)));
        let report = Report::of(py, chosen, title)?;
        let monitor = Monitor::new();
        let result = waiting(py, &report, &monitor, || self.core.evaluate(&request, &monitor))?;
        if !detailed {
            if let Some(e) = result.first_failure() { return Err(raise(py, e)); }
            for text in result.warnings().into_iter().chain(result.shortfall(self.core.precision)) {
                let text = std::ffi::CString::new(text).unwrap_or_default();
                PyErr::warn(py, py.get_type::<PrecisionWarning>().as_any(), &text, 2)?;
            }
        }
        Ok((data(py, &terms, &result)?, self.meta(py, &terms, &request, &result)?))
    }
}

/// Everything per term, under the names the caller used.
fn data<'py>(py: Python<'py>, names: &[String], x: &Evaluation) -> PyResult<Bound<'py, PyDict>> {
    let [values, errors, met, zero, digits] = std::array::from_fn(|_| PyDict::new(py));
    let boolean = |v: Bound<'py, PyAny>| v.call_method1("astype", ("bool",));
    for (name, t) in names.iter().zip(&x.terms) {
        let shape = [t.values.len(), (t.powers.1 - t.powers.0 + 1) as usize];
        let all = || t.values.iter().flatten();
        values.set_item(name, array(py, all().map(|v| v.value), &shape)?)?;
        errors.set_item(name, array(py, all().map(|v| v.error), &shape)?)?;
        met.set_item(name, boolean(array(py, all().map(|v| v.met as u8 as f64), &shape)?)?)?;
        zero.set_item(name, boolean(array(py, all().map(|v| v.zero as u8 as f64), &shape)?)?)?;
        digits.set_item(name, t.values.iter().map(|v| v.iter().map(|v| v.text.as_str()).collect::<Vec<_>>()).collect::<Vec<_>>())?;
    }
    let failures = PyList::empty(py);
    for f in &x.failures {
        if f.is_empty() { failures.append(py.None())?; continue; }
        let d = PyDict::new(py);
        for (t, e) in f { d.set_item(&names[*t], e.to_string())?; }
        failures.append(d)?;
    }
    let out = PyDict::new(py);
    for (name, d) in [("values", values), ("errors", errors), ("met", met), ("zero", zero), ("digits", digits)] { out.set_item(name, d)?; }
    out.set_item("failures", failures)?;
    let reports = PyList::empty(py);
    for r in &x.reports {
        let Some(r) = r else { reports.append(py.None())?; continue };
        let d = PyDict::new(py);
        for (name, v) in r.fields() {
            match v {
                Field::Number(x) if x.fract() == 0.0 && !name.ends_with("seconds") => d.set_item(name, x as u64)?,
                Field::Number(x) => d.set_item(name, x)?,
                Field::Flag(x) => d.set_item(name, x)?,
                Field::Text(x) => d.set_item(name, x)?,
                Field::List(x) => d.set_item(name, x)?,
            }
        }
        reports.append(d)?;
    }
    out.set_item("two_loop", reports)?;
    Ok(out)
}

impl Calculator {
    /// What the numbers belong to.
    fn meta<'py>(&self, py: Python<'py>, names: &[String], r: &Request, x: &Evaluation) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        d.set_item("channel", r.channel.name())?;
        d.set_item("process", r.channel.process())?;
        d.set_item("scheme", r.scheme.name())?;
        d.set_item("normalization", r.normalization.name())?;
        d.set_item("precision", self.core.precision)?;
        d.set_item("parameters", Parameters(self.core.parameters.clone()).inputs(py)?)?;
        d.set_item("invariants", array(py, x.invariants.iter().flatten().copied(), &[x.invariants.len(), 5])?)?;
        d.set_item("mu_r", array(py, x.mu_r.iter().copied(), &[x.mu_r.len()])?)?;
        d.set_item("seconds", x.seconds)?;
        let [powers, terms, seconds, calculations] = std::array::from_fn(|_| PyDict::new(py));
        for (name, t) in names.iter().zip(&x.terms) {
            powers.set_item(name, (t.powers.0..=t.powers.1).collect::<Vec<_>>())?;
            terms.set_item(name, t.term.name())?;
            seconds.set_item(name, t.seconds)?;
            calculations.set_item(name, t.calculation.name())?;
        }
        d.set_item("powers", powers)?;
        d.set_item("names", terms)?;
        d.set_item("seconds_per_term", seconds)?;
        d.set_item("calculations", calculations)?;
        Ok(d)
    }
}

/// The list of terms as dicts; the package wraps it.
#[pyfunction]
fn _terms(py: Python<'_>) -> PyResult<Bound<'_, PyList>> {
    let list = PyList::empty(py);
    for x in &ALL {
        let (d, schemes) = (PyDict::new(py), PyDict::new(py));
        let mut reason = None;
        for channel in [Channel::Gluons, Channel::Quarks] {
            let there = Scheme::ALL.iter().filter(|s| match evaluation::availability(&x.term, channel, **s) {
                Availability::There => true,
                Availability::OtherScheme(_) => false,
                Availability::NotThere(why) => { reason.get_or_insert(why); false }
            });
            schemes.set_item(channel.name(), there.map(|s| s.name()).collect::<Vec<_>>())?;
        }
        let (a, b) = x.term.powers();
        d.set_item("id", x.id)?;
        d.set_item("name", x.term.name())?;
        d.set_item("text", x.text)?;
        d.set_item("powers", (a..=b).collect::<Vec<_>>())?;
        d.set_item("schemes", schemes)?;
        d.set_item("reason", reason)?;
        d.set_item("long", [Channel::Gluons, Channel::Quarks].iter().filter(|c| long(&x.term, **c)).map(|c| c.name()).collect::<Vec<_>>())?;
        list.append(d)?;
    }
    Ok(list)
}

/// The canonical name of a term: term_name("loop1_tree") is "2Re(1loop tree*)".
#[pyfunction]
fn term_name(py: Python<'_>, term: &str) -> PyResult<String> {
    Term::parse(term).map(|t| t.name()).map_err(|e| raise(py, e))
}

/// The command `pp_tth data ...`: _data(["status"]). Returns its exit code.
#[pyfunction]
fn _data(py: Python<'_>, arguments: Vec<String>) -> u8 {
    py.detach(|| evaluation::command::data(&arguments))
}

/// What needs a licence of Symbolica: {"needed" (for more than one thread in the complete two-loop part), "key_set", "summary"}.
#[pyfunction]
fn licence_status(py: Python<'_>) -> PyResult<Bound<'_, PyDict>> {
    let s = evaluation::licence::status();
    let d = PyDict::new(py);
    d.set_item("needed", s.needed)?;
    d.set_item("key_set", s.key_set)?;
    d.set_item("summary", s.summary)?;
    Ok(d)
}

#[pymodule]
fn _evaluation(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<Parameters>()?;
    m.add_class::<Calculator>()?;
    m.add("PpTthError", py.get_type::<PpTthError>())?;
    m.add("KinematicsError", py.get_type::<KinematicsError>())?;
    m.add("AccuracyError", py.get_type::<AccuracyError>())?;
    m.add("UnsupportedError", py.get_type::<UnsupportedError>())?;
    m.add("LicenceError", licence_error(py)?)?;
    m.add("BudgetError", py.get_type::<BudgetError>())?;
    m.add("MissingDataError", py.get_type::<MissingDataError>())?;
    m.add("PrecisionWarning", py.get_type::<PrecisionWarning>())?;
    m.add_function(wrap_pyfunction!(_terms, m)?)?;
    m.add_function(wrap_pyfunction!(_data, m)?)?;
    m.add_function(wrap_pyfunction!(term_name, m)?)?;
    m.add_function(wrap_pyfunction!(licence_status, m)?)
}
