use core_calculation::{calculator::LightQuarkCalculator, kinematics::PhaseSpacePoint};
use core_calculation::{families::Channel, renormalization};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyBytes;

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

/// Full Born, UV counterterms and signed universal infrared poles, resolved by helicity.
#[pyfunction]
fn born_and_poles<'py>(
    py: Python<'py>,
    channel: &str,
    momenta: [[f64; 4]; 5],
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    n_light: u32,
) -> PyResult<Bound<'py, PyAny>> {
    let partons = channel_named(channel)?;
    let point = PhaseSpacePoint::new(momenta, top_mass, higgs_mass)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let result = py
        .detach(|| renormalization::born_and_poles(partons, &point, mu_squared, n_light))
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

#[pymodule]
fn pp_tth(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<Calculator>()?;
    module.add_function(wrap_pyfunction!(born_and_poles, module)?)
}
