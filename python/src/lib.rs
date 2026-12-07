use core_calculation::calculator::{
    ComplexWaypoint, FULL_VIRTUAL_COUPLING_SCHEME, FULL_VIRTUAL_N_LIGHT,
    FullVirtualCalculator as NativeFullVirtual, FullVirtualEvaluation, FullVirtualOptions,
    FullVirtualSource, LightQuarkCalculator,
};
use core_calculation::{
    contraction::PointReductionTable, families::Channel, kinematics::PhaseSpacePoint,
    renormalization,
};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyBytes;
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
    #[pyo3(signature = (channel, anchor, top_mass, higgs_mass, *, last_epsilon_power=0, source_digits=12, warm_digits=None, boundary_cache=None, anchor_reduction_table=None, published_boundary=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        channel: &str,
        anchor: [[f64; 4]; 5],
        top_mass: f64,
        higgs_mass: f64,
        last_epsilon_power: i32,
        source_digits: u32,
        warm_digits: Option<u32>,
        boundary_cache: Option<PathBuf>,
        anchor_reduction_table: Option<PathBuf>,
        published_boundary: Option<PathBuf>,
    ) -> PyResult<Self> {
        let channel = channel_named(channel)?;
        let anchor = PhaseSpacePoint::new(anchor, top_mass, higgs_mass)
            .map_err(|e| PyValueError::new_err(format!("anchor: {e}")))?;
        let options = FullVirtualOptions {
            last_epsilon_power,
            source_digits,
            warm_digits,
        };
        options.validate().map_err(PyValueError::new_err)?;
        py.detach(move || {
            let source = FullVirtualSource::from_paths(
                boundary_cache.as_deref(),
                published_boundary.as_deref(),
            )?;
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

#[pymodule]
fn pp_tth(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<Calculator>()?;
    module.add_class::<FullCalculator>()?;
    module.add_function(wrap_pyfunction!(published_anchor, module)?)?;
    module.add_function(wrap_pyfunction!(born_and_poles, module)?)
}
