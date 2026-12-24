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

/// One-loop amplitudes at any event, computed directly without an anchor or stored integrals.
#[pyfunction]
#[pyo3(signature=(channel,momenta,top_mass,higgs_mass,mu_squared,*,n_light=5,last_epsilon_power=0))]
#[allow(clippy::too_many_arguments)]
fn full_virtual<'py>(
    py: Python<'py>,
    channel: &str,
    momenta: [[f64; 4]; 5],
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    n_light: u32,
    last_epsilon_power: i32,
) -> PyResult<Bound<'py, PyAny>> {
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

/// UV-renormalized two-loop poles linear in the number of light flavours.
/// Uses five-flavour MS-bar alpha_s(mu) with a decoupled massive top at the
/// supplied mu_squared. n_light scales the single-light coefficient.
/// Returns the signed Born–two-loop interference at all qq poles and the
/// gg poles through ε⁻². FullVirtualCalculator.two_loop_light_poles includes
/// the gluon-channel single pole from the native one-loop hard amplitude.
#[pyfunction]
#[pyo3(signature=(channel,momenta,top_mass,higgs_mass,mu_squared,n_light=1))]
fn two_loop_light_poles<'py>(
    py: Python<'py>,
    channel: &str,
    momenta: [[f64; 4]; 5],
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    n_light: u32,
) -> PyResult<Bound<'py, PyAny>> {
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
#[pyfunction]
#[pyo3(signature=(momenta,top_mass,higgs_mass,mu_squared,*,one_loop_hard=None,cdr_hard_epsilon_one=None,tree_poles_only=false))]
#[allow(clippy::too_many_arguments)]
fn full_gluon_poles<'py>(
    py: Python<'py>,
    momenta: [[f64; 4]; 5],
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    one_loop_hard: Option<&Bound<'py, PyAny>>,
    cdr_hard_epsilon_one: Option<[f64; 2]>,
    tree_poles_only: bool,
) -> PyResult<Bound<'py, PyAny>> {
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

#[pymodule]
fn pp_tth(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<Calculator>()?;
    module.add_class::<FullCalculator>()?;
    module.add_function(wrap_pyfunction!(published_anchor, module)?)?;
    module.add_function(wrap_pyfunction!(full_virtual, module)?)?;
    module.add_function(wrap_pyfunction!(full_gluon_poles, module)?)?;
    module.add_function(wrap_pyfunction!(two_loop_light_poles, module)?)?;
    module.add_function(wrap_pyfunction!(born_and_poles, module)?)
}
