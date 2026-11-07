// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Python bindings for `egg-activation-models`. Every function keeps the Rust
//! name and the toolkit's function names, argument order and defaults, so the
//! golden vectors can call it by name. Calls are not all drop-in: parameters
//! are dicts rather than the toolkit's dataclass, and `load_trace_csv` takes
//! the CSV text rather than a path. A parameter argument `p` is
//! `None` (the human preset), a preset name (`"human"`, `"mouse"`) or a dict of
//! fields that override the human preset, such as `preset("mouse")` with
//! changes; it is read through `json.dumps`, by the same Rust code as in
//! JavaScript. Arrays come back as lists and are accepted as any sequence of
//! numbers (numpy arrays too). Invalid input raises `ValueError`
//! (`OverflowError` for a negative integer count or column, `TypeError` for a
//! non-integer one).

use egg_activation_models_rs as imp;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

fn ok<T>(r: imp::Result<T>) -> PyResult<T> {
    r.map_err(|e| PyValueError::new_err(e.to_string()))
}

/// The parameters `p`: None, a preset name or a dict, read as JSON.
fn params(p: Option<&Bound<'_, PyAny>>) -> PyResult<imp::EggActivationParams> {
    let Some(p) = p else {
        return Ok(imp::EggActivationParams::human());
    };
    let json = p.py().import("json")?.call_method1("dumps", (p,))?;
    ok(imp::EggActivationParams::from_json(json.extract::<&str>()?))
}

/// A JSON text as Python objects.
fn loads<'py>(py: Python<'py>, json: &str) -> PyResult<Bound<'py, PyAny>> {
    py.import("json")?.call_method1("loads", (json,))
}

/// The preset `name` ("human" or "mouse") as a dict of every parameter.
#[pyfunction]
fn preset<'py>(py: Python<'py>, name: &str) -> PyResult<Bound<'py, PyAny>> {
    loads(py, &ok(imp::EggActivationParams::preset(name))?.to_json())
}

/// The human sperm beat values as a dict.
#[pyfunction]
fn sperm_params(py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
    loads(py, &imp::SpermParams::default().to_json())
}

/// Onset times (s) of the first transient and each later Ca2+ spike.
#[pyfunction]
fn spike_times(p: Option<&Bound<'_, PyAny>>) -> PyResult<Vec<f64>> {
    ok(imp::spike_times(&params(p)?))
}

/// (t, ca, onsets): normalised cytosolic Ca2+ sampled every dt seconds.
#[pyfunction]
#[pyo3(signature = (p, dt = 1.0))]
fn calcium_trace(
    p: Option<&Bound<'_, PyAny>>,
    dt: f64,
) -> PyResult<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    ok(imp::calcium_trace(&params(p)?, dt))
}

/// Zinc sparks locked to the first n_zinc_sparks onsets: [(time_s, size), ...].
#[pyfunction]
fn zinc_sparks(p: Option<&Bound<'_, PyAny>>, onsets: Vec<f64>) -> PyResult<Vec<(f64, f64)>> {
    ok(imp::zinc_sparks(&params(p)?, &onsets))
}

/// (activity, progress) of the CaMKII model for the trace ca at the evenly spaced times t.
#[pyfunction]
#[pyo3(signature = (t, ca, p = None))]
fn camkii_decoder(
    t: Vec<f64>,
    ca: Vec<f64>,
    p: Option<&Bound<'_, PyAny>>,
) -> PyResult<(Vec<f64>, Vec<f64>)> {
    ok(imp::camkii_decoder(&t, &ca, &params(p)?))
}

/// [(event, time), ...]: when progress first reaches each event threshold.
#[pyfunction]
#[pyo3(signature = (t, progress, p = None))]
fn activation_events(
    t: Vec<f64>,
    progress: Vec<f64>,
    p: Option<&Bound<'_, PyAny>>,
) -> PyResult<Vec<(String, f64)>> {
    ok(imp::activation_events(&t, &progress, &params(p)?))
}

/// [(interval_min, max activity, mean activity), ...] for n_spikes identical spikes at each interval.
#[pyfunction]
#[pyo3(signature = (intervals_min, p = None, n_spikes = 12))]
fn decoding_vs_interval(
    intervals_min: Vec<f64>,
    p: Option<&Bound<'_, PyAny>>,
    n_spikes: u32,
) -> PyResult<Vec<(f64, f64, f64)>> {
    ok(imp::decoding_vs_interval(
        &intervals_min,
        &params(p)?,
        n_spikes,
    ))
}

/// (t_seconds, values normalised to [0, 1)) from CSV text, e.g. open(path).read().
#[pyfunction]
#[pyo3(signature = (text, time_col = 0, value_col = 1, time_unit_s = 1.0))]
fn load_trace_csv(
    text: &str,
    time_col: usize,
    value_col: usize,
    time_unit_s: f64,
) -> PyResult<(Vec<f64>, Vec<f64>)> {
    ok(imp::load_trace_csv(text, time_col, value_col, time_unit_s))
}

#[pymodule]
fn egg_activation_models(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("PRESET_NAMES", imp::PRESET_NAMES.to_vec())?;
    m.add("MAX_SAMPLES", imp::MAX_SAMPLES)?;
    m.add("MAX_SPIKES", imp::MAX_SPIKES)?;
    m.add_function(wrap_pyfunction!(preset, m)?)?;
    m.add_function(wrap_pyfunction!(sperm_params, m)?)?;
    m.add_function(wrap_pyfunction!(spike_times, m)?)?;
    m.add_function(wrap_pyfunction!(calcium_trace, m)?)?;
    m.add_function(wrap_pyfunction!(zinc_sparks, m)?)?;
    m.add_function(wrap_pyfunction!(camkii_decoder, m)?)?;
    m.add_function(wrap_pyfunction!(activation_events, m)?)?;
    m.add_function(wrap_pyfunction!(decoding_vs_interval, m)?)?;
    m.add_function(wrap_pyfunction!(load_trace_csv, m)?)
}
