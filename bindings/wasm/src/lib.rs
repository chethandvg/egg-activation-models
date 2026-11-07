// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! WebAssembly bindings for `egg-activation-models`. Every function keeps the Rust name, so
//! the golden vectors can call it by name; invalid input throws a JS `Error`.
//!
//! A parameter argument `p` is `undefined` or `null` (the human preset), a preset name
//! (`"human"`, `"mouse"`) or an object of fields that override the human preset, such as
//! `preset("mouse")` with changes; it is read through `JSON.stringify`, by the same Rust
//! code as in Python. Number arrays cross the boundary as `Float64Array` (plain arrays are
//! accepted too); results with names in them are plain arrays. Counts and column numbers
//! are ordinary JS numbers that must be whole, so JavaScript never sees a `BigInt` and a
//! fractional count throws instead of being truncated.

use egg_activation_models_rs as imp;
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_namespace = JSON, js_name = stringify, catch)]
    fn json_stringify(value: &JsValue) -> Result<JsValue, JsValue>;

    #[wasm_bindgen(js_namespace = JSON, js_name = parse, catch)]
    fn json_parse(text: &str) -> Result<JsValue, JsValue>;
}

/// The parameters `p`: undefined, null, a preset name or an object, read as JSON.
fn params(p: &JsValue) -> Result<imp::EggActivationParams, JsError> {
    if p.is_undefined() || p.is_null() {
        return Ok(imp::EggActivationParams::human());
    }
    let json = json_stringify(p)
        .ok()
        .and_then(|s| s.as_string())
        .ok_or_else(|| JsError::new("invalid parameters: p cannot be written as JSON"))?;
    Ok(imp::EggActivationParams::from_json(&json)?)
}

/// A JSON text as JS values.
fn parsed(json: &str) -> Result<JsValue, JsError> {
    json_parse(json).map_err(|_| JsError::new("result is not JSON"))
}

/// A result of plain values (tuples become arrays) as JS values.
fn to_js<T: serde::Serialize>(value: &T) -> Result<JsValue, JsError> {
    parsed(&serde_json::to_string(value)?)
}

/// The crate version.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_owned()
}

/// The preset `name` (`"human"` or `"mouse"`) as an object of every parameter.
#[wasm_bindgen]
pub fn preset(name: &str) -> Result<JsValue, JsError> {
    parsed(&imp::EggActivationParams::preset(name)?.to_json())
}

/// The human sperm beat values as an object.
#[wasm_bindgen]
pub fn sperm_params() -> Result<JsValue, JsError> {
    parsed(&imp::SpermParams::default().to_json())
}

/// Onset times (s) of the first transient and each later Ca²⁺ spike.
#[wasm_bindgen]
pub fn spike_times(p: JsValue) -> Result<Vec<f64>, JsError> {
    Ok(imp::spike_times(&params(&p)?)?)
}

/// `[t, ca, onsets]`: normalised cytosolic Ca²⁺ sampled every `dt` seconds.
#[wasm_bindgen]
pub fn calcium_trace(p: JsValue, dt: f64) -> Result<Vec<JsValue>, JsError> {
    let (t, ca, onsets) = imp::calcium_trace(&params(&p)?, dt)?;
    Ok(vec![t.into(), ca.into(), onsets.into()])
}

/// Zinc sparks locked to the first `n_zinc_sparks` onsets: `[[time_s, size], …]`.
#[wasm_bindgen]
pub fn zinc_sparks(p: JsValue, onsets: &[f64]) -> Result<JsValue, JsError> {
    to_js(&imp::zinc_sparks(&params(&p)?, onsets)?)
}

/// `[activity, progress]` of the CaMKII model for the trace `ca` at the evenly spaced times `t`.
#[wasm_bindgen]
pub fn camkii_decoder(t: &[f64], ca: &[f64], p: JsValue) -> Result<Vec<JsValue>, JsError> {
    let (activity, progress) = imp::camkii_decoder(t, ca, &params(&p)?)?;
    Ok(vec![activity.into(), progress.into()])
}

/// `[[event, time], …]`: when `progress` first reaches each event threshold.
#[wasm_bindgen]
pub fn activation_events(t: &[f64], progress: &[f64], p: JsValue) -> Result<JsValue, JsError> {
    to_js(&imp::activation_events(t, progress, &params(&p)?)?)
}

/// `[[interval_min, max activity, mean activity], …]` for `n_spikes` identical spikes at each interval.
#[wasm_bindgen]
pub fn decoding_vs_interval(
    intervals_min: &[f64],
    p: JsValue,
    n_spikes: f64,
) -> Result<JsValue, JsError> {
    let n_spikes = imp::whole("n_spikes", n_spikes)?;
    to_js(&imp::decoding_vs_interval(
        intervals_min,
        &params(&p)?,
        n_spikes,
    )?)
}

/// `[t, values]`: a measured trace from CSV text, times in seconds and values normalised to [0, 1).
#[wasm_bindgen]
pub fn load_trace_csv(
    text: &str,
    time_col: f64,
    value_col: f64,
    time_unit_s: f64,
) -> Result<Vec<JsValue>, JsError> {
    let time_col = imp::whole("time_col", time_col)?;
    let value_col = imp::whole("value_col", value_col)?;
    let (t, v) = imp::load_trace_csv(text, time_col, value_col, time_unit_s)?;
    Ok(vec![t.into(), v.into()])
}
