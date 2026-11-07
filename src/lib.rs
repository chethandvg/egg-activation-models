// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! # Egg activation models
//!
//! Calcium, zinc and CaMKII models of egg activation in Rust, Python and WebAssembly, checked against the earlier toolkit and against measured ranges.
//!
//! Part of [Frequencies of Life](https://chethandvg.github.io/frequencies-of-life/). Each public function corresponds to
//! claims in `claims.yaml`; the README lists what is proved and how.
//!
//! This is a port of `egg_models.py` from the project's earlier Python toolkit,
//! which is kept as the golden-vector oracle. The models are phenomenological:
//! shapes and timings are model parameters (level M in `claims.yaml`), chosen
//! with published measurements in mind, not derived from first principles.
//!
//! - [`spike_times`] places the calcium spikes of one egg: a long first
//!   transient, then spikes whose interval grows from `interval_start_min` to
//!   `interval_end_min`, each interval jittered by a seeded
//!   [`signal_core::SplitMix64`].
//! - [`calcium_trace`] samples the normalised cytosolic Ca²⁺ every `dt` seconds;
//!   later spikes are `dynamics_core::spike_shape`, scaled to peak at
//!   `spike_amplitude`.
//! - [`zinc_sparks`] locks zinc sparks to the first spikes.
//! - [`camkii_decoder`] reads the trace with a CaMKII-like leaky integrator,
//!   `dA/dt = (1 − A)·h(Ca)/τ_on − A/τ_off` with the Hill input
//!   `h = Caⁿ/(Kⁿ + Caⁿ)`, by explicit Euler steps of size `dt`, and integrates
//!   the activity into a progress variable; [`activation_events`] reads off when
//!   progress crosses each event threshold.
//! - [`decoding_vs_interval`] delivers the same number of identical spikes at
//!   different intervals and reports how strongly CaMKII responds.
//! - [`load_trace_csv`] reads a measured fluorescence trace, so that real data
//!   can replace the model trace.
//!
//! ```
//! use egg_activation_models::{
//!     EggActivationParams, activation_events, calcium_trace, camkii_decoder, zinc_sparks,
//! };
//!
//! let p = EggActivationParams::human();
//! let (t, ca, onsets) = calcium_trace(&p, 1.0)?; // 6 h, one sample per second
//! assert_eq!((t.len(), onsets.len()), (21_600, 21));
//! let sparks = zinc_sparks(&p, &onsets)?; // one spark, 60 s after the first rise
//! assert_eq!(sparks, [(60.0, 0.15)]);
//! let (_activity, progress) = camkii_decoder(&t, &ca, &p)?;
//! let events = activation_events(&t, &progress, &p)?;
//! assert_eq!(events[0].0, "Cortical granule exocytosis / zona block");
//! # Ok::<(), egg_activation_models::EggError>(())
//! ```
//!
//! Every function checks its input first: invalid parameters or arguments are
//! an [`EggError`], never a panic, a NaN or an unbounded allocation.

use std::fmt;

mod csv;
mod model;
mod params;

pub use csv::load_trace_csv;
pub use model::{
    activation_events, calcium_trace, camkii_decoder, decoding_vs_interval, spike_times,
    zinc_sparks,
};
pub use params::{EggActivationParams, PRESET_NAMES, SpermParams};

/// The most samples any one trace may hold: 2²⁴, over 190 days at one sample
/// per second. Longer requests are an error rather than an attempt to allocate
/// gigabytes.
pub const MAX_SAMPLES: usize = 1 << 24;

/// The most calcium spikes [`spike_times`] places: 2²⁰.
pub const MAX_SPIKES: usize = 1 << 20;

/// Up to this value every whole number is exact in an `f64` (and in JavaScript).
const MAX_EXACT: f64 = 9_007_199_254_740_992.0;

const POSITIVE: &str = "a finite number greater than 0";
const NON_NEGATIVE: &str = "a finite number of at least 0";
const FRACTION: &str = "a number from 0 to 1";
const FINITE: &str = "finite in every element";
const WHOLE: &str = "a whole number from 0 to 2^53";

/// An argument or parameter outside the range the function accepts.
#[derive(Debug, Clone, PartialEq)]
pub enum EggError {
    /// A number outside its allowed range.
    Invalid {
        /// The parameter or argument.
        name: &'static str,
        /// The offending value (for an array, the offending element or its length).
        value: f64,
        /// What the value must be.
        requirement: &'static str,
    },
    /// Input that is not a number: parameters that cannot be read, an unknown
    /// preset, or an argument rejected by `dynamics-core`.
    Message(String),
}

impl EggError {
    /// The parameter or argument that was out of range (`"params"` for parameters that cannot be read).
    pub fn name(&self) -> &str {
        match self {
            Self::Invalid { name, .. } => name,
            Self::Message(_) => "params",
        }
    }
}

impl fmt::Display for EggError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid {
                name,
                value,
                requirement,
            } => write!(f, "{name} must be {requirement}, got {value}"),
            Self::Message(message) => f.write_str(message),
        }
    }
}

impl std::error::Error for EggError {}

impl From<dynamics_core::DynamicsError> for EggError {
    fn from(e: dynamics_core::DynamicsError) -> Self {
        Self::Message(e.to_string())
    }
}

/// The result type of this crate.
pub type Result<T> = std::result::Result<T, EggError>;

fn require(ok: bool, name: &'static str, value: f64, requirement: &'static str) -> Result<f64> {
    if ok {
        Ok(value)
    } else {
        Err(EggError::Invalid {
            name,
            value,
            requirement,
        })
    }
}

fn positive(name: &'static str, x: f64) -> Result<f64> {
    require(x.is_finite() && x > 0.0, name, x, POSITIVE)
}

fn non_negative(name: &'static str, x: f64) -> Result<f64> {
    require(x.is_finite() && x >= 0.0, name, x, NON_NEGATIVE)
}

fn fraction(name: &'static str, x: f64) -> Result<f64> {
    require((0.0..=1.0).contains(&x), name, x, FRACTION)
}

/// Rejects the first of `xs` (elements, or steps between them) that `ok` refuses.
fn each(
    name: &'static str,
    xs: impl IntoIterator<Item = f64>,
    ok: impl Fn(f64) -> bool,
    requirement: &'static str,
) -> Result<()> {
    match xs.into_iter().find(|&x| !ok(x)) {
        Some(bad) => require(false, name, bad, requirement).map(drop),
        None => Ok(()),
    }
}

fn all_finite(name: &'static str, xs: &[f64]) -> Result<()> {
    each(name, xs.iter().copied(), f64::is_finite, FINITE)
}

/// A whole number given as an `f64`, as JavaScript numbers are: from 0 to 2⁵³,
/// up to which every whole number is exact, and within the range of `T`.
/// Anything else (2.5, −1, NaN, 2⁶⁰) is an [`EggError`] for `name`, never a
/// truncated or wrapped number. The bindings use it for counts and column
/// numbers, and parameter objects for `n_zinc_sparks` and `seed`.
pub fn whole<T: TryFrom<u64>>(name: &'static str, x: f64) -> Result<T> {
    let ok = x.fract() == 0.0 && (0.0..=MAX_EXACT).contains(&x);
    let n = require(ok, name, x, WHOLE)? as u64;
    T::try_from(n).map_err(|_| EggError::Invalid {
        name,
        value: x,
        requirement: "a whole number in range",
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn errors_name_the_argument_and_the_requirement() {
        let e = positive("dt", -1.0).unwrap_err();
        assert_eq!(e.name(), "dt");
        assert_eq!(
            e.to_string(),
            "dt must be a finite number greater than 0, got -1"
        );
        assert_eq!(
            EggError::from(dynamics_core::spike_shape(-1.0, 1.0, 1.0).unwrap_err()).to_string(),
            "s must be a finite number of at least 0, got -1"
        );
    }

    #[test]
    fn whole_numbers_from_f64_are_checked() {
        assert_eq!(whole::<u32>("n", 12.0), Ok(12));
        assert_eq!(whole::<u64>("seed", MAX_EXACT), Ok(1 << 53));
        for bad in [2.5, -1.0, f64::NAN, f64::INFINITY, 2f64.powi(60)] {
            assert_eq!(whole::<u64>("n", bad).unwrap_err().name(), "n");
        }
        assert_eq!(
            whole::<u32>("n", 2f64.powi(40)).unwrap_err().to_string(),
            "n must be a whole number in range, got 1099511627776"
        );
    }
}
