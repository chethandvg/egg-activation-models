// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Model parameters: the human and mouse presets, and the sperm beat values.

use crate::{EggError, Result, WHOLE, fraction, non_negative, positive, require, whole};
use serde::de::{self, Deserializer, Visitor};
use serde::{Deserialize, Serialize};
use std::fmt;

/// The names [`EggActivationParams::preset`] accepts.
pub const PRESET_NAMES: [&str; 2] = ["human", "mouse"];

/// The activation events of the toolkit and the fraction of the final progress
/// at which each one fires (`egg:EVENT-THRESHOLDS`). Cortical granule
/// exocytosis, the resumption of meiosis and the recruitment of maternal mRNAs
/// keep the order that Ducibella et al. 2002 report; the places of the second
/// polar body and the pronuclei are the toolkit's.
const EVENTS: [(&str, f64); 5] = [
    ("Cortical granule exocytosis / zona block", 0.10),
    ("Resumption of meiosis (anaphase II)", 0.25),
    ("Second polar body extruded", 0.45),
    ("Recruitment of maternal mRNAs", 0.70),
    ("Pronuclei form; oscillations cease", 1.00),
];

/// The parameters of the egg-activation model. Times are in seconds unless a
/// name says otherwise; Ca²⁺ and zinc are normalised (the first transient
/// peaks at 1).
///
/// Every value is a model assumption, recorded with its motivation as an M
/// claim in `claims.yaml`. [`Default`] is the human preset.
///
/// As JSON (the form the Python and WebAssembly bindings take), a parameter
/// object lists any of these fields; the missing ones keep their human values,
/// as keyword arguments to the toolkit's dataclass did. `event_thresholds` is a
/// list of `[name, threshold]` pairs, so that their order is kept, and unknown
/// fields are an error.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct EggActivationParams {
    /// How long the oscillations last, in hours (`egg:OSCILLATION-DURATION`).
    pub duration_h: f64,
    /// How long the first transient stays at its plateau (`egg:FIRST-TRANSIENT`).
    pub first_transient_s: f64,
    /// Rise time constant of each transient (`egg:SPIKE-TIME-CONSTANTS`).
    pub spike_rise_s: f64,
    /// Decay time constant of each transient (`egg:SPIKE-TIME-CONSTANTS`).
    pub spike_decay_s: f64,
    /// Interval between spikes at the start, in minutes (`egg:SPIKE-INTERVALS`).
    pub interval_start_min: f64,
    /// Interval between spikes at the end, in minutes (`egg:SPIKE-INTERVALS`).
    pub interval_end_min: f64,
    /// Peak of the later spikes, relative to the first transient (`egg:SPIKE-AMPLITUDE`).
    pub spike_amplitude: f64,
    /// Each interval is scaled by 1 + u, u uniform in [−jitter, jitter) (`egg:INTERVAL-JITTER`).
    pub jitter: f64,
    /// How many of the first spikes release a zinc spark (`egg:ZINC-SPARK-COUNT`).
    #[serde(deserialize_with = "n_zinc_sparks")]
    pub n_zinc_sparks: u32,
    /// Size of the first zinc spark, illustrative (`egg:ZINC-SPARK-SIZES`).
    pub zinc_first_fraction: f64,
    /// Each later spark is this fraction of the one before (`egg:ZINC-SPARK-SIZES`).
    pub zinc_follow_decay: f64,
    /// A spark comes this long after its spike starts (`egg:ZINC-SPARK-DELAY`).
    pub zinc_delay_s: f64,
    /// CaMKII activation time constant during a spike (`egg:CAMKII-ON`).
    pub camkii_on_s: f64,
    /// CaMKII relaxation time constant (`egg:CAMKII-OFF`, `dynamics:TAU-75S`).
    pub camkii_off_s: f64,
    /// Half-activating Ca²⁺ of the Hill input, normalised (`egg:CAMKII-HILL`).
    pub camkii_hill_k: f64,
    /// Hill exponent (`egg:CAMKII-HILL`).
    pub camkii_hill_n: f64,
    /// Activation events and the fraction of the final progress at which each
    /// fires, in order (`egg:EVENT-THRESHOLDS`).
    pub event_thresholds: Vec<(String, f64)>,
    /// Seed of the SplitMix64 stream that jitters the intervals.
    #[serde(deserialize_with = "seed")]
    pub seed: u64,
}

impl Default for EggActivationParams {
    fn default() -> Self {
        Self::human()
    }
}

impl EggActivationParams {
    /// The human preset: transients about 2 min long every 12 to 25 min for 6 h,
    /// one zinc spark.
    pub fn human() -> Self {
        Self {
            duration_h: 6.0,
            first_transient_s: 240.0,
            spike_rise_s: 15.0,
            spike_decay_s: 60.0,
            interval_start_min: 12.0,
            interval_end_min: 25.0,
            spike_amplitude: 0.75,
            jitter: 0.08,
            n_zinc_sparks: 1,
            zinc_first_fraction: 0.15,
            zinc_follow_decay: 0.45,
            zinc_delay_s: 60.0,
            camkii_on_s: 8.0,
            camkii_off_s: 75.0,
            camkii_hill_k: 0.35,
            camkii_hill_n: 4.0,
            event_thresholds: EVENTS.iter().map(|&(n, t)| (n.to_owned(), t)).collect(),
            seed: 11,
        }
    }

    /// The mouse preset: shorter, faster transients every 10 to 15 min for 4 h,
    /// three zinc sparks; everything else as in the human preset.
    pub fn mouse() -> Self {
        Self {
            duration_h: 4.0,
            first_transient_s: 140.0,
            spike_rise_s: 5.0,
            spike_decay_s: 25.0,
            interval_start_min: 10.0,
            interval_end_min: 15.0,
            n_zinc_sparks: 3,
            zinc_first_fraction: 0.10,
            zinc_delay_s: 60.0,
            ..Self::human()
        }
    }

    /// The preset called `name`, one of [`PRESET_NAMES`].
    pub fn preset(name: &str) -> Result<Self> {
        match name {
            "human" => Ok(Self::human()),
            "mouse" => Ok(Self::mouse()),
            _ => Err(EggError::Message(format!(
                "unknown preset {name:?}; the presets are \"human\" and \"mouse\""
            ))),
        }
    }

    /// Parameters from JSON: `null` for the human preset, a preset name such as
    /// `"mouse"`, or an object of fields that override the human preset.
    /// The values are checked when a model function uses them.
    pub fn from_json(json: &str) -> Result<Self> {
        let unreadable =
            |e: serde_json::Error| EggError::Message(format!("invalid parameters: {e}"));
        match serde_json::from_str(json).map_err(unreadable)? {
            serde_json::Value::Null => Ok(Self::human()),
            serde_json::Value::String(name) => Self::preset(&name),
            object @ serde_json::Value::Object(_) => {
                serde_json::from_value(object).map_err(unreadable)
            }
            other => Err(EggError::Message(format!(
                "invalid parameters: expected null, a preset name or an object, got {other}"
            ))),
        }
    }

    /// The parameters as a JSON object, with every field.
    pub fn to_json(&self) -> String {
        serde_json::to_string(self).expect("parameters always serialise")
    }

    /// Checks every parameter. Each model function calls this first.
    ///
    /// Durations, time constants, intervals and the Hill constants must be
    /// finite and greater than 0; `first_transient_s`, `spike_amplitude` and
    /// `zinc_delay_s` finite and at least 0; `jitter` at least 0 and below 1, so
    /// that every interval stays positive; the zinc fractions and the event
    /// thresholds between 0 and 1.
    pub fn validate(&self) -> Result<()> {
        positive("duration_h", self.duration_h)?;
        non_negative("first_transient_s", self.first_transient_s)?;
        positive("spike_rise_s", self.spike_rise_s)?;
        positive("spike_decay_s", self.spike_decay_s)?;
        positive("interval_start_min", self.interval_start_min)?;
        positive("interval_end_min", self.interval_end_min)?;
        non_negative("spike_amplitude", self.spike_amplitude)?;
        require(
            (0.0..1.0).contains(&self.jitter),
            "jitter",
            self.jitter,
            "a number of at least 0 and below 1",
        )?;
        fraction("zinc_first_fraction", self.zinc_first_fraction)?;
        fraction("zinc_follow_decay", self.zinc_follow_decay)?;
        non_negative("zinc_delay_s", self.zinc_delay_s)?;
        positive("camkii_on_s", self.camkii_on_s)?;
        positive("camkii_off_s", self.camkii_off_s)?;
        positive("camkii_hill_k", self.camkii_hill_k)?;
        positive("camkii_hill_n", self.camkii_hill_n)?;
        for &(_, threshold) in &self.event_thresholds {
            fraction("event_thresholds", threshold)?;
        }
        Ok(())
    }
}

/// Human sperm flagellar beat values used by the sonification (`egg:SPERM-BEAT`,
/// `egg:SPERM-HYPERACTIVATED`). The toolkit defines no functions on them.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct SpermParams {
    /// Mean beat frequency of the voices, Hz.
    pub beat_hz_mean: f64,
    /// Spread of the voices around the mean, Hz.
    pub beat_hz_spread: f64,
    /// Number of voices.
    pub n_sperm: u32,
    /// Beat frequency of hyperactivated sperm, Hz.
    pub hyperactivated_hz: f64,
    /// Seed for anything random built on these values.
    pub seed: u64,
}

impl Default for SpermParams {
    fn default() -> Self {
        Self {
            beat_hz_mean: 14.5,
            beat_hz_spread: 3.0,
            n_sperm: 12,
            hyperactivated_hz: 11.7,
            seed: 5,
        }
    }
}

impl SpermParams {
    /// The values as a JSON object.
    pub fn to_json(&self) -> String {
        serde_json::to_string(self).expect("sperm values always serialise")
    }
}

/// Reads the field `name` as a whole number written as an integer or as a
/// whole float (`3` or `3.0`, as JavaScript writes it), with the rules of
/// [`whole`]; an error names the field.
fn whole_number<'de, D: Deserializer<'de>, T: TryFrom<u64>>(
    d: D,
    name: &'static str,
) -> std::result::Result<T, D::Error> {
    struct Whole(&'static str);

    impl Whole {
        fn reject<E: de::Error>(&self, v: impl fmt::Display) -> E {
            E::custom(format_args!("{} must be {WHOLE}, got {v}", self.0))
        }
    }

    impl Visitor<'_> for Whole {
        type Value = f64;

        fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
            write!(f, "{} as {WHOLE}", self.0)
        }

        fn visit_u64<E: de::Error>(self, v: u64) -> std::result::Result<f64, E> {
            // Larger integers are not all exact as f64, so they are rejected, as in JavaScript.
            if v <= 1 << 53 {
                Ok(v as f64)
            } else {
                Err(self.reject(v))
            }
        }

        fn visit_i64<E: de::Error>(self, v: i64) -> std::result::Result<f64, E> {
            Err(self.reject(v))
        }

        fn visit_f64<E: de::Error>(self, v: f64) -> std::result::Result<f64, E> {
            Ok(v)
        }
    }

    let x = d.deserialize_u64(Whole(name))?;
    whole(name, x).map_err(de::Error::custom)
}

fn n_zinc_sparks<'de, D: Deserializer<'de>>(d: D) -> std::result::Result<u32, D::Error> {
    whole_number(d, "n_zinc_sparks")
}

fn seed<'de, D: Deserializer<'de>>(d: D) -> std::result::Result<u64, D::Error> {
    whole_number(d, "seed")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_round_trips_and_overrides_the_human_preset() {
        let mouse = EggActivationParams::mouse();
        assert_eq!(
            EggActivationParams::from_json(&mouse.to_json()),
            Ok(mouse.clone())
        );
        assert_eq!(EggActivationParams::from_json("\"mouse\""), Ok(mouse));
        assert_eq!(
            EggActivationParams::from_json("null"),
            Ok(EggActivationParams::human())
        );
        let p = EggActivationParams::from_json(r#"{"jitter": 0, "n_zinc_sparks": 3.0, "seed": 7}"#)
            .unwrap();
        assert_eq!(
            (p.jitter, p.n_zinc_sparks, p.seed, p.duration_h),
            (0.0, 3, 7, 6.0)
        );
    }

    #[test]
    fn unreadable_parameters_are_errors() {
        for bad in [
            r#"{"durationh": 6}"#,
            r#"{"seed": -1}"#,
            r#"{"seed": 1.5}"#,
            r#"{"seed": 18446744073709551615}"#,
            r#"{"n_zinc_sparks": 5000000000}"#,
            r#"{"jitter": "0.1"}"#,
            r#"{"event_thresholds": {"a": 0.5}}"#,
            r#""rabbit""#,
            "[1, 2]",
            "NaN",
        ] {
            let e = EggActivationParams::from_json(bad).unwrap_err();
            assert!(matches!(e, EggError::Message(_)), "{bad}: {e}");
        }
        // A bad whole number names its field.
        for (bad, field) in [
            (r#"{"seed": 1.5}"#, "seed must be"),
            (r#"{"seed": -1}"#, "seed must be"),
            (r#"{"seed": 18446744073709551615}"#, "seed must be"),
            (r#"{"n_zinc_sparks": 2.5}"#, "n_zinc_sparks must be"),
            (r#"{"n_zinc_sparks": 5000000000}"#, "n_zinc_sparks must be"),
        ] {
            let e = EggActivationParams::from_json(bad).unwrap_err().to_string();
            assert!(
                e.starts_with(&format!("invalid parameters: {field}")),
                "{e}"
            );
        }
    }

    #[test]
    fn validation_names_the_parameter() {
        let p = EggActivationParams {
            jitter: 1.0,
            ..EggActivationParams::human()
        };
        assert_eq!(
            p.validate().unwrap_err().to_string(),
            "jitter must be a number of at least 0 and below 1, got 1"
        );
        assert!(EggActivationParams::human().validate().is_ok());
        assert!(EggActivationParams::mouse().validate().is_ok());
    }
}
