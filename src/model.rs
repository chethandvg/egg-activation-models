// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The model: spike times, the calcium trace, zinc sparks and the CaMKII decoder.

use crate::{
    EggActivationParams, MAX_SAMPLES, MAX_SPIKES, Result, all_finite, each, positive, require,
};
use dynamics_core::{spike_peak_time, spike_shape};
use signal_core::SplitMix64;

const STABLE: &str = "at most 1 / (1/camkii_on_s + 1/camkii_off_s), so that every Euler step keeps the activity in [0, 1]";
const SAME_LENGTH: &str = "as long as t";
/// How far a step of `t` may differ from `t[1] − t[0]`, relative to it.
const EVEN: f64 = 0.01;
const EVENLY_SPACED: &str = "evenly spaced: every step within 1 % of t[1] - t[0]";

/// `numpy.arange(0, stop, dt)`: `t[i] = i·dt` for `i < ⌈stop/dt⌉`.
fn sample_times(stop: f64, dt: f64) -> Result<Vec<f64>> {
    let dt = positive("dt", dt)?;
    let n = (stop / dt).ceil();
    require(
        n <= MAX_SAMPLES as f64,
        "dt",
        dt,
        "large enough for at most MAX_SAMPLES (2^24) samples",
    )?;
    Ok((0..n as usize).map(|i| i as f64 * dt).collect())
}

/// Raises `ca` to the spike `shape(s)` on the samples from `t0` up to `until`;
/// every earlier sample has `s < 0`, where a spike is 0.
fn add_spike(
    t: &[f64],
    ca: &mut [f64],
    (t0, until): (f64, f64),
    shape: impl Fn(f64) -> Result<f64>,
) -> Result<()> {
    let start = t.partition_point(|&x| x < t0);
    let stop = t.partition_point(|&x| x < until).max(start);
    for (c, &ti) in ca[start..stop].iter_mut().zip(&t[start..stop]) {
        *c = c.max(shape(ti - t0)?);
    }
    Ok(())
}

/// `(onset, until)` for a train of identical spikes at the increasing
/// `onsets`: each spike is needed only until the next one peaks, `peak_time`
/// after the next onset. From then on the next spike, of the same shape but
/// younger, is at least as high, because the shape is largest at `peak_time`
/// (`dynamics:SPIKE-PEAK`) and, by its derivative,
/// `e^(−s/decay)·(e^(−s/rise)·(1/rise + 1/decay) − 1/decay)`, which changes
/// sign once, rises before it and falls after it. That fall is tested here (`egg:CALCIUM-TRACE-SHAPE`), not proved. So
/// the largest value at each sample is unchanged and a spike costs about one
/// interval of samples, not the rest of the trace.
fn spans(onsets: &[f64], peak_time: f64) -> impl Iterator<Item = (f64, f64)> + '_ {
    onsets.iter().enumerate().map(move |(i, &t0)| {
        let next = onsets
            .get(i + 1)
            .map_or(f64::INFINITY, |&t1| t1 + peak_time);
        (t0, next)
    })
}

/// The Hill input `cⁿ/(Kⁿ + cⁿ)` for `c ≥ 0`, computed as the toolkit does
/// from `kn = Kⁿ` while `Kⁿ` is a normal floating-point number and the sum is
/// finite. Elsewhere the toolkit's floating point breaks down: where `Kⁿ`
/// underflows, its quotient is 0/0, or loses precision, or is `cⁿ/cⁿ = 1`
/// (`Kⁿ` = 0 and `cⁿ` a tiny subnormal number, even for `c` just above `K`);
/// where the sum overflows, it can be inf/inf. There it uses the equal form
/// `1/(1 + (K/c)ⁿ)`, which is 0 for `c = 0`. Either way the result is a number
/// in [0, 1], never NaN.
fn hill(c: f64, k: f64, n: f64, kn: f64) -> f64 {
    let x = c.powf(n);
    let sum = kn + x;
    if kn.is_normal() && sum.is_finite() {
        x / sum
    } else {
        1.0 / (1.0 + (k / c).powf(n))
    }
}

/// Checks a CaMKII time step: finite, positive and small enough that
/// `dt·(1/τ_on + 1/τ_off) ≤ 1`, the condition under which every Euler step maps
/// [0, 1] into [0, 1] (`egg:EULER-STEP-IS-FRACTION`).
fn camkii_step(dt: f64, p: &EggActivationParams) -> Result<f64> {
    positive("dt", dt)?;
    require(
        dt * (1.0 / p.camkii_on_s + 1.0 / p.camkii_off_s) <= 1.0,
        "dt",
        dt,
        STABLE,
    )
}

/// The toolkit's explicit Euler integration of the CaMKII model at step `dt`:
/// `A[0] = 0` and `A[i] = A[i−1] + dt·((1 − A[i−1])·h[i]/τ_on − A[i−1]/τ_off)` with
/// `h = Caⁿ/(Kⁿ + Caⁿ)` ([`hill`]). The step is the model, so it is kept as it
/// is; the callers check `dt` with [`camkii_step`] first.
fn camkii_activity(ca: &[f64], dt: f64, p: &EggActivationParams) -> Vec<f64> {
    let (k, n, on, off) = (
        p.camkii_hill_k,
        p.camkii_hill_n,
        p.camkii_on_s,
        p.camkii_off_s,
    );
    let kn = k.powf(n);
    let mut a = 0.0;
    let mut activity = Vec::with_capacity(ca.len());
    activity.extend(ca.first().map(|_| 0.0));
    for &c in ca.iter().skip(1) {
        let h = hill(c, k, n, kn);
        a += dt * ((1.0 - a) * h / on - a / off);
        activity.push(a);
    }
    activity
}

fn same_length(t: &[f64], name: &'static str, xs: &[f64]) -> Result<()> {
    require(t.len() == xs.len(), name, xs.len() as f64, SAME_LENGTH).map(drop)
}

/// Onset times (s) of the first transient (at 0) and of each later Ca²⁺ spike.
///
/// The first later spike comes `first_transient_s + 0.6·interval_start_min`
/// minutes in; each interval after it grows linearly from `interval_start_min`
/// to `interval_end_min` over the oscillation period and is scaled by `1 + u`,
/// with `u` drawn uniformly from `[−jitter, jitter)` by
/// `signal_core::SplitMix64::new(seed).uniform`. Spikes stop 2 min before the
/// end (`egg:SPIKE-INTERVALS`, `egg:INTERVAL-JITTER`).
///
/// The toolkit drew `u` from numpy's PCG64 generator, so its jittered times
/// differ from these; with `jitter = 0` they are the same.
pub fn spike_times(p: &EggActivationParams) -> Result<Vec<f64>> {
    p.validate()?;
    let mut rng = SplitMix64::new(p.seed);
    let t_end = p.duration_h * 3600.0;
    let mut times = vec![0.0];
    let mut t = p.first_transient_s + p.interval_start_min * 60.0 * 0.6;
    while t < t_end - 120.0 {
        require(
            times.len() < MAX_SPIKES,
            "duration_h",
            p.duration_h,
            "short enough for at most MAX_SPIKES (2^20) spikes",
        )?;
        times.push(t);
        let frac = t / t_end;
        let interval =
            60.0 * (p.interval_start_min + frac * (p.interval_end_min - p.interval_start_min));
        t += interval * (1.0 + rng.uniform(-p.jitter, p.jitter));
    }
    Ok(times)
}

/// Normalised cytosolic Ca²⁺ sampled every `dt` seconds over the oscillation
/// period: `(t, ca, onsets)`, with `t[i] = i·dt` and `onsets` from [`spike_times`]
/// (`egg:CALCIUM-TRACE-MODEL`).
///
/// The trace is the larger of all transients at each sample. The first rises
/// as `1 − e^(−s/rise)`, stays up for `first_transient_s` and then decays with
/// `spike_decay_s`. Each later spike is `dynamics_core::spike_shape` divided by
/// its value at `dynamics_core::spike_peak_time`, so that it peaks at exactly
/// `spike_amplitude` (`dynamics:SPIKE-PEAK`). A later spike is evaluated only
/// until the next one peaks, after which the next one is at least as high, so
/// the cost is about samples + spikes × (peak time / dt), not samples × spikes.
pub fn calcium_trace(p: &EggActivationParams, dt: f64) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let onsets = spike_times(p)?;
    let t = sample_times(p.duration_h * 3600.0, dt)?;
    let (rise, decay, plateau) = (p.spike_rise_s, p.spike_decay_s, p.first_transient_s);
    let peak_time = spike_peak_time(rise, decay)?;
    let peak = spike_shape(peak_time, rise, decay)?;
    let mut ca = vec![0.0; t.len()];
    add_spike(&t, &mut ca, (0.0, f64::INFINITY), |s| {
        let up = -(-s / rise).exp_m1();
        Ok(up
            * if s < plateau {
                1.0
            } else {
                (-(s - plateau) / decay).exp()
            })
    })?;
    for span in spans(&onsets[1..], peak_time) {
        add_spike(&t, &mut ca, span, |s| {
            Ok(p.spike_amplitude * (spike_shape(s, rise, decay)? / peak))
        })?;
    }
    Ok((t, ca, onsets))
}

/// Zinc sparks locked to the first `n_zinc_sparks` onsets: `(time_s, size)`,
/// each `zinc_delay_s` after its spike starts. The first has size
/// `zinc_first_fraction` and each later one `zinc_follow_decay` times the one
/// before. The sizes are illustrative, not measured (`egg:ZINC-SPARK-SIZES`).
pub fn zinc_sparks(p: &EggActivationParams, onsets: &[f64]) -> Result<Vec<(f64, f64)>> {
    p.validate()?;
    all_finite("onsets", onsets)?;
    let mut size = p.zinc_first_fraction;
    Ok(onsets
        .iter()
        .take(p.n_zinc_sparks as usize)
        .map(|&t0| {
            let spark = (t0 + p.zinc_delay_s, size);
            size *= p.zinc_follow_decay;
            spark
        })
        .collect())
}

/// The CaMKII decoder: `(activity, progress)` for a Ca²⁺ trace `ca` sampled at
/// the evenly spaced times `t` (`egg:CAMKII-MODEL`).
///
/// The activity follows `dA/dt = (1 − A)·h/τ_on − A/τ_off`, `h = Caⁿ/(Kⁿ + Caⁿ)`,
/// by the toolkit's explicit Euler steps of `dt = t[1] − t[0]` from `A = 0`
/// (the toolkit read only `t[0]` and `t[1]`; here every later step must be
/// within 1 % of that one, so that a gap, such as a row that
/// [`load_trace_csv`](crate::load_trace_csv) skipped, is an error rather than
/// a silent change of the time step). Progress is the running integral of the
/// activity, divided by its final value plus 10⁻¹².
///
/// Stability: an explicit Euler step can overshoot. `dt` must satisfy
/// `dt·(1/τ_on + 1/τ_off) ≤ 1` (at most 600/83 s, about 7.23 s, for the
/// presets, which use τ_on = 8 s and τ_off = 75 s); then every step keeps the
/// activity in [0, 1]
/// in exact arithmetic (proved in Lean, `egg:CAMKII-ACTIVITY-IS-FRACTION`). The
/// condition is sufficient, not necessary: steps up to the smaller time
/// constant would stay in [0, 1] too, and the stricter one also keeps each step
/// from overshooting the level the activity is heading for. A larger `dt` is an
/// error. `t` and `ca` must be equally long, at least 2 samples, and finite,
/// with `ca ≥ 0`. The Hill input is computed so that it is never NaN, even
/// when `Kⁿ` underflows or `Kⁿ + Caⁿ` overflows (see `hill` in the source).
pub fn camkii_decoder(
    t: &[f64],
    ca: &[f64],
    p: &EggActivationParams,
) -> Result<(Vec<f64>, Vec<f64>)> {
    p.validate()?;
    same_length(t, "ca", ca)?;
    require(t.len() >= 2, "t", t.len() as f64, "at least 2 samples long")?;
    all_finite("t", t)?;
    each(
        "ca",
        ca.iter().copied(),
        |x| x.is_finite() && x >= 0.0,
        "finite and at least 0 in every element",
    )?;
    let dt = camkii_step(t[1] - t[0], p)?;
    each(
        "t",
        t.windows(2).map(|w| w[1] - w[0]),
        |step| (step - dt).abs() <= EVEN * dt,
        EVENLY_SPACED,
    )?;
    let activity = camkii_activity(ca, dt, p);
    let mut total = 0.0;
    let mut progress: Vec<f64> = activity
        .iter()
        .map(|&a| {
            total += a;
            total * dt
        })
        .collect();
    let norm = progress[progress.len() - 1] + 1e-12;
    progress.iter_mut().for_each(|x| *x /= norm);
    Ok((activity, progress))
}

/// The time at which `progress` first reaches each event threshold (capped at
/// 0.999), as `(name, t)` in the order of `event_thresholds`; the last time if
/// it never does (`egg:EVENT-THRESHOLDS`). `progress` must be non-decreasing,
/// as [`camkii_decoder`] makes it, and as long as `t`.
pub fn activation_events(
    t: &[f64],
    progress: &[f64],
    p: &EggActivationParams,
) -> Result<Vec<(String, f64)>> {
    p.validate()?;
    require(!t.is_empty(), "t", 0.0, "at least 1 sample long")?;
    same_length(t, "progress", progress)?;
    all_finite("t", t)?;
    all_finite("progress", progress)?;
    each(
        "progress",
        progress.windows(2).map(|w| w[1] - w[0]),
        |step| step >= 0.0,
        "non-decreasing, with no step below 0",
    )?;
    Ok(p.event_thresholds
        .iter()
        .map(|(name, threshold)| {
            let i = progress.partition_point(|&x| x < threshold.min(0.999));
            (name.clone(), t[i.min(t.len() - 1)])
        })
        .collect())
}

/// Frequency decoding in silico: `n_spikes` identical spikes (the unscaled
/// `dynamics_core::spike_shape`) delivered every `interval` minutes and read by
/// the CaMKII model at the toolkit's 1 s step, over the spikes and 10 minutes
/// more. Returns `(interval, max activity, mean activity over the n_spikes
/// intervals)` for each interval (`egg:DECODING-PROTOCOL`).
///
/// Every interval must be positive and long enough that the spikes span at
/// least 1 s and at most `MAX_SAMPLES` seconds; `n_spikes` must be from 1 to
/// `MAX_SPIKES`, and the 1 s step must be stable (see [`camkii_decoder`]).
pub fn decoding_vs_interval(
    intervals_min: &[f64],
    p: &EggActivationParams,
    n_spikes: u32,
) -> Result<Vec<(f64, f64, f64)>> {
    p.validate()?;
    let dt = camkii_step(1.0, p)?;
    require(
        (1..=MAX_SPIKES).contains(&(n_spikes as usize)),
        "n_spikes",
        n_spikes.into(),
        "from 1 to MAX_SPIKES (2^20)",
    )?;
    let n = f64::from(n_spikes);
    let (rise, decay) = (p.spike_rise_s, p.spike_decay_s);
    let peak_time = spike_peak_time(rise, decay)?;
    intervals_min
        .iter()
        .map(|&interval| {
            positive("intervals_min", interval)?;
            let span = n * interval * 60.0;
            require(
                (1.0..=(MAX_SAMPLES - 600) as f64).contains(&span),
                "intervals_min",
                interval,
                "long enough that the spikes span at least 1 s and short enough for MAX_SAMPLES (2^24) samples",
            )?;
            let t = sample_times(span + 600.0, dt)?;
            let mut ca = vec![0.0; t.len()];
            let onsets: Vec<f64> = (0..n_spikes)
                .map(|k| f64::from(k) * interval * 60.0)
                .collect();
            for span in spans(&onsets, peak_time) {
                add_spike(&t, &mut ca, span, |s| Ok(spike_shape(s, rise, decay)?))?;
            }
            let activity = camkii_activity(&ca, dt, p);
            let max = activity.iter().fold(0.0_f64, |m, &a| m.max(a));
            let window = &activity[..span as usize];
            let mean = window.iter().sum::<f64>() / window.len() as f64;
            Ok((interval, max, mean))
        })
        .collect()
}
