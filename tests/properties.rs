// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Property tests over many inputs, for what single golden vectors cannot show:
//! the presets against the measured ranges in `biological-rhythms-dataset`,
//! monotone decoding, bounded CaMKII activity, and NaN handling. Random inputs
//! come from signal-core's seeded SplitMix64, so every run checks the same cases.

use biological_rhythms_dataset as bio;
use egg_activation_models::*;
use signal_core::SplitMix64;

fn human() -> EggActivationParams {
    EggActivationParams::human()
}

/// The measured `[min, max]` of a dataset record, converted from minutes to seconds.
fn range_s(id: &str) -> (f64, f64) {
    let r = bio::get(id).expect("the record exists");
    assert_eq!(r.unit, bio::Unit::Minutes, "{id} is in minutes");
    (
        60.0 * r.min.expect("a range"),
        60.0 * r.max.expect("a range"),
    )
}

fn value(id: &str) -> f64 {
    bio::get(id)
        .expect("the record exists")
        .value
        .expect("a single value")
}

#[test]
fn human_intervals_fall_in_the_measured_range() {
    // egg:HUMAN-INTERVALS-IN-RANGE: every interval of the human preset, for the
    // preset's seed (11) and 2000 others, lies within the 10-35 min that Taylor
    // et al. 1993 measured, read from the dataset rather than copied.
    let (lo, hi) = range_s("bio:HUMAN-CA-SPIKE-INTERVAL");
    for seed in 0..=2000 {
        let onsets = spike_times(&EggActivationParams { seed, ..human() }).unwrap();
        assert!(onsets.len() > 10, "seed {seed}: {} spikes", onsets.len());
        for w in onsets.windows(2) {
            let interval = w[1] - w[0];
            assert!(
                (lo..=hi).contains(&interval),
                "seed {seed}: interval {interval} s"
            );
        }
    }
}

#[test]
fn presets_match_the_dataset_records() {
    // egg:PRESETS-MATCH-DATASET
    assert_eq!(
        f64::from(human().n_zinc_sparks),
        value("bio:HUMAN-ZINC-SPARKS-PER-EGG")
    );
    let sperm = SpermParams::default();
    assert_eq!(
        sperm.hyperactivated_hz,
        value("bio:HUMAN-SPERM-BEAT-HYPERACTIVATED")
    );
    let (viscous, watery) = (
        value("bio:HUMAN-SPERM-BEAT-VISCOUS"),
        value("bio:HUMAN-SPERM-BEAT-DILUTED-SEMEN"),
    );
    assert!(viscous < sperm.beat_hz_mean && sperm.beat_hz_mean < watery);
}

fn mean_activity(intervals: &[f64], p: &EggActivationParams, n: u32) -> Vec<f64> {
    decoding_vs_interval(intervals, p, n)
        .unwrap()
        .iter()
        .map(|r| r.2)
        .collect()
}

#[test]
fn shorter_intervals_give_more_camkii_activity() {
    // egg:DECODING-MONOTONE: from 2 to 40 min, for both presets and 1 to 12 spikes,
    // the mean activity strictly falls as the interval grows.
    let grid: Vec<f64> = (2..=40).step_by(2).map(f64::from).collect();
    let mut rng = SplitMix64::new(2026);
    for p in [EggActivationParams::human(), EggActivationParams::mouse()] {
        for n in [1, 4, 12] {
            let means = mean_activity(&grid, &p, n);
            assert!(means.windows(2).all(|w| w[0] > w[1]), "{means:?}");
        }
        for _ in 0..25 {
            let (a, b) = (rng.uniform(2.0, 40.0), rng.uniform(2.0, 40.0));
            let n = 1 + (rng.next_u64() % 12) as u32;
            let (short, long) = (a.min(b), a.max(b));
            if short < long {
                let means = mean_activity(&[short, long], &p, n);
                assert!(means[0] > means[1], "{short} vs {long} min, {n} spikes");
            }
        }
    }
    // Below the width of a spike the curve turns over, as in the toolkit: the claim starts at 2 min.
    let means = mean_activity(&[0.1, 0.75], &human(), 12);
    assert!(means[0] < means[1]);
}

/// The largest step `camkii_decoder` accepts for these parameters.
fn largest_stable_step(p: &EggActivationParams) -> f64 {
    let stable = |dt: f64| camkii_decoder(&[0.0, dt], &[0.0, 0.0], p).is_ok();
    let mut dt = 1.0 / (1.0 / p.camkii_on_s + 1.0 / p.camkii_off_s);
    while !stable(dt) {
        dt = f64::from_bits(dt.to_bits() - 1);
    }
    while stable(f64::from_bits(dt.to_bits() + 1)) {
        dt = f64::from_bits(dt.to_bits() + 1);
    }
    dt
}

#[test]
fn camkii_activity_stays_a_fraction() {
    // egg:CAMKII-FRACTION-IN-CODE: random traces (Ca up to 3, above the normalised
    // range too), random constants, steps up to the largest stable one.
    let mut rng = SplitMix64::new(7);
    for case in 0..300 {
        let p = EggActivationParams {
            camkii_on_s: rng.uniform(0.5, 30.0),
            camkii_off_s: rng.uniform(1.0, 300.0),
            camkii_hill_k: rng.uniform(0.01, 2.0),
            camkii_hill_n: rng.uniform(0.5, 8.0),
            ..human()
        };
        let top = largest_stable_step(&p);
        let dt = if case % 3 == 0 {
            top
        } else {
            rng.uniform(0.0, 1.0) * top + 1e-9
        };
        let t: Vec<f64> = (0..400).map(|i| f64::from(i) * dt).collect();
        let ca: Vec<f64> = (0..400)
            .map(|i| {
                if (i / 40) % 2 == 0 {
                    rng.uniform(0.0, 3.0)
                } else {
                    0.0
                }
            })
            .collect();
        let (activity, progress) = camkii_decoder(&t, &ca, &p).unwrap();
        assert!(
            activity.iter().all(|a| (0.0..=1.0).contains(a)),
            "case {case}"
        );
        assert!(progress.windows(2).all(|w| w[0] <= w[1]));
        assert!(progress.iter().all(|x| (0.0..=1.0).contains(x)));
        let over = f64::from_bits(top.to_bits() + 1);
        assert_eq!(
            camkii_decoder(&[0.0, over], &[0.0, 0.0], &p)
                .unwrap_err()
                .name(),
            "dt"
        );
    }
    // The presets allow steps up to 600/83 s, about 7.23 s.
    assert!((largest_stable_step(&human()) - 600.0 / 83.0).abs() < 1e-12);
}

#[test]
fn camkii_activity_is_never_nan() {
    // egg:CAMKII-FRACTION-IN-CODE: where K^n underflows or K^n + Ca^n overflows,
    // the Hill input switches to the equal form 1/(1 + (K/Ca)^n), so the activity
    // and progress stay numbers in [0, 1] for extreme Hill constants too.
    let ca = [0.0, 0.0, 1e-300, 1e-6, 0.35, 0.5, 1.0, 3.0, 1e300, 0.0];
    let t: Vec<f64> = (0..ca.len()).map(|i| i as f64).collect();
    let fraction = |x: &f64| (0.0..=1.0).contains(x);
    for camkii_hill_k in [1e-5, 0.35, 0.999, 1.0, 10.0, 1e5] {
        for camkii_hill_n in [0.5, 4.0, 70.0, 1000.0, 1e6] {
            let p = EggActivationParams {
                camkii_hill_k,
                camkii_hill_n,
                ..human()
            };
            let (activity, progress) = camkii_decoder(&t, &ca, &p).unwrap();
            assert!(
                activity.iter().chain(&progress).all(fraction),
                "K = {camkii_hill_k}, n = {camkii_hill_n}: {activity:?}"
            );
            for (_, max, mean) in decoding_vs_interval(&[0.5, 10.0], &p, 2).unwrap() {
                assert!(fraction(&max) && fraction(&mean));
            }
        }
    }
    // K^1000 and 0^1000 both underflow: the toolkit's 0/0 gave NaN, here h = 0.
    let p = EggActivationParams {
        camkii_hill_n: 1000.0,
        ..human()
    };
    let (activity, _) = camkii_decoder(&[0.0, 1.0, 2.0, 3.0], &[0.0, 0.0, 0.5, 0.0], &p).unwrap();
    assert_eq!(activity, [0.0, 0.0, 0.125, 0.125 - 0.125 / 75.0]);
    // Only K^n underflows, to 0, while Ca^n is a tiny subnormal number: the
    // toolkit's Ca^n/Ca^n gave 1, here h keeps its exact value. One step from
    // A = 0 with dt = 1 and τ_on = 8 gives activity[1] = h/8 exactly.
    let h = |camkii_hill_k: f64, camkii_hill_n: f64, c: f64| {
        let p = EggActivationParams {
            camkii_hill_k,
            camkii_hill_n,
            ..human()
        };
        8.0 * camkii_decoder(&[0.0, 1.0], &[0.0, c], &p).unwrap().0[1]
    };
    let k = 2f64.powi(-270);
    assert!((h(k, 4.0, 4.0 * k) - 256.0 / 257.0).abs() < 1e-12);
    let (k, f) = (0.474_571, 1.001_611);
    assert!((h(k, 1000.0, f * k) - 1.0 / (1.0 + f.powf(-1000.0))).abs() < 1e-12);
}

#[test]
fn camkii_decoder_needs_evenly_spaced_times() {
    // egg:INPUT-VALIDATION: a row that load_trace_csv skips leaves a gap in t,
    // which the decoder rejects instead of stepping over it with t[1] - t[0].
    let (t, v) = load_trace_csv("0,0\n1,1\nbad,0\n5,1\n6,0\n", 0, 1, 1.0).unwrap();
    assert_eq!(t, [0.0, 1.0, 5.0, 6.0]);
    let e = camkii_decoder(&t, &v, &human()).unwrap_err();
    assert_eq!(
        e.to_string(),
        "t must be evenly spaced: every step within 1 % of t[1] - t[0], got 4"
    );
    // Rounding in times such as 0.1·i, and steps within 1 %, are accepted.
    let t: Vec<f64> = (0..1000).map(|i| 0.1 * f64::from(i)).collect();
    assert!(camkii_decoder(&t, &[0.5; 1000], &human()).is_ok());
    let uneven = [0.0, 1.0, 2.004, 2.996, 4.0];
    assert!(camkii_decoder(&uneven, &[0.5; 5], &human()).is_ok());
}

#[test]
fn each_later_spike_is_needed_only_until_the_next_one_peaks() {
    // egg:CALCIUM-TRACE-SHAPE: calcium_trace evaluates a later spike only until
    // the next one peaks. Its trace is never below any later spike evaluated
    // over the whole trace (so nothing is lost), here with spikes closer than
    // their width and long tails.
    let mut rng = SplitMix64::new(5);
    for seed in 0..20 {
        let p = EggActivationParams {
            duration_h: 0.25,
            interval_start_min: rng.uniform(0.05, 3.0),
            interval_end_min: rng.uniform(0.05, 3.0),
            jitter: 0.5,
            spike_rise_s: rng.uniform(1.0, 60.0),
            spike_decay_s: rng.uniform(1.0, 300.0),
            seed,
            ..human()
        };
        let (rise, decay) = (p.spike_rise_s, p.spike_decay_s);
        let shape = |s: f64| dynamics_core::spike_shape(s, rise, decay).unwrap();
        let peak = shape(dynamics_core::spike_peak_time(rise, decay).unwrap());
        let (t, ca, onsets) = calcium_trace(&p, 1.0).unwrap();
        for (&ti, &c) in t.iter().zip(&ca) {
            for &t0 in onsets[1..].iter().filter(|&&t0| t0 <= ti) {
                let spike = p.spike_amplitude * (shape(ti - t0) / peak);
                assert!(c >= spike - 1e-15, "seed {seed}, t = {ti}: {c} < {spike}");
            }
        }
    }
    // A day of spikes 12 s apart (7,171 of them) costs about one interval each.
    let dense = EggActivationParams {
        duration_h: 24.0,
        interval_start_min: 0.2,
        interval_end_min: 0.2,
        jitter: 0.0,
        ..human()
    };
    assert_eq!(calcium_trace(&dense, 1.0).unwrap().2.len(), 7171);
    let too_many = u32::try_from(MAX_SPIKES + 1).unwrap();
    assert_eq!(
        decoding_vs_interval(&[1e-6], &human(), too_many)
            .unwrap_err()
            .name(),
        "n_spikes"
    );
}

#[test]
fn later_spikes_peak_at_spike_amplitude() {
    // egg:CALCIUM-TRACE-SHAPE: sampled every 0.25 s, each later spike tops out
    // within 1e-4 of spike_amplitude, never above it, and the trace stays in [0, 1].
    for p in [EggActivationParams::human(), EggActivationParams::mouse()] {
        let dt = 0.25;
        let (t, ca, onsets) = calcium_trace(&p, dt).unwrap();
        assert!(ca.iter().all(|c| (0.0..=1.0).contains(c)));
        let peak = dynamics_core::spike_peak_time(p.spike_rise_s, p.spike_decay_s).unwrap();
        for &t0 in &onsets[1..] {
            let window =
                t.partition_point(|&x| x < t0)..t.partition_point(|&x| x < t0 + 2.0 * peak);
            let top = ca[window].iter().fold(0.0_f64, |m, &c| m.max(c));
            assert!(
                top <= p.spike_amplitude + 1e-15 && top > p.spike_amplitude - 1e-4,
                "{top}"
            );
        }
        let plateau = &ca[..(p.first_transient_s / dt) as usize];
        assert!(plateau.iter().fold(0.0_f64, |m, &c| m.max(c)) > 0.999);
    }
}

#[test]
fn spike_times_are_seeded_and_jitter_only_moves_them() {
    // egg:SPLITMIX-JITTER
    let (a, b) = (
        spike_times(&human()).unwrap(),
        spike_times(&human()).unwrap(),
    );
    assert_eq!(a, b);
    assert_ne!(
        a,
        spike_times(&EggActivationParams {
            seed: 12,
            ..human()
        })
        .unwrap()
    );
    let steady = |seed| {
        spike_times(&EggActivationParams {
            jitter: 0.0,
            seed,
            ..human()
        })
        .unwrap()
    };
    assert_eq!(steady(1), steady(2));
    assert_eq!(steady(1)[..2], [0.0, 240.0 + 12.0 * 60.0 * 0.6]);
}

#[test]
fn rejects_nan_and_infinity_everywhere() {
    // egg:INPUT-VALIDATION: every number parameter (NaN, ±infinity, -1), and every array argument.
    type Set = fn(&mut EggActivationParams, f64);
    let fields: &[(&str, Set)] = &[
        ("duration_h", |p, x| p.duration_h = x),
        ("first_transient_s", |p, x| p.first_transient_s = x),
        ("spike_rise_s", |p, x| p.spike_rise_s = x),
        ("spike_decay_s", |p, x| p.spike_decay_s = x),
        ("interval_start_min", |p, x| p.interval_start_min = x),
        ("interval_end_min", |p, x| p.interval_end_min = x),
        ("spike_amplitude", |p, x| p.spike_amplitude = x),
        ("jitter", |p, x| p.jitter = x),
        ("zinc_first_fraction", |p, x| p.zinc_first_fraction = x),
        ("zinc_follow_decay", |p, x| p.zinc_follow_decay = x),
        ("zinc_delay_s", |p, x| p.zinc_delay_s = x),
        ("camkii_on_s", |p, x| p.camkii_on_s = x),
        ("camkii_off_s", |p, x| p.camkii_off_s = x),
        ("camkii_hill_k", |p, x| p.camkii_hill_k = x),
        ("camkii_hill_n", |p, x| p.camkii_hill_n = x),
        ("event_thresholds", |p, x| p.event_thresholds[2].1 = x),
    ];
    let (t, ca) = ([0.0, 1.0, 2.0], [0.0, 0.5, 1.0]);
    for &(name, set) in fields {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
            let mut p = human();
            set(&mut p, bad);
            for result in [
                spike_times(&p).map(drop),
                calcium_trace(&p, 60.0).map(drop),
                zinc_sparks(&p, &[0.0]).map(drop),
                camkii_decoder(&t, &ca, &p).map(drop),
                activation_events(&t, &[0.0, 0.5, 1.0], &p).map(drop),
                decoding_vs_interval(&[10.0], &p, 2).map(drop),
            ] {
                assert_eq!(result.unwrap_err().name(), name, "{name} = {bad}");
            }
        }
    }
    let p = human();
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(calcium_trace(&p, bad).unwrap_err().name(), "dt");
        assert_eq!(zinc_sparks(&p, &[bad]).unwrap_err().name(), "onsets");
        assert_eq!(
            camkii_decoder(&[0.0, 1.0, bad], &ca, &p)
                .unwrap_err()
                .name(),
            "t"
        );
        assert_eq!(
            camkii_decoder(&t, &[0.0, bad, 1.0], &p).unwrap_err().name(),
            "ca"
        );
        assert_eq!(
            activation_events(&t, &[0.0, bad, 1.0], &p)
                .unwrap_err()
                .name(),
            "progress"
        );
        assert_eq!(
            decoding_vs_interval(&[bad], &p, 2).unwrap_err().name(),
            "intervals_min"
        );
        assert_eq!(
            load_trace_csv("0,1\n", 0, 1, bad).unwrap_err().name(),
            "time_unit_s"
        );
    }
}

#[test]
fn csv_traces_are_normalised_and_rows_skipped_whole() {
    // egg:CSV-TRACE
    let mut rng = SplitMix64::new(3);
    let mut text = String::from("time_s,dF/F\n\n");
    for i in 0..500 {
        match i % 50 {
            7 => text.push_str("oops,1\n"),
            8 => text.push_str(&format!("{i},nan\n")),
            _ => text.push_str(&format!(
                "{},{}\r\n",
                0.5 * f64::from(i),
                rng.uniform(-2.0, 9.0)
            )),
        }
    }
    let (t, v) = load_trace_csv(&text, 0, 1, 1.0).unwrap();
    assert_eq!((t.len(), v.len()), (480, 480));
    assert!(v.iter().all(|x| (0.0..1.0).contains(x)));
    assert_eq!(v.iter().fold(1.0_f64, |m, &x| m.min(x)), 0.0);
    assert!(t.windows(2).all(|w| w[0] < w[1]));
}
