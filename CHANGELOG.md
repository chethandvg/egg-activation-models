# Changelog

All notable changes are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-11-07

### Added

- A Rust port of `egg_models.py` from the earlier Python toolkit: `spike_times`, `calcium_trace`, `zinc_sparks`, `camkii_decoder`, `activation_events`, `decoding_vs_interval` and `load_trace_csv`.
- `EggActivationParams` with the `human` and `mouse` presets (`EggActivationParams::preset`, `PRESET_NAMES`), read from and written to JSON objects whose missing fields keep their human values; `SpermParams` with the sperm beat values.
- Spike-interval jitter from signal-core's `SplitMix64` in place of numpy's PCG64 (so jittered spike times differ from the old toolkit's); later spikes from dynamics-core's `spike_shape`, scaled with `spike_peak_time`.
- `camkii_decoder` keeps the toolkit's explicit Euler step and rejects a step above `1 / (1/camkii_on_s + 1/camkii_off_s)` (a sufficient condition under which the activity provably stays in [0, 1]) and times that are not evenly spaced (a step more than 1 % from the first). Its Hill input switches to the equal form `1/(1 + (K/Ca)ⁿ)` where `Kⁿ` underflows or `Kⁿ + Caⁿ` overflows, so it is never NaN, and not 1 for `Ca` just above `K` when `Kⁿ` underflows to 0.
- `calcium_trace` and `decoding_vs_interval` evaluate each later spike only until the next one peaks, which leaves the trace unchanged (up to rounding) and cuts the cost from samples × spikes to about samples + spikes × (peak time / dt).
- `load_trace_csv` reads CSV text (so it works in the browser), one record per line, and skips a row whole when its time or value is not a finite number.
- `EggError` for invalid input (a bad `seed` or `n_zinc_sparks` in a parameter object names the field), `whole` for whole numbers given as `f64`, and the limits `MAX_SAMPLES` (2²⁴) and `MAX_SPIKES` (2²⁰), which also bounds `decoding_vs_interval`'s `n_spikes`.
- Python (PyO3) and WebAssembly bindings with the same function names. Parameters are a preset name, an object of overrides or `None`/`null`; in JavaScript counts and column numbers are numbers that must be whole.
- Lean 4 proofs of two P-level claims: one Euler step of the CaMKII model maps [0, 1] into [0, 1] when `dt·(1/τ_on + 1/τ_off) ≤ 1`, and so the simulated activity is a fraction at every step.
- Golden vectors (76 cases) from the toolkit's code, shared by Rust, Python and WebAssembly, and property tests, including the human preset's intervals against the measured human range read from biological-rhythms-dataset and monotone decoding from 2 to 40 min.
- Every model parameter recorded as an M claim, linked where there is one to the measurement (an R claim in biological-rhythms-dataset) or paper that motivated it; τ_off = 75 s is dynamics-core's assumption `dynamics:TAU-75S`.
