# Egg activation models

**Calcium, zinc and CaMKII models of egg activation in Rust, Python and WebAssembly, checked against the earlier toolkit and against measured ranges.**

[![CI](https://github.com/chethandvg/egg-activation-models/actions/workflows/ci.yml/badge.svg)](https://github.com/chethandvg/egg-activation-models/actions/workflows/ci.yml)
[![Proofs](https://github.com/chethandvg/egg-activation-models/actions/workflows/proofs.yml/badge.svg)](https://github.com/chethandvg/egg-activation-models/actions/workflows/proofs.yml)
[![Licence](https://img.shields.io/badge/licence-PolyForm--Noncommercial--1.0.0-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24044051.svg)](https://doi.org/10.5281/zenodo.24044051)
[![crates.io](https://img.shields.io/crates/v/egg-activation-models)](https://crates.io/crates/egg-activation-models)
[![PyPI](https://img.shields.io/pypi/v/egg-activation-models)](https://pypi.org/project/egg-activation-models/)
[![npm](https://img.shields.io/npm/v/@chethandvg/egg-activation-models)](https://www.npmjs.com/package/@chethandvg/egg-activation-models)

Part of **[Frequencies of Life](https://chethandvg.github.io/frequencies-of-life/)**, open code for the rhythms of life in which every claim says how it is known: proved, verified, tested, referenced or assumed.

At fertilisation the sperm sets off a train of calcium spikes in the egg, minutes apart, for hours. This crate is a small, transparent model of that train and of how an egg might count it: where the spikes fall, the zinc sparks that follow the first ones, and a CaMKII-like integrator that adds the spikes up until activation events fire. It is phenomenological. Every parameter is a stated model assumption (level M), linked to the measurement or paper that motivated it where there is one. The measurements themselves (level R) live in [biological-rhythms-dataset](https://github.com/chethandvg/biological-rhythms-dataset); the CaMKII time constant, τ = 75 s, is shared with [dynamics-core](https://github.com/chethandvg/dynamics-core), where it is an assumption too.

## Claims and evidence

<!-- claims-table:start -->
| Claim | Level | Statement | Evidence |
|---|---|---|---|
| `egg:EULER-STEP-IS-FRACTION` | P | For 0 ≤ A ≤ 1, 0 ≤ h ≤ 1, τ_on, τ_off > 0 and dt ≥ 0 with dt·(1/τ_on + 1/τ_off) ≤ 1, one explicit Euler step of the CaMKII model, A + dt·((1 − A)·h/τ_on − A/τ_off), lies in [0, 1]. | [`EggActivationModels.eulerStep_mem`](proofs/EggActivationModels/Basic.lean) |
| `egg:CAMKII-ACTIVITY-IS-FRACTION` | P | For any calcium samples Ca ≥ 0, K > 0, any Hill exponent n, τ_on, τ_off > 0 and a step dt ≥ 0 with dt·(1/τ_on + 1/τ_off) ≤ 1, the CaMKII activity simulated from A = 0 with the Hill input Caⁿ/(Kⁿ + Caⁿ) is in [0, 1] at every step: it is always a valid fraction. | [`EggActivationModels.activity_mem`](proofs/EggActivationModels/Basic.lean) |
| `egg:CAMKII-FRACTION-IN-CODE` | T | camkii_decoder rejects every step dt with dt·(1/camkii_on_s + 1/camkii_off_s) > 1 (above about 7.23 s, 600/83 s, for the presets), and for 300 random traces, time constants, Hill constants and steps up to the largest accepted one, its floating-point activity stays in [0, 1] and its progress is non-decreasing and in [0, 1]; for Hill constants K from 1e-5 to 1e5 and n up to 1e6, where Kⁿ and Caⁿ underflow or overflow, the activity, the progress and decoding_vs_interval's results are never NaN and stay in [0, 1]; in two cases where Kⁿ underflows to 0 and Caⁿ is a tiny subnormal number, the Hill input is within 1e-12 of its exact value. | [`tests/properties.rs`](tests/properties.rs), [`vectors/camkii.json`](vectors/camkii.json), [`vectors/errors.json`](vectors/errors.json) |
| `egg:HUMAN-INTERVALS-IN-RANGE` | T | Every interval between successive calcium spikes of the human preset (11.2 to 24.4 min with its seed, 11) lies within the 10–35 min measured in human eggs at fertilisation, for the preset's seed and 2,000 others; the test reads the range from biological-rhythms-dataset. | [`tests/properties.rs`](tests/properties.rs) |
| `egg:PRESETS-MATCH-DATASET` | T | The human preset's one zinc spark equals the dataset's count for human eggs, the hyperactivated sperm beat (11.7 Hz) equals the dataset's median, and the mean sperm beat (14.5 Hz) lies between the dataset's medians in viscous medium (10 Hz) and diluted semen (19 Hz); the test reads these values from biological-rhythms-dataset. | [`tests/properties.rs`](tests/properties.rs) |
| `egg:DECODING-MONOTONE` | T | In decoding_vs_interval, for the human and mouse presets and 1, 4 or 12 spikes, the mean CaMKII activity strictly falls as the interval grows, on a grid from 2 to 40 min and for 50 random pairs of intervals in that range: shorter intervals give more activity. | [`tests/properties.rs`](tests/properties.rs), [`vectors/decoding.json`](vectors/decoding.json) |
| `egg:SPLITMIX-JITTER` | T | spike_times draws each interval's jitter u from signal-core's SplitMix64::new(seed).uniform(−jitter, jitter) and reproduces an independent Python port of the generator bit for bit; the same seed always gives the same times, and with jitter 0 the times do not depend on the seed. | [`vectors/spikes.json`](vectors/spikes.json), [`tests/properties.rs`](tests/properties.rs) |
| `egg:CALCIUM-TRACE-SHAPE` | T | In calcium_trace every later spike is dynamics-core's spike_shape divided by its value at spike_peak_time, so it peaks at spike_amplitude: sampled every 0.25 s, each later spike of both presets tops out within 1e-4 below spike_amplitude and never above it, the first transient reaches 0.999 on its plateau, and the trace stays in [0, 1]. Each later spike is evaluated only until the next one peaks, and for 20 random trains of overlapping spikes the trace is nowhere more than 1e-15 below any later spike evaluated over the whole trace. | [`vectors/calcium.json`](vectors/calcium.json), [`tests/properties.rs`](tests/properties.rs) |
| `egg:CSV-TRACE` | T | load_trace_csv reads CSV text with one record per line (commas, quoted fields without line breaks, CRLF) as Python's csv module reads such text, takes numbers written with ASCII digits, skips every row whose time or value is not a finite number, whole, scales times by time_unit_s and normalises the values to [0, 1) by (v − min)/(max − min + 1e-12). | [`vectors/traces.json`](vectors/traces.json), [`tests/properties.rs`](tests/properties.rs), [`src/csv.rs`](src/csv.rs) |
| `egg:INPUT-VALIDATION` | T | Every function rejects parameters that are not finite or are out of range (non-positive durations, time constants, intervals and Hill constants; jitter outside [0, 1); zinc fractions and event thresholds outside [0, 1]; counts and seeds that are not whole numbers from 0 to 2^53), unknown fields and presets, an unstable CaMKII step, times for the decoder that are not evenly spaced (a step more than 1 % from t[1] − t[0]), arrays of different lengths or with NaN, negative calcium, decreasing progress, more than 2^24 samples or 2^20 spikes and CSV text without a row of numbers; Rust returns EggError, Python raises ValueError (TypeError or OverflowError for a bad integer argument) and JavaScript throws an Error. | [`vectors/errors.json`](vectors/errors.json), [`tests/properties.rs`](tests/properties.rs), [`src/lib.rs`](src/lib.rs), [`src/params.rs`](src/params.rs), [`bindings/python/tests/test_vectors.py`](bindings/python/tests/test_vectors.py), [`bindings/wasm/tests/vectors.test.mjs`](bindings/wasm/tests/vectors.test.mjs) |
| `egg:IMPLEMENTATIONS-AGREE` | T | The Rust crate, the Python bindings and the WebAssembly bindings all reproduce every golden vector computed by the earlier toolkit's egg_models.py (with SplitMix64 jitter and a CSV reader that skips bad rows whole): presets, spike times, CSV traces and zinc sparks exactly, the rest within 1e-12 relative or 1e-14 absolute. | [`vectors/generate.py`](vectors/generate.py), [`tests/vectors.rs`](tests/vectors.rs), [`bindings/python/tests/test_vectors.py`](bindings/python/tests/test_vectors.py), [`bindings/wasm/tests/vectors.test.mjs`](bindings/wasm/tests/vectors.test.mjs) |
| `egg:OSCILLATION-DURATION` | M | The calcium oscillations last 6 h in the human preset and 4 h in the mouse preset. | assumption: The mouse value follows the report that Ca2+ oscillations in fertilised mouse eggs continue for about 4 h and stop close to pronucleus formation. For human eggs the duration is less well characterised; 6 h is an assumption. |
| `egg:FIRST-TRANSIENT` | M | The first calcium transient is the largest and longest: it stays at its plateau for 240 s (human) or 140 s (mouse) before it decays, and sets the scale (peak 1) for the rest of the trace. | assumption: The mouse plateau, 140 s, is close to the 2.3 ± 0.6 min first transient measured in mouse eggs; the human 240 s (about 4 min) is an assumption. In the model the first transient is above half its peak for about 4.5 min (human) and 2.6 min (mouse). |
| `egg:SPIKE-TIME-CONSTANTS` | M | Each later spike rises with a time constant of 15 s and decays with 60 s in the human preset, and 5 s and 25 s in the mouse preset. | assumption: Chosen so that the spikes last about as long as measured: a human spike is above half its peak for 74 s and above a tenth for 175 s, against transients of about 2 min in human eggs; a mouse spike is above half its peak for 29 s, against 0.5 ± 0.1 min in mouse eggs. The rise-and-decay shape is a convenient form, not a fitted one. |
| `egg:SPIKE-INTERVALS` | M | The interval between spikes grows linearly over the oscillation period, from 12 to 25 min in the human preset and from 10 to 15 min in the mouse preset; the first later spike comes first_transient_s + 0.6·interval_start_min after the first (11.2 min human, 8.3 min mouse), and spikes stop 2 min before the end. | assumption: Oscillations slow down as the egg approaches interphase. The human values sit inside the 10–35 min range measured at fertilisation. The mouse values are much slower than the 3.4 ± 1.4 min measured in zona-free mouse eggs at IVF and close to the 9.5 min between zinc sparks in mostly strontium-activated mouse eggs: mouse intervals depend strongly on the conditions. |
| `egg:INTERVAL-JITTER` | M | Each interval is scaled by 1 + u with u uniform in [−0.08, 0.08), from a SplitMix64 stream seeded with 11. | assumption: Biology is not a metronome: ±8 % is an illustrative amount of irregularity, not a measured one, and the seed only makes the result repeatable. |
| `egg:SPIKE-AMPLITUDE` | M | Every later spike peaks at 0.75 of the first transient. | assumption: The first transient is the largest; 0.75 is an illustrative ratio, not a measured one. |
| `egg:CALCIUM-TRACE-MODEL` | M | The normalised cytosolic Ca2+ is the larger, at each moment, of a long first transient (rise, plateau, decay) and a train of identical rise-and-decay spikes. | assumption: A phenomenological description of the shape of the trace, not a mechanism: nothing here models IP3 receptors, stores or pumps. A measured trace (load_trace_csv) can replace it. |
| `egg:ZINC-SPARK-COUNT` | M | The first spike releases the only zinc spark in the human preset; the first three spikes each release one in the mouse preset. | assumption: One spark per human egg follows the observation in human eggs activated with PLCζ (artificially, not by sperm). Three mouse sparks sit within the 1–5 sparks per egg seen in mostly strontium-activated mouse eggs; the count at fertilisation by sperm may differ. |
| `egg:ZINC-SPARK-SIZES` | M | The first zinc spark has size 0.15 (human) or 0.10 (mouse), and each later spark is 0.45 of the one before. | assumption: Illustrative sizes only, in units of the egg's releasable zinc: they are not measured values and should not be read as the fraction of zinc a real egg releases. |
| `egg:ZINC-SPARK-DELAY` | M | Each zinc spark comes 60 s after its calcium spike starts. | assumption: The spark is tightly coupled to the first Ca2+ transient in human eggs; the 60 s delay is an illustrative choice, not a measured latency. |
| `egg:CAMKII-MODEL` | M | CaMKII activity A follows dA/dt = (1 − A)·h/τ_on − A/τ_off with the Hill input h = Caⁿ/(Kⁿ + Caⁿ), integrated by explicit Euler steps of the trace's sampling interval, and the egg's progress is the running integral of A, normalised to 1 at the end of the trace. | assumption: A leaky integrator stands in for CaMKII, and summing its activity stands in for the egg adding up its calcium signals, which mouse eggs have been shown to do. The model is not evidence that eggs decode frequency: CaMKII returns to baseline between spikes at egg intervals, and the evidence favours counting and summation. The Euler step at dt is part of the model, as in the toolkit. |
| `egg:CAMKII-ON` | M | CaMKII activates with a time constant of 8 s while calcium is high. | assumption: An illustrative choice that lets activity rise within one spike; not a measured rate. |
| `egg:CAMKII-OFF` | M | CaMKII relaxes with a time constant of 75 s. | assumption: The same τ = 75 s as dynamics-core's model assumption dynamics:TAU-75S, which is itself an M claim, not a measurement: chosen so that activity is back near baseline about 5 minutes after a calcium rise, as reported for CaMKII in mouse eggs (Markoulaki et al. 2003, cited on dynamics:TAU-75S). Whether the paper gives that 5-minute figure has not yet been checked against its full text. |
| `egg:CAMKII-HILL` | M | The Hill input is half-activated at Ca = 0.35 of the first transient's peak, with exponent 4. | assumption: Illustrative constants that make CaMKII respond to spikes but not to the low baseline between them; not fitted to egg data. |
| `egg:EVENT-THRESHOLDS` | M | Activation events fire when the normalised progress first reaches 0.10 (cortical granule exocytosis and zona block), 0.25 (resumption of meiosis), 0.45 (second polar body), 0.70 (recruitment of maternal mRNAs) and 1.00, capped at 0.999 (pronuclei form and oscillations cease). | assumption: In mouse eggs activated with controlled Ca2+ transients, cortical granule exocytosis, cell-cycle resumption and the recruitment of maternal mRNAs form a temporal series, each initiated by a different number of transients; the model keeps that order. That paper's abstract does not name the second polar body or pronucleus formation: their places in the order are the toolkit's and have not been checked against the full text. The threshold values are illustrative, not fitted. Because progress is normalised to the whole trace, every event is reached by the end of any trace, so the model cannot show activation failing. |
| `egg:DECODING-PROTOCOL` | M | decoding_vs_interval delivers 12 (by default) identical unscaled spikes at a fixed interval, reads them with the CaMKII model at 1 s steps over the spikes and 10 minutes more, and reports the largest activity and the mean activity over the spikes. | assumption: An in-silico counterpart of delivering the same number of Ca2+ pulses at different intervals; the protocol and its read-outs are choices, not a reproduction of a published experiment. |
| `egg:SPERM-BEAT` | M | The sperm voices beat at a mean of 14.5 Hz with a spread of 3 Hz, 12 voices, seed 5. | assumption: 14.5 Hz sits between the median flagellar beat of human sperm in viscous medium (10 Hz) and in diluted semen (19 Hz); the spread and the number of voices are choices for the sonification. |
| `egg:SPERM-HYPERACTIVATED` | M | Hyperactivated sperm beat at 11.7 Hz. | assumption: Uses the median measured in head-adhered human sperm hyperactivated with 4-aminopyridine, a drug trigger rather than physiological capacitation. |
<!-- claims-table:end -->

Levels: **P** machine-checked proof (Lean 4) · **V** verified numerics · **T** tested · **R** referenced (DOI or PMID) · **M** model assumption.

## Use

A port of `egg_models.py` from the project's earlier Python toolkit. Times are in seconds unless a name says otherwise (`duration_h`, `interval_start_min`); calcium and zinc are normalised, with the first transient's plateau at 1.

- `spike_times(p)` places the spikes: a long first transient at 0, then spikes whose interval grows from `interval_start_min` to `interval_end_min`, each interval jittered by a seeded SplitMix64.
- `calcium_trace(p, dt)` samples the trace every `dt` seconds and returns `(t, ca, onsets)`. Later spikes are [dynamics-core](https://github.com/chethandvg/dynamics-core)'s `spike_shape`, scaled with `spike_peak_time` to peak at `spike_amplitude`.
- `zinc_sparks(p, onsets)` returns `(time_s, size)` for the first `n_zinc_sparks` spikes. The sizes are illustrative.
- `camkii_decoder(t, ca, p)` returns `(activity, progress)`: `dA/dt = (1 − A)·h/τ_on − A/τ_off` with `h = Caⁿ/(Kⁿ + Caⁿ)`, by explicit Euler steps of `dt = t[1] − t[0]`, and progress, the running integral of `A`, normalised to 1. The times must be evenly spaced (every step within 1 % of the first), and the step must satisfy `dt·(1/τ_on + 1/τ_off) ≤ 1` (up to about 7.23 s, 600/83 s, for the presets), a condition under which the activity provably stays a fraction; a larger step is an error.
- `activation_events(t, progress, p)` returns `(event, time)` for the first time progress reaches each threshold.
- `decoding_vs_interval(intervals_min, p, n_spikes)` returns `(interval, max activity, mean activity)` for `n_spikes` identical spikes at each interval.
- `load_trace_csv(text, time_col, value_col, time_unit_s)` reads a measured trace from CSV text and normalises it to [0, 1), so that your own data can replace the model trace. It skips rows that are not numbers, so a bad row in the middle leaves a gap in `t`, which `camkii_decoder` then rejects: resample such data to even steps first.

Parameters come from the presets `human` and `mouse`. In Rust they are an `EggActivationParams` struct; in Python and JavaScript a parameter argument `p` is a preset name, a dict or object of fields that override the human preset (such as `preset("mouse")` with changes), or `None`/`null` for the human preset. `event_thresholds` is a list of `[name, threshold]` pairs, so that their order is kept. `sperm_params()` gives the sperm beat values (`SpermParams` in Rust).

**Rust**

```toml
[dependencies]
egg-activation-models = "0.1.1"
```

```rust
use egg_activation_models::{
    EggActivationParams, activation_events, calcium_trace, camkii_decoder, zinc_sparks,
};

let p = EggActivationParams::human();
let (t, ca, onsets) = calcium_trace(&p, 1.0)?; // 6 h, one sample per second
assert_eq!((t.len(), onsets.len()), (21_600, 21));
let sparks = zinc_sparks(&p, &onsets)?; // one spark, 60 s after the first rise
assert_eq!(sparks, [(60.0, 0.15)]);
let (_activity, progress) = camkii_decoder(&t, &ca, &p)?;
let events = activation_events(&t, &progress, &p)?;
assert_eq!(events[0].0, "Cortical granule exocytosis / zona block");
```

**Python** (wheels for the usual Linux, macOS and Windows platforms, listed in [bindings/python](bindings/python))

```bash
pip install egg-activation-models
```

```python
import egg_activation_models as egg

p = egg.preset("human")  # a dict of every parameter
t, ca, onsets = egg.calcium_trace(p, 1.0)  # 21600 samples, 21 spikes
egg.zinc_sparks(p, onsets)  # [(60.0, 0.15)]
activity, progress = egg.camkii_decoder(t, ca, p)
egg.activation_events(t, progress, p)[0]  # ('Cortical granule exocytosis / zona block', 443.0)
egg.decoding_vs_interval([5, 10, 20])  # mean activity 0.412, 0.211, 0.106
egg.camkii_decoder([0.0, 10.0], [0.0, 1.0], p)
# ValueError: dt must be at most 1 / (1/camkii_on_s + 1/camkii_off_s), ..., got 10
```

**JavaScript / WebAssembly** (the browser build is shown; in Node, `require("@chethandvg/egg-activation-models")` gives the same functions and needs no `init()`; more in [bindings/wasm](bindings/wasm))

```bash
npm install @chethandvg/egg-activation-models
```

```js
import init, { preset, calcium_trace, camkii_decoder, activation_events } from "@chethandvg/egg-activation-models/web";

await init();
const p = preset("mouse"); // a plain object: change any field
p.jitter = 0;
const [t, ca, onsets] = calcium_trace(p, 1); // Float64Arrays: 14400 samples, 20 spikes
const [activity, progress] = camkii_decoder(t, ca, p);
activation_events(t, progress, p); // [["Cortical granule exocytosis / zona block", 274], ...]
```

The six hours of the human preset at one sample per second, through the decoder and the events, take about 3 ms in Node (measured on Windows).

The functions are `preset`, `sperm_params`, `spike_times`, `calcium_trace`, `zinc_sparks`, `camkii_decoder`, `activation_events`, `decoding_vs_interval` and `load_trace_csv`, with the same names in all three languages and the toolkit's argument order (Rust has `EggActivationParams::preset` and `SpermParams::default()` for the first two). Python keeps the toolkit's defaults (`dt=1.0`, `n_spikes=12`, `time_col=0`, `value_col=1`, `time_unit_s=1.0`). Errors are `EggError` in Rust, `ValueError` in Python (`TypeError` or `OverflowError` for an integer argument that is not a whole number or is negative) and `Error` in JavaScript. In JavaScript, `n_spikes`, `time_col` and `value_col` are numbers that must be whole. In a parameter object (Python and JavaScript), `n_zinc_sparks` and `seed` must be whole numbers from 0 to 2⁵³, written as `3` or `3.0`, and an error names the field; larger seeds work only in Rust.

### Differences from `egg_models.py`

- **Jitter:** spike intervals are jittered with signal-core's SplitMix64, not numpy's PCG64, so the jittered spike times differ from the old toolkit's. The method and the order of draws are the same, and with `jitter = 0` the times agree.
- **CSV:** `load_trace_csv` takes the CSV text instead of a path, so it also works in the browser. It skips a row whole when its time or value is not a finite number; the toolkit kept the time of a row whose value did not parse, and let NaN through. It reads one record per line and numbers in ASCII digits, so three inputs that the toolkit's `csv` and `float` accepted are read differently: a number with underscores (`1_000`) or in non-ASCII digits is skipped, and a quoted field that spans a line break is read as parts of two rows.
- **Strict input:** invalid parameters and arguments are errors. The toolkit ran an unstable Euler step without complaint; here a step that breaks `dt·(1/τ_on + 1/τ_off) ≤ 1` is rejected. The toolkit read only `t[1] − t[0]` and stepped over any gap in `t`; here unevenly spaced times are rejected.
- **No NaN:** where `Kⁿ` underflows (a large Hill exponent or a tiny `K`), the toolkit's Hill input was 0/0, NaN, if `Caⁿ` underflowed too, and could be 1 for `Ca` just above `K`; where `Kⁿ + Caⁿ` overflowed it could be inf/inf, NaN. Here those cases use the equal form `1/(1 + (K/Ca)ⁿ)`, which is 0 at `Ca = 0`.
- **Same trace, less work:** each later spike is evaluated only until the next one peaks, because after that the next spike, of the same shape, is at least as high. The trace is the same (up to rounding), and a day of spikes 12 s apart, 7,171 of them, takes about 10 ms from Python instead of several seconds.
- **Not here:** `HUMAN_MORPHOKINETICS_H`, `FETAL_HEART_RATE`, `cell_count_timeline` and `heart_rate_at` now live in [biological-rhythms-dataset](https://github.com/chethandvg/biological-rhythms-dataset).

### Planned

Mechanistic models of the calcium oscillator itself, Goldbeter, Dupont and Berridge (1990) and Li and Rinzel (1994), are planned for a later version. They are not implemented here, so nothing in this release says how the spikes arise.

## How it is verified

- **Proofs:** the Lean 4 file [`proofs/EggActivationModels/Basic.lean`](proofs/EggActivationModels/Basic.lean) proves the two P-level claims about `eulerStep`, `hill` and `activity`, which mirror the Rust loop. One Euler step maps [0, 1] into [0, 1] whenever `0 ≤ h ≤ 1` and `dt·(1/τ_on + 1/τ_off) ≤ 1`: with `u = dt/τ_on` and `v = dt/τ_off` the step from `a` is `(1 − a)·h·u + a·(1 − v)`, which is at least 0, and 1 minus it is `(1 − a)·(1 − h·u) + a·v`, also at least 0, because `u + v ≤ 1`. The Hill input is in [0, 1) for any `Ca ≥ 0` (the helper lemma `hill_mem`), so by induction the simulated activity is a fraction at every step. CI rebuilds the proofs with Mathlib, rejects `sorry`, and allows only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Referenced and assumed:** every parameter is an M claim. Where a measurement motivated it, the claim depends on the R claim in [biological-rhythms-dataset](https://github.com/chethandvg/biological-rhythms-dataset) (for example the 10–35 min human interval, Taylor et al. 1993), and the property tests read those measured values from the dataset crate rather than copying them: every interval of the human preset lies inside the measured human range, for 2,001 seeds (the preset's and 2,000 others). τ_off = 75 s depends on [dynamics-core](https://github.com/chethandvg/dynamics-core)'s `dynamics:TAU-75S`, which is a model assumption (M), not a measurement: it is motivated by Markoulaki et al. 2003, and its 5-minute figure has not yet been checked against that paper's full text. Two other papers, Marangos et al. 2003 (the 4 h mouse duration) and Tóth et al. 2006 (summation), are cited as sources on M claims; neither is an R claim in the dataset yet.
- **Implementation:** one Rust implementation, compiled to Python (PyO3) and WebAssembly. The same 76 golden vectors in [`vectors/`](vectors) are checked in all three: Rust and Python on Linux and Windows, WebAssembly on Linux. Their oracle, [`vectors/generate.py`](vectors/generate.py), is the toolkit's `egg_models.py` run with numpy, copied with the documented changes (SplitMix64 jitter, the CSV reader); nothing in it calls the Rust code. Presets, spike times, zinc sparks and CSV traces match exactly; the rest within 1e-12 relative or 1e-14 absolute (the largest difference seen on Windows is 9.9e-15 relative). The error cases are the crate's own input rules. Property tests in [`tests/properties.rs`](tests/properties.rs) check the presets against the dataset, that shorter intervals give more mean CaMKII activity (from 2 to 40 min), that the floating-point activity stays in [0, 1] and is never NaN, even for extreme Hill constants, that evaluating each spike only until the next one peaks loses nothing, the spike peaks, evenly spaced times, and NaN handling everywhere.
- **What the proofs don't cover:** they are about exact real numbers; the Rust code uses 64-bit floating point and `powf`, so the bound in code is tested, not proved. In floating point `Kⁿ` and `Caⁿ` can underflow or overflow; where `Kⁿ` underflows or their sum overflows, the code switches to the equal form `1/(1 + (K/Ca)ⁿ)`, and that switch is tested, not proved. The proofs show that the stability condition is sufficient, not that it is necessary: in exact arithmetic a step stays in [0, 1] whenever `dt ≤ min(τ_on, τ_off)` (8 s for the presets), and the stricter condition also keeps each step from overshooting the level the activity is heading for. They assume evenly spaced samples, which the code checks. Monotone decoding, the spike shapes, the CSV reader and input validation are tested, not proved. Nothing here proves anything about eggs: the model's shapes, intervals, zinc sizes, Hill constants and event thresholds are assumptions, and the model is not evidence that eggs decode spike frequency; the evidence in mouse eggs favours summing and counting (Tóth et al. 2006; Ducibella et al. 2002).

## Cite

If you use this work, please cite it. GitHub's **Cite this repository** button gives APA and BibTeX from [CITATION.cff](CITATION.cff).

## Licence

Code: free for non-commercial use under the PolyForm Noncommercial License 1.0.0 ([LICENSE](LICENSE)). For commercial use, see [COMMERCIAL.md](COMMERCIAL.md). Copyright notices are in [NOTICE](NOTICE).
