# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
# SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
"""Write the golden vectors for egg-activation-models from the reference implementation.

The oracle is `egg_models.py` from the project's earlier Python toolkit. Its
functions are copied below unchanged, with three deliberate differences, all
documented in the README:

* randomness comes from `SplitMix64`, the pure-Python port of signal-core's
  generator (copied from signal-core's vectors/generate.py), in place of
  numpy's PCG64, so the jittered spike times differ from the old toolkit's;
* `load_trace_csv` reads CSV text instead of a file, and skips a row whole
  when its time or value is not a finite number (the toolkit appended the time
  before parsing the value, and let NaN through);
* the parameter objects are JSON: `params` turns one into the dataclass (the
  missing fields keep their human values, as keyword arguments did) and
  `as_json` turns the dataclass back, with `event_thresholds` as a list of
  [name, threshold] pairs so that their order is kept.

Nothing here calls the Rust code. Run with numpy installed:

    python vectors/generate.py
"""

from __future__ import annotations

import csv
import io
import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EXACT = {"rel": 0, "abs": 0}
CLOSE = {"rel": 1e-12, "abs": 1e-14}
AGREE = "egg:IMPLEMENTATIONS-AGREE"


def write(name: str, description: str, cases: list[dict], tolerance: dict = CLOSE) -> None:
    doc = {"schema": "golden-vectors@1", "description": description, "tolerance": tolerance, "cases": cases}
    (HERE / f"{name}.json").write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


# signal-core's random number generator, ported (copied from signal-core/vectors/generate.py) ----

MASK = (1 << 64) - 1
GAMMA = 0x9E3779B97F4A7C15


class SplitMix64:
    """SplitMix64 (Steele, Lea and Flood 2014), with the numpy Generator method egg_models.py calls."""

    def __init__(self, seed: int) -> None:
        self.state = seed & MASK

    def next_u64(self) -> int:
        self.state = (self.state + GAMMA) & MASK
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        return z ^ (z >> 31)

    def random(self) -> float:
        return (self.next_u64() >> 11) * 2.0**-53  # exact: 53 bits times a power of two

    def uniform(self, low: float, high: float) -> float:
        return low + (high - low) * self.random()


class _Random:
    """Stands in for `np.random` inside the copied egg_models.py code."""

    default_rng = SplitMix64


rng_module = _Random()


# The reference implementation: egg_models.py ------------------------------------------------
# (docstrings shortened; the code is as in the toolkit)


@dataclass
class EggActivationParams:
    """Defaults follow HUMAN measurements; see PRESETS for mouse."""

    duration_h: float = 6.0
    first_transient_s: float = 240.0
    spike_rise_s: float = 15.0
    spike_decay_s: float = 60.0
    interval_start_min: float = 12.0
    interval_end_min: float = 25.0
    spike_amplitude: float = 0.75
    jitter: float = 0.08
    n_zinc_sparks: int = 1
    zinc_first_fraction: float = 0.15
    zinc_follow_decay: float = 0.45
    zinc_delay_s: float = 60.0
    camkii_on_s: float = 8.0
    camkii_off_s: float = 75.0
    camkii_hill_k: float = 0.35
    camkii_hill_n: float = 4.0
    event_thresholds: dict = field(
        default_factory=lambda: {
            "Cortical granule exocytosis / zona block": 0.10,
            "Resumption of meiosis (anaphase II)": 0.25,
            "Second polar body extruded": 0.45,
            "Recruitment of maternal mRNAs": 0.70,
            "Pronuclei form; oscillations cease": 1.00,
        }
    )
    seed: int = 11


PRESETS = {
    "human": EggActivationParams(),
    "mouse": EggActivationParams(
        duration_h=4.0,
        first_transient_s=140.0,
        spike_rise_s=5.0,
        spike_decay_s=25.0,
        interval_start_min=10.0,
        interval_end_min=15.0,
        n_zinc_sparks=3,
        zinc_first_fraction=0.10,
        zinc_delay_s=60.0,
    ),
}


def spike_times(p: EggActivationParams) -> np.ndarray:
    """Onset times (s) of the first transient and each subsequent Ca2+ spike."""
    rng = rng_module.default_rng(p.seed)  # the one changed line: was np.random.default_rng(p.seed)
    t_end = p.duration_h * 3600
    times = [0.0]
    t = p.first_transient_s + p.interval_start_min * 60 * 0.6
    while t < t_end - 120:
        times.append(t)
        frac = t / t_end
        interval = 60 * (p.interval_start_min + frac * (p.interval_end_min - p.interval_start_min))
        t += interval * (1 + rng.uniform(-p.jitter, p.jitter))
    return np.array(times)


def calcium_trace(p: EggActivationParams, dt: float = 1.0):
    """Returns (t, ca, onsets): normalised cytosolic Ca2+ sampled every dt seconds."""
    t = np.arange(0, p.duration_h * 3600, dt)
    ca = np.zeros_like(t)
    onsets = spike_times(p)
    for i, t0 in enumerate(onsets):
        s = t - t0
        on = s >= 0
        rise = 1 - np.exp(-np.clip(s, 0, None) / p.spike_rise_s)
        if i == 0:  # long first transient: rise, plateau, decay
            shape = rise * np.where(s < p.first_transient_s, 1.0, np.exp(-(s - p.first_transient_s) / p.spike_decay_s))
            amp = 1.0
        else:
            shape = rise * np.exp(-np.clip(s, 0, None) / p.spike_decay_s)
            r, d = p.spike_rise_s, p.spike_decay_s  # normalise so the spike peaks at `amp`
            s_pk = r * np.log(1 + d / r)
            shape /= (1 - np.exp(-s_pk / r)) * np.exp(-s_pk / d)
            amp = p.spike_amplitude
        ca = np.maximum(ca, amp * shape * on)
    return t, ca, onsets


def zinc_sparks(p: EggActivationParams, onsets: np.ndarray):
    """Zinc exocytosis events locked to the first n Ca2+ spikes: list of (time_s, size)."""
    events, size = [], p.zinc_first_fraction
    for t0 in onsets[: p.n_zinc_sparks]:
        events.append((float(t0) + p.zinc_delay_s, size))  # spark peaks shortly after the Ca2+ rise
        size *= p.zinc_follow_decay
    return events


def camkii_decoder(t: np.ndarray, ca: np.ndarray, p: EggActivationParams):
    """Leaky-integrator model of CaMKII: dA/dt = (1 - A) * h(Ca) / tau_on - A / tau_off."""
    dt = t[1] - t[0]
    h = ca**p.camkii_hill_n / (p.camkii_hill_k**p.camkii_hill_n + ca**p.camkii_hill_n)
    A = np.zeros_like(ca)
    for i in range(1, len(t)):
        a = A[i - 1]
        A[i] = a + dt * ((1 - a) * h[i] / p.camkii_on_s - a / p.camkii_off_s)
    P = np.cumsum(A) * dt
    return A, P / (P[-1] + 1e-12)


def activation_events(t: np.ndarray, progress: np.ndarray, p: EggActivationParams):
    """Times at which the integrated CaMKII progress crosses each event threshold."""
    out = []
    for name, thr in p.event_thresholds.items():
        idx = np.searchsorted(progress, min(thr, 0.999))
        out.append((name, float(t[min(idx, len(t) - 1)])))
    return out


def decoding_vs_interval(intervals_min, p: EggActivationParams | None = None, n_spikes: int = 12):
    """Same number of identical spikes delivered at different intervals: (interval, max A, mean A)."""
    p = p or EggActivationParams()
    res = []
    for iv in intervals_min:
        dur = n_spikes * iv * 60 + 600
        t = np.arange(0, dur, 1.0)
        ca = np.zeros_like(t)
        for k in range(n_spikes):
            s = t - k * iv * 60
            ca = np.maximum(
                ca,
                (s >= 0)
                * (1 - np.exp(-np.clip(s, 0, None) / p.spike_rise_s))
                * np.exp(-np.clip(s, 0, None) / p.spike_decay_s),
            )
        dt = 1.0
        h = ca**p.camkii_hill_n / (p.camkii_hill_k**p.camkii_hill_n + ca**p.camkii_hill_n)
        A = np.zeros_like(ca)
        for i in range(1, len(t)):
            a = A[i - 1]
            A[i] = a + dt * ((1 - a) * h[i] / p.camkii_on_s - a / p.camkii_off_s)
        res.append((iv, float(A.max()), float(A[: int(n_spikes * iv * 60)].mean())))
    return res


def load_trace_csv(text: str, time_col: int = 0, value_col: int = 1, time_unit_s: float = 1.0):
    """Load a fluorescence trace from CSV text. Returns (t_seconds, normalised_values 0..1)."""
    ts, vs = [], []
    with io.StringIO(text, newline="") as fh:  # changed: text, not a path
        for row in csv.reader(fh):
            try:
                t, v = float(row[time_col]) * time_unit_s, float(row[value_col])  # changed: both, then append
            except (ValueError, IndexError):
                continue  # skip header/blank lines
            if math.isfinite(t) and math.isfinite(v):  # changed: skip NaN and infinity
                ts.append(t)
                vs.append(v)
    t, v = np.array(ts), np.array(vs)
    v = (v - v.min()) / (np.ptp(v) + 1e-12)
    return t, v


@dataclass
class SpermParams:
    """Human sperm flagellar beat frequency (Gallagher et al. 2019; Ooi et al. 2014)."""

    beat_hz_mean: float = 14.5
    beat_hz_spread: float = 3.0
    n_sperm: int = 12
    hyperactivated_hz: float = 11.7
    seed: int = 5


# Adapters between the JSON form of the crate's API and the toolkit -------------------------


def params(d) -> EggActivationParams:
    """A JSON parameter argument (null, a preset name or an object of overrides) as the dataclass."""
    if d is None:
        return EggActivationParams()
    if isinstance(d, str):
        return PRESETS[d]
    d = dict(d)
    if "event_thresholds" in d:
        d["event_thresholds"] = dict(d["event_thresholds"])
    return EggActivationParams(**d)


def as_json(p) -> dict:
    d = asdict(p)
    if "event_thresholds" in d:
        d["event_thresholds"] = [list(item) for item in d["event_thresholds"].items()]
    return d


def lists(*arrays) -> list:
    return [np.asarray(a, dtype=float).tolist() for a in arrays]


ORACLE = {
    "preset": lambda name: as_json(PRESETS[name]),
    "sperm_params": lambda: as_json(SpermParams()),
    "spike_times": lambda p: spike_times(params(p)).tolist(),
    "calcium_trace": lambda p, dt: lists(*calcium_trace(params(p), dt)),
    "zinc_sparks": lambda p, onsets: [list(e) for e in zinc_sparks(params(p), np.array(onsets, dtype=float))],
    "camkii_decoder": lambda t, ca, p: lists(*camkii_decoder(np.array(t), np.array(ca), params(p))),
    "activation_events": lambda t, progress, p: [
        list(e) for e in activation_events(np.array(t), np.array(progress), params(p))
    ],
    "decoding_vs_interval": lambda ivs, p, n: [list(r) for r in decoding_vs_interval(ivs, params(p), n)],
    "load_trace_csv": lambda text, tc, vc, unit: lists(*load_trace_csv(text, tc, vc, unit)),
}


def case(claim: str, fn: str, *args, note: str | None = None, tolerance: dict | None = None) -> dict:
    """A case whose expected value comes from the oracle."""
    c = {"claim": claim, "fn": fn, "args": list(args), "expected": ORACLE[fn](*args)}
    if tolerance is not None:
        c["tolerance"] = tolerance
    if note:
        c["note"] = note
    return c


def error(fn: str, *args, note: str) -> dict:
    return {"claim": "egg:INPUT-VALIDATION", "fn": fn, "args": list(args), "error": True, "note": note}


# The cases ------------------------------------------------------------------------------------

HALF_HOUR = {"duration_h": 0.5}
MOUSE_HALF_HOUR = {**as_json(PRESETS["mouse"]), "duration_h": 0.5}


def presets() -> list[dict]:
    return [
        case(AGREE, "preset", "human", note="every human parameter (each is an M claim)"),
        case(AGREE, "preset", "mouse", note="every mouse parameter"),
        case(AGREE, "sperm_params", note="the sperm beat values"),
    ]


def spikes() -> list[dict]:
    jitter, intervals = "egg:SPLITMIX-JITTER", "egg:SPIKE-INTERVALS"
    return [
        case(jitter, "spike_times", "human", note="the human preset: 6 h, intervals 12 to 25 min, seed 11"),
        case(jitter, "spike_times", "mouse", note="the mouse preset: 4 h, intervals 10 to 15 min"),
        case(intervals, "spike_times", {"jitter": 0}, note="no jitter: the schedule alone, as in the toolkit"),
        case(intervals, "spike_times", {"jitter": 0, "interval_end_min": 8}, note="intervals that shrink"),
        case(jitter, "spike_times", {"seed": 0}),
        case(jitter, "spike_times", {"seed": 2**53 - 1}, note="the largest seed a JavaScript number holds"),
        case(jitter, "spike_times", {"jitter": 0.5, "seed": 3, "duration_h": 2}),
        case(intervals, "spike_times", {"duration_h": 0.05}, note="too short for a second spike: only the first"),
    ]


def calcium() -> list[dict]:
    shape = "egg:CALCIUM-TRACE-SHAPE"
    return [
        case(shape, "calcium_trace", HALF_HOUR, 5.0, note="half an hour of the human preset, every 5 s"),
        case(shape, "calcium_trace", MOUSE_HALF_HOUR, 2.0, note="half an hour of the mouse preset, every 2 s"),
        case(shape, "calcium_trace", "human", 60.0, note="the whole human preset, once a minute"),
        case(shape, "calcium_trace", {"duration_h": 0.25, "first_transient_s": 0, "jitter": 0}, 0.7),
        case(shape, "calcium_trace", {"duration_h": 0.4, "spike_amplitude": 1.5, "seed": 4}, 3.0),
    ]


def zinc() -> list[dict]:
    count, sizes = "egg:ZINC-SPARK-COUNT", "egg:ZINC-SPARK-SIZES"
    human, mouse = spike_times(PRESETS["human"]).tolist(), spike_times(PRESETS["mouse"]).tolist()
    return [
        case(count, "zinc_sparks", "human", human, note="one spark, 60 s after the first rise"),
        case(sizes, "zinc_sparks", "mouse", mouse, note="three sparks, each 0.45 of the one before"),
        case(sizes, "zinc_sparks", {"n_zinc_sparks": 5}, [0.0, 100.0], note="more sparks than spikes"),
        case(count, "zinc_sparks", {"n_zinc_sparks": 0}, [0.0, 100.0], note="no sparks"),
    ]


def camkii() -> list[dict]:
    model, events = "egg:CAMKII-MODEL", "egg:EVENT-THRESHOLDS"
    out = []
    for p, dt, note in (
        ({"duration_h": 1.0}, 4.0, "an hour of the human preset, every 4 s"),
        (MOUSE_HALF_HOUR, 2.0, "half an hour of the mouse preset, every 2 s"),
    ):
        t, ca, _ = calcium_trace(params(p), dt)
        a, progress = camkii_decoder(t, ca, params(p))
        out.append(case(model, "camkii_decoder", t.tolist(), ca.tolist(), p, note=note))
        out.append(case(events, "activation_events", t.tolist(), progress.tolist(), p, note=note))
    t = [2.0 * i + 10.0 for i in range(40)]
    ca = [0.5 + 0.5 * math.sin(0.3 * i) for i in range(40)]
    custom = {"camkii_hill_n": 2.5, "camkii_hill_k": 0.5, "camkii_on_s": 4.0}
    out.append(case(model, "camkii_decoder", t, ca, custom, note="a loaded trace starting at 10 s"))
    _, progress = camkii_decoder(np.array(t), np.array(ca), params(custom))
    thresholds = {"event_thresholds": [["start", 0.0], ["half", 0.5], ["end", 1.0], ["early", 0.01]]}
    out.append(
        case(events, "activation_events", t, progress.tolist(), thresholds, note="0 is the first sample; 1 is capped")
    )
    out.append(case(model, "camkii_decoder", [0.0, 7.0], [0.0, 1.0], {}, note="7 s: just inside the stable range"))
    return out


def decoding() -> list[dict]:
    monotone, protocol = "egg:DECODING-MONOTONE", "egg:DECODING-PROTOCOL"
    return [
        case(monotone, "decoding_vs_interval", [2, 5, 10, 20, 30], "human", 12, note="12 spikes, as in the toolkit"),
        case(monotone, "decoding_vs_interval", [3.4, 10, 15], "mouse", 4),
        case(protocol, "decoding_vs_interval", [0.5, 1, 1.5], "human", 2, note="spikes closer than their width"),
        case(protocol, "decoding_vs_interval", [], None, 12, note="no intervals, no results"),
    ]


def traces() -> list[dict]:
    claim = "egg:CSV-TRACE"
    return [
        case(claim, "load_trace_csv", "time,ratio\n0,1.2\n1,1.5\n2,0.9\n3,1.1\n", 0, 1, 1.0, note="a header row"),
        case(
            claim,
            "load_trace_csv",
            'frame,"F, raw",t_min\r\n\r\n1, 220.5 ,0.5\r\n2,"231",1.0\r\n3,219.75,1.5\r\n',
            2,
            1,
            60.0,
            note="CRLF, a blank line, quoted fields, spaces, minutes",
        ),
        case(claim, "load_trace_csv", "0,1\n1,oops\n2,3\nnan,4\n3,inf\n4,2\n", 0, 1, 1.0, note="rows skipped whole"),
        case(claim, "load_trace_csv", "0,5\n1,5\n2,5\n", 0, 1, 1.0, note="a flat trace normalises to 0"),
    ]


def errors() -> list[dict]:
    t, ca = [0.0, 1.0, 2.0], [0.0, 0.5, 1.0]
    return [
        error("preset", "rabbit", note="an unknown preset"),
        error("spike_times", "rabbit", note="an unknown preset"),
        error("spike_times", {"duration_h": 0}, note="duration_h must be > 0"),
        error("spike_times", {"duration_h": -1}, note="duration_h must be > 0"),
        error("spike_times", {"jitter": 1}, note="jitter must be below 1, so intervals stay positive"),
        error("spike_times", {"jitter": -0.1}, note="jitter must be >= 0"),
        error("spike_times", {"interval_start_min": 0}, note="intervals must be > 0"),
        error("spike_times", {"spike_rise_s": 0}, note="time constants must be > 0"),
        error("spike_times", {"camkii_off_s": -75}, note="every parameter is checked"),
        error("spike_times", {"zinc_first_fraction": 1.5}, note="a fraction must be in [0, 1]"),
        error("spike_times", {"event_thresholds": [["x", 1.5]]}, note="thresholds must be in [0, 1]"),
        error("spike_times", {"seed": -1}, note="a seed is a whole number >= 0"),
        error("spike_times", {"seed": 1.5}, note="a seed is a whole number"),
        error("spike_times", {"n_zinc_sparks": 2.5}, note="a spark count is a whole number"),
        error("spike_times", {"durationh": 6}, note="an unknown field"),
        error("spike_times", {"jitter": "0.1"}, note="a number, not a string"),
        error(
            "spike_times",
            {"duration_h": 1e4, "interval_start_min": 0.001, "interval_end_min": 0.001},
            note="more than 2^20 spikes",
        ),
        error("calcium_trace", "human", 0.0, note="dt must be > 0"),
        error("calcium_trace", "human", -1.0, note="dt must be > 0"),
        error("calcium_trace", "human", 1e-3, note="21.6 million samples: more than 2^24"),
        error("camkii_decoder", [0.0, 60.0, 120.0], ca, "human", note="dt = 60 s: unstable Euler steps"),
        error("camkii_decoder", [0.0, 7.5], [0.0, 1.0], "human", note="7.5 s: just outside the stable range"),
        error("camkii_decoder", [0.0], [0.0], "human", note="at least 2 samples"),
        error("camkii_decoder", t, ca[:2], "human", note="t and ca differ in length"),
        error("camkii_decoder", [1.0, 0.0, -1.0], ca, "human", note="t must increase"),
        error("camkii_decoder", [0.0, 1.0, 5.0, 6.0], [0.0, 1.0, 0.0, 1.0], "human", note="a gap: t must be even"),
        error("camkii_decoder", t, [0.0, -0.5, 1.0], "human", note="Ca must be >= 0"),
        error("activation_events", t, [0.0, 0.6, 0.5], "human", note="progress must not decrease"),
        error("activation_events", [], [], "human", note="at least 1 sample"),
        error("activation_events", t, [0.0, 1.0], "human", note="t and progress differ in length"),
        error("decoding_vs_interval", [0], "human", 12, note="an interval must be > 0"),
        error("decoding_vs_interval", [-5], "human", 12, note="an interval must be > 0"),
        error("decoding_vs_interval", [0.001], "human", 12, note="12 spikes 0.06 s apart span under 1 s"),
        error("decoding_vs_interval", [10], "human", 0, note="at least 1 spike"),
        error("decoding_vs_interval", [1e-6], "human", 2**20 + 1, note="more than 2^20 spikes"),
        error("decoding_vs_interval", [10], "human", 2.5, note="a spike count is a whole number"),
        error("decoding_vs_interval", [10], {"camkii_on_s": 0.5}, 12, note="the 1 s step is unstable here"),
        error("load_trace_csv", "time,ratio\n", 0, 1, 1.0, note="no rows of numbers"),
        error("load_trace_csv", "0,1\n1,2\n", 0, 1, 0.0, note="time_unit_s must be > 0"),
        error("load_trace_csv", "0,1\n1,2\n", 1.5, 1, 1.0, note="a column is a whole number"),
        error("load_trace_csv", "0,1\n1,2\n", -1, 1, 1.0, note="a column is >= 0"),
    ]


if __name__ == "__main__":
    write("presets", "The human and mouse presets and the sperm beat values.", presets(), EXACT)
    write("spikes", "spike_times, with SplitMix64 jitter, bit for bit.", spikes(), EXACT)
    write("calcium", "calcium_trace against egg_models.py.", calcium())
    write("zinc", "zinc_sparks against egg_models.py.", zinc(), EXACT)
    write("camkii", "camkii_decoder (explicit Euler) and activation_events against egg_models.py.", camkii())
    write("decoding", "decoding_vs_interval against egg_models.py.", decoding())
    write("traces", "load_trace_csv (CSV text) against egg_models.py's reader.", traces(), EXACT)
    write("errors", "Invalid input is rejected with an error in every binding.", errors())
