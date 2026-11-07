# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
# SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
"""The shared golden vectors, checked against the Python bindings."""

from array import array
from pathlib import Path

import egg_activation_models as egg
import pytest
from evidence_kernel.vectors import check_dir

VECTORS = Path(__file__).resolve().parents[3] / "vectors"


def test_golden_vectors():
    assert check_dir(VECTORS, egg) > 0


def test_parameters_are_none_a_preset_name_or_a_dict():
    human = egg.spike_times(None)
    assert egg.spike_times("human") == human == egg.spike_times({}) == egg.spike_times(egg.preset("human"))
    mouse = egg.preset("mouse")
    assert egg.spike_times(mouse) == egg.spike_times("mouse")
    mouse["jitter"] = 0.0
    steady = egg.spike_times(mouse)
    assert steady != egg.spike_times("mouse") and steady == egg.spike_times({**mouse, "seed": 99})
    assert egg.PRESET_NAMES == ["human", "mouse"]
    assert (egg.MAX_SAMPLES, egg.MAX_SPIKES) == (2**24, 2**20)


def test_the_pipeline_runs_on_any_sequence():
    t, ca, onsets = egg.calcium_trace("mouse", 2.0)
    activity, progress = egg.camkii_decoder(array("d", t), tuple(ca), "mouse")
    assert (activity, progress) == egg.camkii_decoder(t, ca, "mouse")
    assert all(0.0 <= a <= 1.0 for a in activity) and progress[-1] == pytest.approx(1.0)
    events = egg.activation_events(t, progress, "mouse")
    assert [name for name, _ in events] == [name for name, _ in egg.preset("mouse")["event_thresholds"]]
    assert [time for _, time in events] == sorted(time for _, time in events)
    assert egg.zinc_sparks("mouse", onsets)[0] == (onsets[0] + 60.0, 0.1)


def test_numpy_arrays_are_accepted():
    np = pytest.importorskip("numpy")  # optional: the package itself does not need numpy
    t, ca, _ = egg.calcium_trace("mouse", 2.0)
    assert egg.camkii_decoder(np.array(t), np.array(ca), "mouse") == egg.camkii_decoder(t, ca, "mouse")


def test_defaults_follow_the_toolkit():
    t, ca, _ = egg.calcium_trace("human")
    assert len(t) == 21600 and t[1] == 1.0
    assert egg.decoding_vs_interval([10.0]) == egg.decoding_vs_interval([10.0], None, 12)
    assert egg.load_trace_csv("0,1\n1,3\n") == egg.load_trace_csv("0,1\n1,3\n", 0, 1, 1.0)


@pytest.mark.parametrize(
    ("call", "error", "message"),
    [
        (lambda: egg.spike_times({"jitter": 1.0}), ValueError, "jitter must be"),
        (lambda: egg.spike_times({"durationh": 6}), ValueError, "unknown field"),
        (lambda: egg.spike_times({"seed": 1.5}), ValueError, "seed must be a whole number"),
        (lambda: egg.spike_times({"duration_h": float("nan")}), ValueError, "invalid parameters"),
        (lambda: egg.spike_times(object()), TypeError, "not JSON serializable"),
        (lambda: egg.preset("rabbit"), ValueError, "unknown preset"),
        (lambda: egg.calcium_trace("human", 0.0), ValueError, "dt must be"),
        (lambda: egg.camkii_decoder([0.0, 60.0], [0.0, 1.0]), ValueError, "dt must be at most"),
        (lambda: egg.decoding_vs_interval([10.0], None, 2.5), TypeError, None),
        (lambda: egg.decoding_vs_interval([10.0], None, -1), OverflowError, None),
        (lambda: egg.load_trace_csv("0,1", -1), OverflowError, None),
    ],
)
def test_invalid_input_raises(call, error, message):
    with pytest.raises(error, match=message):
        call()
