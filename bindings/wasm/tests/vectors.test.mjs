// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
// The shared golden vectors, checked against the WebAssembly build.

import assert from "node:assert/strict";
import { createRequire } from "node:module";
import { test } from "node:test";
import { checkDir } from "golden-vectors";

const impl = createRequire(import.meta.url)("../pkg/node/egg_activation_models_wasm.js");

test("golden vectors", () => {
  assert.ok(checkDir(new URL("../../../vectors/", import.meta.url), impl) > 0);
});

test("parameters are undefined, null, a preset name or an object", () => {
  const human = Array.from(impl.spike_times());
  for (const p of [null, "human", {}, impl.preset("human")]) assert.deepEqual(Array.from(impl.spike_times(p)), human);
  const mouse = impl.preset("mouse");
  assert.deepEqual(impl.spike_times(mouse), impl.spike_times("mouse"));
  mouse.jitter = 0;
  assert.deepEqual(impl.spike_times(mouse), impl.spike_times({ ...mouse, seed: 99 }));
  assert.throws(() => impl.spike_times({ jitter: 1 }), /^Error: jitter must be/);
  assert.throws(() => impl.spike_times({ duration_h: NaN }), /invalid parameters/);
  assert.throws(() => impl.spike_times({ seed: 10n }), /./);
});

test("the pipeline runs in the browser's numbers", () => {
  const [t, ca, onsets] = impl.calcium_trace("human", 1);
  assert.ok(t instanceof Float64Array && ca instanceof Float64Array && onsets instanceof Float64Array);
  assert.equal(t.length, 21600);
  const [activity, progress] = impl.camkii_decoder(t, ca, "human");
  assert.ok(activity.every((a) => a >= 0 && a <= 1));
  const events = impl.activation_events(t, progress, "human");
  assert.deepEqual(events[0][0], "Cortical granule exocytosis / zona block");
  assert.deepEqual(impl.zinc_sparks("human", onsets), [[60, 0.15]]);
});

test("counts and columns are whole numbers, never truncated", () => {
  for (const n of [2.5, -1, NaN, Infinity, 2 ** 53 + 2]) {
    assert.throws(() => impl.decoding_vs_interval([10], null, n), /^Error: n_spikes must be /, `n = ${n}`);
  }
  assert.throws(() => impl.load_trace_csv("0,1\n1,2\n", 0.5, 1, 1), /^Error: time_col must be /);
  assert.throws(() => impl.spike_times({ seed: 1.5 }), /seed must be a whole number/);
  assert.throws(() => impl.spike_times({ n_zinc_sparks: -1 }), /n_zinc_sparks must be a whole number/);
  assert.throws(() => impl.camkii_decoder([0, 60], [0, 1], null), /^Error: dt must be at most/);
});
