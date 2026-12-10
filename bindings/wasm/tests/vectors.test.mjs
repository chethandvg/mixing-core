// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
// The shared golden vectors, checked against the WebAssembly build.

import assert from "node:assert/strict";
import { createRequire } from "node:module";
import { test } from "node:test";
import { checkDir } from "golden-vectors";

const impl = createRequire(import.meta.url)("../pkg/node/mixing_core_wasm.js");

test("golden vectors", () => {
  assert.ok(checkDir(new URL("../../../vectors/", import.meta.url), impl) > 0);
});

test("signals are typed arrays, the middle of the filter is exact, errors throw", () => {
  const x = Float64Array.from({ length: 1000 }, (_, i) => Math.sin(i * 0.37) * 0.8);
  const [low, mid, high] = impl.split(x, 2, 48000);
  assert.ok(low instanceof Float64Array && mid.length === x.length && high.length === x.length);
  assert.deepEqual(impl.dj_filter(x, 2, 48000, 0, 0.5), x);
  const y = impl.limit(x.map((v) => 4 * v), 2, 48000, -1, 0.0015, 0.05);
  assert.ok(y.every((v) => Math.abs(v) <= 10 ** (-1 / 20)));
  assert.deepEqual(Array.from(impl.position_after(0.5, [1.08], [1000])), [1080, 0.5]);
  assert.throws(() => impl.split(x, 2.5, 48000), /channels must be a whole number/);
  assert.throws(() => impl.play(x, 1, 0, 1, -1, "cubic"), /frames must be a whole number/);
  assert.throws(() => impl.crossfade_gains(0.5, "linear"), /curve/);
  assert.throws(() => impl.split_response(4000, 100), /MIN_SR/);
});
