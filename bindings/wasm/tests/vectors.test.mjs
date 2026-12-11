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

test("the key-keeping stage gives back the input at rate 1 and keeps the length", () => {
  const x = Float64Array.from({ length: 2 * 4000 }, (_, i) => Math.sin(i * 0.11) * 0.4);
  const y = impl.key_lock(x, 2, 8000, 1);
  assert.ok(y instanceof Float64Array && y.length === x.length);
  assert.ok(y.every((v, i) => Math.abs(v - x[i]) < 1e-6));
  assert.equal(impl.key_lock(x, 2, 8000, 1.25).length, 2 * 3200);
  const [start, ahead, change] = impl.key_lock_timing(48000, 1.08);
  assert.ok(start === 2048 && ahead > start && change % 256 === 0);
  assert.throws(() => impl.key_lock(x, 2, 8000, 2.5), /KEYLOCK_MAX_RATE/);
  assert.throws(() => impl.key_lock(x, 1.5, 8000, 1), /channels must be a whole number/);
});

test("the effects keep time and pass the input at rest", () => {
  const x = new Float64Array(3 * 6000 + 1);
  x[0] = 1;
  const y = impl.echo(x, 1, 48000, 120, 0.25, 1);
  assert.ok(y instanceof Float64Array);
  assert.deepEqual([...y.keys()].filter((i) => y[i] !== 0), [0, 6000, 12000, 18000]);
  assert.equal(impl.echo_delay(0.75, 128, 48000), 16875);
  assert.equal(impl.echo_repeats(0.6, -90), 21);
  const z = Float64Array.from({ length: 1600 }, (_, i) => Math.sin(i * 0.3) * 0.5);
  for (const effect of ["echo", "reverb", "flanger"]) assert.deepEqual(impl.fx_unit(z, 2, 8000, effect, 120, 0.5, 0), z);
  assert.throws(() => impl.fx_unit(z, 2, 8000, "chorus", 120, 0.5, 0.5), /effect/);
  assert.throws(() => impl.echo(z, 2.5, 8000, 120, 0.5, 0.5), /channels must be a whole number/);
});
