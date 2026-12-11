# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
"""The shared golden vectors, checked against the Python bindings."""

from pathlib import Path

import mixing_core as mc
import numpy as np
import pytest
from evidence_kernel.vectors import check_dir

VECTORS = Path(__file__).resolve().parents[3] / "vectors"


def plain(value):
    """numpy arrays and tuples as lists, for the vector comparison."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, tuple):
        return [plain(v) for v in value]
    return value


def by_name(module):
    """Every public function of `module`, under its own name, returning plain values."""

    def wrap(fn):
        return lambda *args: plain(fn(*args))

    return {name: wrap(fn) for name, fn in vars(module).items() if callable(fn) and not name.startswith("_")}


def test_golden_vectors():
    assert check_dir(VECTORS, by_name(mc)) > 0


def test_signals_are_numpy_arrays_and_the_middle_is_exact():
    rng = np.random.default_rng(1)
    x = rng.uniform(-1, 1, 2 * 500)
    low, mid, high = mc.split(x, 2, 48000)
    assert all(isinstance(b, np.ndarray) and b.dtype == np.float64 and b.shape == x.shape for b in (low, mid, high))
    assert np.array_equal(mc.eq(x, 2, 48000, [1.0, 1.0, 1.0]), low + mid + high)
    assert np.array_equal(mc.dj_filter(x, 2, 48000, 0.0, 0.7), x)
    assert np.array_equal(mc.dj_filter(x.tolist(), 2, 48000, -0.4, 0.0), mc.dj_filter(x, 2, 48000, -0.4, 0.0))
    y = mc.limit(4 * x, 2, 48000, -1.0, mc.LOOKAHEAD_SECONDS, mc.RELEASE_SECONDS)
    assert np.max(np.abs(y)) <= 10 ** (-1 / 20)
    assert mc.position_after(0.5, [1.08], [1000]) == (1080, 0.5)
    assert (mc.BLOCK_FRAMES, mc.LOW_MID_HZ, mc.MID_HIGH_HZ, mc.FLUSH_BELOW) == (128, 250.0, 2500.0, 1e-30)
    assert (mc.MAX_RELEASE_SECONDS, mc.MIN_BAND_GAIN) == (10.0, 1e-15)
    assert np.array_equal(mc.eq(x, 2, 48000, [1.0, 1e-300, 1.0]), mc.eq(x, 2, 48000, [1.0, 0.0, 1.0]))


def test_key_lock_keeps_length_and_gives_back_the_input_at_rate_one():
    rng = np.random.default_rng(2)
    x = rng.uniform(-0.5, 0.5, 2 * 4000)
    y = mc.key_lock(x, 2, 8000, 1.0)
    assert isinstance(y, np.ndarray) and y.dtype == np.float64 and y.shape == x.shape
    assert np.max(np.abs(y - x)) < 1e-6
    assert mc.key_lock(x, 2, 8000, 1.25).shape == (2 * 3200,)
    start, ahead, change = mc.key_lock_timing(48000, 1.08)
    assert start == 2048 and ahead > start and change % 256 == 0
    assert (mc.KEYLOCK_MIN_RATE, mc.KEYLOCK_MAX_RATE, mc.KEYLOCK_MAX_SR) == (0.5, 2.0, 384000)
    with pytest.raises(ValueError, match="KEYLOCK_MAX_RATE"):
        mc.key_lock(x, 2, 8000, 2.5)


def test_effects_keep_time_and_pass_the_input_at_rest():
    x = np.zeros(3 * 6000 + 1)
    x[0] = 1.0
    y = mc.echo(x, 1, 48000, 120.0, 0.25, 1.0)
    assert isinstance(y, np.ndarray) and np.flatnonzero(y).tolist() == [0, 6000, 12000, 18000]
    assert mc.echo_delay(0.75, 128.0, 48000) == 16875 and mc.beat_frames(0.25, 128.0, 48000) == 5625.0
    assert mc.echo_repeats(mc.ECHO_FEEDBACK, -90.0) == 21
    rng = np.random.default_rng(3)
    z = rng.uniform(-0.5, 0.5, 2 * 800)
    for effect in ("echo", "reverb", "flanger"):
        assert np.array_equal(mc.fx_unit(z, 2, 8000, effect, 120.0, 0.5, 0.0), z)
    assert (mc.FX_TIMES, mc.FX_MIN_BPM, mc.FX_MAX_BPM) == ([0.25, 0.5, 0.75, 1.0, 2.0], 40.0, 300.0)
    with pytest.raises(ValueError, match="effect"):
        mc.fx_unit(z, 2, 8000, "chorus", 120.0, 0.5, 0.5)


def test_errors():
    with pytest.raises(ValueError, match="curve"):
        mc.crossfade_gains(0.5, "linear")
    with pytest.raises(ValueError, match="whole number of frames"):
        mc.split([0.1, 0.2, 0.3], 2, 48000)
    with pytest.raises(ValueError, match="MIN_SR"):
        mc.split_response(4000, 100.0)
    with pytest.raises(OverflowError):
        mc.limiter_latency(-48000, 0.001)
    with pytest.raises(TypeError):
        mc.play([0.0, 0.1], 1, 0.0, 1.0, 2.5, "cubic")
    with pytest.raises(ValueError):
        mc.dj_filter([0.1, float("nan")], 1, 48000, float("nan"), 0.0)
