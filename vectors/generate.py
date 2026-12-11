# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
"""Write the golden vectors for mixing-core from independent references.

Nothing here calls the Rust code, and nothing copies its formulas. The references:

* second-order sections: the analogue prototypes N(s)/D(s), with the bilinear
  substitution s = c(z - 1)/(z + 1), c = 1/tan(pi f/sr), expanded as polynomials
  in z in 50-digit arithmetic (mpmath); the crate uses closed-form coefficients;
* the split's magnitudes: the prototypes evaluated directly at s = i c tan(w/2)
  (the image of z = e^{iw}) in 50-digit arithmetic, without any coefficients;
* the split, the EQ and the DJ filter at a fixed setting: scipy.signal.lfilter
  with those coefficients (the crate runs its filter as a trapezoidal
  state-variable filter, which equals the same section from rest);
* the crossfader laws: sin in 50-digit arithmetic, and exact fractions for the cut;
* the limiter: a brute-force transcription of the gain rule (window minimum and
  mean recomputed in full for every frame, sums with math.fsum), where the crate
  keeps a sliding minimum and a running sum;
* the play position: exact fractions (start + n r), and the interpolation from
  the Hermite basis functions in 50-digit arithmetic;
* cents and tempo ratios: 1200 log2 |r| in 50 digits, and exact fractions;
* the effects: beat fractions in exact fractions, echo repeat counts from powers in
  50 digits, the echo by its recurrence written out sample by sample (y = x + a·r,
  line = x + g·r, r = the line D frames back), and, where no reference is needed,
  the input itself at amount 0 and silence for silence.

Run with numpy, scipy and mpmath installed:

    python vectors/generate.py
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy.signal

mp.mp.dps = 50
HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261210)
BUTTERWORTH_Q = 1 / math.sqrt(2)
LOW_MID_HZ, MID_HIGH_HZ = 250.0, 2500.0
COEFF = {"rel": 1e-13, "abs": 1e-15}
SIGNAL = {"rel": 0, "abs": 1e-10}


def write(name: str, description: str, cases: list[dict], tolerance: dict) -> None:
    """One case per line, so that diffs show which cases changed."""
    doc = {"schema": "golden-vectors@1", "description": description, "tolerance": tolerance, "cases": cases}
    head = json.dumps({k: doc[k] for k in ("schema", "description", "tolerance")}, indent=1, ensure_ascii=False)
    body = ",\n".join("  " + json.dumps(c, ensure_ascii=False) for c in cases)
    text = head[:-2] + ',\n "cases": [\n' + body + "\n ]\n}\n"
    assert json.loads(text) == doc
    (HERE / f"{name}.json").write_text(text, encoding="utf-8", newline="\n")  # LF on every platform


def case(claim: str, fn: str, args: list, expected, note: str | None = None, tolerance: dict | None = None) -> dict:
    c = {"claim": claim, "fn": fn, "args": args, "expected": expected}
    if tolerance is not None:
        c["tolerance"] = tolerance
    if note:
        c["note"] = note
    return c


def error(fn: str, args: list, note: str) -> dict:
    return {"claim": "mix:INPUT-VALIDATION", "fn": fn, "args": args, "error": True, "note": note}


def signal(frames: int, channels: int, amp: float = 1.0, rng: np.random.Generator = RNG) -> list[float]:
    return [round(float(v), 6) for v in rng.uniform(-amp, amp, frames * channels)]


# Second-order sections by the bilinear substitution ----------------------------------


def prototype(kind: str, q) -> list:
    """Numerator coefficients of s^2, s, 1 over D(s) = s^2 + s/q + 1."""
    return {"lowpass": [0, 0, 1], "highpass": [1, 0, 0], "allpass": [1, -1 / q, 1]}[kind]


def poly_mul(a: list, b: list) -> list:
    out = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def bilinear(coeffs: list, c) -> list:
    """sum_k coeffs[k] s^(2-k) with s = c (z - 1)/(z + 1), times (z + 1)^2: coefficients of z^2, z, 1."""
    total = [mp.mpf(0)] * 3
    for k, a in enumerate(coeffs):
        power = 2 - k
        term = [mp.mpf(1)]
        for _ in range(power):
            term = poly_mul(term, [c, -c])  # c (z - 1)
        for _ in range(2 - power):
            term = poly_mul(term, [mp.mpf(1), mp.mpf(1)])  # (z + 1)
        total = [t + a * x for t, x in zip(total, term, strict=True)]
    return total


def section(kind: str, sr, f, q) -> list:
    """[b0, b1, b2, a1, a2] in 50-digit arithmetic."""
    q = mp.mpf(q)
    c = 1 / mp.tan(mp.pi * mp.mpf(f) / mp.mpf(sr))
    num = bilinear([mp.mpf(v) for v in prototype(kind, q)], c)
    den = bilinear([mp.mpf(1), 1 / q, mp.mpf(1)], c)
    return [x / den[0] for x in num] + [den[1] / den[0], den[2] / den[0]]


def as_floats(xs) -> list[float]:
    return [float(x) for x in xs]


def coefficient_cases() -> list[dict]:
    cases = []
    for sr, f, q in [
        (48000, 250, BUTTERWORTH_Q),
        (48000, 2500, BUTTERWORTH_Q),
        (44100, 250, BUTTERWORTH_Q),
        (44100, 2500, BUTTERWORTH_Q),
        (96000, 250, BUTTERWORTH_Q),
        (8000, 2500, BUTTERWORTH_Q),
        (48000, 20, 4.0),
        (48000, 20000, 0.5),
        (22050, 9922.5, 2.0),
    ]:
        for kind in ("lowpass", "highpass", "allpass"):
            cases.append(
                case("mix:SECTION-COEFFICIENTS", f"{kind}_coefficients", [sr, f, q], as_floats(section(kind, sr, f, q)))
            )
    return cases


# The split's magnitudes from the prototypes --------------------------------------------


def split_magnitudes(sr: int, f: float) -> list[float]:
    """|low|, |mid|, |high|, |sum| with each section evaluated at s = i c tan(w/2)."""
    q = mp.mpf(BUTTERWORTH_Q)
    w = 2 * mp.pi * mp.mpf(f) / sr

    def s_at(fc):
        return 1j * mp.tan(w / 2) / mp.tan(mp.pi * mp.mpf(fc) / sr)

    def h(kind, s):
        n = prototype(kind, q)
        return (n[0] * s**2 + n[1] * s + n[2]) / (s**2 + s / q + 1)

    s1, s2 = s_at(LOW_MID_HZ), s_at(MID_HIGH_HZ)
    low = h("allpass", s2) * h("lowpass", s1) ** 2
    mid = h("lowpass", s2) ** 2 * h("highpass", s1) ** 2
    high = h("highpass", s2) ** 2 * h("highpass", s1) ** 2
    return [float(abs(v)) for v in (low, mid, high, low + mid + high)]


def response_cases() -> list[dict]:
    cases = []
    for sr in (8000, 44100, 48000, 96000):
        for f in (10.0, 50.0, 125.0, 250.0, 500.0, 790.5694150420949, 1000.0, 2500.0, 5000.0, 0.45 * sr):
            if f < sr / 2:
                cases.append(case("mix:SPLIT-RESPONSE", "split_response", [sr, f], split_magnitudes(sr, f)))
    return cases


# Filters through scipy -----------------------------------------------------------------


def run(coeffs: list[float], x: np.ndarray) -> np.ndarray:
    b, a = coeffs[:3], [1.0, *coeffs[3:]]
    return scipy.signal.lfilter(b, a, x)


def split_reference(x: list[float], channels: int, sr: int) -> list[np.ndarray]:
    q = BUTTERWORTH_Q
    lp1, hp1 = as_floats(section("lowpass", sr, LOW_MID_HZ, q)), as_floats(section("highpass", sr, LOW_MID_HZ, q))
    lp2, hp2 = as_floats(section("lowpass", sr, MID_HIGH_HZ, q)), as_floats(section("highpass", sr, MID_HIGH_HZ, q))
    ap2 = as_floats(section("allpass", sr, MID_HIGH_HZ, q))
    xs = np.array(x).reshape(-1, channels)
    bands = [np.zeros_like(xs) for _ in range(3)]
    for c in range(channels):
        v = xs[:, c]
        h = run(hp1, run(hp1, v))
        bands[0][:, c] = run(ap2, run(lp1, run(lp1, v)))
        bands[1][:, c] = run(lp2, run(lp2, h))
        bands[2][:, c] = run(hp2, run(hp2, h))
    return [b.reshape(-1) for b in bands]


def split_cases() -> tuple[list[dict], list[dict]]:
    splits, eqs = [], []
    gain_sets = [([1.0, 1.0, 1.0], [0.0, 1.0, 1.0]), ([1.5, 0.0, 0.25], [0.5011872336272722, 1.0, 0.0])] * 2
    for (frames, channels, sr), sets in zip(
        [(200, 1, 8000), (160, 2, 44100), (300, 1, 48000), (130, 2, 96000)], gain_sets, strict=True
    ):
        x = signal(frames, channels)
        bands = split_reference(x, channels, sr)
        splits.append(case("mix:SPLIT-RESPONSE", "split", [x, channels, sr], [b.tolist() for b in bands]))
        for gains in sets:
            y = sum(g * b for g, b in zip(gains, bands, strict=True))
            claim = "mix:EQ-KILL" if 0.0 in gains else "mix:EQ-UNITY"
            eqs.append(case(claim, "eq", [x, channels, sr, gains], y.tolist()))
    return splits, eqs


FILTER_LOW_HZ, FILTER_HIGH_HZ, FILTER_MAX_FRACTION, FILTER_BLEND, EDGE_MAX_Q = 20.0, 20000.0, 0.45, 0.05, 4.0


def cutoff(k, sr):
    k = mp.mpf(k)
    top = min(mp.mpf(FILTER_HIGH_HZ), FILTER_MAX_FRACTION * mp.mpf(sr))
    return top * (FILTER_LOW_HZ / top) ** (-k) if k <= 0 else FILTER_LOW_HZ * (top / FILTER_LOW_HZ) ** k


def quality(edge):
    q0 = 1 / mp.sqrt(2)
    return q0 * (EDGE_MAX_Q / q0) ** mp.mpf(edge)


def mix(k) -> Fraction:
    return min(Fraction(1), abs(Fraction(k)) / Fraction(FILTER_BLEND))


def filter_cases() -> list[dict]:
    cases = []
    for k, sr in [(-1.0, 48000), (-0.5, 44100), (0.0, 48000), (0.25, 48000), (1.0, 8000), (0.7, 96000)]:
        cases.append(case("mix:FILTER-SIDES", "filter_cutoff", [k, sr], float(cutoff(k, sr))))
    for edge in (0.0, 0.25, 0.5, 1.0):
        cases.append(case("mix:FILTER-SIDES", "filter_q", [edge], float(quality(edge))))
    for k in (-1.0, -0.05, -0.025, 0.0, 0.01, 0.3):
        cases.append(case("mix:FILTER-NEUTRAL", "filter_mix", [k], float(mix(k))))
    for k, edge, channels, sr in [
        (-0.6, 0.0, 1, 48000),
        (-0.2, 0.7, 2, 44100),
        (-0.03, 0.0, 1, 48000),
        (0.0, 0.5, 2, 48000),
        (0.02, 0.3, 1, 44100),
        (0.4, 1.0, 1, 48000),
        (1.0, 0.0, 2, 8000),
    ]:
        x = signal(220, channels)
        xs = np.array(x).reshape(-1, channels)
        if k == 0.0:
            y = xs
        else:
            kind = "lowpass" if k < 0 else "highpass"
            coeffs = as_floats(section(kind, sr, cutoff(k, sr), quality(edge)))
            wet = np.column_stack([run(coeffs, xs[:, c]) for c in range(channels)])
            m = float(mix(k))
            y = (1 - m) * xs + m * wet
        claim = "mix:FILTER-NEUTRAL" if k == 0.0 else "mix:FILTER-SIDES"
        note = "the middle: the input itself" if k == 0.0 else None
        cases.append(case(claim, "dj_filter", [x, channels, sr, k, edge], y.reshape(-1).tolist(), note))
    return cases


# Crossfader laws -------------------------------------------------------------------------


SHARP_CUT_WIDTH = Fraction(1, 16)


def crossfade_cases() -> list[dict]:
    cases = []
    for x in (0.0, 0.1, 0.25, 0.5, 0.7, 0.9375, 1.0, 0.03125, 0.999):
        a, b = mp.sin(mp.pi / 2 * (1 - mp.mpf(x))), mp.sin(mp.pi / 2 * mp.mpf(x))
        cases.append(case("mix:CROSSFADE-CODE", "crossfade_gains", [x, "smooth"], [float(a), float(b)]))
        fx = Fraction(x)
        sa, sb = min(Fraction(1), (1 - fx) / SHARP_CUT_WIDTH), min(Fraction(1), fx / SHARP_CUT_WIDTH)
        cases.append(case("mix:CROSSFADE-CODE", "crossfade_gains", [x, "sharp"], [float(sa), float(sb)]))
    return cases


# The limiter, by brute force ---------------------------------------------------------


def limiter_reference(
    x: list[float], channels: int, sr: int, ceiling_db: float, look_s: float, release_s: float
) -> list[float]:
    c = 10.0 ** (ceiling_db / 20.0)
    look = math.floor(look_s * sr + 0.5)
    r = math.exp(-1.0 / (release_s * sr))
    frames = [x[i : i + channels] for i in range(0, len(x), channels)] + [[0.0] * channels] * look
    req, env, out = [], [], []
    prev = 1.0
    for t, frame in enumerate(frames):
        peak = max(abs(v) for v in frame)
        req.append(c / peak if peak > c else 1.0)
        m = min(req[max(0, t - look) : t + 1])
        up = 1.0 - (1.0 - prev) * r
        # Just below 1 the release step stops moving; with nothing to limit the envelope is then exactly 1.
        prev = 1.0 if m == 1.0 and up == prev else min(m, up)
        env.append(prev)
        window = [env[t - j] if t - j >= 0 else 1.0 for j in range(look + 1)]
        gain = 1.0 if all(v == 1.0 for v in window) else min(1.0, math.fsum(window) / (look + 1))
        delayed = frames[t - look] if t >= look else [0.0] * channels
        out.extend(max(-c, min(c, v * gain)) for v in delayed)
    return out[look * channels :]


def limiter_cases() -> list[dict]:
    cases = []
    for frames, channels, sr, ceiling_db, look_s, release_s, amp in [
        (240, 1, 8000, 0.0, 0.002, 0.01, 3.0),
        (200, 2, 8000, -1.0, 0.001, 0.02, 2.0),
        (300, 1, 44100, -3.0, 0.0005, 0.005, 1.5),
        (180, 2, 48000, -0.3, 0.0015, 0.05, 0.9),
    ]:
        x = signal(frames, channels, amp)
        if channels == 1:
            x[50] = 9.0
        y = limiter_reference(x, channels, sr, ceiling_db, look_s, release_s)
        claim = "mix:LIMITER-TRANSPARENT" if amp < 10 ** (ceiling_db / 20) else "mix:LIMITER-CEILING"
        cases.append(case(claim, "limit", [x, channels, sr, ceiling_db, look_s, release_s], y))
    # A loud burst, then quiet input: once the release is over the output is the input, bit for bit.
    # Its own generator, so that the other files' random signals stay as they were.
    burst = np.random.default_rng(2026121002)
    x = signal(30, 1, 3.0, burst) + signal(370, 1, 0.5, burst)
    args = [x, 1, 8000, -1.0, 0.001, 0.001]
    y = limiter_reference(*args)
    exact = next(i for i in range(len(x)) if y[i:] == x[i:])
    assert 30 < exact < len(x) - 50, exact
    note = f"a loud burst, then quiet input: from frame {exact} on the output is the input, bit for bit"
    cases.append(case("mix:LIMITER-TRANSPARENT", "limit", args, y, note))
    for sr, look_s, frames in [(48000, 0.0015, 72), (44100, 0.005, 221), (8000, 0.1, 800)]:
        cases.append(case("mix:LIMITER-CEILING", "limiter_latency", [sr, look_s], frames))
    return cases


# Speed change ----------------------------------------------------------------------------


def interpolate(track: list[float], channels: int, pos: Fraction, c: int, kind: str):
    whole = math.floor(pos)
    t = mp.mpf(pos.numerator) / pos.denominator - whole
    frames = len(track) // channels

    def y(i):
        return mp.mpf(track[i * channels + c]) if 0 <= i < frames else mp.mpf(0)

    y0, y1 = y(whole), y(whole + 1)
    if kind == "linear":
        return y0 + t * (y1 - y0)
    m0, m1 = (y1 - y(whole - 1)) / 2, (y(whole + 2) - y0) / 2  # Catmull-Rom tangents
    h00, h10 = 2 * t**3 - 3 * t**2 + 1, t**3 - 2 * t**2 + t
    h01, h11 = -2 * t**3 + 3 * t**2, t**3 - t**2
    return h00 * y0 + h10 * m0 + h01 * y1 + h11 * m1


def play_cases() -> list[dict]:
    cases = []
    for channels, start, rate, frames, kind in [
        (1, 10.0, 1.0, 40, "cubic"),
        (1, 3.25, 1.08, 120, "cubic"),
        (2, 50.5, 0.92, 100, "cubic"),
        (1, 150.0, -1.5, 110, "cubic"),
        (1, -5.75, 0.6180339887498949, 60, "linear"),
        (2, 20.125, 1.04, 80, "linear"),
        (1, 190.0, 2.5, 30, "cubic"),
    ]:
        track = signal(200, channels)
        s, r = Fraction(start), Fraction(rate)
        out = [float(interpolate(track, channels, s + n * r, c, kind)) for n in range(frames) for c in range(channels)]
        cases.append(case("mix:SPEED-INTERPOLATION", "play", [track, channels, start, rate, frames, kind], out))
    for start, rates, lengths in [
        (0.25, [1.0], [48000]),
        (12.5, [1.08], [1000003]),
        (-3.0, [0.92, 1.04, -2.0], [4410, 17, 99991]),
        (1e6 + 0.375, [1.0000001, 0.9999999], [10000000, 10000000]),
        (7.0, [0.0, 0.5, 3.0], [100, 3, 1]),
        (100.0, [1.0 / 3.0, 0.1], [3000000, 7]),
    ]:
        exact = Fraction(start) + sum(n * Fraction(r) for r, n in zip(rates, lengths, strict=True))
        whole = math.floor(exact)
        margin = sum(2.0**-52 * (abs(n * r) + 1.0) for r, n in zip(rates, lengths, strict=True))
        frac = exact - whole
        assert margin < float(frac) < 1 - margin, "too close to a whole frame for a fair comparison"
        cases.append(
            case(
                "mix:SPEED-POSITION",
                "position_after",
                [start, rates, lengths],
                [whole, float(frac)],
                tolerance={"rel": 0, "abs": margin},
                note="tolerance: the stated margin, the sum of 2^-52 (|n r| + 1) over the segments",
            )
        )
    for r in (1.08, 0.92, 2.0, 0.5, 1.0, -1.0, 1.0594630943592953, 1e-3):
        cases.append(case("mix:RATE-PITCH-TEMPO", "rate_to_cents", [r], float(1200 * mp.log(abs(mp.mpf(r)), 2))))
    for track_bpm, target_bpm in [(120.0, 126.0), (128.0, 124.0), (174.0, 87.0), (98.5, 100.0)]:
        cases.append(
            case(
                "mix:RATE-PITCH-TEMPO",
                "rate_for_bpm",
                [track_bpm, target_bpm],
                float(Fraction(target_bpm) / Fraction(track_bpm)),
            )
        )
    return cases


def error_cases() -> list[dict]:
    x = [0.1, 0.2, 0.3, 0.4]
    return [
        error("lowpass_coefficients", [48000, 24000, 0.7], "the cutoff at the Nyquist frequency"),
        error("highpass_coefficients", [48000, 1000, 0], "a quality factor of 0"),
        error("allpass_coefficients", [48000, -5, 0.7], "a negative cutoff"),
        error("split_response", [48000, 0], "a frequency of 0"),
        error("split_response", [4000, 100], "a sample rate below MIN_SR"),
        error("split", [[0.1, 0.2, 0.3], 2, 48000], "not a whole number of frames"),
        error("split", [x, 0, 48000], "no channels"),
        error("eq", [x, 1, 48000, [1.0, 1.0]], "two gains instead of three"),
        error("eq", [x, 1, 48000, [1.0, -1.0, 1.0]], "a negative gain"),
        error("dj_filter", [x, 1, 48000, 1.5, 0.0], "the control beyond +1"),
        error("dj_filter", [x, 1, 48000, 0.5, -0.1], "a negative Edge"),
        error("filter_cutoff", [-1.2, 48000], "the control beyond -1"),
        error("filter_q", [2.0], "Edge above 1"),
        error("filter_mix", [1.01], "the control beyond +1"),
        error("crossfade_gains", [1.5, "smooth"], "the fader beyond the B end"),
        error("crossfade_gains", [0.5, "linear"], "an unknown curve"),
        error("limit", [x, 1, 48000, 1.0, 0.001, 0.05], "a ceiling above full scale"),
        error("limit", [x, 1, 48000, 0.0, 0.2, 0.05], "a look-ahead above MAX_LOOKAHEAD_SECONDS"),
        error("limit", [x, 1, 48000, 0.0, 0.001, 0.0], "a release time of 0"),
        error("limit", [x, 1, 48000, 0.0, 0.001, 10.5], "a release time above MAX_RELEASE_SECONDS"),
        error("limiter_latency", [48000, 0.00001], "a look-ahead of less than one frame"),
        error("play", [x, 1, 0.0, 1.0, 4, "sinc"], "an unknown interpolation"),
        error("play", [x, 1, 1e300, 1.0, 4, "cubic"], "a start beyond MAX_POSITION"),
        error("play", [x, 1, 0.0, 1e7, 4, "cubic"], "a rate above 1e6"),
        error("position_after", [0.0, [1.0, 1.0], [5]], "rates and frames differ in length"),
        error("rate_to_cents", [0.0], "a stopped deck has no pitch"),
        error("rate_for_bpm", [0.0, 120.0], "a tempo of 0"),
        error("rate_for_bpm", [120.0, -1.0], "a negative tempo"),
    ]


def keylock_cases() -> list[dict]:
    """The key-keeping stage where the answer needs no reference: at rate 1 the output is the
    input itself, and silence stays silence at any rate, round(frames / rate) frames long.
    Its own random numbers, so that the other files do not change."""
    rng = np.random.default_rng(20261211)
    cases = []
    for frames, channels, sr in [(300, 1, 8000), (400, 2, 8000), (250, 2, 16000), (200, 2, 44100)]:
        x = signal(frames, channels, 0.5, rng)
        cases.append(case("mix:KEYLOCK-IDENTITY", "key_lock", [x, channels, sr, 1.0], x, f"{sr} Hz, rate 1: the input"))
    for rate in [0.5, 0.92, 1.08, 2.0]:
        frames = 300
        out = round(frames / rate)
        cases.append(
            case(
                "mix:KEYLOCK-TIMING",
                "key_lock",
                [[0.0] * (2 * frames), 2, 8000, rate],
                [0.0] * (2 * out),
                f"silence at rate {rate}: round({frames} / {rate}) = {out} frames",
            )
        )
    return cases


def keylock_errors() -> list[dict]:
    x = [0.1, -0.2, 0.3, -0.4]
    return [
        error("key_lock", [x, 2, 8000, 0.4], "a rate below KEYLOCK_MIN_RATE"),
        error("key_lock", [x, 2, 8000, 2.5], "a rate above KEYLOCK_MAX_RATE"),
        error("key_lock", [x, 2, 4000, 1.0], "a sample rate below MIN_SR"),
        error("key_lock", [x, 2, 400000, 1.0], "a sample rate above KEYLOCK_MAX_SR"),
        error("key_lock", [x[:3], 2, 8000, 1.0], "not a whole number of frames"),
        error("key_lock", [x, 0, 8000, 1.0], "no channels"),
        error("key_lock_timing", [48000, 0.3], "a rate below KEYLOCK_MIN_RATE"),
    ]


def fx_cases() -> list[dict]:
    """The effects unit. Its own random numbers, so that the other files do not change."""
    rng = np.random.default_rng(20261212)
    cases = []
    times = [0.25, 0.5, 0.75, 1.0, 2.0]
    for sr, bpm in [(48000, 100.0), (48000, 120.0), (48000, 128.0), (44100, 120.0), (48000, 124.0), (96000, 174.3)]:
        for beats in times:
            exact = Fraction(beats) * 60 * sr / Fraction(bpm)
            cases.append(
                case("mix:ECHO-TIME", "beat_frames", [beats, bpm, sr], float(exact), f"{beats} x 60 x {sr} / {bpm}")
            )
            nearest = math.floor(exact + Fraction(1, 2))
            cases.append(case("mix:ECHO-TIME", "echo_delay", [beats, bpm, sr], nearest, "the nearest whole frame"))
    for g, db in [(0.6, -90.0), (0.3, -90.0), (0.6, -60.0), (0.95, -90.0), (0.12, -6.0), (0.0, -90.0)]:
        if g == 0:
            k = 1
        else:
            k = 1
            while mp.power(mp.mpf(g), k) > mp.power(10, mp.mpf(db) / 20):
                k += 1
        cases.append(
            case("mix:ECHO-DECAY-CODE", "echo_repeats", [g, db], k, f"the smallest k with {g}^k <= 10^({db}/20)")
        )
    # The echo by its recurrence: r(n) = line(n - D), line(n) = x(n) + g r(n), y(n) = x(n) + a r(n).
    for sr, bpm, beats, amount, channels, frames in [
        (8000, 120.0, 0.25, 1.0, 1, 4200),
        (8000, 128.0, 0.25, 0.7, 2, 2100),
        (8000, 300.0, 0.0625, 0.5, 1, 900),
    ]:
        d = math.floor(Fraction(beats) * 60 * sr / Fraction(bpm) + Fraction(1, 2))
        g = 0.6 * amount
        for kind in ["impulse", "noise"]:
            if kind == "impulse":
                x = [0.0] * (frames * channels)
                x[:channels] = [1.0] * channels
            else:
                x = signal(frames, channels, 0.8, rng)
            line = [0.0] * len(x)
            y = []
            for n in range(frames):
                for c in range(channels):
                    r = line[(n - d) * channels + c] if n >= d else 0.0
                    line[n * channels + c] = x[n * channels + c] + g * r
                    y.append(x[n * channels + c] + amount * r)
            cases.append(
                case(
                    "mix:ECHO-TIME",
                    "echo",
                    [x, channels, sr, bpm, beats, amount],
                    y,
                    f"{kind}, D = {d} frames, feedback {g:g}",
                )
            )
    for effect in ["echo", "reverb", "flanger"]:
        x = signal(500, 2, 0.8, rng)
        cases.append(
            case("mix:FX-REST", "fx_unit", [x, 2, 8000, effect, 126.0, 0.5, 0.0], x, f"{effect} at amount 0: the input")
        )
        cases.append(
            case(
                "mix:FX-REST",
                effect,
                [[0.0] * 600, 2, 8000, 90.0, 2.0, 1.0],
                [0.0] * 600,
                f"{effect}: silence for silence",
            )
        )
    return cases


def fx_errors() -> list[dict]:
    x = [0.1, -0.2, 0.3, -0.4]
    return [
        error("echo", [x, 2, 48000, 120.0, 3.0, 0.5], "a time above FX_MAX_BEATS"),
        error("echo", [x, 2, 48000, 120.0, 0.01, 0.5], "a time below FX_MIN_BEATS"),
        error("reverb", [x, 2, 48000, 20.0, 1.0, 0.5], "a tempo below FX_MIN_BPM"),
        error("flanger", [x, 2, 48000, 400.0, 1.0, 0.5], "a tempo above FX_MAX_BPM"),
        error("echo", [x, 2, 48000, 120.0, 1.0, 1.5], "an amount above 1"),
        error("echo", [x, 4, 48000, 120.0, 1.0, 0.5], "four channels (the effects take one or two)"),
        error("echo", [x[:3], 2, 48000, 120.0, 1.0, 0.5], "not a whole number of frames"),
        error("fx_unit", [x, 2, 48000, "chorus", 120.0, 1.0, 0.5], "an unknown effect"),
        error("fx_unit", [x, 2, 400000, "echo", 120.0, 1.0, 0.5], "a sample rate above FX_MAX_SR"),
        error("beat_frames", [1.0, 0.0, 48000], "a tempo of 0"),
        error("echo_delay", [0.5, 120.0, 4000], "a sample rate below MIN_SR"),
        error("echo_repeats", [1.0, -90.0], "a feedback of 1"),
        error("echo_repeats", [0.5, 0.0], "0 dB"),
    ]


if __name__ == "__main__":
    splits, eqs = split_cases()
    write(
        "sections",
        "Second-order section coefficients (bilinear substitution, mpmath, 50 digits).",
        coefficient_cases(),
        COEFF,
    )
    write(
        "split",
        "Split magnitudes (prototypes at s = i c tan(w/2), mpmath) and the split itself (scipy lfilter).",
        response_cases() + splits,
        SIGNAL,
    )
    write("eq", "The three-band EQ: band gains times the scipy split, summed.", eqs, SIGNAL)
    write(
        "filter",
        "The DJ filter's control mapping (mpmath) and output at fixed settings (scipy lfilter).",
        filter_cases(),
        SIGNAL,
    )
    write(
        "crossfade",
        "Crossfader gains (mpmath sin; exact fractions for the cut).",
        crossfade_cases(),
        {"rel": 0, "abs": 1e-15},
    )
    write(
        "limiter",
        "The limiter by brute force (window minimum and mean recomputed for every frame).",
        limiter_cases(),
        {"rel": 0, "abs": 1e-12},
    )
    write(
        "speed",
        "Play positions in exact fractions, Hermite interpolation in mpmath, cents and tempo ratios.",
        play_cases(),
        {"rel": 1e-15, "abs": 1e-12},
    )
    write(
        "keylock",
        "The key-keeping stage where the answer needs no reference: the input at rate 1, silence at any rate.",
        keylock_cases(),
        {"rel": 0, "abs": 1e-6},
    )
    write(
        "fx",
        "The effects: beat fractions (exact fractions), echo repeat counts (mpmath), the echo by its recurrence,"
        " and the input at amount 0.",
        fx_cases(),
        {"rel": 0, "abs": 1e-12},
    )
    write(
        "errors",
        "Invalid input is rejected with an error in every binding (the crate's own input rules).",
        error_cases() + keylock_errors() + fx_errors(),
        {"rel": 0, "abs": 0},
    )
