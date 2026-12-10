"""pyTDS.adaptive_params reproduces the brief's aTDS (adaptive.py + calib) when the
pyTDS extensions are off (no max_window, no hypnograms, one system).

Brief pipeline: adaptive_params(signals, window_rule="bartlett", tolerance="fixed",
min_window=61), then calib(p0, pairs) with z=2, 20 rotations per pair, seed 0.
"""
import os
import sys
from itertools import combinations

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
import _brief_reference as BRIEF  # noqa: E402
import pyTDS  # noqa: E402

DATA = os.path.join(os.path.dirname(__file__), "..", "data")


def _brief(X, max_pairs=50, seed=0):
    p0, _ = BRIEF.adaptive_params([X[:, i] for i in range(X.shape[1])], window_rule="bartlett",
                                  tolerance="fixed", min_window=61)
    # calibration pairs chosen as in pyTDS (all pairs, or max_pairs drawn with the seed)
    rng = np.random.default_rng(seed)
    combos = list(combinations(range(X.shape[1]), 2))
    if len(combos) > max_pairs:
        combos = [combos[c] for c in rng.choice(len(combos), max_pairs, replace=False)]
    p, fail = BRIEF.calib(p0, [(X[:, i], X[:, j]) for i, j in combos])
    return p, fail


def _key(p):
    return p.window, p.overlap, p.max_lag, p.tolerance


def _benchmark():
    d = np.loadtxt(os.path.join(DATA, "data-delta.txt"))[:, 1]
    s = np.loadtxt(os.path.join(DATA, "data-sigma.txt"))[:, 1]
    n = min(len(d), len(s))
    return np.column_stack([d[:n], s[:n]])


def test_benchmark_eeg_matches_brief():
    X = _benchmark()
    ref, ref_fail = _brief(X)
    got, info = pyTDS.adaptive_params(X, return_info=True)
    assert _key(got) == _key(ref)
    assert info["calibration_failed"] == ref_fail
    # values the brief's code gives on the delta/sigma benchmark (window not clipped)
    assert _key(got) == (1760, 880, 879, 180)


def _system(kind, n, seed):
    rng = np.random.default_rng(seed)
    t = np.arange(n)
    if kind == "ar":           # AR(1) signals of different memory, window from the Bartlett rule
        out = []
        for phi in (0.6, 0.8, 0.9):
            e = rng.standard_normal(n)
            x = np.zeros(n)
            for k in range(1, n):
                x[k] = phi * x[k - 1] + e[k]
            out.append(x)
        return np.column_stack(out)
    if kind == "rhythm":       # one oscillating signal: max lag capped by its period
        x = np.sin(2 * np.pi * t / 40) + 0.3 * rng.standard_normal(n)
        y = np.roll(x, 5) + 0.5 * rng.standard_normal(n)
        return np.column_stack([x, y, rng.standard_normal(n).cumsum() * 0.05 + rng.standard_normal(n)])
    if kind == "many":         # 11 signals = 55 pairs > 50: calibration pair subsampling
        return rng.standard_normal((n, 11)) + 0.02 * rng.standard_normal((n, 11)).cumsum(0)
    raise ValueError(kind)


@pytest.mark.parametrize("kind,n,seed", [("ar", 6000, 1), ("rhythm", 5000, 2), ("many", 3000, 3)])
def test_synthetic_systems_match_brief(kind, n, seed):
    X = _system(kind, n, seed)
    ref, ref_fail = _brief(X)
    got, info = pyTDS.adaptive_params(X, return_info=True)
    assert _key(got) == _key(ref)
    assert info["calibration_failed"] == ref_fail
