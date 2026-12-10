"""
Tests for the vectorized core (identical to the loop reference), aTDS
(pyTDS.adaptive) and the stage-wise tools (pyTDS.stages).
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

import pyTDS
from pyTDS.params import TDSParams
from pyTDS.core import time_delay_interaction, stable_label
from pyTDS.adaptive import adaptive_params, bartlett_factor, calibrate_tolerance
from pyTDS.stages import (stage_bouts, window_stages, stage_tds, stage_window_cap,
                          stage_matched_surrogate, stage_matched_null)
import _loop_reference as REF


# ── vectorized core == loop reference ────────────────────────────────────────

@pytest.mark.parametrize("seed", range(40))
def test_vectorized_core_identical_to_loop(seed):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(5, 2000))
    L = int(rng.integers(3, 150))
    p = TDSParams(window=L, overlap=int(rng.integers(1, L + 3)),
                  max_lag=int(rng.integers(0, 100)), tolerance=int(rng.integers(0, 4)),
                  window_anchor=["center", "end"][seed % 2],
                  stability_anchor=["center", "any", "end"][(seed // 2) % 3])
    x = rng.standard_normal(n)
    y = np.roll(x, int(rng.integers(-15, 15))) + rng.random() * rng.standard_normal(n)
    if seed % 5 == 0:
        x[: min(n, 300)] = 2.0          # flat stretch -> sentinel
    if seed % 3 == 0:
        x = np.round(x)                 # many ties
    ref = REF.time_delay_interaction(x, y, p)
    new = time_delay_interaction(x, y, p)
    for a, b in zip(ref, new):
        assert np.array_equal(a, b, equal_nan=True)
    assert np.array_equal(REF.stable_label(ref[0], p), stable_label(ref[0], p))


def test_vectorized_core_benchmark_data_identical():
    d = os.path.join(os.path.dirname(__file__), "..", "data")
    x = np.loadtxt(os.path.join(d, "data-delta.txt"))[:, 1]
    y = np.loadtxt(os.path.join(d, "data-sigma.txt"))[:, 1]
    for p in (TDSParams(), TDSParams(stability_anchor="any"), TDSParams(stability_anchor="end")):
        assert pyTDS.tds(x, y, p)["score"] == REF.tds(x, y, p)["score"]


# ── aTDS ─────────────────────────────────────────────────────────────────────

def _ar1(n, phi, rng):
    e = rng.standard_normal(n)
    x = np.empty(n)
    x[0] = e[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i]
    return x


def test_bartlett_factor_white_vs_ar1():
    rng = np.random.default_rng(0)
    assert bartlett_factor(rng.standard_normal(20000)) < 1.5
    # AR(1) phi = 0.9: B >= (1 + phi^2) / (1 - phi^2) ~ 5.3 (plus sampling
    # noise of the ACF summed up to its first zero crossing)
    assert 4.0 < bartlett_factor(_ar1(20000, 0.9, rng)) < 15.0


def test_adaptive_window_follows_time_scale_and_caps():
    rng = np.random.default_rng(1)
    fast = [_ar1(20000, 0.5, rng) for _ in range(2)]
    slow = [_ar1(20000, 0.97, rng) for _ in range(2)]
    pf = adaptive_params(fast, calibrate=False)
    ps = adaptive_params(slow, calibrate=False)
    assert pf.window == 61                      # floor
    assert ps.window > pf.window
    assert ps.overlap == ps.window // 2
    capped = adaptive_params(slow, calibrate=False, max_window=90)
    assert capped.window == 90 and capped.max_lag <= 44
    with pytest.raises(ValueError):
        adaptive_params(slow, calibrate=False, max_window=50, d_max=40)


def test_adaptive_cohort_one_shared_param_set():
    rng = np.random.default_rng(2)
    cohort = [np.column_stack([_ar1(5000, 0.8, rng) for _ in range(3)]) for _ in range(4)]
    p, info = adaptive_params(cohort, return_info=True, n_shifts=5)
    assert info["n_systems"] == 4 and len(info["bartlett_per_system_max"]) == 4
    assert isinstance(p, TDSParams) and 0 <= p.tolerance <= max(1, p.max_lag // 4)


def test_calibrated_tolerance_keeps_chance_score_low():
    rng = np.random.default_rng(3)
    pairs = [(_ar1(6000, 0.9, rng), _ar1(6000, 0.9, rng)) for _ in range(4)]
    p0 = TDSParams(window=120, overlap=60, max_lag=59)
    p, info = calibrate_tolerance(p0, pairs, n_shifts=10)
    assert not info["calibration_failed"]
    assert info["null_by_tolerance"][p.tolerance]["upper"] <= 5.0


def test_tds_adaptive_option_detects_coupling():
    rng = np.random.default_rng(4)
    x = _ar1(8000, 0.9, rng)
    y = np.roll(x, 7) + 0.5 * rng.standard_normal(8000)
    r = pyTDS.tds(x, y, params="adaptive", n_shifts=5)
    assert isinstance(r["params"], TDSParams)
    assert r["score"] > 50
    assert np.median(r["stable_taus"]) == -7
    m = pyTDS.tds_matrix(np.column_stack([x, y]), params="adaptive", n_shifts=5)
    assert m[0, 1] == pytest.approx(r["score"])


# ── stage tools ──────────────────────────────────────────────────────────────

def test_stage_bouts_and_window_stages():
    st = np.array([0] * 100 + [1] * 50 + [-1] * 10 + [1] * 40)
    assert stage_bouts(st) == [(0, 0, 100), (1, 100, 50), (-1, 150, 10), (1, 160, 40)]
    p = TDSParams(window=20, overlap=10)
    ws = window_stages(st, p, purity=0.8)
    assert ws[0] == 0 and ws[10] == 1 and ws[14] == -1   # window at 140 spans stage 1 + unscored


def test_stage_tds_separates_coupled_stage():
    rng = np.random.default_rng(5)
    n = 6000
    x = rng.standard_normal(n)
    y = rng.standard_normal(n)
    st = np.repeat([1, 2], n // 2)
    y[: n // 2] = np.roll(x, 3)[: n // 2] + 0.3 * rng.standard_normal(n // 2)
    s = stage_tds(x, y, st, TDSParams(), codes=(1, 2))
    assert s[0] > 80 and s[1] < 20


def test_stage_window_cap_from_bouts():
    # stage 1 bouts of 300 s, stage 2 bouts of 90 s
    h = np.concatenate([np.full(300, 1), np.full(90, 2)] * 10)
    cap = stage_window_cap([h], codes=(1, 2))
    span = cap + 4 * (cap // 2)
    assert span <= 90 < (cap + 1) + 4 * ((cap + 1) // 2)


def test_stage_matched_surrogate_matches_stage_of_a():
    rng = np.random.default_rng(6)
    hb = np.repeat([0, 1, 2, 3], 500)
    yb = hb.astype(float) * 10 + rng.random(len(hb))      # value encodes b's stage
    ha = np.concatenate([np.full(300, 2), np.full(700, 1), np.full(200, 3), np.full(100, 0)])
    ys, missing = stage_matched_surrogate(yb, hb, ha, rng)
    assert not missing and len(ys) == len(ha)
    assert np.array_equal(np.floor(ys / 10), ha)        # same stage at every sample
    ys2, missing2 = stage_matched_surrogate(yb[:1000], hb[:1000], ha, rng)
    assert missing2 == {2, 3}


def test_stage_matched_null_is_low_for_independent_subjects():
    rng = np.random.default_rng(7)
    systems, hyps = [], []
    for _ in range(4):
        s = rng.standard_normal(3000)
        systems.append(np.column_stack([s, np.roll(s, 2) + 0.3 * rng.standard_normal(3000)]))
        hyps.append(np.repeat([1, 2], 1500))
    null = stage_matched_null(systems, hyps, TDSParams(), n_draws=6, codes=(1, 2))
    real = pyTDS.stage_tds_matrix(systems[0], hyps[0], TDSParams(), codes=(1, 2))
    assert null.shape == (1, 6, 2)
    assert np.nanmax(null) < 30 < real.min()


def test_within_bout_bartlett_ignores_stage_cycling():
    rng = np.random.default_rng(8)
    st = np.repeat(np.tile([1, 2], 10), 600)              # 20 bouts of 10 min
    x = (st * 3.0) + rng.standard_normal(len(st))           # level jumps with the stage
    from pyTDS.adaptive import bout_bartlett_factor
    assert bartlett_factor(x) > 20                         # whole night: stage cycling
    assert bout_bartlett_factor(x, st) < 2                 # inside bouts: white noise
    p = adaptive_params([x, x[::-1].copy()], hypnograms=st, calibrate=False)
    assert p.window == 61


def test_stage_scores_tested_excludes_untested_windows():
    from pyTDS.stages import stage_scores
    labels = np.array([0, 1, 1, 1, 0])
    ws = np.array([1, 1, 1, 1, 1])
    assert stage_scores(labels, ws, [1])[0] == pytest.approx(60.0)
    tested = np.array([False, True, True, True, False])
    assert stage_scores(labels, ws, [1], tested=tested)[0] == pytest.approx(100.0)
    # too few tested windows -> NaN
    tested = np.array([False, True, True, False, False])
    assert np.isnan(stage_scores(labels, ws, [1], tested=tested)[0])
