"""
Tests for pyTDS.core — includes the default and centred-rule benchmarks on Ronny's original data.
"""

import numpy as np
import pytest
import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from pyTDS.params import TDSParams
from pyTDS.utils import zscore, pbc_xcorr
from pyTDS.core import time_delay_interaction, stable_label, tds_score, tds
from pyTDS.core import tested_mask as _tested_mask


# ── Utility tests ──────────────────────────────────────────────────────────────

def test_zscore_basic():
    x = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    z = zscore(x)
    assert abs(np.mean(z)) < 1e-10
    assert abs(np.std(z) - 1.0) < 1e-10

def test_zscore_flat():
    x = np.ones(60)
    z = zscore(x)
    assert np.all(z == 0)

def test_pbc_xcorr_identical_signals():
    """Identical signals → peak at lag 0."""
    rng = np.random.default_rng(42)
    seg = zscore(rng.standard_normal(60))
    lags, C = pbc_xcorr(seg, seg, max_lag=30)
    assert lags[np.argmax(np.abs(C))] == 0

def test_pbc_xcorr_known_shift():
    """
    np.roll(base, 5) delays signal 2 by 5 steps (s1 leads s2 by 5).
    With the formula C[k] = sum_i s1[(i+k)%N] * s2[i], the peak is at k = -5:
    you need to ADVANCE s1 by 5 (shift left) to align with s2.
    τ₀ < 0  → s1 leads s2.
    τ₀ > 0  → s2 leads s1.
    """
    rng = np.random.default_rng(0)
    base = zscore(rng.standard_normal(60))
    shift = 5
    shifted = np.roll(base, shift)   # s2 is s1 delayed by 5 → s1 leads s2
    lags, C = pbc_xcorr(base, shifted, max_lag=30)
    detected = lags[np.argmax(np.abs(C))]
    assert detected == -shift, f"Expected lag {-shift} (s1 leads s2), got {detected}"

def test_pbc_xcorr_returns_correct_shape():
    # N=60, max_lag=30: aliasing caps the effective max lag at
    # (60 - 1) // 2 == 29, so lags run -29 .. +29 (length 59), not -30..+30.
    seg = zscore(np.random.randn(60))
    lags, C = pbc_xcorr(seg, seg, max_lag=30)
    assert len(lags) == 59   # -29 .. +29
    assert len(C) == 59


def test_pbc_xcorr_aliasing_limits_lags_even_n():
    """N=60, max_lag=30: returned lags are -29..29, no duplicates."""
    rng = np.random.default_rng(1)
    seg1 = zscore(rng.standard_normal(60))
    seg2 = zscore(rng.standard_normal(60))
    lags, C = pbc_xcorr(seg1, seg2, max_lag=30)
    assert list(lags) == list(range(-29, 30))
    assert len(set(lags.tolist())) == len(lags)


def test_pbc_xcorr_aliasing_limits_lags_odd_n():
    """N=61, max_lag=30: returned lags are -30..30 (no aliasing for odd N)."""
    rng = np.random.default_rng(2)
    seg1 = zscore(rng.standard_normal(61))
    seg2 = zscore(rng.standard_normal(61))
    lags, C = pbc_xcorr(seg1, seg2, max_lag=30)
    assert list(lags) == list(range(-30, 31))
    assert len(set(lags.tolist())) == len(lags)


def test_pbc_xcorr_swap_reverses_C():
    """pbc_xcorr(b, a) equals pbc_xcorr(a, b) with C reversed."""
    rng = np.random.default_rng(3)
    seg1 = zscore(rng.standard_normal(60))
    seg2 = zscore(rng.standard_normal(60))
    lags_ab, C_ab = pbc_xcorr(seg1, seg2, max_lag=30)
    lags_ba, C_ba = pbc_xcorr(seg2, seg1, max_lag=30)
    assert list(lags_ab) == list(lags_ba)
    assert np.allclose(C_ba, C_ab[::-1])


# ── Core algorithm tests ───────────────────────────────────────────────────────

def test_time_delay_interaction_output_shape():
    rng = np.random.default_rng(1)
    N = 300
    s1 = rng.standard_normal(N)
    s2 = rng.standard_normal(N)
    params = TDSParams(window=60, overlap=30)
    tau, t_vec, cmax = time_delay_interaction(s1, s2, params)
    assert len(tau) == len(t_vec) == len(cmax)
    assert len(tau) > 0

def test_stable_label_all_stable():
    """Constant delay series → all stable."""
    tau = np.zeros(50, dtype=float)   # delay always 0
    stbl = stable_label(tau, TDSParams(stability_anchor="any"))
    assert np.mean(stbl) > 0.8        # most should be labelled stable
    assert np.all(stable_label(tau)[2:-2] == 1)

def test_stable_label_all_unstable():
    """Rapidly alternating delays → should be mostly unstable."""
    rng = np.random.default_rng(7)
    tau = rng.integers(-30, 30, size=100).astype(float)
    stbl = stable_label(tau)
    assert np.mean(stbl) < 0.5

def test_tds_score_range():
    stbl = np.array([1, 0, 1, 1, 0, 1])
    score = tds_score(stbl)
    assert 0.0 <= score <= 100.0

def test_tds_score_full_stable():
    assert tds_score(np.ones(100, dtype=int)) == 100.0

def test_tds_score_full_unstable():
    assert tds_score(np.zeros(100, dtype=int)) == 0.0

def test_tds_dict_keys():
    rng = np.random.default_rng(3)
    s1, s2 = rng.standard_normal(300), rng.standard_normal(300)
    result = tds(s1, s2)
    assert set(result.keys()) == {"score", "tau", "t_vec", "cmax", "stbl_lbl", "stable_taus", "tested"}
    assert 0.0 <= result["score"] <= 100.0

def test_tds_params_configurable():
    """Different params give different (but valid) results."""
    rng = np.random.default_rng(5)
    s1, s2 = rng.standard_normal(600), rng.standard_normal(600)
    r1 = tds(s1, s2, TDSParams(window=60, overlap=30))
    r2 = tds(s1, s2, TDSParams(window=30, overlap=15))
    assert 0.0 <= r1["score"] <= 100.0
    assert 0.0 <= r2["score"] <= 100.0


# ── stability_anchor / causality ───────────────────────────────────────────────

def test_stable_label_default_regression_exact_labels():
    """The "any" stability_anchor (0.2.x default) reproduces the original exact labels."""
    tau = np.array([0, 5, 5, 5, 5, 5, 9, 9, 9], dtype=float)
    np.testing.assert_array_equal(
        stable_label(tau, TDSParams(stability_anchor="any")), np.array([0, 1, 1, 1, 1, 1, 0, 0, 0])
    )

def test_stable_label_default_anchor_is_non_causal():
    """"any" anchor is look-ahead: label at index 1 flips once
    future data (indices 2..5) arrive."""
    tau = np.array([0, 5, 5, 5, 5, 5, 9, 9, 9], dtype=float)
    p = TDSParams(stability_anchor="any")
    assert stable_label(tau, p)[1] == 1
    assert stable_label(tau[:2], p)[1] == 0

def test_stable_label_end_anchor_prefix_invariance():
    """"end" anchor guarantees stable_label(tau)[:k] == stable_label(tau[:k])."""
    rng = np.random.default_rng(1234)
    tau = rng.integers(-4, 5, size=80).astype(float)
    p = TDSParams(stability_anchor="end")
    full = stable_label(tau, p)
    for k in range(len(tau) + 1):
        np.testing.assert_array_equal(full[:k], stable_label(tau[:k], p))

def test_stable_label_end_anchor_prefix_invariance_with_nans():
    """Same prefix-invariance guarantee holds with NaN and sentinel values
    present (covers the skip branch)."""
    rng = np.random.default_rng(4321)
    tau = rng.integers(-4, 5, size=80).astype(float)
    max_lag = TDSParams().max_lag
    tau[3] = np.nan
    tau[17] = np.nan
    tau[40] = max_lag + 1  # sentinel: outside valid range
    tau[65] = np.nan
    p = TDSParams(stability_anchor="end")
    full = stable_label(tau, p)
    for k in range(len(tau) + 1):
        np.testing.assert_array_equal(full[:k], stable_label(tau[:k], p))

def test_stable_label_end_anchor_prefix_invariance_nondefault_params():
    """Prefix invariance holds for non-default stability_window/min/tolerance."""
    rng = np.random.default_rng(99)
    tau = rng.integers(-4, 5, size=80).astype(float)
    p = TDSParams(
        stability_anchor="end", stability_window=7, stability_min=5, tolerance=2
    )
    full = stable_label(tau, p)
    for k in range(len(tau) + 1):
        np.testing.assert_array_equal(full[:k], stable_label(tau[:k], p))

def test_stable_label_end_anchor_is_subset_of_any():
    """"end" labels are always a subset of "any" labels."""
    rng = np.random.default_rng(2024)
    tau = rng.integers(-4, 5, size=80).astype(float)
    any_ = stable_label(tau, TDSParams(stability_anchor="any"))
    end = stable_label(tau, TDSParams(stability_anchor="end"))
    assert np.all(end <= any_)

    # Strict subset on the fixed regression series (avoid a flaky
    # strict-inequality assertion on the random series above).
    tau_fixed = np.array([0, 5, 5, 5, 5, 5, 9, 9, 9], dtype=float)
    any_fixed = stable_label(tau_fixed, TDSParams(stability_anchor="any"))
    end_fixed = stable_label(tau_fixed, TDSParams(stability_anchor="end"))
    assert np.sum(end_fixed) < np.sum(any_fixed)

def test_stable_label_end_anchor_warmup_is_zero():
    """First stability_window - 1 labels are always 0 in "end" mode."""
    rng = np.random.default_rng(55)
    tau = rng.integers(-4, 5, size=40).astype(float)
    p = TDSParams(stability_anchor="end")
    lbl = stable_label(tau, p)
    assert np.all(lbl[: p.stability_window - 1] == 0)

def test_stable_label_invalid_stability_anchor_raises():
    """Post-construction mutation of stability_anchor is caught at call time."""
    tau = np.array([0, 5, 5, 5, 5, 5, 9, 9, 9], dtype=float)
    p = TDSParams()
    p.stability_anchor = "last"
    with pytest.raises(ValueError):
        stable_label(tau, p)

def test_tds_params_invalid_stability_anchor_raises():
    with pytest.raises(ValueError):
        TDSParams(stability_anchor="Last")

def test_tds_params_invalid_window_anchor_raises():
    with pytest.raises(ValueError):
        TDSParams(window_anchor="middle")

def test_tds_threads_stability_anchor():
    """tds() forwards stability_anchor through to stable_label()/score."""
    rng = np.random.default_rng(6)
    N = 600
    s1, s2 = rng.standard_normal(N), rng.standard_normal(N)
    r_any = tds(s1, s2, TDSParams(stability_anchor="any"))
    r_end = tds(s1, s2, TDSParams(stability_anchor="end"))
    assert np.all(r_end["stbl_lbl"] <= r_any["stbl_lbl"])
    assert r_end["score"] <= r_any["score"]
    np.testing.assert_array_equal(
        r_end["stbl_lbl"],
        stable_label(r_end["tau"], TDSParams(stability_anchor="end")),
    )


# ── Benchmark: centred rule on Ronny's data ───────────────────────────────────

def load_ronny_data():
    """Load data-delta.txt and data-sigma.txt from the data/ folder."""
    data_dir = os.path.join(os.path.dirname(__file__), "..", "data")
    delta_path = os.path.join(data_dir, "data-delta.txt")
    sigma_path = os.path.join(data_dir, "data-sigma.txt")
    if not os.path.exists(delta_path) or not os.path.exists(sigma_path):
        return None, None
    delta = np.loadtxt(delta_path)[:, 1]   # column 1 = signal values
    sigma = np.loadtxt(sigma_path)[:, 1]
    return delta, sigma


def test_benchmark():
    """
    Run TDS on Ronny's data (data-delta.txt + data-sigma.txt).
    Checks that the score is in a valid range and the algorithm runs end-to-end.
    """
    delta, sigma = load_ronny_data()
    if delta is None:
        pytest.skip("Benchmark data not found in data/ folder")

    result = tds(sigma, delta)
    score = result["score"]
    print(f"\nBenchmark TDS score: {score:.4f}%")
    assert 0.0 <= score <= 100.0


def test_center_rule_ronny_reference_vectors():
    """Reference vectors from the comments of Ronny's TDS_stability_routine.m."""
    p = TDSParams(stability_anchor="center")
    tau = np.array([1, 2, 3, 4, 5, 2, 2, 2, 2, 2, 5, 6, 7], dtype=float)
    lbl = stable_label(tau, p)
    assert list(lbl[2:-2]) == [0, 0, 0, 0, 1, 1, 1, 0, 0]
    assert list(lbl[:2]) == [0, 0] and list(lbl[-2:]) == [0, 0]
    m = _tested_mask(len(tau), p)
    assert not m[:2].any() and not m[-2:].any() and m[2:-2].all()

    tau = np.array([3, 3, -1, 0, 0, 1, -30, 1, 1, -22, -21], dtype=float)
    lbl = stable_label(tau, p)
    assert list(lbl[2:-2]) == [0, 1, 1, 1, 0, 0, 0]
    assert list(lbl[:2]) == [0, 0] and list(lbl[-2:]) == [0, 0]
    m = _tested_mask(len(tau), p)
    assert not m[:2].any() and not m[-2:].any() and m[2:-2].all()


def test_center_rule_benchmark_delta_sigma():
    """
    Pin of the optional centred rule (stability_anchor="center") on Ronny's delta/sigma data. pyTDS uses
    60-sample windows; Ronny's TDS.m uses 61-sample windows and gives 41.89 %
    on these data, so the scores are close but not identical; the stability
    rule itself is identical (see test_center_rule_ronny_reference_vectors).
    """
    delta, sigma = load_ronny_data()
    if delta is None:
        pytest.skip("Benchmark data not found in data/ folder")
    n = min(len(delta), len(sigma))
    delta, sigma = delta[:n], sigma[:n]
    for a, b in ((sigma, delta), (delta, sigma)):
        r = tds(a, b, TDSParams(stability_anchor="center"))
        assert len(r["tau"]) == 997
        assert int(r["stbl_lbl"].sum()) == 417
        assert int(r["tested"].sum()) == 993
        assert r["score"] == pytest.approx(100 * 417 / 993)


def test_default_rule_benchmark_delta_sigma():
    """Default ("any") rule on delta/sigma: 579 stable of 997, all tested."""
    delta, sigma = load_ronny_data()
    if delta is None:
        pytest.skip("Benchmark data not found in data/ folder")
    assert TDSParams().stability_anchor == "any"
    n = min(len(delta), len(sigma))
    r = tds(delta[:n], sigma[:n])
    assert len(r["tau"]) == 997
    assert int(r["stbl_lbl"].sum()) == 579
    assert int(r["tested"].sum()) == 997
    assert r["score"] == pytest.approx(58.07422266800402, rel=1e-9)


# ── center rule: edge cases ───────────────────────────────────────────────────

def test_center_rule_short_series_all_zero():
    pc = TDSParams(stability_anchor="center")
    for n in range(0, 5):
        tau = np.zeros(n)
        assert list(stable_label(tau, pc)) == [0] * n
        assert not _tested_mask(n, pc).any()
        assert tds_score(stable_label(tau, pc), pc) == 0.0

def test_center_rule_nan_and_sentinel_block_middle():
    p = TDSParams(stability_anchor="center")
    base = np.zeros(11)
    assert np.all(stable_label(base, p)[2:-2] == 1)
    for bad in (np.nan, p.max_lag + 1, -(p.max_lag + 1)):
        tau = base.copy()
        tau[5] = bad
        lbl = stable_label(tau, p)
        # every middle whose window contains index 5 is 0 (middles 3..7)
        assert list(lbl[3:8]) == [0] * 5
        assert lbl[2] == 1 and lbl[8] == 1  # windows 0..4 and 6..10 do not contain index 5
    # windows not containing the bad point stay stable
    tau = np.zeros(15)
    tau[2] = np.nan
    lbl = stable_label(tau, p)
    assert list(lbl[2:5]) == [0, 0, 0] and lbl[5] == 1

def test_center_rule_even_stability_window_raises():
    tau = np.zeros(20)
    p = TDSParams(stability_anchor="any", stability_window=4, stability_min=3)
    p.stability_anchor = "center"
    with pytest.raises(ValueError):
        stable_label(tau, p)
    with pytest.raises(ValueError):
        TDSParams(stability_anchor="center", stability_window=4, stability_min=3)
    with pytest.raises(ValueError):
        TDSParams(stability_anchor="center", stability_window=1, stability_min=1)

def test_center_rule_nondefault_hand_computed():
    p = TDSParams(stability_anchor="center", stability_window=7, stability_min=5, tolerance=2)
    tau = np.array([0, 1, 2, 2, 3, 9, 4, 4, 4, 4, 4, 4, 0], dtype=float)
    # h = 3, tested j = 3..9
    # j=3 (2): seg [0,1,2,2,3,9,4] within 2 of 2 -> 0,1,2,2,3,4 = 6 -> 1
    # j=4 (3): seg [1,2,2,3,9,4,4] -> 1,2,2,3,4,4 = 6 -> 1
    # j=5 (9): only itself -> 0
    # j=6 (4): seg [2,2,3,9,4,4,4] -> 2,2,3,4,4,4 = 6 -> 1
    # j=7 (4): seg [3,9,4,4,4,4,4] -> 3,4x5 = 6 -> 1
    # j=8 (4): seg [9,4,4,4,4,4,4] -> 6 -> 1
    # j=9 (4): seg [4,4,4,4,4,4,0] -> 6 -> 1
    expected = [0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0]
    np.testing.assert_array_equal(stable_label(tau, p), expected)
    m = _tested_mask(len(tau), p)
    assert list(np.flatnonzero(m)) == list(range(3, 10))
    assert tds_score(stable_label(tau, p), p) == pytest.approx(100 * 6 / 7)

def test_tds_score_any_end_equals_plain_mean():
    rng = np.random.default_rng(11)
    lbl = rng.integers(0, 2, size=57)
    for a in ("any", "end"):
        assert tds_score(lbl, TDSParams(stability_anchor=a)) == float(np.mean(lbl) * 100)
        assert _tested_mask(57, TDSParams(stability_anchor=a)).all()

def test_tds_score_center_uses_tested_denominator():
    tau = np.zeros(10)
    pc = TDSParams(stability_anchor="center")
    assert tds_score(stable_label(tau, pc), pc) == 100.0
    p_any = TDSParams(stability_anchor="any")
    assert tds_score(stable_label(tau, p_any), p_any) == 100.0
    # untested edges do not dilute the score
    lbl = np.array([0, 0, 1, 1, 1, 1, 1, 1, 0, 0])
    assert tds_score(lbl, pc) == 100.0

def test_tds_returns_tested():
    rng = np.random.default_rng(3)
    pc = TDSParams(stability_anchor="center")
    r = tds(rng.standard_normal(300), rng.standard_normal(300), pc)
    assert r["tested"].dtype == bool and len(r["tested"]) == len(r["tau"])
    assert r["tested"].sum() == len(r["tau"]) - 4
    r = tds(rng.standard_normal(300), rng.standard_normal(300))
    assert r["tested"].all()
    r = tds(rng.standard_normal(300), rng.standard_normal(300), TDSParams(stability_anchor="end"))
    assert r["tested"].all()

def test_calibrate_tolerance_runs_with_default():
    from pyTDS.adaptive import calibrate_tolerance
    rng = np.random.default_rng(0)
    x = rng.standard_normal(1500)
    y = rng.standard_normal(1500)
    p, info = calibrate_tolerance(TDSParams(), [(x, y)], n_shifts=5)
    assert p.stability_anchor == "any"
    assert 0 in info["null_by_tolerance"]


def test_tds_sign_convention_planted_lead():
    """
    End-to-end pin of the τ sign convention through tds():
    y[t] = x[t - 25] (x leads y by 25) → tds(x, y) gives τ ≈ -25,
    and swapping the arguments flips the sign.
    """
    rng = np.random.default_rng(0)
    x = np.convolve(rng.standard_normal(3000), np.ones(5) / 5, mode="same")
    lead = 25
    y = np.roll(x, lead)   # y[t] = x[t - 25] → x leads y
    params = TDSParams(window=120, overlap=60, max_lag=40)

    fwd = tds(x, y, params)
    rev = tds(y, x, params)
    assert np.median(fwd["tau"]) == -lead, "s1 leading s2 must give negative τ"
    assert np.median(rev["tau"]) == lead, "s2 leading s1 must give positive τ"
    assert fwd["score"] > 90
