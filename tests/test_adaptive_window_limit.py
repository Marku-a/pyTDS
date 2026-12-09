"""
Sampling rate (TDSParams.fs) and the optional aTDS window limit in seconds
(TDSParams.max_window_seconds).

The "unchanged" tests compare against tests/data/window_limit_baseline.npz,
written by tests/_make_window_limit_baseline.py on commit e3c34d4 (before
these fields existed): existing calls must stay bit-identical.
"""
import os
import sys

import numpy as np
import pytest

from pyTDS import TDSParams, tds
from pyTDS.adaptive import adaptive_params
from pyTDS.network import tds_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _make_window_limit_baseline import (  # noqa: E402
    OUT as BASELINE_PATH, PARAM_FIELDS, compute, ar1_system, short_system,
)


@pytest.fixture(scope="module")
def ar1():
    return ar1_system(phi=0.999, T=20000, n=4, seed=0)


def _key_params(p):
    return [getattr(p, f) for f in PARAM_FIELDS]


# ── nothing changed for existing calls ──────────────────────────────────────

def test_defaults_unchanged():
    p = TDSParams()
    assert p.fs == 1.0
    assert p.max_window_seconds is None
    assert (p.window, p.overlap, p.max_lag, p.tolerance) == (60, 30, 30, 1)


def test_results_bit_identical_to_previous_commit():
    """TDSParams(), aTDS without a limit, max_window in samples, tds_matrix."""
    base = np.load(BASELINE_PATH)
    now = compute()
    assert set(now) == set(base.files)
    for k in base.files:
        np.testing.assert_array_equal(now[k], base[k], err_msg=k)


# ── validation ──────────────────────────────────────────────────────────────

@pytest.mark.parametrize("fs", [0, -1.0, float("nan"), float("inf")])
def test_fs_must_be_positive(fs):
    with pytest.raises(ValueError):
        TDSParams(fs=fs)


@pytest.mark.parametrize("sec", [0, -5.0, float("nan"), float("inf")])
def test_max_window_seconds_must_be_positive(sec):
    with pytest.raises(ValueError):
        TDSParams(max_window_seconds=sec)


def test_both_limits_raise(ar1):
    with pytest.raises(ValueError):
        adaptive_params(ar1, max_window=100, calibrate=False,
                        base=TDSParams(max_window_seconds=120))


def test_limit_below_one_sample_raises(ar1):
    with pytest.raises(ValueError):
        adaptive_params(ar1, calibrate=False,
                        base=TDSParams(fs=1.0, max_window_seconds=0.5))


# ── the limit ───────────────────────────────────────────────────────────────

def test_no_limit_picks_long_window(ar1):
    p, info = adaptive_params(ar1, calibrate=False, return_info=True)
    assert p.window > 600
    assert info["window_capped"] is False


def test_limit_120s_at_1hz(ar1):
    base = TDSParams(fs=1.0, max_window_seconds=120)
    p, info = adaptive_params(ar1, base=base, return_info=True)
    assert p.window <= 120
    assert info["window_capped"] is True
    assert info["window_uncapped"] > 600
    assert p.fs == 1.0 and p.max_window_seconds == 120


def test_limit_same_as_max_window_samples(ar1):
    """The seconds limit reuses the max_window logic: identical result."""
    a = adaptive_params(ar1, base=TDSParams(fs=1.0, max_window_seconds=120))
    b = adaptive_params(ar1, max_window=120)
    assert _key_params(a) == _key_params(b)


def test_limit_120s_at_4hz(ar1):
    base = TDSParams(fs=4.0, max_window_seconds=120)
    p, info = adaptive_params(ar1, base=base, calibrate=False, return_info=True)
    assert p.window <= 480
    assert info["window_capped"] is True
    assert p.fs == 4.0 and p.max_window_seconds == 120


def test_limit_above_choice_changes_nothing(ar1):
    p0, i0 = adaptive_params(ar1, return_info=True)
    big = TDSParams(fs=1.0, max_window_seconds=10 * i0["window_uncapped"])
    p1, i1 = adaptive_params(ar1, base=big, return_info=True)
    assert _key_params(p1) == _key_params(p0)
    assert i1["window_capped"] is False
    assert i0["window_capped"] is False


def test_max_window_samples_sets_window_capped(ar1):
    _, info = adaptive_params(ar1, max_window=120, calibrate=False, return_info=True)
    assert info["window_capped"] is True


# ── tds() / tds_matrix() forward base ───────────────────────────────────────

def test_tds_adaptive_respects_limit(ar1):
    base = TDSParams(fs=4.0, max_window_seconds=60)
    r = tds(ar1[:, 0], ar1[:, 1], params="adaptive", base=base, calibrate=False)
    assert r["params"].window <= 240
    r0 = tds(ar1[:, 0], ar1[:, 1], params="adaptive", calibrate=False)
    assert r0["params"].window > 600


def test_tds_matrix_adaptive_respects_limit(ar1):
    base = TDSParams(fs=1.0, max_window_seconds=120)
    m = tds_matrix(ar1, params="adaptive", base=base, calibrate=False)
    expected = tds_matrix(ar1, params=adaptive_params(ar1, max_window=120,
                                                      calibrate=False))
    np.testing.assert_array_equal(m, expected)


def test_tds_matrix_base_without_limit_matches_default():
    sm = short_system()
    np.testing.assert_array_equal(
        tds_matrix(sm, params="adaptive", base=TDSParams()),
        tds_matrix(sm, params="adaptive"),
    )


def test_limit_never_lengthens_window(ar1):
    """A limit above the default 10 % ceiling (2000) but below window_uncapped
    must not raise the window the way an explicit max_window would."""
    p0 = adaptive_params(ar1, calibrate=False)
    p1, info = adaptive_params(ar1, calibrate=False, return_info=True,
                               base=TDSParams(max_window_seconds=3000))
    assert p0.window == 2000
    assert _key_params(p1) == _key_params(p0)
    assert info["window_capped"] is False


def test_limit_equal_to_default_ceiling_is_not_capped(ar1):
    p0 = adaptive_params(ar1, calibrate=False)
    p1, info = adaptive_params(ar1, calibrate=False, return_info=True,
                               base=TDSParams(max_window_seconds=p0.window))
    assert _key_params(p1) == _key_params(p0)
    assert info["window_capped"] is False
