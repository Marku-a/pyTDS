"""
Shim for the reader re-run (rerun_v2/reader): keeps the OLD experiments/adaptive API
(window_rule=, tolerance=, min_window, max_window, ...) but computes every aTDS
(window_rule="bartlett" + tolerance="calibrated") with master's pyTDS.adaptive.adaptive_params.
Baselines (v1 decorr rule, tolerance="fixed" window-only constructions) keep the old code
(adaptive_old.py, verbatim copy of the old module).

Extra keyword (new): ``limit_s`` = field window limit in SECONDS (needs ``fs`` of the signals in Hz).
It is passed to master as base.max_window_seconds/base.fs, i.e. cap = int(limit_s*fs) samples;
master applies it only if it lowers the default ceiling (max_window_frac * T).
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from adaptive_old import *  # noqa: F401,F403  (decorrelation_time, acf, bartlett_factor, dominant_period, tds_adaptive, ...)
from adaptive_old import adaptive_params as _old_adaptive_params
from pyTDS import adaptive as _master
from pyTDS.params import TDSParams


def _is_cohort(signals):
    return isinstance(signals, (list, tuple)) and len(signals) > 0 and \
        all(isinstance(s, np.ndarray) and s.ndim == 2 for s in signals)


def _flatten(signals):
    """Cohort (list of T x N arrays) -> flat list of 1-D columns, as the old code pooled them."""
    if _is_cohort(signals):
        return [np.asarray(s[:, i], float) for s in signals for i in range(s.shape[1])]
    return signals


def _legacy_info(info, signals):
    """Add the old info keys (bartlett, periods, null_score_by_tolerance, T) next to master's."""
    sysm = _master._as_cohort(signals)[0]
    info = dict(info)
    info["T"] = len(sysm[0])
    info["bartlett"] = [_master.bartlett_factor(c) for c in sysm]
    info["periods"] = [_master.dominant_period(c) for c in sysm]
    info["window_rule"] = "bartlett"
    if "null_by_tolerance" in info:
        info["null_score_by_tolerance"] = {t: v["mean"] for t, v in info["null_by_tolerance"].items()}
    return info


def adaptive_params(signals, cycles=10.0, window_rule="decorr", n_eff=30.0, quantile=1.0, min_window=None,
                    max_window_frac=0.1, max_window=None, cap_lag_by_period=True, tolerance="fixed",
                    alpha_stab=0.05, n_shifts=20, max_pairs=50, seed=0, base=None, limit_s=None, fs=None):
    if window_rule == "bartlett" and tolerance == "calibrated":
        assert quantile == 1.0, "master aTDS uses the slowest signal only"
        if limit_s is not None:
            assert max_window is None and fs is not None
            base = replace(base or TDSParams(), fs=float(fs), max_window_seconds=float(limit_s))
        kw = {} if min_window is None else {"min_window": int(min_window)}
        params, info = _master.adaptive_params(
            signals, n_eff=n_eff, max_window=max_window, max_window_frac=max_window_frac,
            cap_lag_by_period=cap_lag_by_period, calibrate=True, n_shifts=n_shifts, max_pairs=max_pairs,
            alpha_stab=alpha_stab, seed=seed, base=base, return_info=True, **kw)
        return params, _legacy_info(info, signals)
    # baselines: old code, old defaults (min_window 20)
    if limit_s is not None:
        raise ValueError("limit_s only for the aTDS (bartlett + calibrated) path")
    return _old_adaptive_params(_flatten(signals), cycles=cycles, window_rule=window_rule, n_eff=n_eff,
                                quantile=quantile, min_window=20 if min_window is None else min_window,
                                max_window_frac=max_window_frac, max_window=max_window,
                                cap_lag_by_period=cap_lag_by_period, tolerance=tolerance, alpha_stab=alpha_stab,
                                n_shifts=n_shifts, max_pairs=max_pairs, seed=seed, base=base)
