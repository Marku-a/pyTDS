"""Shim: 'aTDS' = the master algorithm pyTDS.adaptive.adaptive_params.

Keeps the call signature the v2.1 experiment scripts use. The old
implementation is kept in adaptive_old.py (historical baselines only).
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "..", "..", ".."))

import pyTDS.adaptive as _m  # noqa: E402
from pyTDS.adaptive import acf, bartlett_factor, dominant_period  # noqa: E402,F401
from adaptive_old import decorrelation_time, tds_adaptive  # noqa: E402,F401
import adaptive_old as _old  # noqa: E402


def adaptive_params(signals, window_rule="bartlett", tolerance="fixed", min_window=None,
                    max_window=None, d_max=None, **kw):
    if window_rule != "bartlett":
        return _old.adaptive_params(signals, window_rule=window_rule, tolerance=tolerance,
                                    min_window=20 if min_window is None else min_window, max_window=max_window, **kw)
    params, info = _m.adaptive_params(signals, d_max=d_max, max_window=max_window,
                                      min_window=min_window or 61, calibrate=(tolerance == "calibrated"),
                                      return_info=True, **kw)
    # keys the old scripts read (first system of the input)
    first = signals[0] if (isinstance(signals, (list, tuple)) and len(signals) and np.ndim(signals[0]) == 2) else signals
    sysg = _m._as_system(first)
    info["bartlett"] = [float(bartlett_factor(s)) for s in sysg]
    info["periods"] = [dominant_period(s) for s in sysg]
    return params, info
