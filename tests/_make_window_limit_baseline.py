"""
Regenerate tests/data/window_limit_baseline.npz.

Run this on commit e3c34d4, the last commit BEFORE `fs` / `max_window_seconds`
were added. The stored arrays record what pyTDS gave before that change, so
test_adaptive_window_limit.py can prove the existing calls still give
bit-identical results. Do not regenerate it on a later commit.

    python tests/_make_window_limit_baseline.py
"""
import os

import numpy as np

from pyTDS import TDSParams, tds
from pyTDS.adaptive import adaptive_params
from pyTDS.network import tds_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "window_limit_baseline.npz")


def benchmark_signals():
    d = os.path.join(HERE, "..", "data")
    delta = np.loadtxt(os.path.join(d, "data-delta.txt"))[:, 1]
    sigma = np.loadtxt(os.path.join(d, "data-sigma.txt"))[:, 1]
    return delta, sigma


def ar1_system(phi=0.999, T=20000, n=4, seed=0):
    rng = np.random.default_rng(seed)
    x = np.zeros((T, n))
    e = rng.standard_normal((T, n))
    for t in range(1, T):
        x[t] = phi * x[t - 1] + e[t]
    return x


def short_system(T=3000, n=3, seed=1):
    """Faster system so the adaptive tds_matrix call stays quick."""
    return ar1_system(phi=0.9, T=T, n=n, seed=seed)


PARAM_FIELDS = ("window", "overlap", "max_lag", "stability_window",
                "stability_min", "tolerance")


# The baseline predates the "center" default (0.3.0); it is computed with the
# 0.2.x default rule so the stored arrays stay valid.
ANY = TDSParams(stability_anchor="any")


def compute():
    out = {}
    delta, sigma = benchmark_signals()

    r = tds(delta, sigma, ANY)
    for k in ("score", "tau", "t_vec", "cmax", "stbl_lbl"):
        out[f"fixed_{k}"] = np.asarray(r[k])

    r = tds(delta, sigma, params="adaptive", base=ANY)
    for k in ("score", "tau", "t_vec", "cmax", "stbl_lbl"):
        out[f"adtds_{k}"] = np.asarray(r[k])
    out["adtds_params"] = np.array([getattr(r["params"], f) for f in PARAM_FIELDS])

    ar = ar1_system()
    p, info = adaptive_params(ar, base=ANY, return_info=True)
    out["ar1_params"] = np.array([getattr(p, f) for f in PARAM_FIELDS])
    out["ar1_window_uncapped"] = np.array(info["window_uncapped"])

    p, info = adaptive_params(ar, base=ANY, max_window=120, calibrate=False, return_info=True)
    out["ar1_mw120_params"] = np.array([getattr(p, f) for f in PARAM_FIELDS])

    sm = short_system()
    out["adtdsmat"] = tds_matrix(sm, params="adaptive", base=ANY)
    out["fixedmat"] = tds_matrix(sm, params=ANY)
    return out


if __name__ == "__main__":
    np.savez(OUT, **compute())
    print("wrote", OUT)
