"""Convert the MSc-project NComm cohort (All_data_clean.mat) into the per-subject cache analysis.py reads.

    python prepare_ncom.py <All_data_clean.mat> <cache_dir>

The .mat file is ``01 repreduce NCOM/surrogate test/All_data_clean.mat`` in the MSc-project repository
(built by get_clean_data.m there): 35 subjects of the Bashan et al. 2012 cohort, 10 signals at 1 Hz
(HR, Resp, Chin, Leg, Eye, delta, theta, alpha, sigma, beta band powers), one stage label per second
(awake, LS, DS, REM; NA or empty = unscored). Reading MATLAB tables needs the ``mat-io`` package.

The cache holds raw signals: keep it outside the repository and never commit it.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

CODES = {"awake": 0, "LS": 1, "DS": 2, "REM": 3}


def _label(x) -> str:
    try:
        a = np.asarray(x).ravel()
        v = str(a[0]) if a.size else ""
    except Exception:  # MATLAB empty cell
        return ""
    return v


def main(mat_path: str, cache_dir: str) -> None:
    import matio  # pip install mat-io

    m = matio.load_from_mat(mat_path)
    s = m["p_data_stucrt"][0, 0]
    os.makedirs(cache_dir, exist_ok=True)
    n = s["data"].size
    for k in range(n):
        name = str(s["p_name"].ravel()[k].ravel()[0])
        df = s["data"].ravel()[k]
        cols = list(df.columns)
        assert cols == ["HR", "Resp", "Chin", "Leg", "Eye", "delta", "theta", "alpha", "sigma", "beta"], cols
        X = df.to_numpy(float).astype(np.float32)
        lab = [_label(x) for x in s["sleep_stages"].ravel()[k].ravel()]
        stages = np.array([CODES.get(v, -1) for v in lab], dtype=np.int8)
        assert len(stages) == len(X)
        meta = {"subject": name, "time_add_s": float(np.asarray(s["time_add"].ravel()[k]).ravel()[0]),
                "n_samples": int(len(X)), "source": "MSc project All_data_clean.mat"}
        np.savez_compressed(os.path.join(cache_dir, f"ncom_{name}.npz"), X=X, stages=stages,
                            events=np.zeros(len(X), bool), meta=json.dumps(meta))
        print(name, X.shape, {c: int((stages == v).sum()) for c, v in CODES.items()}, int((stages < 0).sum()))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
