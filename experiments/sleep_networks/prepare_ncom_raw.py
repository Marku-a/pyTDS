"""Convert the original NComm 2012 files (<subject>.dat + <subject>_sleepstages_conv.dat) into the cache
analysis.py reads, keeping the time axis intact.

    python prepare_ncom_raw.py <dir with the .dat files> <cache_dir>

<subject>.dat: one row per second, 10 columns (HR, Resp, Chin, Leg, Eye, delta, theta, alpha, sigma, beta),
followed by a footer that is not 10 columns wide (ignored). <subject>_sleepstages_conv.dat: one 30-s epoch
per row, ``time code stage`` with time in seconds from the start of the .dat file.

Gap handling (differs from the MSc get_clean_data.m, which deleted bad rows and joined the rest):
- a second is invalid if any of the 10 values is NaN or exactly 0 (the MSc rule);
- leading and trailing invalid seconds are cut; the record starts on the first 30-s epoch boundary;
- interior invalid seconds stay in place: their values are filled by linear interpolation only so the FFT
  is defined, their stage is set to -1 and ``valid`` marks them, so analysis.py drops every window that
  touches one. No two non-adjacent seconds are ever joined.

The cache holds raw signals: keep it outside the repository and never commit it.
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

CODES = {"awake": 0, "LS": 1, "DS": 2, "REM": 3}
NCOL = 10


def read_signals(path: str) -> np.ndarray:
    rows = []
    with open(path) as f:
        for line in f:
            tok = line.split()
            if len(tok) != NCOL:
                break
            rows.append([float(t) for t in tok])
    return np.array(rows, float)


def read_stages(path: str, n: int) -> np.ndarray:
    st = np.full(n, -1, np.int8)
    ep = []
    with open(path) as f:
        for line in f:
            tok = line.split()
            if len(tok) >= 3:
                ep.append((int(float(tok[0])), CODES.get(tok[2], -1)))
    for k, (t, c) in enumerate(ep):
        end = ep[k + 1][0] if k + 1 < len(ep) else t + 30
        st[max(0, t):max(0, min(n, end))] = c
    return st


def fill(X: np.ndarray, valid: np.ndarray) -> np.ndarray:
    X = X.copy()
    t = np.arange(len(X))
    for j in range(X.shape[1]):
        X[~valid, j] = np.interp(t[~valid], t[valid], X[valid, j])
    return X


def main(src: str, cache_dir: str) -> None:
    os.makedirs(cache_dir, exist_ok=True)
    files = sorted(f for f in glob.glob(os.path.join(src, "*.dat")) if not f.endswith("_sleepstages_conv.dat"))
    summary = []
    for f in files:
        name = os.path.basename(f)[:-4]
        sf = os.path.join(src, f"{name}_sleepstages_conv.dat")
        if not os.path.exists(sf):
            print("no stages for", name)
            continue
        X = read_signals(f)
        st = read_stages(sf, len(X))
        valid = np.all(np.isfinite(X) & (X != 0), axis=1)
        ok = np.flatnonzero(valid)
        a, b = int(ok[0]), int(ok[-1]) + 1
        a = -(-a // 30) * 30          # start on a 30-s epoch boundary, so TDS windows line up with epochs
        a = a if valid[a] else int(ok[ok >= a][0])
        X, st, valid = X[a:b], st[a:b], valid[a:b]
        n_gap = int((~valid).sum())
        runs = np.diff(np.concatenate([[0], (~valid).astype(int), [0]]))
        n_runs = int((runs == 1).sum())
        Xf = fill(X, valid)
        st = np.where(valid, st, -1).astype(np.int8)
        meta = {"subject": name, "crop_start_s": a, "n_samples": int(len(X)), "n_invalid_interior": n_gap,
                "n_gaps": n_runs, "source": "NCOMM-2012-data .dat"}
        np.savez_compressed(os.path.join(cache_dir, f"ncom_{name}.npz"), X=Xf.astype(np.float32), stages=st,
                            events=np.zeros(len(X), bool), valid=valid, meta=json.dumps(meta))
        summary.append(meta)
        print(name, X.shape, "interior invalid s:", n_gap, "gaps:", n_runs,
              {c: int((st == v).sum()) for c, v in CODES.items()})
    with open(os.path.join(cache_dir, "_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
