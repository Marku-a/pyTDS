"""Small helpers shared by synthetic.py and fields.py (SPEC v1). Not part of the SPEC definitions:
common.py holds those; this only adds the shared-null pair test, meta files and the pool wrapper."""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")  # parallelism is over tasks, not BLAS threads

import csv
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import scipy

import common
from common import _null_pairs, check_finite, tds_stat, xcorr_stat

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent


def git_head() -> str:
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()


def shared_test(x, y, plist: dict, xcorr_lag: int, K: int, kind: str, seed: int) -> dict:
    """One pair, ALL variants against the SAME K surrogates (null as common._null_pairs: rotation shift range
    max(2*window, n/10) capped at n/3 -- 2*window taken over the largest variant window -- or IAAFT of both).
    p = (1 + #null>=obs) / (1 + K). Returns {variant: dict, "xcorr": dict}."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    check_finite(x, y)
    rng = np.random.default_rng(seed)
    names = list(plist)
    obs = {v: tds_stat(x, y, plist[v]) for v in names}
    xo = xcorr_stat(x, y, xcorr_lag)
    ns = {v: np.empty(K) for v in names}
    nx = np.empty(K)
    min_shift = 2 * max(p.window for p in plist.values())
    for k, (a, b) in enumerate(_null_pairs(x, y, kind, K, rng, min_shift)):
        for v in names:
            ns[v][k] = tds_stat(a, b, plist[v])[0]
        nx[k] = xcorr_stat(a, b, xcorr_lag)[0]
    out = {}
    for v in names:
        s, lag, nw = obs[v]
        out[v] = {"score": s, "lag": lag, "n_windows": nw, "chance95": float(np.percentile(ns[v], 95)),
                  "chance_mean": float(ns[v].mean()), "p": float((1 + np.sum(ns[v] >= s)) / (1 + K))}
    out["xcorr"] = {"score": xo[0], "lag": xo[1], "n_windows": 1, "chance95": float(np.percentile(nx, 95)),
                    "chance_mean": float(nx.mean()), "p": float((1 + np.sum(nx >= xo[0])) / (1 + K))}
    return out


def pmap(fn, tasks, jobs: int):
    tasks = list(tasks)
    if jobs <= 1 or len(tasks) <= 1:
        return [fn(t) for t in tasks]
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        return list(ex.map(fn, tasks, chunksize=1))


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if (isinstance(v, float) and np.isnan(v)) else v) for k, v in r.items()})
    assert path.stat().st_size < 2_000_000, f"{path} too large"


def write_meta(path: Path, t0: float, extra: dict) -> None:
    meta = {"git_head": git_head(), "command": " ".join([sys.executable] + sys.argv),
            "wall_time_s": round(time.time() - t0, 1), "numpy": np.__version__, "scipy": scipy.__version__,
            "python": sys.version.split()[0], **extra}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(meta, indent=2, default=str))


def table(rows: list[dict], cols: list[str], title: str, fmt: str = "{:.3f}") -> None:
    print(f"\n== {title} ==")
    def f(v):
        if isinstance(v, (float, np.floating)):
            return "nan" if np.isnan(v) else fmt.format(v)
        return str(v)
    w = [max(len(c), *(len(f(r.get(c, ""))) for r in rows)) if rows else len(c) for c in cols]
    print("  ".join(c.ljust(n) for c, n in zip(cols, w)))
    for r in rows:
        print("  ".join(f(r.get(c, "")).ljust(n) for c, n in zip(cols, w)))
