"""Compare the brief's aTDS (adaptive.py + exp4.calib) with pyTDS.adaptive_params.

usage: python -I brief_vs_pytds.py MODE CORE_ROOT BRIEF_ROOT REPO_ROOT NPZ...
MODE  = pytds | brief      CORE_ROOT = repo whose pyTDS.core is used
"""
import ast
import json
import sys
from dataclasses import replace
from itertools import combinations

import numpy as np

mode, core_root, brief_root, repo_root, *npz = sys.argv[1:]
sys.path.insert(0, core_root)
import pyTDS.core  # noqa: E402  (fix which core is used before the brief inserts its own path)
from pyTDS.core import stable_label, tds_score, time_delay_interaction  # noqa: E402
from pyTDS.params import TDSParams  # noqa: E402


def systems():
    d = np.loadtxt(f"{repo_root}/data/data-delta.txt")[:, 1]
    s = np.loadtxt(f"{repo_root}/data/data-sigma.txt")[:, 1]
    n = min(len(d), len(s))
    yield "data-delta+sigma", np.column_stack([d[:n], s[:n]])
    for f in npz:
        z = np.load(f, allow_pickle=True)
        yield f.split("/")[-1][:-4], z["X"].astype(float)


def pairs_like_pytds(X, max_pairs=50, seed=0):
    # same pair selection as pyTDS.adaptive_params for one system
    rng = np.random.default_rng(seed)
    combos = [(0, i, j) for i, j in combinations(range(X.shape[1]), 2)]
    if len(combos) > max_pairs:
        sel = rng.choice(len(combos), max_pairs, replace=False)
        combos = [combos[c] for c in sel]
    return [(X[:, i], X[:, j]) for _, i, j in combos]


if mode == "brief":
    sys.path.insert(0, f"{brief_root}/atds_brief/experiments/atds_code")
    from adaptive import adaptive_params as brief_ap  # noqa: E402
    src = open(f"{brief_root}/atds_brief/experiments/exp4.py").read()
    fn = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "calib")
    ns = dict(np=np, replace=replace, time_delay_interaction=time_delay_interaction,
              stable_label=stable_label, tds_score=tds_score)
    exec(compile(ast.Module([fn], []), "exp4.calib", "exec"), ns)
    calib = ns["calib"]
else:
    sys.path.insert(0, repo_root)
    import pyTDS  # noqa: E402
    assert pyTDS.__file__.startswith(repo_root), pyTDS.__file__

out = {"core": pyTDS.core.__file__}
for name, X in systems():
    if mode == "brief":
        p0, _ = brief_ap([X[:, i] for i in range(X.shape[1])], window_rule="bartlett",
                         tolerance="fixed", min_window=61)
        p, fail = calib(p0, pairs_like_pytds(X))
    else:
        p, info = pyTDS.adaptive_params(X, return_info=True)
        fail = info["calibration_failed"]
    out[name] = dict(window=p.window, step=p.overlap, max_lag=p.max_lag, tolerance=p.tolerance,
                     calibration_failed=bool(fail))
print(json.dumps(out))
