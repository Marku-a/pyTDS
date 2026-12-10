"""H4 (sleep): gain dz(variant) - dz(published) for LS-DS, W-DS, REM-DS per cohort, Holm-corrected
over cohorts x contrasts (SPEC v1 §5), metric n_links_sm (stage-matched null), per variant.

Reproduces contrast_table() of experiments/sleep_networks/analysis.py (same subject mask: all
settings finite for both stages) and adds a bootstrap two-sided p (B=5000, subjects resampled).
Output: results/verdict_sleep.csv
Usage: python experiments/atds_review/sleep_verdict.py
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
STAGES = ["W", "LS", "DS", "REM"]
CONTRASTS = [("LS", "DS"), ("W", "DS"), ("REM", "DS")]
COHORTS = ["sleepedf", "ucddb", "cinc_stage"]
VARIANTS = ["atds_limit", "atds", "atds_nolimit", "pub_caltol", "win_only"]
B = 5000


def dz(d):
    sd = d.std(ddof=1)
    return d.mean() / sd if len(d) > 2 and sd > 0 else np.nan


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj, run = np.empty(len(p)), 0.0
    for k, i in enumerate(order):
        run = max(run, min(1.0, (len(p) - k) * p[i]))
        adj[i] = run
    return adj


def main():
    rows = []
    for c in COHORTS:
        f = os.path.join(RES, f"sleep_{c}.json")
        if not os.path.exists(f):
            print("skip", c, "(no results yet)")
            continue
        r = json.load(open(f))
        met = {k: np.asarray(v, float) for k, v in r["metrics"]["n_links_sm"].items()}
        settings = [s for s in met]
        reported = {(x["contrast"], x["setting"]): x for x in r["contrasts"]["n_links_sm"]}
        for a, b in CONTRASTS:
            ia, ib = STAGES.index(a), STAGES.index(b)
            ok = np.ones(len(met["published"]), bool)
            for s in settings:
                ok &= np.isfinite(met[s][:, ia]) & np.isfinite(met[s][:, ib])
            d = {s: met[s][ok, ia] - met[s][ok, ib] for s in settings}
            n = int(ok.sum())
            rng = np.random.default_rng(20261210)
            idx = [rng.integers(0, n, n) for _ in range(B)]
            d0 = d["published"]
            for v in VARIANTS:
                if v not in d:
                    continue
                g = dz(d[v]) - dz(d0)
                bs = np.array([dz(d[v][i]) - dz(d0[i]) for i in idx])
                bs = bs[np.isfinite(bs)]
                rep = reported.get((f"{a}-{b}", v), {})
                rows.append(dict(cohort=c, contrast=f"{a}-{b}", variant=v, n=n, dz_published=dz(d0), dz=dz(d[v]),
                                 dz_reported=rep.get("dz"), gain=g,
                                 gain_lo=np.percentile(bs, 2.5), gain_hi=np.percentile(bs, 97.5),
                                 p=min(1.0, 2 * min((bs <= 0).mean(), (bs >= 0).mean()))))
    out = pd.DataFrame(rows)
    for v, g in out.groupby("variant"):
        out.loc[g.index, "p_holm"] = holm(g["p"].to_numpy())
    out["sig_holm"] = out["p_holm"] < 0.05
    out.to_csv(os.path.join(RES, "verdict_sleep.csv"), index=False)
    pd.set_option("display.width", 220)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
