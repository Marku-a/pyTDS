"""Pick SHHS-1 recordings for the three questions (writes id lists for prepare.py --ids).

    python select_shhs.py <shhs1-dataset-*.csv> <out_dir> [--n-stage 300] [--n-per-group 100] [--seed 0]

ids_stage.txt : stage differences and age  -- AHI (3 %) < 5, random, spread over the full age range.
ids_apnea.txt : apnea                      -- AHI (3 %) groups <5, 5-15, 15-30, >=30, n per group, matched on age
                                              decade and sex to the >=30 group.
Only recordings with all four stages scored (>= 10 min each of W, LS, DS, REM by the dataset's summary variables,
if present) are eligible.
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd

AHI = "ahi_a0h3a"
AGE = "age_s1"
SEX = "gender"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("out")
    ap.add_argument("--n-stage", type=int, default=300)
    ap.add_argument("--n-per-group", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    d = pd.read_csv(a.csv, low_memory=False)
    d = d.dropna(subset=[AHI, AGE, SEX])
    for k in ("timest1", "timest2", "timest34", "timerem"):
        if k in d.columns:
            d = d[d[k].fillna(0) >= (10 if k != "timest1" else 0)]
    if "timest34" in d.columns:
        d = d[d["timest34"] >= 10]
    os.makedirs(a.out, exist_ok=True)

    low = d[d[AHI] < 5].copy()
    low["dec"] = (low[AGE] // 10).astype(int)
    per = max(1, a.n_stage // low["dec"].nunique())
    pick = pd.concat([g.sample(min(len(g), per), random_state=a.seed) for _, g in low.groupby("dec")])
    _write(os.path.join(a.out, "ids_stage.txt"), pick)

    d["grp"] = pd.cut(d[AHI], [-np.inf, 5, 15, 30, np.inf], right=False, labels=["<5", "5-15", "15-30", ">=30"])
    d["dec"] = (d[AGE] // 10).astype(int)
    sev = d[d.grp == ">=30"]
    sev = sev.sample(min(len(sev), a.n_per_group), random_state=a.seed)
    strata = sev.groupby(["dec", SEX]).size()
    parts = [sev]
    for g in ["<5", "5-15", "15-30"]:
        pool = d[d.grp == g]
        for (dec, sx), n in strata.items():
            c = pool[(pool.dec == dec) & (pool[SEX] == sx)]
            parts.append(c.sample(min(len(c), n), random_state=int(rng.integers(1 << 30))))
    _write(os.path.join(a.out, "ids_apnea.txt"), pd.concat(parts))
    print(len(pick), "stage/age recordings;", sum(len(p) for p in parts), "apnea recordings")


def _write(path, df):
    with open(path, "w") as f:
        for i in sorted(df["nsrrid"].astype(int).unique()):
            f.write(f"shhs1-{i}\n")


if __name__ == "__main__":
    main()
