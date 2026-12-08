"""Pick PhysioNet/CinC Challenge 2018 training records for the three questions (same design as select_shhs.py).

    python select_cinc2018.py <raw_dir> <out_dir> [--n-stage 200] [--n-per-group 40] [--seed 0]

<raw_dir> holds age-sex.csv and <id>/<id>.hea + <id>/<id>.arousal for the training records (annotations only;
the signals are downloaded later, for the selected ids). Writes
    summary.csv    : per record AHI (scored apneas + hypopneas per hour of sleep), minutes per stage, age, sex
    ids_stage.txt  : stage differences and age -- AHI < 5, spread over age decades
    ids_apnea.txt  : apnea -- AHI groups <5, 5-15, 15-30, >=30, n per group, matched on age decade and sex
                     to the >=30 group
Eligible: >= 10 min each of W, LS, DS (N3) and REM (as in select_shhs.py).
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import datasets as D  # noqa: E402


def summarize(raw):
    import wfdb
    info = pd.read_csv(os.path.join(raw, "age-sex.csv")).set_index("Record")
    rows = []
    for r in sorted(d for d in os.listdir(raw) if os.path.isdir(os.path.join(raw, d))):
        base = os.path.join(raw, r, r)
        if not (os.path.exists(base + ".hea") and os.path.exists(base + ".arousal")):
            continue
        h = wfdb.rdheader(base)
        n_sec = int(h.sig_len / h.fs)
        st, ev, n_ev = D.cinc_annotations(base, n_sec, h.fs)
        sleep_h = (st >= 1).sum() / 3600
        rows.append({"record": r, "age": info.loc[r, "Age"] if r in info.index else np.nan,
                     "sex": info.loc[r, "Sex"] if r in info.index else None,
                     "ahi": n_ev / sleep_h if sleep_h > 0 else np.nan, "sleep_h": sleep_h,
                     **{f"min_{s}": (st == c).sum() / 60 for s, c in zip(["W", "LS", "DS", "REM"], range(4))}})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw")
    ap.add_argument("out")
    ap.add_argument("--n-stage", type=int, default=200)
    ap.add_argument("--n-per-group", type=int, default=40)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)
    s = summarize(a.raw)
    s.to_csv(os.path.join(a.out, "summary.csv"), index=False)
    d = s.dropna(subset=["ahi", "age", "sex"])
    d = d[(d[["min_W", "min_LS", "min_DS", "min_REM"]] >= 10).all(axis=1)].copy()
    d["dec"] = (d["age"] // 10).astype(int)

    low = d[d.ahi < 5]
    decs = sorted(low.dec.unique())
    # fill age decades as evenly as possible up to n_stage
    pick, left = [], a.n_stage
    groups = {k: g.sample(frac=1, random_state=a.seed) for k, g in low.groupby("dec")}
    while left > 0 and any(len(g) for g in groups.values()):
        for k in decs:
            if left and len(groups[k]):
                pick.append(groups[k].iloc[:1])
                groups[k] = groups[k].iloc[1:]
                left -= 1
    pick = pd.concat(pick) if pick else low.iloc[:0]
    _write(os.path.join(a.out, "ids_stage.txt"), pick)

    d["grp"] = pd.cut(d.ahi, [-np.inf, 5, 15, 30, np.inf], right=False, labels=["<5", "5-15", "15-30", ">=30"])
    sev = d[d.grp == ">=30"]
    sev = sev.sample(min(len(sev), a.n_per_group), random_state=a.seed)
    strata = sev.groupby(["dec", "sex"]).size()
    parts = [sev]
    for g in ["<5", "5-15", "15-30"]:
        pool = d[d.grp == g]
        for (dec, sx), n in strata.items():
            c = pool[(pool.dec == dec) & (pool.sex == sx)]
            parts.append(c.sample(min(len(c), n), random_state=int(rng.integers(1 << 30))))
    apnea = pd.concat(parts)
    _write(os.path.join(a.out, "ids_apnea.txt"), apnea)
    print(f"{len(s)} records, {len(d)} eligible (all 4 stages >= 10 min), {(d.ahi < 5).sum()} with AHI < 5")
    print("stage/age:", len(pick), "by decade", pick.dec.value_counts().sort_index().to_dict())
    print("apnea:", len(apnea), "by group", apnea.grp.value_counts().to_dict())


def _write(path, df):
    with open(path, "w") as f:
        for r in sorted(df["record"].unique()):
            f.write(f"{r}\n")


if __name__ == "__main__":
    main()
