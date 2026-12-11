"""Request 4 (age, apnea): tables from analysis.py outputs, as pre-registered in SPEC_request4.md.

    python request4_report.py <results_dir> <out_json>

Reads <results_dir>/{cinc2018_stage,sleepedf,cinc2018_apnea,ucddb}_r4.json and writes one JSON with
  - Spearman rho (age; AHI partial on age) per cohort, measure, stage and setting, 95 % bootstrap CI,
  - paired bootstrap CI of rho(aTDS 120 s) - rho(published) on the same resampled subjects,
  - mean of each measure per AHI group (CinC apnea set),
  - within-subject event vs event-free light-sleep windows (from analysis.py).
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy import stats

STAGES = ["W", "LS", "DS", "REM"]
SETS = ["published", "atds_mws120"]  # request 4 compares these two
MEASURES = ["n_links_sm", "mean_tds", "n_links_sm_brain-brain", "n_links_sm_brain-organ",
            "mean_tds_brain-brain", "mean_tds_brain-organ"]
B = 5000
SEED = 0


def _rank_resid(y, x, z):
    ry, rx = stats.rankdata(y), stats.rankdata(x)
    if z is not None:
        rz = stats.rankdata(z)
        rz = rz - rz.mean()
        vz = float(rz @ rz)
        ry = ry - (ry @ rz) / vz * rz
        rx = rx - (rx @ rz) / vz * rz
    return ry, rx


def rho(y, x, z=None):
    ry, rx = _rank_resid(y, x, z)
    if ry.std() == 0 or rx.std() == 0:
        return np.nan
    return float(np.corrcoef(ry, rx)[0, 1])


def corr_rows(d, cov, partial=None):
    subs = d["subjects"]
    x = np.array([np.nan if s.get(cov) is None else float(s[cov]) for s in subs])
    z = None if partial is None else np.array([np.nan if s.get(partial) is None else float(s[partial])
                                               for s in subs])
    rows = []
    for m in MEASURES:
        if m not in d["metrics"]:
            continue
        for k, st in enumerate(STAGES):
            Y = {s: np.array(d["metrics"][m][s], float)[:, k] for s in SETS}
            ok = np.isfinite(x) & np.all([np.isfinite(Y[s]) for s in SETS], axis=0)
            if z is not None:
                ok &= np.isfinite(z)
            n = int(ok.sum())
            if n < 8:
                continue
            zz = None if z is None else z[ok]
            r = {s: rho(Y[s][ok], x[ok], zz) for s in SETS}
            rng = np.random.default_rng(SEED)
            bs = np.full((B, 2), np.nan)
            for b in range(B):
                i = rng.integers(0, n, n)
                bs[b] = [rho(Y[s][ok][i], x[ok][i], None if zz is None else zz[i]) for s in SETS]
            diff = bs[:, 1] - bs[:, 0]
            row = {"measure": m, "stage": st, "n": n, "covariate": cov, "partial": partial}
            for j, s in enumerate(SETS):
                row[s] = {"rho": r[s], "ci": np.nanpercentile(bs[:, j], [2.5, 97.5]).tolist(),
                          "p": _p(r[s], n, zz is not None)}
            row["diff"] = {"value": r[SETS[1]] - r[SETS[0]], "ci": np.nanpercentile(diff, [2.5, 97.5]).tolist()}
            rows.append(row)
    return rows


def _p(r, n, partial):
    if not np.isfinite(r):
        return np.nan
    df = n - 2 - int(partial)
    t = r * np.sqrt(df / max(1e-12, 1 - r * r))
    return float(2 * stats.t.sf(abs(t), df))


def group_means(d):
    ahi = np.array([s["ahi"] for s in d["subjects"]], float)
    age = np.array([s.get("age", np.nan) for s in d["subjects"]], float)
    edges = [(-np.inf, 5, "<5"), (5, 15, "5-15"), (15, 30, "15-30"), (30, np.inf, ">=30")]
    out = {}
    for lo, hi, lab in edges:
        g = (ahi >= lo) & (ahi < hi)
        out[lab] = {"n": int(g.sum()), "age_mean": float(np.nanmean(age[g])),
                    "ahi_median": float(np.median(ahi[g]))}
        for m in ["n_links_sm", "mean_tds"]:
            for s in SETS:
                v = np.array(d["metrics"][m][s], float)[g]
                out[lab][f"{m}|{s}"] = np.nanmean(v, axis=0).tolist()
    return out


def main():
    res, out_path = sys.argv[1], sys.argv[2]
    L = lambda n: json.load(open(os.path.join(res, f"{n}_r4.json")))  # noqa: E731
    out = {"settings_params": {}, "age": {}, "ahi": {}, "ahi_groups": {}, "events": {}, "cohorts": {}}
    for name in ["cinc2018_stage", "sleepedf", "cinc2018_apnea", "ucddb"]:
        p = os.path.join(res, f"{name}_r4.json")
        if not os.path.exists(p):
            continue
        d = L(name)
        assert d["stability_anchor"] == "any", name
        ages = [s.get("age") for s in d["subjects"] if s.get("age") is not None]
        ahis = [s.get("ahi") for s in d["subjects"] if s.get("ahi") is not None]
        out["cohorts"][name] = {"n": d["n_subjects"], "nodes": len(d["nodes"]),
                                "age_range": [min(ages), max(ages)] if ages else None,
                                "ahi_range": [min(ahis), max(ahis)] if ahis else None,
                                "subjects_with_stage": {s: d["subjects_with_stage"][s] for s in SETS},
                                "null_p95": {s: d["null_p95_median_over_links"]["sm"][s] for s in SETS}}
        out["settings_params"][name] = {s: {k: d["params"][s][k] for k in ("window", "overlap", "max_lag", "tolerance")}
                                        for s in SETS}
        if name in ("cinc2018_stage", "sleepedf"):
            out["age"][name] = corr_rows(d, "age")
        if name in ("cinc2018_apnea", "ucddb"):
            out["ahi"][name] = corr_rows(d, "ahi", partial="age")
            out["events"][name] = {s: {k: v for k, v in d.get("apnea_events", {}).get(s, {}).items()
                                       if k != "per_subject"} for s in SETS}
        if name == "cinc2018_apnea":
            out["ahi_groups"][name] = group_means(d)
        print(name, "done", flush=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print("wrote", out_path)


if __name__ == "__main__":
    main()
