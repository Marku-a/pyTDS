"""Request 1 of the NComm report (aTDS 120 s vs published), repeated on a PhysioNet cohort (addendum of SPEC_request4.md).

    python physionet_replication.py <analysis.json> <out.json>

Input: analysis.py JSON written with --stability-anchor any --max-window-seconds 120
--null-settings published,atds_mws120 --save-raw.
"""
from __future__ import annotations

import json
import sys
from itertools import combinations

import numpy as np

STAGES = ["W", "LS", "DS", "REM"]
CONTRASTS = [("LS", "DS"), ("W", "DS"), ("REM", "DS"), ("LS", "REM"), ("W", "REM")]
MAIN = "atds_mws120"
B = 5000
SEED = 0


def dz(d):
    d = np.asarray(d, float)
    sd = d.std(ddof=1) if len(d) > 2 else 0
    return float(d.mean() / sd) if sd > 0 else np.nan


def boot(f, n):
    rng = np.random.default_rng(SEED)
    v = np.array([f(rng.integers(0, n, n)) for _ in range(B)], float)
    v = v[np.isfinite(v)]
    return [float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))] if len(v) else [np.nan, np.nan]


def kind(name):
    return "brain" if "_" in name else "organ"


def group_network(d, s):
    """1a: all subjects' windows pooled per link and stage; link if pooled %TDS > per-link p95 of the
    setting's stage-matched draws."""
    names = d["nodes"]
    pairs = list(combinations(range(len(names)), 2))
    kinds = np.array(["-".join(sorted([kind(names[i]), kind(names[j])])) for i, j in pairs])
    cnt = np.array(d["raw"]["counts"][s], float)                           # (S, P, 4, 2)
    pooled = 100 * cnt[..., 0].sum(0) / np.maximum(cnt[..., 1].sum(0), 1)  # (P, 4)
    thr = np.nanpercentile(np.array(d["raw"]["sm_draws"][s], float), 95, axis=1)  # (P, 4)
    sig = pooled > thr
    out = {"n_links": sig.sum(0).tolist(), "n_pairs": len(pairs)}
    for k in ["brain-brain", "brain-organ", "organ-organ"]:
        m = kinds == k
        out[f"n_links_{k}"] = sig[m].sum(0).tolist()
        out[f"strength_{k}"] = pooled[m].mean(0).tolist()
        out[f"n_pairs_{k}"] = int(m.sum())
    out["strength"] = pooled.mean(0).tolist()
    if "HR" in names:
        h = np.array([names[i] == "HR" or names[j] == "HR" for i, j in pairs])
        out["hr_links"] = sig[h].sum(0).tolist()
    return out


def contrasts(d, metric, settings, ref="published"):
    """Paired d_z per contrast on subjects that have both stages under every setting in `settings`."""
    M = {s: np.array(d["metrics"][metric][s], float) for s in settings}
    rows = []
    for a, b in CONTRASTS:
        ia, ib = STAGES.index(a), STAGES.index(b)
        ok = np.all([np.isfinite(M[s][:, ia]) & np.isfinite(M[s][:, ib]) for s in settings], axis=0)
        n = int(ok.sum())
        row = {"contrast": f"{a}-{b}", "n": n}
        D = {s: M[s][ok, ia] - M[s][ok, ib] for s in settings}
        for s in settings:
            row[s] = dz(D[s])
        if ref in settings:
            for s in settings:
                if s != ref:
                    row[f"gain_{s}"] = dz(D[s]) - dz(D[ref])
                    row[f"gain_ci_{s}"] = boot(lambda i, s=s: dz(D[s][i]) - dz(D[ref][i]), n)
        rows.append(row)
    return rows


def main():
    d = json.load(open(sys.argv[1]))
    assert d["stability_anchor"] == "any"
    P = lambda s: [d["params"][s][k] for k in ("window", "overlap", "max_lag", "tolerance")]  # noqa: E731
    nw = {s: np.array(d["n_windows"][s]) for s in d["n_windows"]}
    all4 = {s: int(np.sum(np.all(nw[s] >= 3, axis=1))) for s in nw}
    out = {
        "source": sys.argv[1], "n_subjects": d["n_subjects"], "nodes": d["nodes"], "stability_anchor": "any",
        "params": {s: P(s) for s in ["published", MAIN]},
        "subjects_all4": all4,
        "r1a": {s: group_network(d, s) for s in ["published", MAIN]},
        "r1b": {m: contrasts(d, m, ["published", MAIN]) for m in ["n_links_sm", "mean_tds"]},
    }
    json.dump(out, open(sys.argv[2], "w"), indent=1)
    print("params", out["params"], "\nall4", all4)
    for s, g in out["r1a"].items():
        print("1a", s, g["n_links"], np.round(g["strength"], 1).tolist(), g.get("hr_links"))
    for m, rows in out["r1b"].items():
        for r in rows:
            print("1b", m, r["contrast"], r["n"], round(r["published"], 2), round(r[MAIN], 2),
                  np.round(r[f"gain_ci_{MAIN}"], 2).tolist())


if __name__ == "__main__":
    main()
