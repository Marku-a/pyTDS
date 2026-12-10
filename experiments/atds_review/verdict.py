"""Apply the SPEC v1 §6 verdict rule to the physiology rows (H1, H5) with Holm correction.

For each dataset and each aTDS variant (atds_limit, atds_nolimit):
  dAUC vs published, vs rescaled, vs xcorr; record-cluster bootstrap (B=5000) for CI and a two-sided
  bootstrap p (2*min(P(d<=0), P(d>=0))). Holm over datasets (family H5) per variant.
  H1 on real data = cross-subject FPR (Wilson upper <= 0.075) from the summary file.
Output: results/verdict_physio.csv
Usage: python experiments/atds_review/verdict.py
"""
from __future__ import annotations

import glob
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
B = 5000


def auc_fast(pos, neg):
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    allv = np.concatenate([pos, neg])
    ranks = pd.Series(allv).rank().to_numpy()
    return (ranks[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def stat_by_record(df, col):
    """dict record -> (pos array, neg array) for one variant's score column."""
    out = {}
    for rec, g in df.groupby("record"):
        out[rec] = (g.loc[g.test == "within", col].to_numpy(), g.loc[g.test == "cross", col].to_numpy())
    return out


def pooled_auc(d, recs):
    pos = np.concatenate([d[r][0] for r in recs]) if len(recs) else np.array([])
    neg = np.concatenate([d[r][1] for r in recs]) if len(recs) else np.array([])
    return auc_fast(pos, neg)


def holm(p):
    p = np.asarray(p, float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for k, i in enumerate(order):
        run = max(run, min(1.0, (m - k) * p[i]))
        adj[i] = run
    return adj


def main():
    rows = []
    for f in sorted(glob.glob(os.path.join(RES, "physio_*_rows.csv"))):
        ds = os.path.basename(f)[len("physio_"):-len("_rows.csv")]
        r = pd.read_csv(f)
        if "record" not in r or "test" not in r:
            continue
        summ = pd.read_csv(os.path.join(RES, f"physio_{ds}_summary.csv")).set_index("variant")
        per = {v: stat_by_record(g, "score") for v, g in r.groupby("variant")}
        per["xcorr"] = stat_by_record(r[r.variant == "published"], "xcorr")
        recs = np.array(sorted(per["published"].keys()))
        rng = np.random.default_rng(20261210)
        boots = [recs[rng.integers(0, len(recs), len(recs))] for _ in range(B)]
        base = {k: pooled_auc(per[k], recs) for k in per}
        bdist = {k: np.array([pooled_auc(per[k], b) for b in boots]) for k in per}
        for v in ("atds_limit", "atds_nolimit"):
            if v not in per:
                continue
            row = dict(dataset=ds, variant=v, n_records=len(recs), auc=base[v], auc_published=base["published"],
                       auc_rescaled=base.get("rescaled", np.nan), auc_xcorr=base["xcorr"])
            for ref in ("published", "rescaled", "xcorr"):
                if ref not in per:
                    continue
                d = bdist[v] - bdist[ref]
                row[f"d_{ref}"] = base[v] - base[ref]
                row[f"d_{ref}_lo"], row[f"d_{ref}_hi"] = np.nanpercentile(d, [2.5, 97.5])
                row[f"p_{ref}"] = min(1.0, 2 * min(np.nanmean(d <= 0), np.nanmean(d >= 0)))
            row["fpr"] = summ.loc[v, "fpr"]
            row["fpr_hi"] = summ.loc[v, "fpr_hi"]
            rows.append(row)
    out = pd.DataFrame(rows)
    for v, g in out.groupby("variant"):
        out.loc[g.index, "p_published_holm"] = holm(g["p_published"].to_numpy())
    out["H1_ok"] = out["fpr_hi"] <= 0.075
    out["gain_sig"] = (out["d_published"] > 0) & (out["p_published_holm"] < 0.05)
    out["not_worse_rescaled"] = out["d_rescaled"] >= -0.02
    out["not_worse_xcorr"] = out["d_xcorr"] >= -0.02

    def verdict(x):
        if not x.H1_ok:
            return "does not work (FPR)"
        if not x.gain_sig:
            return "no significant gain over published"
        if not (x.not_worse_rescaled and x.not_worse_xcorr):
            return "improves TDS but a simpler method does as well"
        return "works"

    out["verdict"] = out.apply(verdict, axis=1)
    # Post hoc (after Phase 3 review; labelled post hoc in REPORT): H1 on the point FPR, and rule (c) as
    # non-inferiority on the CI (lower bound of d >= -0.02) instead of the point estimate.
    out["H1_point_ok"] = out["fpr"] <= 0.05
    out["noninf_rescaled_ci"] = out["d_rescaled_lo"] >= -0.02
    out["noninf_xcorr_ci"] = out["d_xcorr_lo"] >= -0.02

    def verdict_posthoc(x):
        if not x.H1_point_ok:
            return "FPR > 0.05"
        if not x.gain_sig:
            return "no significant gain over published"
        if not (x.noninf_rescaled_ci and x.noninf_xcorr_ci):
            return "improves TDS but a simpler method does as well or better"
        return "works"

    out["verdict_posthoc"] = out.apply(verdict_posthoc, axis=1)
    out.to_csv(os.path.join(RES, "verdict_physio.csv"), index=False)
    pd.set_option("display.width", 250)
    print(out[["dataset", "variant", "n_records", "auc", "auc_published", "d_published", "d_published_lo",
               "d_published_hi", "p_published_holm", "d_rescaled", "d_xcorr", "fpr", "fpr_hi", "verdict", "verdict_posthoc"]]
          .round(3).to_string(index=False))


if __name__ == "__main__":
    main()
