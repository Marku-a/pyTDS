"""Part A (reproduction checks) and Part B (sharper / weaker) of SPEC_ncom.md from an analysis.py JSON
written with --save-raw.

    python ncom_report.py <analysis.json> <out.json> [--md out.md]
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations

import numpy as np
from scipy import stats

STAGES = ["W", "LS", "DS", "REM"]
CONTRASTS = [("LS", "DS"), ("W", "DS"), ("REM", "DS"), ("LS", "REM"), ("W", "REM")]
PRIMARY = ["atds", "atds_cap120", "pub_caltol"]
SECONDARY = ["atds_tol1", "atds_cap300"]
THRESH = (5.0, 7.0, 9.0)
B = 5000
SEED = 0
LEVEL_BONF = 1 - 0.05 / (len(PRIMARY) * len(CONTRASTS))


def dz(d):
    d = np.asarray(d, float)
    sd = d.std(ddof=1)
    return float(d.mean() / sd) if len(d) > 2 and sd > 0 else np.nan


def boot(f, n, level):
    rng = np.random.default_rng(SEED)
    v = np.array([f(rng.integers(0, n, n)) for _ in range(B)], float)
    v = v[np.isfinite(v)]
    lo = (1 - level) / 2
    return [float(np.quantile(v, lo)), float(np.quantile(v, 1 - lo))]


def kind(name):
    return "brain" if name.startswith("EEG_") else "organ"


def part_a(d, setting):
    names = d["nodes"]
    pairs = list(combinations(range(len(names)), 2))
    kinds = np.array(["-".join(sorted([kind(names[i]), kind(names[j])])) for i, j in pairs])
    cnt = np.array(d["raw"]["counts"][setting])                      # (S, P, 4, 2): stable, tested
    pooled = 100 * cnt[..., 0].sum(0) / np.maximum(cnt[..., 1].sum(0), 1)   # (P, 4) group-weighted %TDS
    out = {"setting": setting, "pooled_tds": pooled.tolist(), "pairs": [[names[i], names[j]] for i, j in pairs]}
    out["n_links"] = {str(t): {k: (pooled >= t)[(kinds == k) if k != "all" else slice(None)].sum(0).tolist()
                               for k in ["all", "brain-brain", "brain-organ", "organ-organ"]} for t in THRESH}
    out["mean_strength"] = {k: pooled[(kinds == k) if k != "all" else slice(None)].mean(0).tolist()
                            for k in ["all", "brain-brain", "brain-organ", "organ-organ"]}
    hr = np.array([names[i] == "HR" or names[j] == "HR" for i, j in pairs])
    out["hr_links_at7"] = (pooled[hr] >= 7).sum(0).tolist()
    # per-subject tests (Wilcoxon over subjects)
    tests = {}
    for m in ["n_links_sm", "mean_tds"]:
        M = np.array(d["metrics"][m][setting], float)                 # (S, 4)
        for a, b in [("W", "LS"), ("W", "REM"), ("LS", "REM"), ("REM", "DS"), ("W", "DS"), ("LS", "DS")]:
            x, y = M[:, STAGES.index(a)], M[:, STAGES.index(b)]
            ok = np.isfinite(x) & np.isfinite(y)
            dd = x[ok] - y[ok]
            tests[f"{m}:{a}-{b}"] = {"n": int(ok.sum()), "mean_a": float(x[ok].mean()), "mean_b": float(y[ok].mean()),
                                     "dz": dz(dd), "frac_pos": float((dd > 0).mean()),
                                     "p": float(stats.wilcoxon(dd).pvalue) if np.any(dd != 0) else 1.0}
    out["tests"] = tests
    s = {st: i for i, st in enumerate(STAGES)}
    L7 = np.array(out["n_links"]["7.0"]["all"])
    S_all = np.array(out["mean_strength"]["all"])
    bb = np.array(out["mean_strength"]["brain-brain"])
    nbb = np.array(out["n_links"]["7.0"]["brain-brain"])
    t = tests
    out["checks"] = {
        "R1 links W,LS > REM > DS (pooled, 7%)": bool(min(L7[s["W"]], L7[s["LS"]]) > L7[s["REM"]] > L7[s["DS"]]),
        "R1 per subject (n_links_sm): W>REM, LS>REM, REM>DS, p<0.05": bool(
            all(t[f"n_links_sm:{c}"]["p"] < 0.05 and t[f"n_links_sm:{c}"]["dz"] > 0 for c in ["W-REM", "LS-REM", "REM-DS"])),
        "R2 W vs LS not significant (n_links_sm)": bool(t["n_links_sm:W-LS"]["p"] >= 0.05),
        "R3 strength W,LS > REM,DS (pooled mean)": bool(min(S_all[s["W"]], S_all[s["LS"]]) > max(S_all[s["REM"]], S_all[s["DS"]])),
        "R4 brain-brain link count about constant (max-min <= 2 of 10)": bool(nbb.max() - nbb.min() <= 2),
        "R5 brain-brain strength: LS,DS > W > REM": bool(min(bb[s["LS"]], bb[s["DS"]]) > bb[s["W"]] > bb[s["REM"]]),
        "R6 no HR links in DS at 7%": bool(out["hr_links_at7"][s["DS"]] == 0),
    }
    return out


def part_b(d, metric="n_links_sm", settings=None):
    settings = settings or PRIMARY + SECONDARY
    M = {s: np.array(d["metrics"][metric][s], float) for s in ["published"] + settings if s in d["metrics"][metric]}
    rows = []
    for a, b in CONTRASTS:
        ia, ib = STAGES.index(a), STAGES.index(b)
        ok = np.ones(len(M["published"]), bool)
        for s in ["published"] + [x for x in PRIMARY if x in M]:
            ok &= np.isfinite(M[s][:, ia]) & np.isfinite(M[s][:, ib])
        d0 = M["published"][ok, ia] - M["published"][ok, ib]
        n = int(ok.sum())
        rows.append({"contrast": f"{a}-{b}", "setting": "published", "n": n, "dz": dz(d0),
                     "ci95": boot(lambda i: dz(d0[i]), n, 0.95), "frac_pos": float((d0 > 0).mean())})
        for s in settings:
            if s not in M:
                continue
            ok2 = ok & np.isfinite(M[s][:, ia]) & np.isfinite(M[s][:, ib])
            d1 = M[s][ok2, ia] - M[s][ok2, ib]
            d0b = M["published"][ok2, ia] - M["published"][ok2, ib]
            n2 = int(ok2.sum())
            g = dz(d1) - dz(d0b)
            ci95 = boot(lambda i: dz(d1[i]) - dz(d0b[i]), n2, 0.95)
            cib = boot(lambda i: dz(d1[i]) - dz(d0b[i]), n2, LEVEL_BONF)
            verdict = ("sharper" if cib[0] > 0 else "weaker" if cib[1] < 0 else
                       "suggestive sharper" if ci95[0] > 0 else "suggestive weaker" if ci95[1] < 0 else "no change")
            rows.append({"contrast": f"{a}-{b}", "setting": s, "n": n2, "dz": dz(d1),
                         "ci95": boot(lambda i: dz(d1[i]), n2, 0.95), "frac_pos": float((d1 > 0).mean()),
                         "dz_published_same_subjects": dz(d0b), "gain": g, "gain_ci95": ci95,
                         "gain_ci_bonf": cib, "family": "primary" if s in PRIMARY else "secondary",
                         "verdict": verdict})
    return rows


def main():
    global PRIMARY, SECONDARY, LEVEL_BONF
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--primary", default=",".join(PRIMARY), help="settings in the primary family")
    ap.add_argument("--secondary", default=",".join(SECONDARY))
    a = ap.parse_args()
    PRIMARY = [x for x in a.primary.split(",") if x]
    SECONDARY = [x for x in a.secondary.split(",") if x]
    LEVEL_BONF = 1 - 0.05 / (len(PRIMARY) * len(CONTRASTS))
    d = json.load(open(a.inp))
    res = {"source": a.inp, "stability_anchor": d["stability_anchor"], "assign": d.get("assign"),
           "n_subjects": d["n_subjects"],
           "params": {k: [v["window"], v["overlap"], v["max_lag"], v["tolerance"]] for k, v in d["params"].items()},
           "subjects_with_stage": d["subjects_with_stage"],
           "part_a": part_a(d, "published"),
           "primary": PRIMARY, "bonferroni_level": LEVEL_BONF,
           "part_b": {m: part_b(d, m) for m in ["n_links_sm", "n_links_rot", "excess_sm", "mean_tds"]}}
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps(res["part_a"]["checks"], indent=1))
    for r in res["part_b"]["n_links_sm"]:
        print(r["contrast"], r["setting"], r["n"], round(r["dz"], 2), r.get("gain") and round(r["gain"], 2),
              r.get("verdict", ""))


if __name__ == "__main__":
    main()
