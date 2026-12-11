"""Stage-wise physiological networks with published TDS vs aTDS, two nulls, stage contrasts, covariates.

    python analysis.py <cache_dir> <out_json> [--n-draws 200] [--n-rot 10] [--workers 4] [--max-subjects N]

<cache_dir> holds the per-subject .npz files written by prepare.py (any cohort: sleepedf, ucddb, shhs).

Settings (one parameter set per setting for the whole cohort; all TDS via pyTDS):
    published   window 60, step 30, max lag 30, tolerance 1 (Bashan et al. 2012), 1-Hz samples.
    atds        pyTDS.adaptive_params(cohort, hypnograms=..., max_window=stage_window_cap(hypnograms)):
                Bartlett window inside stage bouts, capped for stage-wise networks; tolerance
                calibrated on rotations.
    atds_nocap  pyTDS.adaptive_params(cohort) as in the brief (whole-night Bartlett factor, 10 % ceiling);
                real scores only, to show the window problem.
    ablations   pub_caltol (published window, calibrated tolerance), atds_tol1 (aTDS window, tolerance 1).

Nulls:
    stage-matched cross-subject surrogates (pyTDS.stage_matched_null): per link and stage, 95th percentile
    -> link significant in a subject/stage if its TDS exceeds it (as in Bashan et al. 2012).
    rotation null (aTDS): y circularly rotated within the subject; per link and stage, 95th percentile of the
    rotations pooled over subjects.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
import time
from dataclasses import asdict, replace
from itertools import combinations
from multiprocessing import Pool

import warnings

import numpy as np
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import datasets as D  # noqa: E402
import pyTDS  # noqa: E402
from pyTDS import TDSParams  # noqa: E402
from pyTDS.core import stable_label, tested_mask, time_delay_interaction  # noqa: E402
from pyTDS.stages import (stage_matched_surrogate, stage_scores, stage_window_cap,  # noqa: E402
                          window_stages, window_starts)

STAGES = ["W", "LS", "DS", "REM"]
CODES = (0, 1, 2, 3)
CONTRASTS = [("LS", "DS"), ("W", "DS"), ("REM", "DS"), ("LS", "REM"), ("W", "REM")]
PURITY = 0.8
SEED = 0
N_BOOT = 5000
G: dict = {}


# ───────────────────────────────────────────────────────────── data / params

def load(cache_dir, max_subjects=None):
    files = sorted(glob.glob(os.path.join(cache_dir, "*.npz")))
    subs = [D.load_cached(f) for f in files]
    subs = [s for s in subs if (s["stages"] >= 1).sum() > 3600]          # at least 1 h of sleep
    if max_subjects:
        subs = subs[:max_subjects]
    return subs


def node_kind(name):
    return "brain" if "_" in name else "organ"


def make_settings(subs, caps=(), stability_anchor="end", max_window_seconds=(), mws_hypnograms=True):
    X = [s["X"] for s in subs]
    H = [s["stages"] for s in subs]
    cap = stage_window_cap(H, codes=CODES)
    base = TDSParams(stability_anchor=stability_anchor)
    pa, ia = pyTDS.adaptive_params(X, hypnograms=H, max_window=cap, seed=SEED, base=base, return_info=True)
    pn, inn = pyTDS.adaptive_params(X, seed=SEED, calibrate=False, base=base, return_info=True)
    pub = base
    pc, ic = pyTDS.calibrate_tolerance(pub, _calib_pairs(X), seed=SEED)
    settings = {
        "published": pub,
        "atds": pa,
        "atds_nocap": replace(pn, tolerance=1),
        "pub_caltol": pc,
        "atds_tol1": replace(pa, tolerance=1),
    }
    for c in caps:
        pc_, ic_ = pyTDS.adaptive_params(X, hypnograms=H, max_window=int(c), seed=SEED, base=base, return_info=True)
        settings[f"atds_cap{int(c)}"] = pc_
    for m in max_window_seconds:
        # the package route: TDSParams(fs=1, max_window_seconds=m) passed as base to adaptive_params
        bm = replace(base, fs=1.0, max_window_seconds=float(m))
        pm, im = pyTDS.adaptive_params(X, hypnograms=H if mws_hypnograms else None, seed=SEED, base=bm,
                                       return_info=True)
        settings[f"atds_mws{int(m)}"] = pm
    info = {"stage_window_cap": cap, "atds": _clean(ia), "atds_nocap": _clean(inn), "pub_caltol": _clean(ic)}
    return settings, info


def _calib_pairs(X, n=50):
    rng = np.random.default_rng(SEED)
    combos = [(k, i, j) for k in range(len(X)) for i, j in combinations(range(X[0].shape[1]), 2)]
    sel = rng.choice(len(combos), min(n, len(combos)), replace=False)
    return [(X[combos[c][0]][:, combos[c][1]], X[combos[c][0]][:, combos[c][2]]) for c in sel]


def _clean(d):
    out = {}
    for k, v in d.items():
        if k == "bartlett_per_system_max":
            v = {"median": float(np.median(v)), "min": float(np.min(v)), "max": float(np.max(v))}
        if k == "null_by_tolerance":
            v = {str(t): r for t, r in v.items()}
        out[k] = v
    return out


# ───────────────────────────────────────────────────────────── workers

def _labels(x, y, p):
    tau = time_delay_interaction(x, y, p)[0]
    return stable_label(tau, p)


def _ws(st, p, valid=None):
    """Stage of each window: 'purity' (>= 80 % of its samples, default) or 'center' (stage of the window's
    middle sample, as in the MSc-project reproduction of Bashan et al. 2012). Windows that contain a sample
    marked invalid (a gap in the raw recording, filled only to keep the FFT defined) get no stage."""
    starts = window_starts(len(st), p)
    if G.get("assign", "purity") == "center":
        c = np.asarray(st)[starts + p.window // 2].astype(int)
        out = np.where(np.isin(c, CODES), c, -1)
    else:
        out = window_stages(st, p, PURITY, CODES)
    if valid is not None and not np.all(valid):
        cs = np.concatenate([[0], np.cumsum(~np.asarray(valid, bool))])
        out[(cs[starts + p.window] - cs[starts]) > 0] = -1
    return out


def _scores(lab, ws, p, codes=CODES):
    """Per-stage TDS (%) over the windows the stability rule tests (all for "any"/"end")."""
    return stage_scores(lab, ws, codes, tested=tested_mask(len(lab), p))


def _counts(lab, ws, p):
    """Stable and tested window counts per stage (for group-weighted pooling as in Bashan et al. 2012)."""
    t = tested_mask(len(lab), p)
    return np.array([[float(np.sum(lab[(ws == c) & t])), float(np.sum((ws == c) & t))] for c in CODES])


def _event_classes(ev, st, p):
    """Window class for the apnea analysis: 1 = event window (>= 10 s of events), 0 = event-free, -1 other.
    Only light-sleep windows (stage LS) are classed."""
    starts = window_starts(len(st), p)
    cs = np.concatenate([[0], np.cumsum(ev)])
    n_ev = cs[starts + p.window] - cs[starts]
    ws = window_stages(st, p, PURITY, CODES)
    cl = np.full(len(starts), -1)
    cl[(ws == 1) & (n_ev == 0)] = 0
    cl[(ws == 1) & (n_ev >= 10)] = 1
    return cl


def w_real(s):
    sub = G["subs"][s]
    X, st, ev = sub["X"], sub["stages"], sub["events"]
    out = {}
    for name, p in G["settings"].items():
        ws = _ws(st, p, sub["valid"])
        cl = _event_classes(ev, st, p) if ev.any() else None
        res = np.full((len(G["pairs"]), 4), np.nan)
        cnt = np.zeros((len(G["pairs"]), 4, 2))
        evr = np.full((len(G["pairs"]), 2), np.nan)
        for k, (i, j) in enumerate(G["pairs"]):
            lab = _labels(X[:, i], X[:, j], p)
            res[k] = _scores(lab, ws, p)
            cnt[k] = _counts(lab, ws, p)
            if cl is not None:
                evr[k] = _scores(lab, cl, p, (0, 1))
        n_win = np.array([(ws == c).sum() for c in CODES])
        out[name] = {"tds": res, "n_win": n_win, "events": evr, "counts": cnt}
    return s, out


def w_rot(s):
    sub = G["subs"][s]
    X, st, ev = sub["X"], sub["stages"], sub["events"]
    rng = np.random.default_rng(SEED + 1000 + s)
    out = {}
    for name in G["null_settings"]:
        p = G["settings"][name]
        n = len(st)
        lo = max(p.window, n // 10)
        ws = _ws(st, p, sub["valid"])
        cl = _event_classes(ev, st, p) if ev.any() else None
        res = np.full((len(G["pairs"]), G["n_rot"], 4), np.nan)
        evr = np.full((len(G["pairs"]), G["n_rot"], 2), np.nan)
        for k, (i, j) in enumerate(G["pairs"]):
            for r in range(G["n_rot"]):
                lab = _labels(X[:, i], np.roll(X[:, j], int(rng.integers(lo, n - lo))), p)
                res[k, r] = _scores(lab, ws, p)
                if cl is not None:
                    evr[k, r] = _scores(lab, cl, p, (0, 1))
        out[name] = {"tds": res, "events": evr}
    return s, out


def w_sm(k):
    i, j = G["pairs"][k]
    rng = np.random.default_rng(SEED + 5000 + k)
    subs = G["subs"]
    out = {}
    draws = [tuple(rng.choice(len(subs), 2, replace=False)) for _ in range(G["n_draws"])]
    for name in G["null_settings"]:
        p = G["settings"][name]
        res = np.full((G["n_draws"], 4), np.nan)
        r2 = np.random.default_rng(SEED + 9000 + k)
        for d, (a, b) in enumerate(draws):
            ha = subs[a]["stages"]
            y, miss = stage_matched_surrogate(subs[b]["X"][:, j], subs[b]["stages"], ha, r2, CODES)
            lab = _labels(subs[a]["X"][:, i], y, p)
            r = _scores(lab, _ws(ha, p, subs[a]["valid"]), p)
            for c in miss:
                r[c] = np.nan
            res[d] = r
        out[name] = res
    return k, out


# ───────────────────────────────────────────────────────────── statistics

def boot_ci(f, n, rng, B=N_BOOT):
    v = []
    for _ in range(B):
        idx = rng.integers(0, n, n)
        v.append(f(idx))
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] if len(v) else [np.nan, np.nan]


def dz(d):
    d = np.asarray(d, float)
    sd = d.std(ddof=1)
    return float(d.mean() / sd) if len(d) > 2 and sd > 0 else np.nan


def contrast_table(metric, settings_list):
    """metric[setting]: (n_sub, 4). Paired Cohen dz per contrast, bootstrap CI, and gain vs published."""
    rows = []
    for a, b in CONTRASTS:
        ia, ib = STAGES.index(a), STAGES.index(b)
        ok = np.ones(len(next(iter(metric.values()))), bool)
        for s in settings_list:
            ok &= np.isfinite(metric[s][:, ia]) & np.isfinite(metric[s][:, ib])
        diffs = {s: metric[s][ok, ia] - metric[s][ok, ib] for s in settings_list}
        n = int(ok.sum())
        for s in settings_list:
            d = diffs[s]
            rng = np.random.default_rng(SEED)
            row = {"contrast": f"{a}-{b}", "setting": s, "n": n, "mean_diff": float(d.mean()) if n else np.nan,
                   "dz": dz(d), "ci": boot_ci(lambda idx: dz(d[idx]), n, rng) if n > 2 else [np.nan, np.nan],
                   "frac_positive": float((d > 0).mean()) if n else np.nan,
                   "p_wilcoxon": float(stats.wilcoxon(d).pvalue) if n > 5 and np.any(d != 0) else np.nan}
            if s != "published" and "published" in diffs and n > 2:
                d0 = diffs["published"]
                rng = np.random.default_rng(SEED)
                row["gain_vs_published"] = dz(d) - dz(d0)
                row["gain_ci"] = boot_ci(lambda idx: dz(d[idx]) - dz(d0[idx]), n, rng)
            rows.append(row)
    return rows


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    o = np.argsort(pv)
    r = pv[o] * len(pv) / (np.arange(len(pv)) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    qq = np.empty_like(pv)
    qq[o] = np.minimum(r, 1)
    q[ok] = qq
    return q


def link_level(tds, contrast):
    """Per link: Wilcoxon paired test of the contrast across subjects; BH-FDR. tds: (S, P, 4)."""
    a, b = (STAGES.index(c) for c in contrast)
    ps, signs = [], []
    for k in range(tds.shape[1]):
        x, y = tds[:, k, a], tds[:, k, b]
        ok = np.isfinite(x) & np.isfinite(y)
        d = x[ok] - y[ok]
        ps.append(stats.wilcoxon(d).pvalue if ok.sum() > 5 and np.any(d != 0) else np.nan)
        signs.append(np.sign(np.median(d)) if ok.sum() else 0)
    q = bh(ps)
    sig = q < 0.05
    return {"n_links_fdr05": int(np.sum(sig)), "n_pos": int(np.sum(sig & (np.array(signs) > 0))),
            "n_neg": int(np.sum(sig & (np.array(signs) < 0))), "n_tested": int(np.isfinite(q).sum())}


def stage_classification(tds):
    """Leave-one-subject-out nearest-centroid classification of the stage from the link-TDS vector."""
    S = tds.shape[0]
    full = [s for s in range(S) if np.all(np.isfinite(tds[s]))]
    if len(full) < 5:
        return {"n_subjects": len(full), "accuracy": np.nan}
    correct = total = 0
    for t in full:
        tr = [s for s in full if s != t]
        Xtr = np.concatenate([tds[tr, :, c] for c in range(4)])
        mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9
        cents = np.array([((tds[tr, :, c] - mu) / sd).mean(0) for c in range(4)])
        for c in range(4):
            z = (tds[t, :, c] - mu) / sd
            correct += int(np.argmin(((cents - z) ** 2).sum(1)) == c)
            total += 1
    return {"n_subjects": len(full), "accuracy": correct / total}


def corr_table(metric, cov, settings_list, label, partial=None):
    """Spearman correlation of per-stage metric with a covariate (optionally partial on `partial`)."""
    rows = []
    for k, st in enumerate(STAGES):
        for s in settings_list:
            y = metric[s][:, k]
            ok = np.isfinite(y) & np.isfinite(cov)
            if partial is not None:
                ok &= np.isfinite(partial)
            n = int(ok.sum())
            if n < 8:
                continue
            yy, xx = y[ok], cov[ok]
            zz = partial[ok] if partial is not None else None

            def rho(idx, yy=yy, xx=xx, zz=zz):
                ry, rx = stats.rankdata(yy[idx]), stats.rankdata(xx[idx])
                if zz is not None:
                    rz = stats.rankdata(zz[idx])
                    rz = rz - rz.mean()
                    vz = float(rz @ rz)
                    if vz == 0:
                        return np.nan
                    ry = ry - (ry @ rz) / vz * rz
                    rx = rx - (rx @ rz) / vz * rz
                if ry.std() == 0 or rx.std() == 0:
                    return np.nan
                return float(np.corrcoef(ry, rx)[0, 1])
            r = rho(np.arange(n))
            t = r * np.sqrt((n - 2 - (zz is not None)) / max(1e-12, 1 - r * r)) if np.isfinite(r) else np.nan
            pv = float(2 * stats.t.sf(abs(t), n - 2 - (zz is not None))) if np.isfinite(t) else np.nan
            rows.append({"covariate": label, "stage": st, "setting": s, "n": n, "rho": r, "p": pv,
                         "ci": boot_ci(rho, n, np.random.default_rng(SEED), B=1000)})
    return rows


# ───────────────────────────────────────────────────────────── main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cache")
    ap.add_argument("out")
    ap.add_argument("--n-draws", type=int, default=200)
    ap.add_argument("--n-rot", type=int, default=10)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--max-subjects", type=int, default=None)
    ap.add_argument("--caps", default="90,120,300,600", help="extra fixed window caps for the sensitivity sweep")
    ap.add_argument("--stability-anchor", default="end", choices=["end", "any", "center"],
                    help="stability rule for every setting: 'any' is the pyTDS default (Bashan et al. 2012), "
                         "'center' the Bartsch/TDS.m middle-point rule, 'end' causal")
    ap.add_argument("--max-window-seconds", default="",
                    help="comma-separated aTDS window limits in seconds via TDSParams.max_window_seconds")
    ap.add_argument("--mws-no-hypnograms", action="store_true",
                    help="--max-window-seconds settings use the whole-night Bartlett factor (as in the brief)")
    ap.add_argument("--assign", default="purity", choices=["purity", "center"],
                    help="window-to-stage assignment: >= 80 %% of samples (purity) or the middle sample (center)")
    ap.add_argument("--null-settings", default=None,
                    help="comma-separated settings that get the nulls (default: all except atds_nocap)")
    ap.add_argument("--save-raw", action="store_true",
                    help="also store per-subject link TDS, stable/tested counts and the stage-matched draws")
    a = ap.parse_args()
    caps = [int(c) for c in a.caps.split(",") if c]
    t0 = time.time()

    subs = load(a.cache, a.max_subjects)
    names = D.NAMES[_dataset_of(a.cache, subs)]
    P = len(names)
    pairs = list(combinations(range(P), 2))
    mws = [float(x) for x in a.max_window_seconds.split(",") if x]
    settings, pinfo = make_settings(subs, caps, a.stability_anchor, mws, not a.mws_no_hypnograms)
    print("params:", {k: (v.window, v.overlap, v.max_lag, v.tolerance) for k, v in settings.items()},
          "cap", pinfo["stage_window_cap"], f"{time.time() - t0:.0f}s", flush=True)
    null_settings = (a.null_settings.split(",") if a.null_settings else
                     ["published", "atds", "pub_caltol", "atds_tol1"] + [k for k in settings if k.startswith("atds_cap")])
    G.update(subs=subs, settings=settings, pairs=pairs, n_rot=a.n_rot, n_draws=a.n_draws, assign=a.assign,
             null_settings=null_settings)

    with Pool(a.workers) as pool:
        real = dict(pool.imap_unordered(w_real, range(len(subs))))
        print(f"real done {time.time() - t0:.0f}s", flush=True)
        sm = dict(pool.imap_unordered(w_sm, range(len(pairs))))
        print(f"stage-matched null done {time.time() - t0:.0f}s", flush=True)
        rot = dict(pool.imap_unordered(w_rot, range(len(subs))))
        print(f"rotation null done {time.time() - t0:.0f}s", flush=True)

    S = len(subs)
    allset = list(settings)
    nullset = G["null_settings"]
    TDS = {s: np.stack([real[k][s]["tds"] for k in range(S)]) for s in allset}            # (S, P, 4)
    NWIN = {s: np.stack([real[k][s]["n_win"] for k in range(S)]) for s in allset}         # (S, 4)
    SM = {s: np.stack([sm[k][s] for k in range(len(pairs))]) for s in nullset}             # (P, D, 4)
    ROT = {s: np.stack([rot[k][s]["tds"] for k in range(S)]) for s in nullset}             # (S, P, R, 4)

    thr_sm = {s: np.nanpercentile(SM[s], 95, axis=1) for s in nullset}                    # (P, 4)
    thr_rot = {s: np.nanpercentile(ROT[s].transpose(1, 3, 0, 2).reshape(len(pairs), 4, -1), 95, axis=2)
               for s in nullset}
    kinds = np.array([f"{node_kind(names[i])}-{node_kind(names[j])}".replace("organ-brain", "brain-organ")
                      for i, j in pairs])

    def nsig(s, thr, mask=None):
        m = TDS[s] > thr[None]
        m = np.where(np.isfinite(TDS[s]), m, np.nan)
        if mask is not None:
            m = m[:, mask]
        return np.nansum(m, axis=1) * np.where(np.all(np.isnan(m), axis=1), np.nan, 1)

    metrics = {
        "mean_tds": {s: np.nanmean(TDS[s], axis=1) for s in allset},
        "n_links_sm": {s: nsig(s, thr_sm[s]) for s in nullset},
        "n_links_rot": {s: nsig(s, thr_rot[s]) for s in nullset},
        "excess_sm": {s: np.nanmean(TDS[s] - np.nanmean(SM[s], axis=1)[None], axis=1) for s in nullset},
    }
    for kind in ["brain-brain", "brain-organ", "organ-organ"]:
        msk = kinds == kind
        if msk.any():
            metrics[f"n_links_sm_{kind}"] = {s: nsig(s, thr_sm[s], msk) for s in nullset}
            metrics[f"mean_tds_{kind}"] = {s: np.nanmean(TDS[s][:, msk], axis=1) for s in allset}
    # with the uncapped window most stages have no usable window: mean_tds is NaN there
    main_set = list(G["null_settings"])

    out = {
        "cache": os.path.basename(os.path.normpath(a.cache)), "n_subjects": S, "nodes": names,
        "n_pairs": len(pairs), "n_draws": a.n_draws, "n_rot": a.n_rot, "stability_anchor": a.stability_anchor,
        "subjects": [s["meta"] for s in subs],
        "params": {k: asdict(v) for k, v in settings.items()}, "param_info": pinfo,
        "stage_minutes": np.stack([[(s["stages"] == c).sum() / 60 for c in CODES] for s in subs]).tolist(),
        "n_windows": {s: NWIN[s].tolist() for s in allset},
        "subjects_with_stage": {s: (NWIN[s] >= 3).sum(0).tolist() for s in allset},
        "null_mean": {"sm": {s: np.nanmean(SM[s], axis=(0, 1)).tolist() for s in nullset},
                      "rot": {s: np.nanmean(ROT[s], axis=(0, 1, 2)).tolist() for s in nullset}},
        "null_p95_median_over_links": {"sm": {s: np.nanmedian(thr_sm[s], 0).tolist() for s in nullset},
                                       "rot": {s: np.nanmedian(thr_rot[s], 0).tolist() for s in nullset}},
        "metrics": {m: {s: v.tolist() for s, v in d.items()} for m, d in metrics.items()},
        "stage_means": {m: {s: _mean_se(v) for s, v in d.items()} for m, d in metrics.items()},
        "contrasts": {m: contrast_table(d, [s for s in main_set if s in d]) for m, d in metrics.items()},
        "link_level": {s: {f"{x}-{y}": link_level(TDS[s], (x, y)) for x, y in CONTRASTS} for s in main_set},
        "stage_classification": {s: stage_classification(TDS[s]) for s in main_set},
        "link_matrix_mean": {s: np.nanmean(TDS[s], axis=0).tolist() for s in main_set},
        "link_frac_sig_sm": {s: np.nanmean(np.where(np.isfinite(TDS[s]), TDS[s] > thr_sm[s][None], np.nan),
                                           axis=0).tolist() for s in nullset},
        "kinds": kinds.tolist(),
        "assign": a.assign,
    }
    if a.save_raw:
        out["raw"] = {"tds": {s: TDS[s].tolist() for s in allset},
                      "counts": {s: np.stack([real[k][s]["counts"] for k in range(S)]).tolist() for s in allset},
                      "sm_draws": {s: SM[s].tolist() for s in nullset}}

    covs = {}
    for key in ["age", "ahi"]:
        v = np.array([np.nan if s["meta"].get(key) is None else float(s["meta"][key]) for s in subs])
        if np.isfinite(v).sum() >= 8:
            covs[key] = v
    corr = []
    for key, v in covs.items():
        for m in ["n_links_sm", "mean_tds", "excess_sm", "n_links_sm_brain-brain", "n_links_sm_brain-organ",
                  "n_links_sm_organ-organ"]:
            if m in metrics:
                rows = corr_table(metrics[m], v, [s for s in main_set if s in metrics[m]], key,
                                  partial=covs.get("age") if key == "ahi" else None)
                for r in rows:
                    r["metric"] = m
                corr += rows
    out["correlations"] = corr

    # apnea: within-subject event vs event-free light-sleep windows (excess over the rotation null)
    if any(s["events"].any() for s in subs):
        ev = {}
        for s in nullset:
            R = np.stack([real[k][s]["events"] for k in range(S)])                         # (S, P, 2)
            N0 = np.stack([np.nanmean(rot[k][s]["events"], axis=1) for k in range(S)])       # (S, P, 2)
            ex = np.nanmean(R - N0, axis=1)                                                  # (S, 2)
            raw = np.nanmean(R, axis=1)
            ok = np.all(np.isfinite(ex), axis=1)
            d = ex[ok, 1] - ex[ok, 0]
            ev[s] = {"n": int(ok.sum()), "tds_clean": float(np.mean(raw[ok, 0])), "tds_event": float(np.mean(raw[ok, 1])),
                     "excess_clean": float(np.mean(ex[ok, 0])), "excess_event": float(np.mean(ex[ok, 1])),
                     "dz_event_minus_clean": dz(d),
                     "ci": boot_ci(lambda idx: dz(d[idx]), len(d), np.random.default_rng(SEED)),
                     "p_wilcoxon": float(stats.wilcoxon(d).pvalue) if len(d) > 5 else np.nan,
                     "per_subject": ex.tolist()}
        out["apnea_events"] = ev

    out["runtime_s"] = time.time() - t0
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(out, f, default=_json)
    print(f"wrote {a.out} in {time.time() - t0:.0f}s")


def _mean_se(v):
    v = np.asarray(v, float)
    m = np.nanmean(v, axis=0)
    n = np.sum(np.isfinite(v), axis=0)
    se = np.nanstd(v, axis=0, ddof=1) / np.sqrt(np.maximum(n, 1))
    return {"mean": m.tolist(), "se": se.tolist(), "n": n.tolist()}


def _dataset_of(cache, subs):
    n = subs[0]["X"].shape[1]
    base = os.path.basename(os.path.normpath(cache)).lower()
    for k in ("ncom", "sleepedf", "ucddb", "shhs", "cinc2018"):
        if k in base:
            return k
    return "sleepedf" if n == 13 else "shhs"


def _json(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(type(o))


if __name__ == "__main__":
    main()
