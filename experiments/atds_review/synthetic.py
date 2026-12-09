"""
Synthetic experiments S1-S6 of SPEC.md v1 (known answer). All stationary -> no field limit (limit_s=None):
variants published (pyTDS defaults in samples, physiological=False), rescaled, tol_only, win_only, atds_nolimit.
S5/S6 use the real delta/sigma EEG pair in `data/` (S5 with the sleep limit of 120 s, S6 published params).

  python experiments/atds_review/synthetic.py [--smoke] [--jobs 4] [--only S1,S2,...] [--out DIR]

Sign: pyTDS tau < 0 means x leads y. lead_s = -lag/fs (positive = x leads).
Per-cell parameters are derived ONCE from 10 independent calibration realisations (cohort mode) with seeds
distinct from the test reps, then applied to all test reps of the cell.
"""
import runutil  # noqa: F401  (sets thread env first)

import argparse
import sys
import time
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.signal import lfilter, resample_poly

import common
from common import (auc, boot_ci, check_finite, params_row, stable_seed, tds_stat, variant_params,
                    wilson, xcorr_stat)
from pyTDS.core import stable_label, time_delay_interaction
from pyTDS.params import TDSParams
from runutil import REPO, pmap, shared_test, table, write_csv, write_meta

sys.path.insert(0, str(REPO / "examples"))
from rulkov_validation import coupled_rulkov_with_delay  # noqa: E402  (the example's generator, unchanged)

NV = ["published", "rescaled", "tol_only", "win_only", "atds_nolimit"]
N_CAL = 10


def ar1(n, phi, rng):
    e = rng.standard_normal(n) * np.sqrt(1 - phi ** 2)
    return lfilter([1.0], [1.0, -phi], e)


def gen_s1(r, a, seed, T):
    """x unit-variance AR(1), tc = 2r; y_t = a x_{t-d} + sqrt(1-a^2) z_t, d = 5r."""
    rng = np.random.default_rng(seed)
    phi, d, burn = float(np.exp(-1 / (2 * r))), 5 * r, 20 * r
    N = burn + d + T
    x, z = ar1(N, phi, rng), ar1(N, phi, rng)
    y = np.zeros(N)
    y[d:] = a * x[:-d] + np.sqrt(1 - a * a) * z[d:]
    return x[burn + d:], y[burn + d:]


def gen_ar_pair(phi, T, seed):
    rng = np.random.default_rng(seed)
    burn = int(min(10 / (1 - phi), 20000))
    return ar1(T + burn, phi, rng)[burn:], ar1(T + burn, phi, rng)[burn:]


def gen_s3(delay, g, seed, n=6000):
    """Example generator, unchanged. The example is deterministic (no RNG), so reps differ by a small seeded
    jitter of the alpha parameters (+-0.05); same jitter for coupled and uncoupled rep i."""
    rng = np.random.default_rng(seed)
    alpha = [4.5 + rng.uniform(-0.05, 0.05), 4.1 + rng.uniform(-0.05, 0.05)]
    return coupled_rulkov_with_delay(n, 0.001, alpha, [0.01, -0.01], 1.0, 1.0, g, delay)


def gen_s4a(seed, T, block=2000, a_on=0.5, d=5, phi=0.95):
    rng = np.random.default_rng(seed)
    N = T + d + 500
    x, z = ar1(N, phi, rng), ar1(N, phi, rng)
    t = np.arange(N)
    a = np.where(((t - 500 - d) // block) % 2 == 0, a_on, 0.0)  # first block after burn-in is "on"
    y = np.zeros(N)
    y[d:] = a[d:] * x[:-d] + np.sqrt(1 - a[d:] ** 2) * z[d:]
    return x[500 + d:], y[500 + d:]


def gen_s4b(seed, T, d1=5, d2=15, a=0.5, phi=0.95):
    rng = np.random.default_rng(seed)
    N = T + d2 + 500
    x, z = ar1(N, phi, rng), ar1(N, phi, rng)
    t = np.arange(N)
    d = np.where(t - 500 - d2 < T // 2, d1, d2)
    y = np.zeros(N)
    y[d2:] = a * x[t[d2:] - d[d2:]] + np.sqrt(1 - a * a) * z[d2:]
    return x[500 + d2:], y[500 + d2:]


# ── parameters per cell ──────────────────────────────────────────────────────

def cell_params(task):
    """task = (cell, [ (x,y) generator-args...]) -> variant dict (only picklable pieces)."""
    cell, cal_fn, fs, seed = task
    cal = [list(cal_fn(i)) for i in range(N_CAL)]
    vp = variant_params(cal, fs=fs, limit_s=None, physiological=False, seed=seed)
    return cell, {v: p for v, (p, _) in vp.items() if v in NV}


class Cal:  # picklable calibration generator
    def __init__(self, fn, *a): self.fn, self.a = fn, a
    def __call__(self, i): return self.fn(*self.a, i)


def _s1_cal(r, T, i): return gen_s1(r, 0.3, stable_seed("S1cal", r, i), T)
def _s2_cal(phi, T, i): return gen_ar_pair(phi, T, stable_seed("S2cal", phi, i))
def _s3_cal(delay, n, i): return gen_s3(delay, 0.12, stable_seed("S3cal", delay, i), n)
def _s4a_cal(T, i): return gen_s4a(stable_seed("S4acal", i), T)
def _s4b_cal(T, i): return gen_s4b(stable_seed("S4bcal", i), T)


def derive(cells, jobs):
    """cells: list of (cell_key, Cal, fs). Returns {cell_key: {variant: TDSParams}}."""
    out = pmap(cell_params, [(k, c, fs, stable_seed("params", k)) for k, c, fs in cells], jobs)
    return dict(out)


# ── generic AUC table ────────────────────────────────────────────────────────

def auc_rows(base: dict, pos: dict, neg: dict, taus: dict, hit_fn, plist: dict, B: int, ci_seed: int):
    """pos/neg: {name: array of stat over reps} for variants + 'xcorr'. taus: {name: array of tau on coupled reps}.
    Resamples reps jointly (same index for coupled/uncoupled and all variants)."""
    n = len(pos["published"])
    rows = []
    def A(name, idx): return auc(pos[name][idx], neg[name][idx])
    for name in list(plist) + ["xcorr"]:
        a = A(name, np.arange(n))
        lo, hi = boot_ci(lambda i: A(name, i), n, B, ci_seed)
        dpub = a - A("published", np.arange(n))
        dlo, dhi = boot_ci(lambda i: A(name, i) - A("published", i), n, B, ci_seed)
        dx = a - A("xcorr", np.arange(n))
        xlo, xhi = boot_ci(lambda i: A(name, i) - A("xcorr", i), n, B, ci_seed)
        hits = hit_fn(taus[name])
        rows.append({**base, "variant": name, "auc": a, "auc_lo": lo, "auc_hi": hi,
                     "d_auc_vs_published": dpub, "d_pub_lo": dlo, "d_pub_hi": dhi,
                     "d_auc_vs_xcorr": dx, "d_xc_lo": xlo, "d_xc_hi": xhi,
                     "delay_hit": hits, "mean_score_coupled": float(np.mean(pos[name])),
                     "mean_score_uncoupled": float(np.mean(neg[name])),
                     **(params_row(plist[name], 1.0) if name != "xcorr" else {})})
    return rows


def rep_stats(x, y, plist, xlag):
    out = {v: tds_stat(x, y, p)[:2] for v, p in plist.items()}
    out["xcorr"] = xcorr_stat(x, y, xlag)
    return out


# ── S1 ───────────────────────────────────────────────────────────────────────

def s1_task(t):
    r, coupled, rep, plist, T = t
    a = 0.3 if coupled else 0.0
    x, y = gen_s1(r, a, stable_seed("S1", r, coupled, rep), T)
    return rep_stats(x, y, plist, plist["atds_nolimit"].max_lag)


def run_S1(cfg, jobs):
    rs, T, R, B = cfg["s1_r"], cfg["s1_T"], cfg["reps"], cfg["B"]
    P = derive([(("S1", r), Cal(_s1_cal, r, T), 1.0) for r in rs], jobs)
    tasks = [(r, c, i, P[("S1", r)], T) for r in rs for c in (1, 0) for i in range(R)]
    res = pmap(s1_task, tasks, jobs)
    rows, k = [], 0
    for r in rs:
        pl = P[("S1", r)]
        got = {}
        for c in (1, 0):
            got[c] = res[k:k + R]; k += R
        pos = {n: np.array([g[n][0] for g in got[1]]) for n in list(pl) + ["xcorr"]}
        neg = {n: np.array([g[n][0] for g in got[0]]) for n in list(pl) + ["xcorr"]}
        taus = {n: np.array([g[n][1] for g in got[1]]) for n in list(pl) + ["xcorr"]}
        hit = lambda tv, r=r: float(np.mean(np.abs(tv - (-5 * r)) <= max(1, r)))  # NaN -> False
        rows += auc_rows({"exp": "S1", "r": r, "d": 5 * r, "T": T, "reps": R}, pos, neg, taus, hit, pl, B,
                         stable_seed("S1ci", r))
    return rows, {"reps": R, "T": T, "r": rs, "cal_realisations": N_CAL, "B": B,
                  "seeds": "stable_seed(S1,r,coupled,rep); calibration stable_seed(S1cal,r,i)"}


# ── S2 ───────────────────────────────────────────────────────────────────────

def s2_task(t):
    phi, rep, plist, T, K = t
    x, y = gen_ar_pair(phi, T, stable_seed("S2", phi, rep))
    lag = plist["atds_nolimit"].max_lag
    rot = shared_test(x, y, plist, lag, K, "rot", stable_seed("S2rot", phi, rep))
    ia = shared_test(x, y, plist, lag, K, "iaaft", stable_seed("S2ia", phi, rep))
    return {n: (rot[n]["p"], ia[n]["p"], rot[n]["score"]) for n in rot}


def run_S2(cfg, jobs):
    phis, T, R, K = cfg["s2_phi"], cfg["s2_T"], cfg["reps"], cfg["K99"]
    P = derive([(("S2", f), Cal(_s2_cal, f, T), 1.0) for f in phis], jobs)
    res = pmap(s2_task, [(f, i, P[("S2", f)], T, K) for f in phis for i in range(R)], jobs)
    rows = []
    for j, f in enumerate(phis):
        g, pl = res[j * R:(j + 1) * R], P[("S2", f)]
        for n in list(pl) + ["xcorr"]:
            row = {"exp": "S2", "phi": f, "variant": n, "T": T, "reps": R, "K": K,
                   "mean_score": float(np.mean([r[n][2] for r in g]))}
            for k, nm in ((0, "rot"), (1, "iaaft")):
                kk = int(sum(r[n][k] < 0.05 for r in g))
                lo, hi = wilson(kk, R)
                row.update({f"fpr_{nm}": kk / R, f"fpr_{nm}_lo": lo, f"fpr_{nm}_hi": hi})
            if n != "xcorr":
                row.update(params_row(pl[n], 1.0))
            rows.append(row)
    return rows, {"reps": R, "T": T, "phi": phis, "K": K, "alpha": 0.05,
                  "seeds": "stable_seed(S2,phi,rep); nulls stable_seed(S2rot|S2ia,phi,rep)"}


# ── S3 ───────────────────────────────────────────────────────────────────────

def s3_task(t):
    delay, coupled, rep, plist, n = t
    x, y = gen_s3(delay, 0.12 if coupled else 0.0, stable_seed("S3", delay, rep), n)
    return rep_stats(x, y, plist, plist["atds_nolimit"].max_lag)


def run_S3(cfg, jobs):
    ds, n, R, B = cfg["s3_delay"], cfg["s3_n"], cfg["reps"], cfg["B"]
    P = derive([(("S3", d), Cal(_s3_cal, d, n), 1.0) for d in ds], jobs)
    res = pmap(s3_task, [(d, c, i, P[("S3", d)], n) for d in ds for c in (1, 0) for i in range(R)], jobs)
    rows, k = [], 0
    for d in ds:
        pl, got = P[("S3", d)], {}
        for c in (1, 0):
            got[c] = res[k:k + R]; k += R
        names = list(pl) + ["xcorr"]
        pos = {m: np.array([g[m][0] for g in got[1]]) for m in names}
        neg = {m: np.array([g[m][0] for g in got[0]]) for m in names}
        taus = {m: np.array([g[m][1] for g in got[1]]) for m in names}
        # Coupling is bidirectional (x1<->x2), so the sign is not identified: hit = |median tau| within +-2.
        hit = lambda tv, d=d: float(np.mean(np.abs(np.abs(tv) - d) <= 2))
        rws = auc_rows({"exp": "S3", "delay": d, "n": n, "reps": R}, pos, neg, taus, hit, pl, B, stable_seed("S3ci", d))
        for rw in rws:
            tv = taus[rw["variant"]]
            rw["delay_hit_x_leads"] = float(np.mean(np.abs(tv - (-d)) <= 2))
            rw["delay_hit_pm3"] = float(np.mean(np.abs(np.abs(tv) - d) <= 3))  # the example's own tolerance
        rows += rws
    return rows, {"reps": R, "n": n, "delay": ds, "g": 0.12, "B": B,
                  "note": "example generator is deterministic; reps use seeded alpha jitter +-0.05; delay hit uses |tau| "
                          "because coupling is bidirectional",
                  "seeds": "stable_seed(S3,delay,rep) (same jitter for coupled and uncoupled rep)"}


# ── S4 ───────────────────────────────────────────────────────────────────────

def _bacc(lbl, truth):
    tp, tn = lbl[truth].mean() if truth.any() else np.nan, 1 - lbl[~truth].mean() if (~truth).any() else np.nan
    return float((tp + tn) / 2), float(tp), float(tn)


def s4a_task(t):
    rep, plist, T = t
    x, y = gen_s4a(stable_seed("S4a", rep), T)
    out = {}
    for v, p in plist.items():
        tau, tv, _ = time_delay_interaction(x, y, p)
        lbl = stable_label(tau, p).astype(bool)
        out[v] = _bacc(lbl, ((tv // 2000) % 2) == 0)
    return out


def s4b_task(t):
    rep, plist, T = t
    x, y = gen_s4b(stable_seed("S4b", rep), T)
    out = {}
    for v, p in plist.items():
        tau, tv, _ = time_delay_interaction(x, y, p)
        lbl = stable_label(tau, p).astype(bool)
        sec = (tv - p.window // 2) >= T / 2  # windows lying entirely after the step
        ok = np.abs(tau[sec] + 15) <= p.tolerance
        n2 = int(sec.sum())
        stays = np.flip(np.cumprod(np.flip(ok)).astype(bool)) if n2 else ok  # all ok from i on
        ttt = float(np.argmax(stays)) if stays.any() else np.nan
        out[v] = {"time_to_track_win": ttt, "time_to_track_samples": ttt * p.overlap,
                  "mean_abs_err": float(np.mean(np.abs(tau[sec] + 15))),
                  "frac_stable_correct": float(np.mean(lbl[sec] & ok)), "n_windows_2nd": n2}
    return out


def run_S4(cfg, jobs):
    T, R, B = cfg["s4_T"], cfg["s4_reps"], cfg["B"]
    P = derive([(("S4a",), Cal(_s4a_cal, T), 1.0), (("S4b",), Cal(_s4b_cal, T), 1.0)], jobs)
    pa, pb = P[("S4a",)], P[("S4b",)]
    ra = pmap(s4a_task, [(i, pa, T) for i in range(R)], jobs)
    rb = pmap(s4b_task, [(i, pb, T) for i in range(R)], jobs)
    rows = []
    for v in pa:
        b = np.array([r[v][0] for r in ra])
        lo, hi = boot_ci(lambda i: np.nanmean(b[i]), R, B, 1)
        d = b - np.array([r["published"][0] for r in ra])
        dlo, dhi = boot_ci(lambda i: np.nanmean(b[i] - np.array([r["published"][0] for r in ra])[i]), R, B, 1)
        rows.append({"exp": "S4a", "variant": v, "reps": R, "T": T, "bal_acc": float(np.nanmean(b)), "ci_lo": lo,
                     "ci_hi": hi, "d_vs_published": float(np.nanmean(d)), "d_lo": dlo, "d_hi": dhi,
                     "tpr": float(np.nanmean([r[v][1] for r in ra])), "tnr": float(np.nanmean([r[v][2] for r in ra])),
                     **params_row(pa[v], 1.0)})
    for v in pb:
        g = lambda k: np.array([r[v][k] for r in rb], float)
        f = g("frac_stable_correct")
        lo, hi = boot_ci(lambda i: f[i].mean(), R, B, 2)
        rows.append({"exp": "S4b", "variant": v, "reps": R, "T": T, "frac_stable_correct": float(f.mean()),
                     "ci_lo": lo, "ci_hi": hi, "frac_tracked": float(np.mean(np.isfinite(g("time_to_track_win")))),
                     "time_to_track_win_median": float(np.nanmedian(g("time_to_track_win"))) if np.isfinite(g("time_to_track_win")).any() else np.nan,
                     "time_to_track_samples_median": float(np.nanmedian(g("time_to_track_samples"))) if np.isfinite(g("time_to_track_samples")).any() else np.nan,
                     "mean_abs_err": float(g("mean_abs_err").mean()), "n_windows_2nd": float(g("n_windows_2nd").mean()),
                     **params_row(pb[v], 1.0)})
    return rows, {"reps": R, "T": T, "B": B,
                  "seeds": "stable_seed(S4a|S4b,rep); calibration stable_seed(S4acal|S4bcal,i)",
                  "note": "4b: windows entirely after T/2; tracked = |tau+15|<=tolerance from window i to the end"}


# ── S5, S6 ───────────────────────────────────────────────────────────────────

def load_eeg(smoke=False):
    d = np.loadtxt(REPO / "data" / "data-delta.txt")[:, 1]
    s = np.loadtxt(REPO / "data" / "data-sigma.txt")[:, 1]
    n = min(len(d), len(s))
    return s[:n], d[:n]  # x = sigma, y = delta (tests/test_core.py order)


def s5_task(t):
    fs, K, smoke = t
    sig, dlt = load_eeg()
    if smoke:
        sig, dlt = sig[:6000], dlt[:6000]
    fr = Fraction(fs).limit_denominator(10)
    x, y = (resample_poly(a, fr.numerator, fr.denominator) for a in (sig, dlt))
    check_finite(x, y)
    vp = variant_params([[x, y]], fs=fs, limit_s=120.0, physiological=True, seed=stable_seed("S5", fs))
    plist = {v: p for v, (p, _) in vp.items()}
    res = shared_test(x, y, plist, plist["atds_nolimit"].max_lag, K, "rot", stable_seed("S5null", fs))
    rows = []
    for n, r in res.items():
        rows.append({"exp": "S5", "fs": fs, "variant": n, "n_samples": len(x), "score": r["score"],
                     "p_rot": r["p"], "chance95": r["chance95"], "chance_mean": r["chance_mean"],
                     "lag": r["lag"], "lead_s": -r["lag"] / fs + 0.0, "K": K, "limit_s": 120.0,
                     **(params_row(plist[n], fs) if n != "xcorr" else {})})
    return rows


def run_S5(cfg, jobs):
    fss = cfg["s5_fs"]
    rows = [r for rs in pmap(s5_task, [(f, cfg["K199"], cfg["smoke"]) for f in fss], jobs) for r in rs]
    return rows, {"fs": fss, "K": cfg["K199"], "limit_s": 120.0, "physiological": True, "x": "sigma", "y": "delta",
                  "seeds": "stable_seed(S5,fs) params; stable_seed(S5null,fs) null"}


def run_S6(cfg, jobs):
    s, d = load_eeg()
    rows = []
    for anchor in ("end", "any"):
        p = TDSParams(stability_anchor=anchor)
        for xn, (x, y) in (("sigma->delta", (s, d)), ("delta->sigma", (d, s))):
            sc, lag, nw = tds_stat(x, y, p)
            rows.append({"exp": "S6", "anchor": anchor, "order": xn, "score": sc, "n_windows": nw,
                         "n_stable_windows": round(sc * nw / 100), "median_stable_tau": lag,
                         "matlab_reference": 43.6})
    return rows, {"params": "TDSParams() 60/30/30/1", "n": len(s)}


EXPS = {"S1": (run_S1, ["r", "variant", "auc", "auc_lo", "auc_hi", "d_auc_vs_published", "d_pub_lo", "d_pub_hi",
                        "d_auc_vs_xcorr", "delay_hit", "window", "max_lag", "tolerance"]),
        "S2": (run_S2, ["phi", "variant", "mean_score", "fpr_rot", "fpr_rot_hi", "fpr_iaaft", "fpr_iaaft_hi",
                        "window", "tolerance"]),
        "S3": (run_S3, ["delay", "variant", "auc", "auc_lo", "auc_hi", "d_auc_vs_published", "delay_hit",
                        "delay_hit_x_leads", "window", "tolerance"]),
        "S4": (run_S4, ["exp", "variant", "bal_acc", "d_vs_published", "tpr", "tnr", "frac_stable_correct",
                        "frac_tracked", "time_to_track_samples_median", "mean_abs_err", "window", "tolerance"]),
        "S5": (run_S5, ["fs", "variant", "score", "p_rot", "chance95", "lead_s", "window_s", "max_lag_s", "tolerance_s"]),
        "S6": (run_S6, ["anchor", "order", "score", "n_windows", "matlab_reference"])}
NAMES = {"S1": "S1_slowdown", "S2": "S2_fpr", "S3": "S3_rulkov", "S4": "S4_timevarying", "S5": "S5_samplerate",
         "S6": "S6_benchmark"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO / "experiments/atds_review/results"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    out = Path(a.out) / ("smoke" if a.smoke else "")
    cfg = dict(smoke=a.smoke)
    if a.smoke:
        cfg.update(reps=4, s4_reps=3, B=100, K99=9, K199=9, s1_r=[2, 8], s1_T=6000, s2_phi=[0.5, 0.99], s2_T=2000,
                   s3_delay=[16], s3_n=2000, s4_T=8000, s5_fs=[0.5, 1, 2])
    else:
        cfg.update(reps=100, s4_reps=50, B=2000, K99=99, K199=199, s1_r=[1, 2, 4, 8, 16], s1_T=30000,
                   s2_phi=[0.5, 0.9, 0.99, 0.995, 0.999], s2_T=10000, s3_delay=[8, 16, 32], s3_n=6000, s4_T=20000,
                   s5_fs=[0.5, 1, 2, 4])
    if not a.smoke:
        cfg["s3_reps_note"] = "S3 uses 50 reps"
    only = [s for s in a.only.split(",") if s] or list(EXPS)
    for e in only:
        c = dict(cfg)
        if e == "S3" and not a.smoke:
            c["reps"] = 50
        t0 = time.time()
        rows, meta = EXPS[e][0](c, a.jobs)
        write_csv(out / f"{NAMES[e]}.csv", rows)
        write_meta(out / f"{NAMES[e]}_meta.json", t0, {"experiment": e, "smoke": a.smoke, "limit_s": None
                   if e not in ("S5",) else 120.0, "variants": NV if e != "S5" else NV + ["atds_limit"], **meta})
        table(rows, EXPS[e][1], f"{e} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
