"""
S12 of SPEC.md v1.4: time-varying delay, windowed TDS vs windowed xcorr baselines (LEDGER E14).

  python experiments/atds_review/synthetic_s12.py [--smoke] [--jobs 4] [--out DIR]

Generator: x = AR(1) (phi 0.9, unit-variance process), y(t) = c(t) x(t - d(t)) + sqrt(1 - c(t)^2) z(t), z independent
AR(1). Scenarios: step (d 5 -> 15 at T/2), ramp (d = round(5 + 20 t/T)), intermittent (d = 10, c on only in even
2000-sample blocks). c in {0.3, 0.6}.
Variants published / rescaled / atds_nolimit: parameters calibrated ONCE per (scenario, c) on 10 independent
realisations (as S4), physiological=False, limit None; then max_lag is overridden to 40 for ALL methods.
Sign: pyTDS tau < 0 means x leads y, so the delay estimate is est = -tau (same for swxc lags). A correct estimate of d
gives error 0 (asserted on a noiseless rep).
"""
import runutil  # noqa: F401  (sets thread env first)

import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

import common
from common import ANCHOR, auc, boot_ci, params_row, stable_seed, variant_params, xcorr_stat
from pyTDS.core import stable_label, time_delay_interaction
from pyTDS.params import TDSParams
from pyTDS.utils import pbc_xcorr
from runutil import REPO, pmap, table, write_csv, write_meta
from synthetic import Cal, ar1

VARS = ["published", "rescaled", "atds_nolimit"]
METHODS = ["tds", "swxc", "swxc_med"]
SCEN = ["step", "ramp", "intermittent"]
CS = [0.3, 0.6]
N_CAL = 10
MAXLAG = 40
TOL = 2          # common hit tolerance (samples)
BLOCK = 2000
PHI = 0.9
BURN = 500


def delay_fn(scen, T, t):
    t = np.asarray(t)
    if scen == "step":
        return np.where(t < T // 2, 5, 15)
    if scen == "ramp":
        return np.rint(5 + 20 * t / T).astype(int)
    return np.full(t.shape, 10)


def coupled_fn(scen, t):
    t = np.asarray(t)
    return ((t // BLOCK) % 2 == 0) if scen == "intermittent" else np.ones(t.shape, bool)


def gen_s12(scen, c, seed, T):
    """returns x, y, d(t) (int array), coupled(t) (bool array), all length T (after burn-in)."""
    rng = np.random.default_rng(seed)
    dmax = 25
    N = BURN + dmax + T
    x, z = ar1(N, PHI, rng), ar1(N, PHI, rng)
    t = np.arange(N) - (BURN + dmax)                  # t >= 0 is the kept record
    tc = np.clip(t, 0, T - 1)
    d = delay_fn(scen, T, tc)
    a = np.where(coupled_fn(scen, tc), c, 0.0)
    idx = np.arange(N)
    y = a * x[np.clip(idx - d, 0, None)] + np.sqrt(1 - a ** 2) * z
    k = BURN + dmax
    return x[k:], y[k:], delay_fn(scen, T, np.arange(T)), coupled_fn(scen, np.arange(T))


def _cal(scen, c, T, i):
    x, y, _, _ = gen_s12(scen, c, stable_seed("S12cal", scen, c, i), T)
    return x, y


def cell_params(task):
    scen, c, T = task
    cal = [list(_cal(scen, c, T, i)) for i in range(N_CAL)]
    vp = variant_params(cal, fs=1.0, limit_s=None, physiological=False, seed=stable_seed("S12params", scen, c))
    return (scen, c), {v: replace(vp[v][0], max_lag=MAXLAG) for v in VARS}


# ── per-rep estimation ───────────────────────────────────────────────────────

def _z(s):
    sd = s.std()
    return (s - s.mean()) / sd if sd > 0 else np.zeros_like(s)


def swxc_windows(x, y, p: TDSParams):
    """per-window argmax |r| of pbc_xcorr on the same windows as time_delay_interaction: (lag, |r|)."""
    L, step, n = p.window, p.overlap, len(x)
    starts = np.arange(0, n - L + 1, step)
    lag, pk = np.empty(len(starts)), np.empty(len(starts))
    for i, s in enumerate(starts):
        lags, C = pbc_xcorr(_z(x[s:s + L]), _z(y[s:s + L]), MAXLAG)
        j = int(np.argmax(np.abs(C)))
        lag[i], pk[i] = lags[j], abs(C[j])
    return lag, pk


def running_median(v, k=5):
    h = k // 2
    return np.array([np.median(v[max(0, i - h):i + h + 1]) for i in range(len(v))])


def first_run(hit, n=3):
    """number of windows before the first run of n consecutive hits (NaN if none)."""
    for i in range(len(hit) - n + 1):
        if hit[i:i + n].all():
            return float(i)
    return float("nan")


def metrics(est, truth, tv, T, scen, score=None, coupled_w=None, stable=None):
    err = np.abs(est - truth)
    hit = err <= TOL
    m = {"frac_hit": float(hit.mean()), "median_abs_err": float(np.median(err))}
    m["windows_to_track"] = first_run(hit[tv >= T / 2]) if scen == "step" else float("nan")
    m["auc"] = float("nan")
    if scen == "intermittent":
        m["auc"] = auc(score[coupled_w == 1], score[coupled_w == 0])
    if stable is not None:
        m["frac_stable"] = float(stable.mean())
        m["frac_hit_stable"] = float(hit[stable].mean()) if stable.any() else float("nan")
    return m


def rep_task(t):
    scen, c, rep, plist, T = t
    x, y, d, cpl = gen_s12(scen, c, stable_seed("S12", scen, c, rep), T)
    out = []
    for v in VARS:
        p = plist[v]
        tau, tv, _ = time_delay_interaction(x, y, p)
        lbl = stable_label(tau, p).astype(bool)
        lag, pk = swxc_windows(x, y, p)
        assert len(lag) == len(tau)
        truth = d[tv.astype(int)]
        starts = tv.astype(int) - p.window // 2
        frac = np.array([cpl[s:s + p.window].mean() for s in starts])
        cw = np.where(frac >= 0.8, 1, np.where(frac <= 0.2, 0, -1))
        keep = cw >= 0
        est = {"tds": -tau, "swxc": -lag, "swxc_med": -running_median(lag)}
        score = {"tds": lbl.astype(float), "swxc": pk, "swxc_med": pk}
        for mth in METHODS:
            m = metrics(est[mth], truth, tv, T, scen, score[mth][keep] if scen == "intermittent" else None,
                        cw[keep], lbl if mth == "tds" else None)
            out.append({"scenario": scen, "c": c, "rep": rep, "variant": v, "method": mth,
                        "n_windows": len(tau), **m})
    xc_r, xc_lag = xcorr_stat(x, y, MAXLAG)
    e = -xc_lag
    out.append({"scenario": scen, "c": c, "rep": rep, "variant": "none", "method": "xcorr", "n_windows": 1,
                "frac_hit": float(np.mean(np.abs(e - d) <= TOL)), "median_abs_err": float(np.median(np.abs(e - d))),
                "xcorr_lag_est": e, "xcorr_absr": xc_r})
    return out


# ── summary ──────────────────────────────────────────────────────────────────

def boot_p(dv, B, seed):
    """two-sided bootstrap p of mean(dv) = 0: 2 min(P*(<=0), P*(>=0)) (with +1 correction)."""
    rng = np.random.default_rng(seed)
    n = len(dv)
    b = np.array([dv[rng.integers(0, n, n)].mean() for _ in range(B)])
    return float(min(1.0, 2 * min((1 + np.sum(b <= 0)) / (B + 1), (1 + np.sum(b >= 0)) / (B + 1))))


def holm(ps):
    ps = np.asarray(ps, float)
    o = np.argsort(ps)
    adj, run = np.empty(len(ps)), 0.0
    for r, i in enumerate(o):
        run = max(run, (len(ps) - r) * ps[i])
        adj[i] = min(1.0, run)
    return adj


def summarise(reps, B):
    import itertools
    rows = []
    cell = lambda s, c, v, m, col: np.array([r.get(col, np.nan) for r in sorted(
        (r for r in reps if (r["scenario"], r["c"], r["variant"], r["method"]) == (s, c, v, m)),
        key=lambda r: r["rep"])], float)
    for s, c in itertools.product(SCEN, CS):
        for v, m in [(v, m) for v in VARS for m in METHODS] + [("none", "xcorr")]:
            row = {"scenario": s, "c": c, "variant": v, "method": m}
            for col in ("frac_hit", "median_abs_err", "windows_to_track", "auc", "frac_stable", "frac_hit_stable"):
                a = cell(s, c, v, m, col)
                if len(a) == 0 or not np.isfinite(a).any():
                    continue
                row[col] = float(np.nanmean(a))
                if col in ("frac_hit", "median_abs_err", "auc"):
                    lo, hi = boot_ci(lambda i, a=a: np.nanmean(a[i]), len(a), B, 1)
                    row[col + "_lo"], row[col + "_hi"] = lo, hi
            row["n_reps"] = len(cell(s, c, v, m, "frac_hit"))
            if m == "tds":
                for col, tag in (("frac_hit", ""), ("auc", "_auc")):
                    if col == "auc" and s != "intermittent":
                        continue
                    dv = cell(s, c, v, "tds", col) - cell(s, c, v, "swxc_med", col)
                    row["diff" + tag] = float(dv.mean())
                    row["diff%s_lo" % tag], row["diff%s_hi" % tag] = boot_ci(lambda i, dv=dv: dv[i].mean(), len(dv), B, 2)
                    row["p" + tag] = boot_p(dv, B, 3)
            rows.append(row)
    for v in VARS:  # Holm over the 6 (scenario x c) frac_hit tests; AUC tests (2, intermittent) separately
        for col, tag, sel in (("frac_hit", "", lambda r: True), ("auc", "_auc", lambda r: r["scenario"] == "intermittent")):
            idx = [r for r in rows if r["variant"] == v and r["method"] == "tds" and sel(r)]
            adj = holm([r["p" + tag] for r in idx])
            for r, a in zip(idx, adj):
                r["holm_p" + tag] = float(a)
                r["tds_adds_value" + tag] = bool(r["diff" + tag] > 0 and a < 0.05)
    return rows


def sanity():
    """noiseless step rep: published TDS median tau on windows entirely in the first half must map to d = 5."""
    T = 6000
    x, y, d, _ = gen_s12("step", 1.0, 12345, T)
    p = replace(TDSParams(stability_anchor=ANCHOR), max_lag=MAXLAG)
    tau, tv, _ = time_delay_interaction(x, y, p)
    first = tv + p.window // 2 <= T // 2
    est = -np.median(tau[first])
    assert est == 5 and abs(est - d[0]) == 0, f"sign convention check failed: est={est}, d={d[0]}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO / "experiments/atds_review/results"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    out = Path(a.out) / ("smoke" if a.smoke else "")
    T, R, B = (6000, 3, 100) if a.smoke else (20000, 50, 2000)
    t0 = time.time()
    sanity()
    cells = [(s, c) for s in SCEN for c in CS]
    P = dict(pmap(cell_params, [(s, c, T) for s, c in cells], a.jobs))
    res = pmap(rep_task, [(s, c, i, P[(s, c)], T) for s, c in cells for i in range(R)], a.jobs)
    reps = [r for rr in res for r in rr]
    rows = summarise(reps, B)
    write_csv(out / "S12_timevarying_reps.csv", reps)
    write_csv(out / "S12_timevarying.csv", rows)
    pj = {f"{s}_c{c}": {v: params_row(p, 1.0) for v, p in P[(s, c)].items()} for s, c in cells}
    write_meta(out / "S12_timevarying_meta.json", t0, {
        "experiment": "S12", "smoke": a.smoke, "T": T, "reps": R, "B": B, "cal_realisations": N_CAL, "variants": VARS,
        "limit_s": None, "physiological": False, "hit_tolerance": TOL, "params": pj,
        "note_max_lag": f"max_lag overridden to {MAXLAG} for ALL methods after calibration (dataclasses.replace); "
                        "pyTDS/pbc_xcorr cap the effective lag at (window-1)//2, so published (window 60) uses 29",
        "note_generator": "AR(1) phi=0.9 with unit-variance process (innovation sd sqrt(1-phi^2), as S4)",
        "note_sign": "est = -tau (pyTDS tau<0: x leads y); verified on a noiseless rep",
        "note_holm": "Holm over 6 scenario x c frac_hit tests per variant; AUC tests (intermittent, 2) Holm separately",
        "seeds": "stable_seed(S12,scenario,c,rep); calibration stable_seed(S12cal,scenario,c,i)"})
    table([r for r in rows if r["method"] == "tds"],
          ["scenario", "c", "variant", "frac_hit", "frac_stable", "frac_hit_stable", "median_abs_err", "windows_to_track",
           "auc", "diff", "diff_lo", "diff_hi", "holm_p", "tds_adds_value", "diff_auc", "holm_p_auc"],
          f"S12 TDS rows ({time.time() - t0:.0f} s)")
    table([r for r in rows if r["method"] != "tds"],
          ["scenario", "c", "variant", "method", "frac_hit", "median_abs_err", "windows_to_track", "auc"], "S12 baselines")


if __name__ == "__main__":
    main()
