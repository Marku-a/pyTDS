"""
Synthetic experiments S7-S11 of SPEC.md v1.3 (the old paper's other signal classes). All stationary or
piecewise stationary -> no field limit (limit_s=None): variants published (pyTDS defaults in samples,
physiological=False), rescaled, tol_only, win_only, atds_nolimit; xcorr baseline at atds_nolimit's max_lag.

  python experiments/atds_review/synthetic_extra.py [--smoke] [--jobs 4] [--only S7,S8,...] [--out DIR]

  S7  fGn (Davies-Harte), H in {0.6, 0.75, 0.9}; y = 0.2 x_{t-20} + sqrt(0.96) z
  S8  AR(2) rhythm (period 40, r = 0.97); y = 0.3 x_{t-d} + sqrt(0.91) z, d in {8, 30}
  S9  mixed speeds: 4 signals [xs, ys, xf, yf]; slow tc 32 d 40, fast tc 2 d 5, a = 0.3
  S10 6-node networks, AR(1) tc 8, coupling 0.4, designs (a) 3 disjoint links (b) common driver; BH q = 0.05
  S11 changing memory tc 4 -> 16 at T/2, a = 0.3, d = 5

Sign: pyTDS tau < 0 means x leads y. Parameters per cell come ONCE from 10 independent calibration realisations
(cohort mode, seeds distinct from the test reps), as in synthetic.py, which supplies derive/Cal/auc_rows.
"""
import runutil  # noqa: F401  (sets thread env first)

import argparse
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.signal import lfilter

from common import auc, boot_ci, params_row, stable_seed, tds_stat, xcorr_stat
from runutil import REPO, pmap, shared_test, table, write_csv, write_meta
from synthetic import N_CAL, NV, Cal, ar1, auc_rows, derive, rep_stats  # noqa: F401


def ar1tc(n, tc, rng):
    """unit-variance AR(1) with time constant tc (phi = exp(-1/tc), as S1)."""
    return ar1(n, float(np.exp(-1 / tc)), rng)


def frac_hit(tv, target, tol):
    """fraction of reps whose median stable tau is within +-tol of target (NaN counts as miss)."""
    return float(np.mean(np.abs(np.asarray(tv, float) - target) <= tol))


# ── generators ───────────────────────────────────────────────────────────────

def fgn2(n, H, rng):
    """Two independent exact fGn series (unit variance, Hurst H), Davies-Harte circulant embedding:
    real and imaginary part of FFT(sqrt(lambda) (a + ib)) / sqrt(N) are independent N(0, c) vectors."""
    k = np.arange(n + 1, dtype=float)
    g = 0.5 * (np.abs(k + 1) ** (2 * H) - 2 * k ** (2 * H) + np.abs(k - 1) ** (2 * H))
    c = np.r_[g, g[-2:0:-1]]  # length 2n
    lam = np.fft.fft(c).real
    if lam.min() < -1e-8:
        raise ValueError("circulant embedding not nonnegative definite")
    lam = np.clip(lam, 0, None)
    N = len(c)
    w = np.sqrt(lam) * (rng.standard_normal(N) + 1j * rng.standard_normal(N))
    X = np.fft.fft(w) / np.sqrt(N)
    return X.real[:n].copy(), X.imag[:n].copy()


def gen_s7(H, a, seed, T, d=20):
    rng = np.random.default_rng(seed)
    x, z = fgn2(T + d, H, rng)
    y = np.zeros(T + d)
    y[d:] = a * x[:-d] + np.sqrt(1 - a * a) * z[d:]
    return x[d:], y[d:]


def ar2_rhythm(n, rng, period=40, r=0.97, burn=2000):
    """AR(2) x_t = 2r cos(2pi/P) x_{t-1} - r^2 x_{t-2} + e, scaled to unit (theoretical) variance."""
    p1, p2 = 2 * r * np.cos(2 * np.pi / period), -r * r
    var = (1 - p2) / ((1 + p2) * ((1 - p2) ** 2 - p1 ** 2))  # for unit innovations
    e = rng.standard_normal(n + burn)
    return lfilter([1.0], [1.0, -p1, -p2], e)[burn:] / np.sqrt(var)


def gen_s8(d, a, seed, T):
    rng = np.random.default_rng(seed)
    x, z = ar2_rhythm(T + d, rng), ar2_rhythm(T + d, rng)
    y = np.zeros(T + d)
    y[d:] = a * x[:-d] + np.sqrt(1 - a * a) * z[d:]
    return x[d:], y[d:]


def gen_s9(a, seed, T, tcs=32, ds=40, tcf=2, df=5):
    """[xs, ys, xf, yf]"""
    rng = np.random.default_rng(seed)
    burn = 20 * tcs
    out = []
    for tc, d in ((tcs, ds), (tcf, df)):
        N = burn + d + T
        x, z = ar1tc(N, tc, rng), ar1tc(N, tc, rng)
        y = np.zeros(N)
        y[d:] = a * x[:-d] + np.sqrt(1 - a * a) * z[d:]
        out += [x[burn + d:], y[burn + d:]]
    return out


DESIGNS = {  # (src, dst, delay)
    "a_disjoint": [(0, 1, 5), (2, 3, 10), (4, 5, 20)],
    "b_common_driver": [(0, 1, 10), (0, 2, 20)],
}
INDIRECT = {"a_disjoint": [], "b_common_driver": [(1, 2)]}
NODES, TC10, A10 = 6, 8, 0.4


def gen_s10(design, coupled, seed, T):
    """6 nodes, unit-variance AR(1) tc 8. Driven node = 0.4 * src_{t-d} + sqrt(0.84) * own AR(1); uncoupled
    network = the same nodes (same seed) without links."""
    rng = np.random.default_rng(seed)
    burn, dm = 20 * TC10, 20
    N = burn + dm + T
    own = [ar1tc(N, TC10, rng) for _ in range(NODES)]
    sig = [o.copy() for o in own]
    if coupled:
        for s, t, d in DESIGNS[design]:
            sig[t][d:] = A10 * sig[s][:-d] + np.sqrt(1 - A10 ** 2) * own[t][d:]
    return [v[burn + dm:] for v in sig]


def gen_s11(a, seed, T, tc1=4, tc2=16, d=5):
    rng = np.random.default_rng(seed)
    burn, n1, n2 = 200, T // 2, T - T // 2
    ph1, ph2 = float(np.exp(-1 / tc1)), float(np.exp(-1 / tc2))
    def sw():
        e1 = rng.standard_normal(burn + d + n1) * np.sqrt(1 - ph1 ** 2)
        e2 = rng.standard_normal(n2) * np.sqrt(1 - ph2 ** 2)
        a1 = lfilter([1.0], [1.0, -ph1], e1)
        a2 = lfilter([1.0], [1.0, -ph2], e2, zi=[ph2 * a1[-1]])[0]
        return np.r_[a1, a2]
    x, z = sw(), sw()
    y = np.zeros(len(x))
    y[d:] = a * x[:-d] + np.sqrt(1 - a * a) * z[d:]
    return x[burn + d:], y[burn + d:]


# calibration generators (picklable via Cal)
def _s7_cal(H, T, i): return gen_s7(H, 0.2, stable_seed("S7cal", H, i), T)
def _s8_cal(d, T, i): return gen_s8(d, 0.3, stable_seed("S8cal", d, i), T)
def _s9_cal(T, i): return gen_s9(0.3, stable_seed("S9cal", i), T)
def _s10_cal(design, T, i): return gen_s10(design, 1, stable_seed("S10cal", design, i), T)
def _s11_cal(T, i): return gen_s11(0.3, stable_seed("S11cal", i), T)


# ── generic pair task (S7, S8) ───────────────────────────────────────────────

def pair_task(t):
    fn, args, a, seed, plist = t
    x, y = fn(*args, a, seed)
    return rep_stats(x, y, plist, plist["atds_nolimit"].max_lag)


def run_pair_cells(exp, cells, cfg, jobs):
    """cells: list of dict(key, base, fn, args, a, cal, hit, seedtag, extra). Returns rows."""
    R, B = cfg["reps"], cfg["B"]
    P = derive([(c["key"], c["cal"], 1.0) for c in cells], jobs)
    tasks = [(c["fn"], c["args"], c["a"] if cp else 0.0, stable_seed(exp, *c["seedtag"], cp, i), P[c["key"]])
             for c in cells for cp in (1, 0) for i in range(R)]
    res = pmap(pair_task, tasks, jobs)
    rows, k = [], 0
    for c in cells:
        pl, got = P[c["key"]], {}
        for cp in (1, 0):
            got[cp] = res[k:k + R]; k += R
        names = list(pl) + ["xcorr"]
        pos = {m: np.array([g[m][0] for g in got[1]]) for m in names}
        neg = {m: np.array([g[m][0] for g in got[0]]) for m in names}
        taus = {m: np.array([g[m][1] for g in got[1]]) for m in names}
        rws = auc_rows({"exp": exp, **c["base"], "reps": R}, pos, neg, taus, c["hit"], pl, B,
                       stable_seed(exp + "ci", *c["seedtag"]))
        for rw in rws:
            if c.get("extra"):
                rw.update(c["extra"](taus[rw["variant"]]))
        rows += rws
    return rows


# ── S7, S8 ───────────────────────────────────────────────────────────────────

def run_S7(cfg, jobs):
    T, d = cfg["T"], 20
    cells = [dict(key=("S7", H), base={"H": H, "d": d, "T": T}, fn=_with_T(gen_s7, T), args=(H,), a=0.2, seedtag=(H,),
                  cal=Cal(_s7_cal, H, T), hit=lambda tv: frac_hit(tv, -d, 2))
             for H in cfg["s7_H"]]
    rows = run_pair_cells("S7", cells, cfg, jobs)
    return rows, {"reps": cfg["reps"], "T": T, "H": cfg["s7_H"], "a": 0.2, "d": d, "B": cfg["B"],
                  "cal_realisations": N_CAL, "hit": "median stable tau within +-2 of -d",
                  "seeds": "stable_seed(S7,H,coupled,rep); calibration stable_seed(S7cal,H,i)"}


def run_S8(cfg, jobs):
    T, P_ = cfg["T"], 40
    cells = []
    for d in cfg["s8_d"]:
        def extra(tv, d=d):
            tv = np.asarray(tv, float)
            fin = np.isfinite(tv)
            return {"lag_median": float(np.median(tv[fin])) if fin.any() else np.nan,
                    "frac_found": float(fin.mean()),
                    "frac_alias": frac_hit(tv, -d + P_, 1),             # -d + period
                    "frac_antiphase": frac_hit(tv, -d + P_ // 2, 1)}    # -d + half period
        cells.append(dict(key=("S8", d), base={"d": d, "T": T}, fn=_with_T(gen_s8, T), args=(d,), a=0.3,
                          seedtag=(d,), cal=Cal(_s8_cal, d, T), hit=lambda tv, d=d: frac_hit(tv, -d, 1),
                          extra=extra))
    rows = run_pair_cells("S8", cells, cfg, jobs)
    return rows, {"reps": cfg["reps"], "T": T, "d": cfg["s8_d"], "a": 0.3, "B": cfg["B"], "cal_realisations": N_CAL,
                  "hit": "median stable tau within +-1 of -d; alias = within +-1 of -d+40; antiphase = -d+20",
                  "seeds": "stable_seed(S8,d,coupled,rep); calibration stable_seed(S8cal,d,i)"}


class _with_T:
    """picklable fn(*args, a, seed) -> gen(*args, a, seed, T)"""
    def __init__(self, fn, T): self.fn, self.T = fn, T
    def __call__(self, *args): return self.fn(*args, self.T)


# ── S9 ───────────────────────────────────────────────────────────────────────

def s9_task(t):
    a, seed, plist, T = t
    xs, ys, xf, yf = gen_s9(a, seed, T)
    lag = plist["atds_nolimit"].max_lag
    return rep_stats(xs, ys, plist, lag), rep_stats(xf, yf, plist, lag)


def run_S9(cfg, jobs):
    T, R, B = cfg["T"], cfg["reps"], cfg["B"]
    P = derive([(("S9",), Cal(_s9_cal, T), 1.0)], jobs)[("S9",)]
    res = pmap(s9_task, [(0.3 if c else 0.0, stable_seed("S9", c, i), P, T) for c in (1, 0) for i in range(R)], jobs)
    got = {1: res[:R], 0: res[R:]}
    rows = []
    for j, (pair, tc, d) in enumerate((("slow", 32, 40), ("fast", 2, 5))):
        names = list(P) + ["xcorr"]
        pos = {m: np.array([g[j][m][0] for g in got[1]]) for m in names}
        neg = {m: np.array([g[j][m][0] for g in got[0]]) for m in names}
        taus = {m: np.array([g[j][m][1] for g in got[1]]) for m in names}
        tol_hit = max(1, tc // 2)  # S1 rule: +-max(1, r), r = tc/2
        rws = auc_rows({"exp": "S9", "pair": pair, "tc": tc, "d": d, "T": T, "reps": R}, pos, neg, taus,
                       lambda tv, d=d, h=tol_hit: frac_hit(tv, -d, h), P, B, stable_seed("S9ci", pair))
        for rw in rws:
            rw["delay_hit_pm2"] = frac_hit(taus[rw["variant"]], -d, 2)
            rw["delay_hit_tol"] = tol_hit
        rows += rws
    return rows, {"reps": R, "T": T, "a": 0.3, "B": cfg["B"], "cal_realisations": N_CAL,
                  "note": "one parameter set per 4-signal system (calibration cohort of 10 systems, all pairs); "
                          "delay_hit = within +-max(1, tc/2) of -d (S1 rule), delay_hit_pm2 stricter",
                  "seeds": "stable_seed(S9,coupled,rep); calibration stable_seed(S9cal,i)"}


# ── S10 ──────────────────────────────────────────────────────────────────────

S10V = ["published", "atds_nolimit", "rescaled", "tol_only"]
PAIRS = list(combinations(range(NODES), 2))


def bh(p, q=0.05):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    ok = p[o] <= q * (np.arange(1, m + 1) / m)
    rej = np.zeros(m, bool)
    if ok.any():
        rej[o[: np.max(np.nonzero(ok)[0]) + 1]] = True
    return rej


def s10_task(t):
    design, coupled, rep, plist, T, K = t
    sig = gen_s10(design, coupled, stable_seed("S10", design, coupled, rep), T)
    lag = plist["atds_nolimit"].max_lag
    out = {}
    for i, j in PAIRS:
        r = shared_test(sig[i], sig[j], plist, lag, K, "rot", stable_seed("S10null", design, coupled, rep, i, j))
        out[(i, j)] = {n: (r[n]["p"], r[n]["lag"]) for n in r}
    return out


def run_S10(cfg, jobs):
    T, R, K, B = cfg["s10_T"], cfg["s10_reps"], cfg["K199"], cfg["B"]
    designs = list(DESIGNS)
    P = derive([(("S10", dz), Cal(_s10_cal, dz, T), 1.0) for dz in designs], jobs)
    tasks = [(dz, c, i, {v: P[("S10", dz)][v] for v in S10V}, T, K) for dz in designs for c in (1, 0)
             for i in range(R)]
    res = pmap(s10_task, tasks, jobs)
    rows, k = [], 0
    for dz in designs:
        pl = {v: P[("S10", dz)][v] for v in S10V}
        got = {}
        for c in (1, 0):
            got[c] = res[k:k + R]; k += R
        true = {(s, t): d for s, t, d in DESIGNS[dz]}
        ind = INDIRECT[dz]
        for n in S10V + ["xcorr"]:
            found = fdp = nind = nfalse_c = 0.0
            nhit = ndelay = 0
            false_unc, any_false_unc = 0.0, 0
            for net in got[1]:
                rej = bh([net[pr][n][0] for pr in PAIRS])
                rl = {pr for pr, r in zip(PAIRS, rej) if r}
                tp = rl & set(true)
                found += len(tp)
                fdp += (len(rl) - len(tp)) / max(1, len(rl))
                nind += len(rl & set(ind))
                nfalse_c += len(rl - set(true) - set(ind))
                for pr in tp:
                    ndelay += abs(net[pr][n][1] - (-true[pr])) <= 2
            for net in got[0]:
                rej = bh([net[pr][n][0] for pr in PAIRS])
                false_unc += rej.sum()
                any_false_unc += int(rej.any())
            nt = len(true) * R
            rows.append({"exp": "S10", "design": dz, "variant": n, "nets": R, "K": K, "T": T, "n_true_links": len(true),
                         "true_found": int(found), "true_total": nt, "true_found_frac": found / nt,
                         "found_delay_hit": ndelay / found if found else np.nan,
                         "fdp_mean": fdp / R, "indirect_reported": int(nind), "indirect_total": len(ind) * R,
                         "other_false_coupled": int(nfalse_c),
                         "false_links_uncoupled": int(false_unc), "false_per_uncoupled_net": false_unc / R,
                         "uncoupled_nets_with_false": any_false_unc,
                         **(params_row(pl[n], 1.0) if n != "xcorr" else {})})
    return rows, {"reps": R, "T": T, "K": K, "q": 0.05, "designs": {k_: v for k_, v in DESIGNS.items()},
                  "cal_realisations": N_CAL, "variants": S10V + ["xcorr"],
                  "note": "BH over the 15 pairs of a network per variant; link = undirected pair (i<j, test x=i, y=j); "
                          "FDP counts every reported non-true pair (incl. indirect); delay hit = |lag+d|<=2; "
                          "min p with K=199 is 0.005, so BH needs >=2 links at the minimum p to report anything",
                  "seeds": "stable_seed(S10,design,coupled,rep); nulls stable_seed(S10null,design,coupled,rep,i,j); "
                           "calibration stable_seed(S10cal,design,i)"}


# ── S11 ──────────────────────────────────────────────────────────────────────

def s11_task(t):
    a, seed, plist, T = t
    x, y = gen_s11(a, seed, T)
    lag, h = plist["atds_nolimit"].max_lag, T // 2
    return {"all": rep_stats(x, y, plist, lag), "half1": rep_stats(x[:h], y[:h], plist, lag),
            "half2": rep_stats(x[h:], y[h:], plist, lag)}


def run_S11(cfg, jobs):
    T, R, B = cfg["T"], cfg["reps"], cfg["B"]
    P = derive([(("S11",), Cal(_s11_cal, T), 1.0)], jobs)[("S11",)]
    res = pmap(s11_task, [(0.3 if c else 0.0, stable_seed("S11", c, i), P, T) for c in (1, 0) for i in range(R)], jobs)
    got = {1: res[:R], 0: res[R:]}
    rows = []
    for part in ("all", "half1", "half2"):
        names = list(P) + ["xcorr"]
        pos = {m: np.array([g[part][m][0] for g in got[1]]) for m in names}
        neg = {m: np.array([g[part][m][0] for g in got[0]]) for m in names}
        taus = {m: np.array([g[part][m][1] for g in got[1]]) for m in names}
        rows += auc_rows({"exp": "S11", "part": part, "T": T, "reps": R}, pos, neg, taus,
                         lambda tv: frac_hit(tv, -5, 2), P, B, stable_seed("S11ci", part))
    return rows, {"reps": R, "T": T, "a": 0.3, "d": 5, "tc": [4, 16], "B": cfg["B"], "cal_realisations": N_CAL,
                  "note": "params from whole-record calibration; halves scored separately (T/2 samples each) with "
                          "the same params; delay hit = median stable tau within +-2 of -5",
                  "seeds": "stable_seed(S11,coupled,rep); calibration stable_seed(S11cal,i)"}


EXPS = {"S7": (run_S7, ["H", "variant", "auc", "auc_lo", "auc_hi", "d_auc_vs_published", "d_auc_vs_xcorr",
                        "delay_hit", "window", "max_lag", "tolerance"]),
        "S8": (run_S8, ["d", "variant", "auc", "auc_lo", "auc_hi", "delay_hit", "lag_median", "frac_alias",
                        "frac_antiphase", "window", "max_lag", "tolerance"]),
        "S9": (run_S9, ["pair", "variant", "auc", "auc_lo", "auc_hi", "d_auc_vs_published", "delay_hit",
                        "delay_hit_pm2", "window", "tolerance"]),
        "S10": (run_S10, ["design", "variant", "true_found", "true_total", "found_delay_hit", "fdp_mean",
                          "indirect_reported", "indirect_total", "false_links_uncoupled",
                          "uncoupled_nets_with_false", "window", "tolerance"]),
        "S11": (run_S11, ["part", "variant", "auc", "auc_lo", "auc_hi", "d_auc_vs_published", "delay_hit",
                          "window", "tolerance"])}
NAMES = {"S7": "S7_fgn", "S8": "S8_rhythm", "S9": "S9_mixed", "S10": "S10_network", "S11": "S11_memory"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO / "experiments/atds_review/results"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    out = Path(a.out) / ("smoke" if a.smoke else "")
    if a.smoke:
        base = dict(smoke=True, B=100, K199=19, T=4000, s10_T=2000, s10_reps=2, s7_H=[0.75], s8_d=[8, 30])
        reps = dict(S7=4, S8=4, S9=4, S10=2, S11=4)
    else:
        base = dict(smoke=False, B=2000, K199=199, T=20000, s10_T=10000, s10_reps=10, s7_H=[0.6, 0.75, 0.9],
                    s8_d=[8, 30])
        reps = dict(S7=40, S8=30, S9=40, S10=10, S11=40)
    only = [s for s in a.only.split(",") if s] or list(EXPS)
    for e in only:
        cfg = dict(base, reps=reps[e])
        t0 = time.time()
        rows, meta = EXPS[e][0](cfg, a.jobs)
        write_csv(out / f"{NAMES[e]}.csv", rows)
        write_meta(out / f"{NAMES[e]}_meta.json", t0, {"experiment": e, "smoke": a.smoke, "limit_s": None,
                   "variants": NV if e != "S10" else S10V + ["xcorr"], **meta})
        table(rows, EXPS[e][1], f"{e} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
