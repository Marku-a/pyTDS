"""
Shared definitions for the aTDS review (SPEC.md v1). Every experiment script uses these,
so all fields and datasets are judged the same way. pyTDS itself is used unchanged.

Variants (all one parameter set per system / cohort):
  published     the published TDS setting. Physiology: 60 s / 30 s / 30 s / +-1 s converted to samples at fs
                (Bashan et al. 2012). Non-physiological fields: pyTDS defaults in samples (60/30/30/1), i.e.
                what a user gets without choosing settings (old "nine fields" comparison).
  rescaled      fixed TDS scaled by one factor: window 30*B (B = Bartlett factor of the slowest signal,
                same ceiling as atds_limit), step L//2, max lag (L-1)//2, tolerance max(1, round(L/60)).
                The "one-parameter" baseline the old reviewers asked for.
  tol_only      published window/step/lag, tolerance calibrated on rotations (pyTDS.calibrate_tolerance).
  win_only      aTDS window/step/lag (with the field limit), published tolerance.
  atds_nolimit  pyTDS.adaptive_params defaults (no field limit; 10 % of record ceiling).
  atds_limit    adaptive_params with TDSParams(fs=fs, max_window_seconds=LIMIT) - the new master option.
                Only if the field has a limit (SPEC table); otherwise identical to atds_nolimit and omitted.

Pair test: statistic s(x, y); null by circular rotation of y (or IAAFT surrogates of both);
p = (1 + #{null >= s}) / (1 + K).

Known pyTDS behaviour (reported to the owner, not fixed): windows containing NaN get tau ~ -max_lag and can be
labelled stable. All signals passed here must be finite; `check_finite` enforces it.
"""

from __future__ import annotations

import zlib
from dataclasses import replace
from itertools import combinations

import numpy as np

import pyTDS
from pyTDS.adaptive import bartlett_factor, calibrate_tolerance
from pyTDS.core import stable_label, tds_score, time_delay_interaction
from pyTDS.params import TDSParams

ANCHOR = "any"  # pyTDS v0.3.0 default (Bashan et al. 2012 rule); used by every variant (SPEC_v030 §1)
VARIANTS = ("published", "rescaled", "tol_only", "win_only", "atds_nolimit", "atds_limit")


def stable_seed(*parts) -> int:
    """Process-independent seed (Python's hash() is salted)."""
    return zlib.crc32("|".join(map(str, parts)).encode())


def check_finite(*xs) -> None:
    for x in xs:
        if not np.all(np.isfinite(np.asarray(x, float))):
            raise ValueError("signals must be finite (pyTDS labels NaN windows as stable; see SPEC)")


def published_params(fs: float, physiological: bool) -> TDSParams:
    if not physiological:
        return TDSParams(fs=fs, stability_anchor=ANCHOR)
    return TDSParams(window=max(8, round(60 * fs)), overlap=max(1, round(30 * fs)),
                     max_lag=max(1, round(30 * fs)), tolerance=max(1, round(1 * fs)),
                     fs=fs, stability_anchor=ANCHOR)


def _calib_pairs(cohort, max_pairs=50, seed=0):
    rng = np.random.default_rng(seed)
    combos = [(k, i, j) for k, s in enumerate(cohort) for i, j in combinations(range(len(s)), 2)]
    if len(combos) > max_pairs:
        combos = [combos[c] for c in rng.choice(len(combos), max_pairs, replace=False)]
    return [(cohort[k][i], cohort[k][j]) for k, i, j in combos]


def _as_cohort(signals):
    """list of systems, each a list of 1-D arrays."""
    if isinstance(signals, np.ndarray) and signals.ndim == 2:
        return [[signals[:, i] for i in range(signals.shape[1])]]
    if isinstance(signals[0], np.ndarray) and np.ndim(signals[0]) == 1:
        return [list(signals)]
    return [[s[:, i] for i in range(s.shape[1])] if isinstance(s, np.ndarray) else list(s) for s in signals]


def variant_params(signals, fs: float, limit_s: float | None, physiological: bool,
                   seed: int = 0, hypnograms=None, n_eff: float = 30.0) -> dict:
    """variant -> (TDSParams, info). `signals`: one system or a cohort (see pyTDS.adaptive_params).

    `limit_s` is the field's max window in seconds (SPEC table), or None (no limit).
    """
    cohort = _as_cohort(signals)
    for s in cohort:
        check_finite(*s)
    pub = published_params(fs, physiological)
    base_nolim = replace(pub, max_window_seconds=None)
    base_lim = replace(pub, max_window_seconds=limit_s) if limit_s is not None else base_nolim
    kw = dict(seed=seed, hypnograms=hypnograms, n_eff=n_eff, return_info=True)
    out = {"published": (pub, {})}

    p, info = calibrate_tolerance(pub, _calib_pairs(cohort, seed=seed), seed=seed)
    out["tol_only"] = (p, info)

    arr = [np.column_stack(sys_) for sys_ in cohort]  # pyTDS wants T x N arrays per system
    p, info = pyTDS.adaptive_params(arr, base=base_lim, calibrate=False, **kw)
    out["win_only"] = (replace(p, tolerance=pub.tolerance), info)

    L = p.window  # same ceiling as atds_limit; rhythm lag cap NOT applied (plain rescaling)
    out["rescaled"] = (replace(pub, window=L, overlap=max(1, L // 2), max_lag=(L - 1) // 2,
                               tolerance=max(1, round(L / 60)), max_window_seconds=base_lim.max_window_seconds),
                       {"bartlett_system": info["bartlett_system"]})

    p, info = pyTDS.adaptive_params(arr, base=base_nolim, **kw)
    out["atds_nolimit"] = (p, info)
    if limit_s is not None:
        p, info = pyTDS.adaptive_params(arr, base=base_lim, **kw)
        out["atds_limit"] = (p, info)
    return out


def params_row(p: TDSParams, fs: float) -> dict:
    return {"window": p.window, "step": p.overlap, "max_lag": p.max_lag, "tolerance": p.tolerance,
            "window_s": p.window / fs, "step_s": p.overlap / fs, "max_lag_s": p.max_lag / fs,
            "tolerance_s": p.tolerance / fs}


# ── statistics of one pair ───────────────────────────────────────────────────

def tds_stat(x, y, p: TDSParams) -> tuple[float, float, int]:
    """(score %, median stable tau in samples or NaN, n_windows). tau < 0: x leads y (pyTDS sign)."""
    tau, _, _ = time_delay_interaction(x, y, p)
    lbl = stable_label(tau, p)
    st = tau[lbl == 1]
    return tds_score(lbl, p), (float(np.median(st)) if len(st) else float("nan")), len(tau)


def xcorr_stat(x, y, max_lag: int) -> tuple[float, float]:
    """Whole-record baseline: max_|k|<=max_lag |r(k)| (circular, FFT) and its lag k (k < 0: x leads y,
    same sign as pyTDS)."""
    x = (x - x.mean()) / (x.std() + 1e-12)
    y = (y - y.mean()) / (y.std() + 1e-12)
    n = len(x)
    c = np.fft.irfft(np.fft.rfft(x).conj() * np.fft.rfft(y), n) / n  # c[k] = mean x_t y_{t+k}
    lags = np.r_[np.arange(0, max_lag + 1), np.arange(-max_lag, 0)]
    vals = np.r_[c[: max_lag + 1], c[n - max_lag:]]
    i = int(np.argmax(np.abs(vals)))
    return float(abs(vals[i])), float(-lags[i])  # y lags x by k  ->  x leads  ->  negative


def iaaft(x, rng, n_iter: int = 200) -> np.ndarray:
    """Iterative amplitude-adjusted Fourier surrogate (Schreiber & Schmitz 1996)."""
    x = np.asarray(x, float)
    amp = np.abs(np.fft.rfft(x))
    srt = np.sort(x)
    s = rng.permutation(x)
    for _ in range(n_iter):
        ph = np.angle(np.fft.rfft(s))
        s_new = np.fft.irfft(amp * np.exp(1j * ph), len(x))
        s_new = srt[np.argsort(np.argsort(s_new))]
        if np.array_equal(s_new, s):
            break
        s = s_new
    return s


def _null_pairs(x, y, kind, K, rng, min_shift):
    n = len(x)
    for _ in range(K):
        if kind == "rot":
            lo = min(max(min_shift, n // 10), n // 3)
            yield x, np.roll(y, int(rng.integers(lo, n - lo + 1)))
        elif kind == "iaaft":
            yield iaaft(x, rng), iaaft(y, rng)
        else:
            raise ValueError(kind)


def pair_test(x, y, p: TDSParams, K: int = 199, null: str = "rot", seed: int = 0,
              with_xcorr: bool = True) -> dict:
    """TDS (and whole-record xcorr baseline at the same max lag) against a null of K surrogates."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    check_finite(x, y)
    rng = np.random.default_rng(seed)
    s, lag, nw = tds_stat(x, y, p)
    xc, xl = xcorr_stat(x, y, p.max_lag) if with_xcorr else (np.nan, np.nan)
    ns, nx = np.empty(K), np.empty(K)
    for k, (a, b) in enumerate(_null_pairs(x, y, null, K, rng, 2 * p.window)):
        ns[k] = tds_stat(a, b, p)[0]
        nx[k] = xcorr_stat(a, b, p.max_lag)[0] if with_xcorr else np.nan
    return {"score": s, "lag": lag, "n_windows": nw,
            "chance95": float(np.percentile(ns, 95)), "chance_mean": float(ns.mean()),
            "p": float((1 + np.sum(ns >= s)) / (1 + K)),
            "xcorr": xc, "xcorr_lag": xl,
            "xcorr_p": float((1 + np.sum(nx >= xc)) / (1 + K)) if with_xcorr else np.nan}


def auc(pos, neg) -> float:
    """Mann-Whitney AUC: P(pos > neg) + 0.5 P(tie)."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    pos, neg = pos[np.isfinite(pos)], neg[np.isfinite(neg)]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    gt = (pos[:, None] > neg[None, :]).mean()
    eq = (pos[:, None] == neg[None, :]).mean()
    return float(gt + 0.5 * eq)


def boot_ci(f, n: int, B: int = 2000, seed: int = 0, alpha: float = 0.05) -> tuple[float, float]:
    """Percentile CI of f(idx) over B resamples of 0..n-1."""
    rng = np.random.default_rng(seed)
    v = np.array([f(rng.integers(0, n, n)) for _ in range(B)], float)
    v = v[np.isfinite(v)]
    return (float(np.percentile(v, 100 * alpha / 2)), float(np.percentile(v, 100 * (1 - alpha / 2)))) \
        if len(v) else (np.nan, np.nan)


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    ph = k / n
    d = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / d
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)
