"""
Adaptive TDS (aTDS) — parameters derived from the signals instead of fixed
sample counts.

The published TDS parameters (window 60, step 30, max lag 30, tolerance 1
sample) were chosen for 1-Hz sleep data. aTDS sets them from the data:

==============  ===========================================================
Parameter       Rule
==============  ===========================================================
window ``L``    ``n_eff * B`` where ``B = 1 + 2 * sum_k r(k)^2`` (Bartlett
                variance-inflation factor, summed to the first zero crossing
                of the autocorrelation ``r``) of the slowest signal, so each
                window holds about ``n_eff = 30`` independent samples.
                Floor: ``min_window`` (61) or ``2 * d_max + 1``.
                Ceiling: ``max_window`` if given (e.g. from
                :func:`pyTDS.stages.stage_window_cap` for stage-wise
                networks), else ``max_window_frac`` (10 %) of the record,
                lowered to ``int(base.max_window_seconds * base.fs)`` if
                the base params set a limit in seconds.
step            ``L // 2``
max lag         ``(L - 1) // 2``, capped at half the shortest detected
                rhythm period (beyond that the cross-correlation aliases).
tolerance       Largest ``t`` for which ``mean + z * SE`` of the chance TDS
                score on circularly rotated pairs is ``<= 100 * alpha_stab``
                (5 %). Rotations keep each signal's own dynamics and destroy
                the coupling.
stability rule  "any" rule (default): a window is stable if some 5 consecutive windows containing it have at least 4 within ±tolerance of a common delay that it is itself within.
==============  ===========================================================

For a cohort (a list of subjects), ``B`` is the slowest-signal factor of
each subject, then the median over subjects, so all subjects share one
parameter set and scores stay comparable.

None of the rules looks at the coupling being measured: the window uses
per-signal autocorrelation, the tolerance a coupling-free null, and the
optional window cap the hypnogram only.
"""

from __future__ import annotations

from dataclasses import replace
from itertools import combinations

import numpy as np

from .params import TDSParams
from .core import time_delay_interaction, stable_label, tds_score


# ── per-signal time scales ───────────────────────────────────────────────────

def acf(x: np.ndarray, max_lag: int | None = None) -> np.ndarray:
    """Normalised autocorrelation ``r[0..max_lag]`` via FFT (``r[0] = 1``)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if max_lag is None:
        max_lag = n // 4
    x = x - x.mean()
    if not np.any(x):
        return np.zeros(max_lag + 1)
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    X = np.fft.rfft(x, nfft)
    r = np.fft.irfft(X * np.conj(X), nfft)[: max_lag + 1]
    return r / r[0]


def bartlett_factor(x: np.ndarray, max_lag: int | None = None) -> float:
    """
    Variance inflation of a correlation estimate due to autocorrelation,
    ``B = 1 + 2 * sum_k r(k)^2`` summed until the ACF first crosses zero.
    A window of ``L`` samples holds about ``L / B`` independent samples
    (Bartlett 1946).
    """
    r = acf(x, max_lag)
    neg = np.nonzero(r <= 0)[0]
    K = int(neg[0]) if len(neg) else len(r)
    return float(1.0 + 2.0 * np.sum(r[1:K] ** 2))


def bout_bartlett_factor(x: np.ndarray, stages: np.ndarray, min_bout: int = 300) -> float:
    """
    Bartlett factor measured inside stage bouts: the median of
    :func:`bartlett_factor` over all runs of one scored stage (code >= 0) of at
    least ``min_bout`` samples (ACF up to a quarter of the bout).

    Over a whole night the autocorrelation of most physiological signals is
    dominated by the sleep-stage cycle (non-stationarity), which inflates the
    whole-record factor to hundreds or thousands of samples. Inside bouts the
    factor reflects the signal's own short-term memory, which is what the
    window of a stage-wise analysis has to cover. Falls back to the
    whole-record factor when there is no bout that long.
    """
    from .stages import stage_bouts
    x = np.asarray(x, dtype=float)
    st = np.asarray(stages)[: len(x)]
    vals = [bartlett_factor(x[a:a + n], max_lag=n // 4)
            for c, a, n in stage_bouts(st) if c >= 0 and n >= min_bout]
    return float(np.median(vals)) if vals else bartlett_factor(x)


def dominant_period(x: np.ndarray, max_lag: int | None = None,
                    min_peak: float = 0.3) -> int | None:
    """Lag of the highest ACF peak after its first zero crossing, if ``> min_peak``."""
    r = acf(x, max_lag)
    neg = np.nonzero(r <= 0)[0]
    if len(neg) == 0:
        return None
    z = int(neg[0])
    tail = r[z:]
    if len(tail) < 3:
        return None
    k = int(np.argmax(tail))
    if tail[k] < min_peak or k in (0, len(tail) - 1):
        return None
    return z + k


# ── helpers ──────────────────────────────────────────────────────────────────

def _as_system(signals) -> list[np.ndarray]:
    """One system (subject) → list of equal-length 1-D float arrays."""
    if isinstance(signals, np.ndarray) and signals.ndim == 2:
        cols = [signals[:, i] for i in range(signals.shape[1])]
    else:
        cols = list(signals)
    cols = [np.asarray(c, dtype=float) for c in cols]
    T = min(len(c) for c in cols)
    return [c[:T] for c in cols]


def _as_cohort(signals) -> list[list[np.ndarray]]:
    """Return a list of systems. A list of 2-D arrays is a cohort; anything else is one system."""
    if isinstance(signals, (list, tuple)) and len(signals) and \
            all(isinstance(s, np.ndarray) and s.ndim == 2 for s in signals):
        return [_as_system(s) for s in signals]
    return [_as_system(signals)]


def rotation_null_taus(pairs, params: TDSParams, n_shifts: int = 20,
                       rng: np.random.Generator | None = None) -> list[np.ndarray]:
    """
    tau series of circularly rotated pairs (``y`` rotated by a random shift in
    ``[max(L, n // 10), n - max(L, n // 10))``): coupling destroyed, each
    signal's own dynamics kept.
    """
    rng = rng or np.random.default_rng(0)
    out = []
    for x, y in pairs:
        n = len(x)
        lo = max(params.window, n // 10)
        hi = max(lo + 1, n - lo)
        for _ in range(n_shifts):
            sh = int(rng.integers(lo, hi))
            out.append(time_delay_interaction(x, np.roll(y, sh), params)[0])
    return out


def calibrate_tolerance(params: TDSParams, pairs, n_shifts: int = 20,
                        z: float = 2.0, alpha_stab: float = 0.05,
                        seed: int = 0) -> tuple[TDSParams, dict]:
    """
    Largest tolerance ``t`` in ``0..max(1, max_lag // 4)`` with
    ``mean + z * SE`` of the chance TDS score ``<= 100 * alpha_stab``; chance
    scores from circular rotations pooled over ``pairs``.

    Returns the updated params and an info dict with ``null_by_tolerance``
    and ``calibration_failed`` (True when even ``t = 0`` exceeds the budget).
    """
    rng = np.random.default_rng(seed)
    taus = rotation_null_taus(pairs, params, n_shifts, rng)
    tol, failed, table = 0, False, {}
    for t in range(0, max(1, params.max_lag // 4) + 1):
        p_t = replace(params, tolerance=t)
        s = np.array([tds_score(stable_label(tt, p_t), p_t) for tt in taus])
        ub = float(s.mean() + z * s.std(ddof=1) / np.sqrt(len(s))) if len(s) > 1 else float(s.mean())
        table[t] = {"mean": float(s.mean()), "upper": ub}
        if ub <= 100.0 * alpha_stab:
            tol = t
        else:
            failed = t == 0
            break
    return replace(params, tolerance=tol), {"null_by_tolerance": table,
                                            "calibration_failed": failed}


# ── main entry point ─────────────────────────────────────────────────────────

def adaptive_params(
    signals,
    d_max: int | None = None,
    max_window: int | None = None,
    n_eff: float = 30.0,
    min_window: int = 61,
    max_window_frac: float = 0.1,
    cap_lag_by_period: bool = True,
    calibrate: bool = True,
    n_shifts: int = 20,
    max_pairs: int = 50,
    z: float = 2.0,
    alpha_stab: float = 0.05,
    seed: int = 0,
    base: TDSParams | None = None,
    hypnograms=None,
    min_bout: int = 300,
    return_info: bool = False,
):
    """
    aTDS: derive one :class:`TDSParams` for a system or a cohort of systems.

    Parameters
    ----------
    signals : array (T x N), list of 1-D arrays, or list of 2-D arrays
        One system (all signals of one recording), or a cohort (a list of
        ``T_k x N`` arrays, one per subject). For a cohort one shared
        parameter set is derived (median over subjects).
    d_max : int, optional
        Longest plausible delay in samples; raises the window floor to
        ``2 * d_max + 1``.
    max_window : int, optional
        Upper limit for the window in samples (your time resolution). Use
        this for stage-wise networks, e.g. ``stage_window_cap(hypnograms)``.
        Overrides ``max_window_frac`` and the ``min_window`` floor.
        Cannot be combined with ``base.max_window_seconds``.
    n_eff : float
        Target number of independent samples per window (30).
    min_window : int
        Default window floor (61 samples).
    max_window_frac : float
        Default ceiling as a fraction of the (median) record length (0.1).
    cap_lag_by_period : bool
        Cap ``max_lag`` at half the shortest detected rhythm period.
    calibrate : bool
        Calibrate the tolerance on rotations; if False keep ``base.tolerance``.
    n_shifts, max_pairs, z, alpha_stab, seed :
        Calibration settings (rotations per pair, pairs used, SE multiplier,
        chance-score budget as a fraction, random seed).
    base : TDSParams, optional
        Starting params (stability rule, anchors, sampling rate). Default
        ``TDSParams()``. If ``base.max_window_seconds`` is set, the window is
        capped at ``int(base.max_window_seconds * base.fs)`` samples: if that
        is below the default ``max_window_frac`` ceiling it is applied exactly
        as if passed as ``max_window``; otherwise nothing changes (the limit
        never makes the window longer). The returned params
        keep ``base.fs`` and ``base.max_window_seconds``.
    hypnograms : 1-D int array or list of them, optional
        One stage array per system (same length). If given, the Bartlett
        factor is measured inside stage bouts of at least ``min_bout``
        samples (:func:`bout_bartlett_factor`) instead of over the whole
        record, so slow stage cycling does not inflate the window.
    min_bout : int
        Shortest bout used for the within-bout factor (300 samples).
    return_info : bool
        Also return a dict with the intermediate quantities.

    Returns
    -------
    TDSParams, or (TDSParams, dict) if ``return_info``. The info dict's
    ``window_capped`` is True when the user's upper limit (``max_window``,
    or ``base.max_window_seconds`` if it is below the default
    ``max_window_frac`` ceiling) lowered the window below the Bartlett-based
    ``window_uncapped``.
    """
    base = base or TDSParams()
    limit = None  # upper window limit in samples from base.max_window_seconds
    if base.max_window_seconds is not None:
        if max_window is not None:
            raise ValueError("pass either max_window (samples) or "
                             "base.max_window_seconds (seconds), not both")
        limit = int(base.max_window_seconds * base.fs)
        if limit < 1:
            raise ValueError(
                f"max_window_seconds={base.max_window_seconds} at fs={base.fs} "
                f"is less than one sample")
    cohort = _as_cohort(signals)
    lengths = [len(s[0]) for s in cohort]
    T = float(np.median(lengths))

    if hypnograms is not None:
        hyps = [hypnograms] if isinstance(hypnograms, np.ndarray) and np.ndim(hypnograms) == 1 else list(hypnograms)
        if len(hyps) != len(cohort):
            raise ValueError("need one hypnogram per system")
        B = [np.array([bout_bartlett_factor(c, h, min_bout) for c in s]) for s, h in zip(cohort, hyps)]
    else:
        B = [np.array([bartlett_factor(c) for c in s]) for s in cohort]
    B_sys = float(np.median([b.max() for b in B]))
    L_raw = int(round(n_eff * B_sys))

    lo = int(min_window)
    if d_max is not None:
        lo = max(lo, 2 * int(d_max) + 1)
    if limit is not None:
        # A limit in seconds only lowers the default ceiling, then goes
        # through the max_window branch below like a limit in samples.
        default_hi = max(lo, int(max_window_frac * T))
        max_window = min(limit, default_hi)
    if max_window is not None:
        if d_max is not None and 2 * int(d_max) + 1 > max_window:
            raise ValueError(f"max_window={max_window} is shorter than 2*d_max+1={2 * d_max + 1}")
        hi = int(max_window)
        lo = min(lo, hi)
    else:
        hi = max(lo, int(max_window_frac * T))
    L = int(np.clip(L_raw, lo, hi))
    step = max(1, L // 2)
    max_lag = (L - 1) // 2

    periods = [p for s in cohort for p in (dominant_period(c) for c in s) if p is not None]
    lag_capped = False
    if cap_lag_by_period and periods:
        # a rhythm counts only if it is detected in at least half the systems
        per_sys = [[dominant_period(c) for c in s] for s in cohort]
        n_sig = len(cohort[0])
        mins = []
        for i in range(n_sig):
            ps = [ps_[i] for ps_ in per_sys if ps_[i] is not None]
            if len(ps) >= max(1, len(cohort) / 2):
                mins.append(int(np.median(ps)))
        if mins and min(mins) // 2 < max_lag:
            max_lag = max(1, min(mins) // 2)
            lag_capped = True

    params = replace(base, window=L, overlap=step, max_lag=max_lag)
    info = {
        "n_systems": len(cohort),
        "median_length": T,
        "bartlett_per_system_max": [float(b.max()) for b in B],
        "bartlett_system": B_sys,
        "bartlett_within_bouts": hypnograms is not None,
        "window_uncapped": L_raw,
        "window": L,
        "step": step,
        "max_lag": max_lag,
        "lag_capped_by_rhythm": lag_capped,
        "window_floor": lo,
        "window_ceiling": hi,
        "window_clipped": L != L_raw,
        "window_capped": max_window is not None and L_raw > hi
                         and (limit is None or limit < default_hi),
    }

    if calibrate:
        rng = np.random.default_rng(seed)
        combos = [(k, i, j) for k, s in enumerate(cohort) for i, j in combinations(range(len(s)), 2)]
        if len(combos) > max_pairs:
            sel = rng.choice(len(combos), max_pairs, replace=False)
            combos = [combos[c] for c in sel]
        pairs = [(cohort[k][i], cohort[k][j]) for k, i, j in combos]
        params, cal = calibrate_tolerance(params, pairs, n_shifts=n_shifts, z=z,
                                          alpha_stab=alpha_stab, seed=seed)
        info.update(cal)
    info["tolerance"] = params.tolerance

    return (params, info) if return_info else params
