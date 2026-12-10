"""
Stage-wise TDS — per-stage scores, a window cap for stage-wise networks, and
stage-matched cross-subject surrogates.

Stage arrays are integer arrays with one code per sample (e.g. 0 = W,
1 = light sleep, 2 = deep sleep, 3 = REM); negative codes mean unscored /
excluded.

- :func:`window_stages` assigns each TDS window to a stage when at least
  ``purity`` (80 %) of its samples carry that stage.
- :func:`stage_tds` gives the per-stage TDS score of one pair.
- :func:`stage_window_cap` is an upper limit for the aTDS window computed
  from hypnograms only: the largest window for which, in every stage, at
  least ``coverage`` of the stage's time lies in bouts long enough to hold
  one full stability block (``stability_window`` consecutive windows).
- :func:`stage_matched_surrogate` rebuilds subject ``b``'s signal on subject
  ``a``'s hypnogram, so a surrogate pair ``(x_a, y_b*)`` is in the same
  stage at every moment but has no physiological coupling (Bashan et al.
  2012 cross-subject surrogates, made stage-matched).
"""

from __future__ import annotations

from itertools import combinations

import numpy as np

from .params import TDSParams
from .core import time_delay_interaction, stable_label, tested_mask


def stage_bouts(stages: np.ndarray) -> list[tuple[int, int, int]]:
    """Maximal runs of one code: list of ``(code, start, length)``."""
    s = np.asarray(stages)
    if len(s) == 0:
        return []
    change = np.flatnonzero(np.diff(s)) + 1
    starts = np.concatenate([[0], change])
    ends = np.concatenate([change, [len(s)]])
    return [(int(s[a]), int(a), int(b - a)) for a, b in zip(starts, ends)]


def window_starts(n: int, params: TDSParams) -> np.ndarray:
    """Start sample of each window ``time_delay_interaction`` produces."""
    if n < params.window:
        return np.arange(0)
    return np.arange(0, n - params.window + 1, params.overlap)


def window_stages(stages: np.ndarray, params: TDSParams, purity: float = 0.8,
                  codes=None) -> np.ndarray:
    """Stage code of each TDS window if ``>= purity`` of its samples carry it, else -1."""
    stages = np.asarray(stages)
    starts = window_starts(len(stages), params)
    out = np.full(len(starts), -1, dtype=int)
    if codes is None:
        codes = [c for c in np.unique(stages) if c >= 0]
    for c in codes:
        cs = np.concatenate([[0], np.cumsum(stages == c)])
        ok = (cs[starts + params.window] - cs[starts]) >= purity * params.window
        out[ok] = c
    return out


def stage_scores(labels: np.ndarray, win_stage: np.ndarray, codes,
                 min_windows: int = 3, tested=None) -> np.ndarray:
    """
    Per-stage TDS (%) from stable labels; NaN if fewer than ``min_windows`` windows.

    If ``tested`` (bool per window, see ``tested_mask``) is given, only windows
    with ``tested`` True count, both in the numerator and in the denominator /
    ``min_windows`` check.
    """
    labels = np.asarray(labels)
    out = np.full(len(codes), np.nan)
    for k, c in enumerate(codes):
        m = win_stage == c
        if tested is not None:
            m = m & np.asarray(tested, dtype=bool)
        if m.sum() >= min_windows:
            out[k] = 100.0 * labels[m].sum() / m.sum()
    return out


def stage_tds(s1: np.ndarray, s2: np.ndarray, stages: np.ndarray,
              params: TDSParams | None = None, codes=(0, 1, 2, 3),
              purity: float = 0.8, min_windows: int = 3) -> np.ndarray:
    """
    Per-stage TDS score of one pair. The whole record is analysed in one
    pass (as in the published method); each window then counts for the stage
    that covers at least ``purity`` of it.

    Returns an array with one score per code in ``codes`` (NaN when fewer
    than ``min_windows`` windows are assigned to that stage).
    """
    params = params or TDSParams()
    tau = time_delay_interaction(s1, s2, params)[0]
    lab = stable_label(tau, params)
    ws = window_stages(np.asarray(stages)[: len(s1)], params, purity, codes)
    return stage_scores(lab, ws, codes, min_windows, tested_mask(len(tau), params))


def stage_tds_matrix(signals: np.ndarray, stages: np.ndarray,
                     params: TDSParams | None = None, codes=(0, 1, 2, 3),
                     purity: float = 0.8, min_windows: int = 3,
                     pairs=None) -> np.ndarray:
    """Per-stage TDS of all pairs of a ``T x N`` system: shape ``(n_pairs, n_codes)``."""
    signals = np.asarray(signals, dtype=float)
    pairs = pairs if pairs is not None else list(combinations(range(signals.shape[1]), 2))
    return np.array([stage_tds(signals[:, i], signals[:, j], stages, params, codes,
                               purity, min_windows) for i, j in pairs])


def stage_window_cap(hypnograms, codes=(0, 1, 2, 3), coverage: float = 0.5,
                     stability_window: int = 5, candidates=None) -> int:
    """
    Upper limit for the TDS window (samples) for stage-wise networks,
    from hypnograms only.

    A stable label needs ``stability_window`` consecutive windows, which span
    ``L + (stability_window - 1) * (L // 2)`` samples (about ``3 L``). The cap
    is the largest ``L`` for which, in every stage, at least ``coverage`` of
    that stage's time (pooled over all hypnograms) lies in bouts at least
    that long.

    Parameters
    ----------
    hypnograms : list of 1-D int arrays (one code per sample).
    codes : stage codes that must be resolvable.
    coverage : required fraction of each stage's time (0.5).
    stability_window : as in TDSParams (5).
    candidates : window lengths to test (default 10..3600).
    """
    if isinstance(hypnograms, np.ndarray) and hypnograms.ndim == 1:
        hypnograms = [hypnograms]
    bouts = {c: [] for c in codes}
    for h in hypnograms:
        for c, _, n in stage_bouts(h):
            if c in bouts:
                bouts[c].append(n)
    bouts = {c: np.array(v) for c, v in bouts.items() if len(v)}
    if not bouts:
        raise ValueError("no bouts of the requested stages")
    candidates = np.arange(10, 3601) if candidates is None else np.asarray(candidates)
    best = int(candidates[0])
    for L in candidates:
        span = L + (stability_window - 1) * (L // 2)
        ok = all(v[v >= span].sum() >= coverage * v.sum() for v in bouts.values())
        if ok:
            best = int(L)
        else:
            break
    return best


def stage_matched_surrogate(y_b: np.ndarray, stages_b: np.ndarray, stages_a: np.ndarray,
                            rng: np.random.Generator | None = None,
                            codes=(0, 1, 2, 3)) -> tuple[np.ndarray, set]:
    """
    Rebuild signal ``y_b`` of subject ``b`` on the hypnogram of subject ``a``.

    Each bout of stage ``c`` in ``stages_a`` is filled with consecutive
    stage-``c`` samples of ``y_b`` (the stage-``c`` samples of ``b``
    concatenated in time order, read from a random start and wrapping
    around). The result has the length of ``stages_a``; at every sample it
    comes from the same stage as subject ``a``. Unscored samples of ``a`` are
    filled from ``y_b`` at the same index (wrapping), which only matters for
    windows that are not assigned to a stage anyway.

    Returns ``(y_star, missing)`` where ``missing`` are the codes present in
    ``a`` but absent in ``b`` (their samples are filled from all of ``y_b``
    and those stages must be discarded for this surrogate).
    """
    rng = rng or np.random.default_rng()
    y_b = np.asarray(y_b, dtype=float)
    stages_b = np.asarray(stages_b)[: len(y_b)]
    stages_a = np.asarray(stages_a)
    n = len(stages_a)
    out = y_b[np.arange(n) % len(y_b)].copy()
    pools, ptr, missing = {}, {}, set()
    for c in codes:
        pool = y_b[stages_b == c]
        if len(pool):
            pools[c] = pool
            ptr[c] = int(rng.integers(0, len(pool)))
    for c, a0, ln in stage_bouts(stages_a):
        if c not in codes:
            continue
        if c not in pools:
            missing.add(c)
            continue
        pool = pools[c]
        idx = (ptr[c] + np.arange(ln)) % len(pool)
        out[a0:a0 + ln] = pool[idx]
        ptr[c] = int((ptr[c] + ln) % len(pool))
    return out, missing


def stage_matched_null(systems, hypnograms, params: TDSParams | None = None,
                       pairs=None, n_draws: int = 100, codes=(0, 1, 2, 3),
                       purity: float = 0.8, min_windows: int = 3,
                       seed: int = 0) -> np.ndarray:
    """
    Stage-matched cross-subject null for every link.

    For link ``(i, j)`` and each draw, two different subjects ``a != b`` are
    drawn; the surrogate pair is signal ``i`` of ``a`` and signal ``j`` of
    ``b`` rebuilt on ``a``'s hypnogram (:func:`stage_matched_surrogate`),
    scored per stage with ``a``'s hypnogram exactly like a real pair.

    Returns an array ``(n_pairs, n_draws, n_codes)`` of null per-stage TDS
    scores (NaN where a stage is missing or has too few windows).
    """
    params = params or TDSParams()
    n_sub = len(systems)
    if n_sub < 2:
        raise ValueError("need at least two subjects")
    n_sig = np.asarray(systems[0]).shape[1]
    pairs = pairs if pairs is not None else list(combinations(range(n_sig), 2))
    rng = np.random.default_rng(seed)
    out = np.full((len(pairs), n_draws, len(codes)), np.nan)
    for p, (i, j) in enumerate(pairs):
        for d in range(n_draws):
            a, b = rng.choice(n_sub, 2, replace=False)
            x = np.asarray(systems[a])[:, i]
            y, miss = stage_matched_surrogate(np.asarray(systems[b])[:, j], hypnograms[b],
                                              hypnograms[a], rng, codes)
            r = stage_tds(x, y, hypnograms[a], params, codes, purity, min_windows)
            for k, c in enumerate(codes):
                if c in miss:
                    r[k] = np.nan
            out[p, d] = r
    return out
