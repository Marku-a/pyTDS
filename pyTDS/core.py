"""
Core TDS algorithm — 3 steps:
  1. time_delay_interaction() : sliding-window PBC cross-correlation → τ₀(t)
  2. stable_label()           : label each τ₀ as stable or unstable
  3. tds_score()              : fraction of stable (tested) points × 100
  4. tds()                    : full pipeline combining all three
"""

import numpy as np
from .params import TDSParams, VALID_STABILITY_ANCHORS
from .utils import zscore, pbc_xcorr


def time_delay_interaction(
    s1: np.ndarray,
    s2: np.ndarray,
    params: TDSParams = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Step 1: compute the time delay τ₀ between two signals over time using
    a sliding window with periodic-boundary-condition cross-correlation.

    Parameters
    ----------
    s1, s2 : np.ndarray
        Input signals of equal length (1-D).
    params : TDSParams, optional
        Algorithm parameters. Uses defaults if not provided.

    Returns
    -------
    tau : np.ndarray
        Time delay at each window (samples). Negative τ means ``s1`` leads
        ``s2``; positive τ means ``s2`` leads ``s1`` (see ``pbc_xcorr``).
    t_vec : np.ndarray
        Centre-time of each window (sample index).
    cmax : np.ndarray
        Peak cross-correlation value at each window (signed).

    Sign convention
    ----------------
    τ < 0 means s1 leads s2 (s1's pattern appears first, s2 follows).
    τ > 0 means s2 leads s1. Swapping s1 and s2 flips the sign of τ.
    See ``pbc_xcorr`` for the underlying convention.
    """
    if params is None:
        params = TDSParams()

    s1 = np.asarray(s1, dtype=float)
    s2 = np.asarray(s2, dtype=float)

    N = len(s1)
    L = params.window
    step = params.overlap
    max_lag = params.max_lag

    # All valid window start positions (works for any L and step)
    starts = np.arange(0, N - L + 1, step) if N >= L else np.arange(0)
    n_windows = len(starts)

    tau = np.full(n_windows, np.nan)
    cmax = np.full(n_windows, np.nan)
    if params.window_anchor == "end":
        t_vec = (starts + L).astype(float)
    else:
        t_vec = (starts + L // 2).astype(float)
    if n_windows == 0:
        return tau, t_vec, cmax

    # Vectorized over windows (same arithmetic as zscore() + pbc_xcorr()
    # applied window by window); processed in chunks to bound memory.
    m = min(max_lag, (L - 1) // 2)
    lags = np.concatenate([np.arange(-m, 0), np.arange(0, m + 1)])
    W1 = np.lib.stride_tricks.sliding_window_view(s1, L)
    W2 = np.lib.stride_tricks.sliding_window_view(s2, L)
    chunk = max(1, 2_000_000 // max(L, 1))
    for c0 in range(0, n_windows, chunk):
        st = starts[c0:c0 + chunk]
        Z = []
        flat = np.zeros(len(st), dtype=bool)
        for W in (W1, W2):
            seg = W[st]
            sd = np.std(seg, axis=1)
            mu = np.mean(seg, axis=1)
            with np.errstate(invalid="ignore", divide="ignore"):
                z = (seg - mu[:, None]) / sd[:, None]
            z[sd == 0] = 0.0
            flat |= np.all(z == 0, axis=1)
            Z.append(z)
        xc = np.fft.ifft(np.fft.fft(Z[0], axis=1) * np.conj(np.fft.fft(Z[1], axis=1)), axis=1).real
        xc /= L
        C = np.concatenate([xc[:, L - m:L], xc[:, :m + 1]], axis=1)
        best = np.argmax(np.abs(C), axis=1)
        t_chunk = lags[best].astype(float)
        c_chunk = C[np.arange(len(st)), best]
        # Flat segment → sentinel outside the valid lag range (unstable)
        t_chunk[flat] = max_lag + 1
        c_chunk[flat] = 0.0
        tau[c0:c0 + chunk] = t_chunk
        cmax[c0:c0 + chunk] = c_chunk

    return tau, t_vec, cmax


def stable_label(
    tau: np.ndarray,
    params: TDSParams = None,
) -> np.ndarray:
    """
    Step 2: label each τ₀ value as stable (1) or unstable (0).

    Order-independent rule: for each sliding window of length
    ``stability_window``, every candidate delay ``d`` present in the window
    (not just the first qualifying one) is evaluated. A candidate qualifies
    if at least ``stability_min`` of the points in the window fall within
    ``±tolerance`` of ``d``. Point ``j`` is labeled stable iff *some* window
    containing ``j`` has a qualifying candidate whose in-range set includes
    ``j``. Output length = len(tau).

    Which points within a winning window get labeled is controlled by
    ``params.stability_anchor`` (see ``TDSParams.stability_anchor``):

    - ``"center"`` (default): Bartsch et al. / Ronny's TDS.m rule. With
      ``h = stability_window // 2``, only the middle point ``j`` of each
      centred window ``tau[j-h : j+h+1]`` is labeled. It is stable iff the
      window has no NaN and no sentinel (``|tau| > max_lag``) and at least
      ``stability_min`` of its points (``tau[j]`` itself included) lie
      within ``±tolerance`` of ``tau[j]``. Look-ahead of ``h`` points. The
      first and last ``h`` indices are not tested (label 0; see
      ``tested_mask``). Requires an odd ``stability_window >= 3``.
    - ``"any"``: non-causal / look-ahead. A label at index ``j``
      may be set by any window start in ``[j - stability_window + 1, j]``,
      so it depends on future tau values up to ``j + stability_window - 1``.
      Union over all qualifying candidates' in-range points in that window.
      Matches the published offline definition (Bashan et al. 2012). Not
      safe for walk-forward backtests or real-time use.
    - ``"end"``: causal. Only index ``i + stability_window - 1`` of each
      window is writable, and only if ANY qualifying candidate in that
      window has that last point within tolerance. Guarantee:
      ``stable_label(tau, p)[:k] == stable_label(tau[:k], p)`` for every
      ``k``. The first ``stability_window - 1`` labels are always 0. Labels
      are always a subset of the ``"any"`` labels.

    Deviation note: versions <=0.1.0 stopped at the first qualifying
    candidate in ascending order (``np.unique`` order) and broke out of the
    loop, so results depended on candidate order and were biased toward
    negative lags (e.g. tau=[0,0,0,-1,1] and tau=[0,0,0,1,-1] produced
    different last labels). The ``break`` was present since the initial
    port; no MATLAB reference source is available in this repo to confirm
    whether it originated there. The published definition (Bashan et al.
    2012) does not specify a candidate evaluation order, so this
    implementation now evaluates every candidate and is order-independent.
    New labels (>=0.2.0) are always a superset of the old (<=0.1.0) labels.

    Parameters
    ----------
    tau : np.ndarray
        Time delay series from time_delay_interaction().
    params : TDSParams, optional

    Returns
    -------
    stbl_lbl : np.ndarray
        Binary array, same length as tau. 1 = stable, 0 = unstable.
    """
    if params is None:
        params = TDSParams()

    anchor = params.stability_anchor
    if anchor not in VALID_STABILITY_ANCHORS:
        raise ValueError(
            f"stability_anchor must be one of {VALID_STABILITY_ANCHORS}, "
            f"got {anchor!r}"
        )

    tau = np.asarray(tau, dtype=float)
    N = len(tau)
    win = params.stability_window      # default 5
    min_stable = params.stability_min  # default 4
    tol = params.tolerance             # default 1
    max_lag = params.max_lag           # sentinel threshold

    if anchor == "center" and (win < 3 or win % 2 == 0):
        raise ValueError(
            f"stability_anchor='center' needs an odd stability_window >= 3, got {win}"
        )

    stbl_lbl = np.zeros(N, dtype=int)
    if N < win:
        return stbl_lbl

    # Vectorized over all stability windows (same rule as the per-window loop:
    # skip windows with NaN/sentinel; candidate d = each point in the window).
    seg = np.lib.stride_tricks.sliding_window_view(tau, win)        # (n, win)
    if anchor == "center":
        h = win // 2
        mid = seg[:, h]
        with np.errstate(invalid="ignore"):
            valid = ~(np.any(np.isnan(seg), axis=1) | np.any(np.abs(seg) > max_lag, axis=1))
            cnt = np.sum(np.abs(seg - mid[:, None]) <= tol, axis=1)
        stbl_lbl[h:h + seg.shape[0]] = (valid & (cnt >= min_stable)).astype(int)
        return stbl_lbl

    with np.errstate(invalid="ignore"):
        valid = ~(np.any(np.isnan(seg), axis=1) | np.any(np.abs(seg) > max_lag, axis=1))
        in_range = np.abs(seg[:, :, None] - seg[:, None, :]) <= tol  # (n, cand, point)
    qualifies = (in_range.sum(axis=2) >= min_stable) & valid[:, None]  # (n, cand)

    if anchor == "end":
        last = np.any(in_range[:, :, -1] & qualifies, axis=1)
        stbl_lbl[win - 1:][last] = 1
    else:
        union = np.any(in_range & qualifies[:, :, None], axis=1)        # (n, point)
        n = seg.shape[0]
        for k in range(win):
            stbl_lbl[k:k + n] |= union[:, k].astype(int)

    return stbl_lbl


def tested_mask(n: int, params: TDSParams | None = None) -> np.ndarray:
    """
    Boolean mask (length ``n``) of the points the stability rule actually
    tests; this is the denominator of the TDS score.

    ``"center"``: True for indices ``h .. n-h-1`` (``h = stability_window // 2``),
    False elsewhere (all False if ``n < stability_window``).
    ``"any"`` / ``"end"``: all True.
    """
    if params is None:
        params = TDSParams()
    if params.stability_anchor != "center":
        return np.ones(n, dtype=bool)
    win = params.stability_window
    mask = np.zeros(n, dtype=bool)
    if n >= win:
        h = win // 2
        mask[h:n - h] = True
    return mask


def tds_score(stbl_lbl: np.ndarray, params: TDSParams | None = None) -> float:
    """
    Step 3: compute the TDS score as the percentage of stable points among
    the tested points (see ``tested_mask``).

    Parameters
    ----------
    stbl_lbl : np.ndarray
        Binary stability label array from stable_label().
    params : TDSParams, optional
        Must match the params used for stable_label(). Default ``TDSParams()``
        (``"center"`` rule).

    Returns
    -------
    float
        TDS score in [0.0, 100.0]; 0.0 if no point is tested.
    """
    stbl_lbl = np.asarray(stbl_lbl)
    if len(stbl_lbl) == 0:
        return 0.0
    mask = tested_mask(len(stbl_lbl), params)
    n_tested = int(mask.sum())
    if n_tested == 0:
        return 0.0
    return float(np.mean(stbl_lbl[mask]) * 100)


def tds(
    s1: np.ndarray,
    s2: np.ndarray,
    params: TDSParams | str | None = None,
    *,
    base: TDSParams | None = None,
    **adaptive_kwargs,
) -> dict:
    """
    Full TDS pipeline: runs all three steps and returns everything.

    Parameters
    ----------
    s1, s2 : np.ndarray
        Input signals of equal length.
    params : TDSParams or "adaptive", optional
        ``"adaptive"`` runs aTDS: the parameters are derived from the two
        signals by ``pyTDS.adaptive.adaptive_params`` (extra keyword
        arguments such as ``max_window`` or ``d_max`` are passed to it) and
        returned under the key ``'params'``.
    base : TDSParams, optional
        Only with ``params="adaptive"``: starting params forwarded to
        ``adaptive_params`` (e.g. ``TDSParams(fs=256, max_window_seconds=120)``
        to cap the aTDS window at 2 minutes). Ignored otherwise.

    Returns
    -------
    dict with keys:
        'score'     : float   — TDS score in [0, 100]
        'tau'       : ndarray — time delay series (τ < 0 → s1 leads s2,
                                τ > 0 → s2 leads s1)
        't_vec'     : ndarray — window centre times
        'cmax'      : ndarray — peak cross-correlation per window
        'stbl_lbl'  : ndarray — binary stable/unstable labels
        'stable_taus': ndarray — τ₀ values at stable points only
        'tested'    : ndarray — bool, True where the stability rule tests the
                                point (the score's denominator; see tested_mask())

    'stbl_lbl' and 'score' honour params.stability_anchor (see
    TDSParams.stability_anchor and stable_label()).

    Sign convention: 'tau' < 0 means s1 leads s2; 'tau' > 0 means s2 leads
    s1. Swapping s1 and s2 flips the sign of 'tau' (see
    time_delay_interaction() / pbc_xcorr()).
    """
    adaptive = isinstance(params, str)
    if adaptive:
        if params != "adaptive":
            raise ValueError("params must be a TDSParams, None or 'adaptive'")
        from .adaptive import adaptive_params
        params = adaptive_params([s1, s2], base=base, **adaptive_kwargs)
    elif params is None:
        params = TDSParams()

    tau, t_vec, cmax = time_delay_interaction(s1, s2, params)
    stbl_lbl = stable_label(tau, params)
    score = tds_score(stbl_lbl, params)
    stable_taus = tau[stbl_lbl == 1]

    out = {
        "score": score,
        "tau": tau,
        "t_vec": t_vec,
        "cmax": cmax,
        "stbl_lbl": stbl_lbl,
        "stable_taus": stable_taus,
        "tested": tested_mask(len(tau), params),
    }
    if adaptive:
        out["params"] = params
    return out
