"""
TDSParams — central configuration for all TDS computations.

All parameters have defaults matching the original NCOM paper
(Bashan et al., Nature Communications 2012).
"""

import math
from dataclasses import dataclass

VALID_WINDOW_ANCHORS = ("center", "end")
VALID_STABILITY_ANCHORS = ("center", "any", "end")


@dataclass
class TDSParams:
    """
    Configuration for the TDS algorithm. Pass a single instance through
    all functions so settings are consistent end-to-end.

    Parameters
    ----------
    window : int
        Sliding window size in samples. Default 60 (= 60 s at 1 Hz).
    overlap : int
        Step size between windows in samples. Default 30 (50% overlap).
    max_lag : int
        Maximum cross-correlation lag to search, in samples (±max_lag).
        Default 30. Under periodic boundary conditions, lags with
        |k| > (window - 1) // 2 alias onto the opposite sign, so the
        effective max lag actually searched is
        ``min(max_lag, (window - 1) // 2)`` (see ``pbc_xcorr``). With the
        defaults (window=60, max_lag=30) the effective max lag is 29.
    stability_window : int
        Number of consecutive τ₀ points assessed for stability. Default 5.
    stability_min : int
        Minimum number of points within tolerance to label as stable.
        Default 4 (i.e. 4 out of 5).
    tolerance : int
        Allowed deviation in τ₀ (samples) to still be considered stable.
        Default ±1.
    window_anchor : str
        Where on the window to stamp each t_vec value. ``"center"`` (default)
        uses ``start + L//2``; ``"end"`` uses ``start + L`` (the last sample
        of the window — the earliest moment the result could be known).
    stability_anchor : str
        Which points get labeled. ``"any"`` (default) reproduces the Bashan
        et al. 2012 offline definition and **uses look-ahead** — a label at
        index ``j`` can be set by a window starting at ``j``, so it depends on
        tau up to index ``j + stability_window - 1``. It labels the whole
        stable segment, including its first and last points, and the score is
        stable windows / all windows.
        ``"center"`` is the optional Bartsch et al. / Ronny's TDS.m rule: only
        the middle point of each centred window of ``stability_window`` points
        is labeled, stable iff at least ``stability_min`` of the points
        (itself included) lie within ``tolerance`` of it. It **uses
        look-ahead** of ``h = stability_window // 2`` points; the first and
        last ``h`` points are untested (label 0) and excluded from the score
        (score over tested points). Needs an odd ``stability_window >= 3``.
        ``"end"`` is causal: within each stability window only the last index
        may be labeled, and only if that last point is itself within
        ``tolerance`` of ANY qualifying candidate delay in that window; guarantees
        ``stable_label(tau)[:k] == stable_label(tau[:k])``. Note the first
        ``stability_window - 1`` labels are always 0 in ``"end"`` mode
        (warm-up) and that TDS scores in ``"end"`` mode are never higher
        than in ``"any"`` mode.
    n_surrogates : int
        Number of surrogate subjects for null distribution. Default 1000.
    alpha : float
        Significance level for threshold (1-alpha percentile). Default 0.05.
    fs : float
        Sampling rate in Hz. Default 1.0. Informational for the fixed-window
        algorithm: ``window``, ``overlap``, ``max_lag`` and ``tolerance``
        stay in samples. Used to convert ``max_window_seconds`` to samples.
    max_window_seconds : float or None
        Optional upper limit, in seconds, on the window chosen by aTDS
        (:func:`pyTDS.adaptive.adaptive_params`); the cap in samples is
        ``int(max_window_seconds * fs)``. Default None (no limit). Has no
        effect on fixed-parameter TDS.
    """

    window: int = 60
    overlap: int = 30
    max_lag: int = 30
    stability_window: int = 5
    stability_min: int = 4
    tolerance: int = 1
    n_surrogates: int = 1000
    alpha: float = 0.05
    window_anchor: str = "center"  # "center" → start + L//2; "end" → start + L
    stability_anchor: str = "any"  # "any" → any point in a stable window; "center" → Bartsch middle-point rule; "end" → causal, last point only
    fs: float = 1.0  # sampling rate (Hz); window/overlap/max_lag/tolerance stay in samples
    max_window_seconds: float | None = None  # optional aTDS window limit in seconds; None → off

    def __post_init__(self) -> None:
        if self.window_anchor not in VALID_WINDOW_ANCHORS:
            raise ValueError(
                f"window_anchor must be one of {VALID_WINDOW_ANCHORS}, "
                f"got {self.window_anchor!r}"
            )
        if self.stability_anchor not in VALID_STABILITY_ANCHORS:
            raise ValueError(
                f"stability_anchor must be one of {VALID_STABILITY_ANCHORS}, "
                f"got {self.stability_anchor!r}"
            )
        if self.stability_anchor == "center" and (
                self.stability_window < 3 or self.stability_window % 2 == 0):
            raise ValueError(
                "stability_anchor='center' needs an odd stability_window >= 3, "
                f"got {self.stability_window!r}"
            )
        if not (self.fs > 0 and math.isfinite(self.fs)):
            raise ValueError(f"fs must be finite and > 0, got {self.fs!r}")
        if self.max_window_seconds is not None and not (
                self.max_window_seconds > 0 and math.isfinite(self.max_window_seconds)):
            raise ValueError(
                f"max_window_seconds must be finite and > 0, or None, got {self.max_window_seconds!r}"
            )
