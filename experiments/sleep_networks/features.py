"""1-Hz physiological signals from raw polysomnography channels (same for every cohort).

All outputs are aligned so that sample k describes the 2-s interval starting at second k
(EEG band powers, EOG/EMG amplitude) or second k itself (HR, respiration), and all are 1 Hz,
the sampling rate the published TDS parameters were chosen for (Bashan et al. 2012).

Signals
-------
EEG  : log10 spectral power in delta 0.5-3.5, theta 4-7.5, alpha 8-11.5, sigma 12-15.5,
       beta 16-19.5 Hz (bands of Bashan et al. 2012), 2-s Hann windows stepped by 1 s.
EOG  : log10 standard deviation in 2-s windows stepped by 1 s.
Chin : log10 standard deviation of the 10-Hz high-passed EMG in 2-s windows (or log10 of an
       already 1-Hz EMG envelope, as stored in Sleep-EDF).
HR   : instantaneous heart rate (beats/min) from detected R peaks, linearly interpolated at 1 Hz.
Resp : log10 standard deviation of the 0.05-1 Hz band-passed breathing signal in centred 8-s
       windows (breathing amplitude), at 1 Hz.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.signal import butter, find_peaks, sosfiltfilt

BANDS = [("delta", 0.5, 3.5), ("theta", 4.0, 7.5), ("alpha", 8.0, 11.5),
         ("sigma", 12.0, 15.5), ("beta", 16.0, 19.5)]
EPS = 1e-12


def interp_nan(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float).copy()
    bad = ~np.isfinite(x)
    if bad.all():
        return np.zeros_like(x)
    if bad.any():
        idx = np.arange(len(x))
        x[bad] = np.interp(idx[bad], idx[~bad], x[~bad])
    return x


def _windows(x: np.ndarray, fs: float, win_s: float = 2.0):
    w = int(round(win_s * fs))
    step = int(round(fs))
    n = (len(x) - w) // step + 1
    return np.lib.stride_tricks.sliding_window_view(x, w)[: n * step: step], w


def eeg_bands(x: np.ndarray, fs: float) -> np.ndarray:
    """(5, n_sec) log10 band powers."""
    x = interp_nan(x)
    seg, w = _windows(x, fs)
    win = np.hanning(w)
    freqs = np.fft.rfftfreq(w, 1.0 / fs)
    out = np.empty((len(BANDS), len(seg)))
    for s in range(0, len(seg), 5000):
        blk = seg[s:s + 5000]
        p = np.abs(np.fft.rfft((blk - blk.mean(axis=1, keepdims=True)) * win, axis=1)) ** 2
        for b, (_, lo, hi) in enumerate(BANDS):
            out[b, s:s + 5000] = np.log10(p[:, (freqs >= lo) & (freqs <= hi)].sum(axis=1) + EPS)
    return out


def amplitude(x: np.ndarray, fs: float, highpass: float | None = None) -> np.ndarray:
    """log10 std in 2-s windows stepped by 1 s."""
    x = interp_nan(x)
    if highpass is not None and fs > 2.5 * highpass:
        x = sosfiltfilt(butter(4, highpass / (fs / 2), "high", output="sos"), x)
    seg, _ = _windows(x, fs)
    return np.log10(seg.std(axis=1) + EPS)


def envelope_1hz(x: np.ndarray) -> np.ndarray:
    """An already 1-Hz amplitude envelope (Sleep-EDF EMG): log10."""
    x = interp_nan(x)
    return np.log10(np.maximum(x - min(0.0, x.min()), 0) + 1e-6)


def resp_amplitude(x: np.ndarray, fs: float) -> np.ndarray:
    """log10 breathing amplitude (std in centred 8-s windows) at 1 Hz."""
    x = interp_nan(x)
    if fs >= 2.5:
        x = sosfiltfilt(butter(2, [0.05 / (fs / 2), 1.0 / (fs / 2)], "band", output="sos"), x)
    else:
        x = x - uniform_filter1d(x, size=max(3, int(30 * fs)), mode="nearest")
    w = max(2, int(round(8 * fs)))
    m = uniform_filter1d(x, size=w, mode="nearest")
    v = uniform_filter1d(x * x, size=w, mode="nearest") - m * m
    sd = np.sqrt(np.maximum(v, 0))
    n_sec = int(len(x) / fs)
    idx = np.minimum((np.arange(n_sec) * fs + fs / 2).astype(int), len(x) - 1)
    return np.log10(sd[idx] + EPS)


def r_peaks(ecg: np.ndarray, fs: float) -> np.ndarray:
    """R-peak sample indices (band-pass 5-15 Hz, derivative, squaring, 150-ms integration)."""
    x = interp_nan(ecg)
    y = sosfiltfilt(butter(2, [5 / (fs / 2), min(15, 0.45 * fs) / (fs / 2)], "band", output="sos"), x)
    e = uniform_filter1d(np.gradient(y) ** 2, size=max(1, int(0.15 * fs)))
    # local threshold: 30 % of the running 98th percentile in 10-s blocks
    blk = int(10 * fs)
    thr = np.empty_like(e)
    for s in range(0, len(e), blk):
        thr[s:s + blk] = 0.3 * np.percentile(e[s:s + blk], 98)
    pk, _ = find_peaks(e, distance=max(1, int(0.3 * fs)))
    pk = pk[e[pk] > thr[pk]]
    # refine to the largest |y| within +-75 ms
    h = max(1, int(0.075 * fs))
    sgn = 1.0 if np.percentile(y, 99.5) >= -np.percentile(y, 0.5) else -1.0
    ref = np.array([max(0, p - h) + int(np.argmax(sgn * y[max(0, p - h):p + h + 1])) for p in pk], dtype=int)
    return np.unique(ref)


def heart_rate(ecg: np.ndarray, fs: float, n_sec: int | None = None) -> tuple[np.ndarray, float]:
    """Instantaneous HR (bpm) at 1 Hz and the fraction of seconds covered by accepted beats."""
    pk = r_peaks(ecg, fs)
    n_sec = int(len(ecg) / fs) if n_sec is None else n_sec
    if len(pk) < 10:
        return np.zeros(n_sec), 0.0
    t = pk / fs
    rr = np.diff(t)
    tm = t[1:]
    ok = (rr > 0.33) & (rr < 2.0)
    med = np.convolve(rr, np.ones(9) / 9, mode="same")
    ok &= np.abs(rr - med) < 0.3 * med
    if ok.sum() < 10:
        return np.zeros(n_sec), 0.0
    hr = 60.0 / rr[ok]
    tt = tm[ok]
    grid = np.arange(n_sec) + 0.5
    out = np.interp(grid, tt, hr)
    gap = np.diff(tt)
    covered = float(np.sum(gap[gap < 3.0]) / max(1.0, n_sec))
    return out, covered


def epochs_to_seconds(codes: np.ndarray, n_sec: int, epoch: int = 30, offset: int = 0) -> np.ndarray:
    """Expand per-epoch stage codes to one code per second (-1 where unscored)."""
    out = np.full(n_sec, -1, dtype=np.int8)
    for k, c in enumerate(codes):
        a = offset + k * epoch
        if a >= n_sec:
            break
        out[max(0, a):min(n_sec, a + epoch)] = c
    return out


def crop_to_sleep(X: np.ndarray, stages: np.ndarray, *others, pad: int = 1800):
    """Keep from 30 min before the first to 30 min after the last sleep second (LS, DS, REM)."""
    s = np.flatnonzero(stages >= 1)
    if len(s) == 0:
        raise ValueError("no sleep")
    a, b = max(0, s[0] - pad), min(len(stages), s[-1] + 1 + pad)
    return (X[a:b], stages[a:b]) + tuple(o[a:b] for o in others) + ((a, b),)
