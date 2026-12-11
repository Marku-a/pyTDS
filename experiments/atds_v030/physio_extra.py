"""
P6-P10 of the aTDS review (SPEC.md v1.1/v1.2 section 3): the old paper's other physiological data sets.

  bidmc   P6   ECG (II) -> PLETH, 125 Hz, limit 60 s     53 ICU records, first 8 min (physionet.org, not on the mirror)
  gait    P7   gait_lr:      total force left -> right foot        100 Hz, limit 60 s   (gaitpdb, first trial of every subject)
               gait_heeltoe: left-foot heel -> toe sensor          100 Hz, limit 60 s
  cves    P8   cves_co2: end-tidal CO2 -> CBFV;  cves_abp: mean ABP -> CBFV   4 Hz, limit 300 s (<= 40 subjects)
  prcp    P9   SBP -> RR, 4 Hz, limit 120 s, K = 199 (n = 10)
  apnea   P10  breathing envelope -> SpO2, 8 Hz, limit 120 s (ucddb); extra: stable % inside vs outside events

Design, null, variants, statistics and output files are those of physio.py (imported, not copied: summarize, bootstrap,
git_head): variants from common.variant_params derived ONCE per (data set, pair) in cohort mode from all within-subject
systems, physiological=True; within pairs (x_i, y_i) vs cross pairs (x_i, y_{i+1}) (next subject in sorted order, always a
different subject; y truncated to the common length); rotation null with shifts shared across variants of equal parameters,
K = 99 (199 prcp); whole-record xcorr baseline with its own null. Outputs per data set <ds>:
results/physio_<ds>_{rows.csv,summary.csv,meta.json}.

Preprocessing and reference delays are ported from the old scripts (branch ccr-e180a963-0ftaji,
experiments/atds_real/bidmc.py and experiments/physio_new/{gait,cves,prcp,apnea}.py + SPEC_*.md); the old variants and
statistics are NOT ported. Changes to the old preprocessing (all logged in meta["preprocessing"]):
  - bidmc: ECG band-pass 1-40 Hz, PPG 0.5-10 Hz (4th order, as physio.py P4; old: 0.5-30 / 0.5-8, 2nd order). Reference
    = beat-wise R peak -> PPG foot (argmin of the band-passed PPG 100-500 ms after R), exactly as P4 (SPEC v1.1:
    "identical to P4"); the old script's steepest-upstroke reference (modulo RR) is not used. The same delays compared
    modulo the median RR are reported as the *_alt columns.
  - gait, cves, prcp, apnea: as the old scripts (see each loader). Short NaN gaps are interpolated, longer ones drop the record.
Delay convention: lead_s / ref_s positive = x leads y (lead_s = -tau/fs; pyTDS tau < 0: x leads).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=DeprecationWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from common import (VARIANTS, params_row, stable_seed, tds_stat, variant_params,  # noqa: E402
                    xcorr_stat)
from physio import BOOT, _bp, _rpeaks, git_head, summarize  # noqa: E402
from pyTDS.core import stable_label, tds_score, time_delay_interaction  # noqa: E402

S3 = "https://physionet-open.s3.amazonaws.com"
PN = "https://physionet.org/files"
DATA_ROOT = "/home/claude/data_atds/physio"

# output data set -> config.  tol = "within tolerance" of the reference (SPEC task): seconds.
DS = {
    "bidmc": dict(dir="bidmc", fs=125.0, limit=60.0, K=99, x="ECG II (1-40 Hz)", y="PLETH (0.5-10 Hz)", tol=0.100,
                  modulo=False, masks=[], ref="R peak -> PPG foot (100-500 ms), as P4"),
    "gait_lr": dict(dir="gaitpdb", fs=100.0, limit=60.0, K=99, x="total force left", y="total force right", tol=0.050,
                    modulo=True, masks=[], ref="median time left heel strike -> next right heel strike (20 % of max force), mod stride"),
    "gait_heeltoe": dict(dir="gaitpdb", fs=100.0, limit=60.0, K=99, x="left heel sensor", y="left toe sensor", tol=0.050,
                         modulo=True, masks=[], ref="median heel-sensor rise -> toe-sensor rise within stance (20 % of sensor max), mod stride"),
    "cves_co2": dict(dir="cves", fs=4.0, limit=300.0, K=99, x="end-tidal CO2", y="CBFV (mean L/R)", tol=2.0,
                     modulo=False, masks=[], ref="step response: CO2 change onset (10 %) -> 63 % of CBFV change (median over manoeuvres); ref2 = CO2 63 % -> CBFV 63 %"),
    "cves_abp": dict(dir="cves", fs=4.0, limit=300.0, K=99, x="ABP (mean)", y="CBFV (mean L/R)", tol=2.0,
                     modulo=False, masks=[], ref="first-difference cross-correlation lag within +-10 s"),
    "prcp": dict(dir="prcp", fs=4.0, limit=120.0, K=199, x="SBP", y="RR", tol=1.0, modulo=False,
                 masks=["before", "stand"], ref="beat-domain xcorr SBP_n vs RR_{n+j}, j = 0..5, lag * median RR"),
    "apnea": dict(dir="ucddb", fs=8.0, limit=120.0, K=99, x="breathing envelope", y="SpO2", tol=5.0, modulo=False,
                  masks=["event", "outside"], ref="(a) median per-event SpO2-minimum minus envelope-minimum time; ref2 = (b) event-period xcorr lag"),
}
GROUPS = {"bidmc": ["bidmc"], "gait": ["gait_lr", "gait_heeltoe"], "cves": ["cves_co2", "cves_abp"],
          "prcp": ["prcp"], "apnea": ["apnea"]}
MAX_GAP_S = {"bidmc": 2.0, "apnea": 300.0}  # longest interpolated NaN gap; longer -> record dropped


# ---------------------------------------------------------------- download
def s3_list(prefix: str) -> list[tuple[str, int]]:
    out, tok = [], ""
    while True:
        url = f"{S3}/?list-type=2&prefix={prefix}&max-keys=1000" + (f"&continuation-token={tok}" if tok else "")
        t = subprocess.run(["curl", "-sSf", "--retry", "3", url], capture_output=True, text=True, check=True).stdout
        out += [(k, int(s)) for k, s in re.findall(r"<Key>(.*?)</Key><LastModified>.*?</LastModified><ETag>.*?</ETag><Size>(\d+)</Size>", t)]
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", t)
        if "<IsTruncated>true</IsTruncated>" not in t or not m:
            return out
        tok = m.group(1).replace("+", "%2B")


def fetch(data_dir: str, items: list[tuple[str, str]]) -> dict[str, int]:
    """items: (url, local file name). Download missing files (curl -sSf --retry 3); returns {file: bytes}."""
    os.makedirs(data_dir, exist_ok=True)
    prov = {}
    for url, fn in items:
        dst = os.path.join(data_dir, fn)
        if not os.path.exists(dst) or os.path.getsize(dst) == 0:
            subprocess.run(["curl", "-sSf", "--retry", "3", "-o", dst + ".part", url], check=True)
            os.replace(dst + ".part", dst)
        prov[fn] = os.path.getsize(dst)
    return prov


# ---------------------------------------------------------------- helpers
def fill_gaps(x, fs: float, max_gap_s: float):
    """Linear interpolation of NaN runs <= max_gap_s. Returns (filled, longest_gap_s, frac_nan) or (None, longest, frac)."""
    x = np.asarray(x, float).copy()
    nan = ~np.isfinite(x)
    if not nan.any():
        return x, 0.0, 0.0
    if nan.all():
        return None, float("inf"), 1.0
    d = np.diff(np.r_[0, nan.astype(int), 0])
    runs = np.nonzero(d == -1)[0] - np.nonzero(d == 1)[0]
    longest = float(runs.max()) / fs
    if longest > max_gap_s:
        return None, longest, float(nan.mean())
    idx = np.arange(len(x))
    x[nan] = np.interp(idx[nan], idx[~nan], x[~nan])
    return x, longest, float(nan.mean())


def zs(x):
    x = np.asarray(x, float)
    return (x - x.mean()) / x.std()


def wrap(d, per):
    return (d + per / 2.0) % per - per / 2.0


def _ok(*xs) -> bool:
    return all(np.all(np.isfinite(x)) and np.std(x) > 0 for x in xs)


# ---------------------------------------------------------------- P6 bidmc
def load_bidmc(data_dir, rec):
    import wfdb
    FS = 125
    r = wfdb.rdrecord(os.path.join(data_dir, rec))
    names = [s.strip(",").strip() for s in r.sig_name]
    if int(r.fs) != FS:
        return f"fs {r.fs} != 125"
    n = 8 * 60 * FS
    ecg, ppg = (r.p_signal[:n, names.index(c)].astype(float) for c in ("II", "PLETH"))
    info = {"channels": ["II", "PLETH"], "fs0": float(r.fs), "dur_s": len(ecg) / FS}
    gaps = {}
    for nm, v in (("II", ecg), ("PLETH", ppg)):
        f, gl, fr = fill_gaps(v, FS, MAX_GAP_S["bidmc"])
        gaps[nm] = (gl, fr)
        if f is None:
            return f"{nm}: NaN gap {gl:.1f} s > {MAX_GAP_S['bidmc']} s"
        if nm == "II":
            ecg = f
        else:
            ppg = f
    info["nan_longest_s"] = {k: v[0] for k, v in gaps.items()}
    if len(ecg) < 5 * 60 * FS:
        return f"only {len(ecg) / FS:.0f} s"
    ecg = _bp(ecg, 1, 40, FS)
    ppg = _bp(ppg, 0.5, 10, FS)
    if not _ok(ecg, ppg):
        return "flat/non-finite signal"
    e = -ecg if abs(ecg.min()) > ecg.max() else ecg  # polarity only for R-peak detection
    pk = _rpeaks(e, FS)
    lo, hi = int(round(0.100 * FS)), int(round(0.500 * FS))
    d = [(int(np.argmin(ppg[p + lo:p + hi + 1])) + lo) / FS for p in pk if p + hi < len(ppg)]
    ref = float(np.median(d)) if len(d) >= 20 else np.nan
    rr = float(np.median(np.diff(pk))) / FS if len(pk) > 2 else np.nan
    info.update(n_beats=len(d), median_rr_s=rr)
    return dict(x=ecg, y=ppg, ref=ref, ref2=np.nan, period=rr, group="", masks={}, info=info)


# ---------------------------------------------------------------- P7 gait
def load_gait(data_dir, rec):
    a = np.loadtxt(os.path.join(data_dir, rec + ".txt"))
    if a.ndim != 2 or a.shape[1] < 19:
        return "unexpected columns"
    if not np.isfinite(a[:, 1:19]).all():
        return "non-finite samples"
    return dict(L=a[:, 1:9].astype(np.float32), totL=a[:, 17].copy(), totR=a[:, 18].copy(),
                group="control" if "Co" in rec[:6] else "parkinson")


def _upcross(x, thr):
    return np.nonzero((x[:-1] < thr) & (x[1:] >= thr))[0] + 1


def _downcross(x, thr):
    return np.nonzero((x[:-1] >= thr) & (x[1:] < thr))[0] + 1


def _stances(tot):
    thr = 0.2 * tot.max()
    up, dn = _upcross(tot, thr), _downcross(tot, thr)
    res = []
    for u in up:
        k = dn[dn > u]
        if len(k):
            res.append((u, k[0]))
    return up, res


def _sensor_rises(s):
    _, st = _stances(s["totL"])
    thr = 0.2 * s["L"].max(0)
    rows = []
    for u, e in st:
        seg = s["L"][u:e]
        r = []
        for c in range(8):
            h = np.nonzero(seg[:, c] >= thr[c])[0]
            r.append(h[0] if len(h) else np.nan)
        rows.append(r)
    return np.array(rows, float).reshape(-1, 8)


def build_gait(bundles, fs):
    """-> {gait_lr: {rec: record}, gait_heeltoe: {...}}, info. Heel/toe sensor = earliest/latest rise (median over subjects)."""
    import warnings as w_
    ids = sorted(bundles)
    with w_.catch_warnings():
        w_.simplefilter("ignore", RuntimeWarning)
        med = np.array([np.nanmedian(r, 0) for r in (_sensor_rises(bundles[k]) for k in ids) if len(r) > 3])
        m = np.nanmedian(med, 0)
    heel, toe = int(np.nanargmin(m)), int(np.nanargmax(m))
    out = {"gait_lr": {}, "gait_heeltoe": {}}
    skipped = {}
    for k in ids:
        s = bundles[k]
        upL, st = _stances(s["totL"])
        upR, _ = _stances(s["totR"])
        stride = float(np.median(np.diff(upL))) / fs if len(upL) > 2 else np.nan
        lr = [upR[upR > u][0] - u for u in upL if (upR > u).any()]
        thr = 0.2 * s["L"].max(0)
        ht = []
        for u, e in st:
            seg = s["L"][u:e]
            h = np.nonzero(seg[:, heel] >= thr[heel])[0]
            t = np.nonzero(seg[:, toe] >= thr[toe])[0]
            if len(h) and len(t):
                ht.append(t[0] - h[0])
        info = {"n_strides": int(len(upL)), "stride_s": stride, "dur_s": len(s["totL"]) / fs}
        for ds, x, y, ref in (("gait_lr", s["totL"], s["totR"], float(np.median(lr)) / fs if lr else np.nan),
                              ("gait_heeltoe", s["L"][:, heel].astype(float), s["L"][:, toe].astype(float),
                               float(np.median(ht)) / fs if ht else np.nan)):
            if not _ok(x, y):
                skipped.setdefault(ds, {})[k] = "flat signal"
                continue
            out[ds][k] = dict(x=zs(x), y=zs(y), ref=ref, ref2=np.nan, period=stride, group=s["group"], masks={}, info=info)
    return out, skipped, {"heel_sensor_L": heel + 1, "toe_sensor_L": toe + 1,
                          "median_rise_offset_per_sensor_samples": [float(v) for v in m]}


# ---------------------------------------------------------------- P8 cves
FS_IN, FS_C = 50, 4
PRE_S, MAN_S = 300.0, 180.0
CH_ALIAS = {"cerebral_blood_velocity_right": "R", "cerebral_blood_velocity_left": "L", "abp": "abp", "co2": "co2"}


def _read_hea(path):
    L = [l.split() for l in open(path).read().splitlines() if l and not l.startswith("#")]
    nsig, n = int(L[0][1]), int(L[0][3])
    ch = []
    for s in L[1:1 + nsig]:
        g, rest = s[2].split("(")
        ch.append({"name": s[-1], "gain": float(g), "base": float(rest.split(")")[0])})
    return n, ch


def _read_markers(path):
    """WFDB annotation stream (16-bit words: 6-bit type, 10-bit time increment; SKIP=59, AUX=63) -> [(sample, label)]."""
    d = open(path, "rb").read()
    i = t = 0
    ev = []
    while i + 1 < len(d):
        w = d[i] | (d[i + 1] << 8)
        i += 2
        typ, n = w >> 10, w & 1023
        if typ == 59:
            t += ((d[i] | (d[i + 1] << 8)) << 16) | (d[i + 2] | (d[i + 3] << 8))
            i += 4
        elif typ == 63:
            s = d[i:i + n].decode("latin1").rstrip("\0")
            i += n + (n & 1)
            if ev:
                ev[-1] = (ev[-1][0], s)
        elif w == 0:
            break
        else:
            t += n
            ev.append((t, None))
    return [(t, s) for t, s in ev if s]


def _lp(x, fc=0.5):
    from scipy.signal import butter, sosfiltfilt
    return sosfiltfilt(butter(2, fc, "low", fs=FS_IN, output="sos"), x)


def _etco2(co2):
    from scipy.signal import find_peaks
    amp = np.percentile(co2, 99) - np.percentile(co2, 1)
    pk, _ = find_peaks(co2, distance=int(0.7 * FS_IN), prominence=max(3.0, 0.15 * amp))
    if len(pk) < 20:
        return None
    return np.interp(np.arange(len(co2)), pk, co2[pk])


def _man_times(mk):
    hv = [t / FS_IN for t, s in mk if s == "HYPERVENT"]
    hy = [t / FS_IN for t, s in mk if s.endswith("HYPOVENT")]
    if not hy:
        return None
    t_hy = hy[0]
    est = not hv
    t_hv = hv[0] if hv and hv[0] < t_hy else t_hy - 240.0
    est = est or not (hv and hv[0] < t_hy)
    va = [t / FS_IN for t, s in mk if s == "VALSALVA" and t / FS_IN > t_hy + 60]
    t_end = t_hy + MAN_S + 20
    if va:
        t_end = min(t_end, va[0])
    return t_hv, t_hy, t_end, est


def _cross(v, target, rising, t0):
    for k in range(int(t0 * FS_C), len(v)):
        if (v[k] >= target) if rising else (v[k] <= target):
            return k / FS_C
    return None


def _step_ref(raw, t_hv, t_hy, hv_est):
    from scipy.ndimage import uniform_filter1d
    co2, cb = (uniform_filter1d(raw[k], 5 * FS_C, mode="nearest") for k in ("co2", "cbfv"))
    out = []
    for name, t0 in (("hv", t_hv), ("rebreath", t_hy)):
        if name == "hv" and hv_est:
            continue
        b = slice(int((t0 - 30) * FS_C), int(t0 * FS_C))
        e = slice(int((t0 + MAN_S - 30) * FS_C), int((t0 + MAN_S) * FS_C))
        if e.stop > len(co2) or b.start < 0:
            continue
        dc, db = co2[e].mean() - co2[b].mean(), cb[e].mean() - cb[b].mean()
        if abs(dc) < 3 or abs(db) < 3 or np.sign(dc) != np.sign(db):
            continue
        c10 = _cross(co2, co2[b].mean() + 0.1 * dc, dc > 0, t0)
        c63 = _cross(co2, co2[b].mean() + 0.63 * dc, dc > 0, t0)
        f63 = _cross(cb, cb[b].mean() + 0.63 * db, db > 0, t0)
        if None in (c10, c63, f63):
            continue
        out.append({"man": name, "onset63": f63 - c10, "t63": f63 - c63})
    return out


def _diff_xcorr_lag(x, y, lag):
    dx, dy = zs(np.diff(x)), zs(np.diff(y))
    n = len(dx)
    ks = np.arange(-lag, lag + 1)
    cc = np.array([np.mean(dx[max(0, -k):n - max(0, k)] * dy[max(0, k):n - max(0, -k)]) for k in ks])
    return float(ks[int(np.argmax(np.abs(cc)))]) / FS_C


def load_cves(data_dir, rec):
    from scipy.ndimage import uniform_filter1d
    n, ch = _read_hea(os.path.join(data_dir, rec + ".hea"))
    names = {c["name"] for c in ch}
    if "co2" not in names or "abp" not in names:
        return "no co2/abp channel in header"
    raw = np.fromfile(os.path.join(data_dir, rec + ".dat"), "<i2", count=n * len(ch)).reshape(-1, len(ch)).astype(float)
    sig, bad = {}, {}
    for k, c in enumerate(ch):
        a = CH_ALIAS.get(c["name"])
        if a:
            sig[a] = (raw[:, k] - c["base"]) / c["gain"]
            bad[a] = float(np.mean(np.abs(raw[:, k]) >= 32766))
    if not all(k in sig for k in ("abp", "co2")) or not ({"R", "L"} & set(sig)):
        return "missing channel"
    mt = _man_times(_read_markers(os.path.join(data_dir, rec + ".marker")))
    if mt is None:
        return "no rebreathing marker"
    t_hv, t_hy, t_end, est = mt
    good = [k for k in ("R", "L") if k in sig and bad[k] < 0.01 and np.std(sig[k]) > 1]
    if not good or bad["abp"] > 0.01 or bad["co2"] > 0.01:
        return "saturated/flat channel"
    et = _etco2(sig["co2"])
    if et is None:
        return "no capnogram peaks"
    n = len(sig["abp"])
    t_out, t = np.arange(0, n / FS_IN, 1.0 / FS_C), np.arange(n) / FS_IN
    cb = np.mean([_lp(sig[k]) for k in good], axis=0)
    raw4 = {"co2": np.interp(t_out, t, _lp(et)), "abp": np.interp(t_out, t, _lp(sig["abp"])), "cbfv": np.interp(t_out, t, cb)}
    ma = {k: v - uniform_filter1d(v, 120 * FS_C, mode="nearest") for k, v in raw4.items()}
    i0, i1 = int(max(0, t_hv - PRE_S) * FS_C), int(min(t_end, n / FS_IN) * FS_C)
    seg = {k: v[i0:i1] for k, v in ma.items()}
    if len(seg["co2"]) < 400 * FS_C or not _ok(*seg.values()):
        return "segment too short/flat/non-finite"
    sr = _step_ref(raw4, t_hv, t_hy, est)
    x_co2, x_abp, y = zs(seg["co2"]), zs(seg["abp"]), zs(seg["cbfv"])
    info = {"t_hv_s": t_hv, "t_hy_s": t_hy, "hv_start_estimated": bool(est), "seg_start_s": i0 / FS_C,
            "dur_s": (i1 - i0) / FS_C, "cbfv_sides": "".join(good), "n_manoeuvres_ref": len(sr)}
    return dict(x_co2=x_co2, x_abp=x_abp, y=y, info=info,
                ref_onset=float(np.median([s["onset63"] for s in sr])) if sr else np.nan,
                ref_t63=float(np.median([s["t63"] for s in sr])) if sr else np.nan,
                ref_abp=_diff_xcorr_lag(x_abp, y, int(10.0 * FS_C)))


def build_cves(bundles):
    out = {"cves_co2": {}, "cves_abp": {}}
    for k, b in bundles.items():
        out["cves_co2"][k] = dict(x=b["x_co2"], y=b["y"], ref=b["ref_onset"], ref2=b["ref_t63"], period=np.nan, group="", masks={}, info=b["info"])
        out["cves_abp"][k] = dict(x=b["x_abp"], y=b["y"], ref=b["ref_abp"], ref2=np.nan, period=np.nan, group="", masks={}, info=b["info"])
    return out


# ---------------------------------------------------------------- P9 prcp
PRCP_IDS = "12726 12734 12744 12754 12755 12814 12815 12819 12821 13960".split()
FS_P, FS_FILE = 4, 250
PRE_STAND_S = 240.0


def _p_header(d, rec):
    lines = [l.split() for l in open(os.path.join(d, rec + ".hea")).read().splitlines() if l and not l.startswith("#")]
    nsig = int(lines[0][1])
    sigs = lines[1:1 + nsig]
    names = [s[-1] for s in sigs]
    gains = []
    for s in sigs:
        g = s[2].split("/")[0]
        base = 0.0
        if "(" in g:
            g, b = g.split("(")
            base = float(b.rstrip(")"))
        gains.append((float(g), base))
    assert all(s[1] == "16" for s in sigs)
    return nsig, names, gains, sigs[0][0]


def _p_signal(d, rec, name):
    nsig, names, gains, fn = _p_header(d, rec)
    raw = np.fromfile(os.path.join(d, fn), "<i2").reshape(-1, nsig).astype(float)
    k = names.index(name)
    g, b = gains[k]
    return (raw[:, k] - b) / g


def _read_ann(path):
    """WFDB annotation file -> list of [sample, code, aux text]."""
    w = np.fromfile(path, "<u2")
    t, out, i = 0, [], 0
    while i < len(w):
        v = int(w[i])
        i += 1
        code, dt = v >> 10, v & 1023
        if v == 0:
            break
        if code == 59:
            dd = (int(w[i]) << 16) | int(w[i + 1])
            dd = dd - (1 << 32) if dd >= 1 << 31 else dd
            i += 2
            t += dd
            continue
        if code in (60, 61, 62):
            continue
        if code == 63:
            if out:
                out[-1][2] = bytes(w[i:i + (dt + 1) // 2].view(np.uint8)[:dt]).decode(errors="replace")
            i += (dt + 1) // 2
            continue
        t += dt
        out.append([t, code, ""])
    return out


def _stand_episodes(ev):
    eps, cur = [], None
    for t, _, s in ev:
        sl = s.lower()
        if "stand" in sl and cur is None:
            cur = t
        elif cur is not None and "supine" in sl:
            eps.append((cur, t))
            cur = None
    return eps


def load_prcp(data_dir, rec):
    from scipy.ndimage import median_filter, uniform_filter1d
    abp = _p_signal(data_dir, rec, "ABP")
    if not np.isfinite(abp).all():
        return "non-finite ABP"
    T = len(abp) / FS_FILE
    q = np.array([a[0] for a in _read_ann(os.path.join(data_dir, rec + ".wqrs")) if a[1] in (1, 5)]) / FS_FILE
    on = np.array([a[0] for a in _read_ann(os.path.join(data_dir, rec + ".wabp")) if a[1] == 1])
    nxt = np.append(on[1:], len(abp))
    sbp = np.array([abp[a:b].max() if b > a else np.nan for a, b in zip(on, nxt)])
    ton = on / FS_FILE
    sbp_med = median_filter(np.nan_to_num(sbp, nan=np.nanmedian(sbp)), 11, mode="nearest")
    okS = np.isfinite(sbp) & (sbp > 50) & (sbp < 260) & (np.abs(sbp - sbp_med) < 0.25 * sbp_med)
    rr = np.diff(q)
    tb = q[1:]
    med = median_filter(rr, 11, mode="nearest")
    okR = (rr > 0.3) & (rr < 2.5) & (np.abs(rr - med) < 0.3 * med)
    if okS.sum() < 100 or okR.sum() < 100:
        return "too few valid beats"
    t_out = np.arange(0, T, 1.0 / FS_P)
    s4 = np.interp(t_out, ton[okS], sbp[okS])
    r4 = np.interp(t_out, tb[okR], rr[okR])
    k = 60 * FS_P
    s4 = s4 - uniform_filter1d(s4, k, mode="nearest")
    r4 = r4 - uniform_filter1d(r4, k, mode="nearest")
    if not _ok(s4, r4):
        return "flat/non-finite series"
    # beat-domain reference: SBP_n = pulse following R_n (onset within 0.6 s), RR_n = q[n]-q[n-1]
    m = np.searchsorted(ton, q, side="left")
    has = (m < len(ton)) & (np.where(m < len(ton), ton[np.minimum(m, len(ton) - 1)], 1e9) - q < 0.6)
    mm = np.minimum(m, len(ton) - 1)
    sb = np.where(has & okS[mm], sbp[mm], np.nan)
    rb = np.full(len(q), np.nan)
    rb[1:] = np.where(okR, rr, np.nan)
    rr_med = float(np.median(rr[okR]))

    def dt(v):
        w = np.isfinite(v)
        vi = np.interp(np.arange(len(v)), np.nonzero(w)[0], v[w])
        return vi - uniform_filter1d(vi, 60, mode="nearest"), w
    s, ws = dt(sb)
    r, wr = dt(rb)
    cc = []
    for j in range(6):
        n = len(s) - j
        ok = ws[:n] & wr[j:j + n]
        cc.append(float(np.corrcoef(s[:n][ok], r[j:j + n][ok])[0, 1]))
    j = int(np.nanargmax(cc))
    ref = j * rr_med
    ev = [(a / FS_FILE, c, s_) for a, c, s_ in _read_ann(os.path.join(data_dir, rec + ".anI")) if c == 22]
    eps = _stand_episodes(ev)
    tt = np.arange(len(s4)) / FS_P
    before, stand = np.zeros(len(s4), bool), np.zeros(len(s4), bool)
    for a, b in eps:
        before |= (tt >= a - PRE_STAND_S) & (tt < a)
        stand |= (tt >= a) & (tt < b)
    info = {"dur_s": T, "n_qrs": int(len(q)), "frac_sbp_rejected": float(1 - okS.mean()), "frac_rr_rejected": float(1 - okR.mean()),
            "median_rr_s": rr_med, "ref_lag_beats": j, "ref_r_max": cc[j], "n_stand_episodes": len(eps)}
    return dict(x=zs(s4), y=zs(r4), ref=ref, ref2=np.nan, period=np.nan, group="", masks={"before": before, "stand": stand}, info=info)


# ---------------------------------------------------------------- P10 apnea
FS_A = 8
PAD_S = 30
REF_LAG_S = 60


def _read_edf(path):
    with open(path, "rb") as f:
        h = f.read(256)
        ns, dur = int(h[252:256]), float(h[244:252])
        nrec = int(h[236:244])
        hh = f.read(256 * ns)
        start = h[176:184].decode().strip()

        def fld(off, w):
            return [hh[off * ns + i * w: off * ns + (i + 1) * w].decode().strip() for i in range(ns)]
        label = fld(0, 16)
        pmin, pmax = fld(16 + 80 + 8, 8), fld(16 + 80 + 16, 8)
        dmin, dmax = fld(16 + 80 + 24, 8), fld(16 + 80 + 32, 8)
        nsamp = [int(v) for v in fld(16 + 80 + 40 + 80, 8)]
        raw = np.fromfile(f, dtype="<i2")
    per = sum(nsamp)
    nrec = min(nrec, len(raw) // per)
    raw = raw[:nrec * per].reshape(nrec, per)
    out = {}
    for name in ("Flow", "SpO2"):
        i = label.index(name)
        o = sum(nsamp[:i])
        assert nsamp[i] == int(FS_A * dur), (name, nsamp[i])
        d = raw[:, o:o + nsamp[i]].reshape(-1).astype(float)
        g = (float(pmax[i]) - float(pmin[i])) / (float(dmax[i]) - float(dmin[i]))
        out[name] = (d - float(dmin[i])) * g + float(pmin[i])
    hms = [int(v) for v in start.split(".")]
    return out["Flow"], out["SpO2"], hms[0] * 3600 + hms[1] * 60 + hms[2]


def _read_events(path, t0):
    ev = []
    for line in open(path, errors="ignore"):
        m = re.match(r"^\s*(\d\d):(\d\d):(\d\d)\s+((?:APNEA|HYP)-\S+)\s+(?:[A-Za-z]\S*\s+)?(\d+(?:\.\d+)?)", line)
        if not m:
            continue
        t = int(m[1]) * 3600 + int(m[2]) * 60 + int(m[3])
        ev.append(((t - t0) % 86400, float(m[5]), m[4]))
    return ev


def _ref_a(x, y, events):
    d = []
    for o, dur, _ in events:
        a, e, n = int(o * FS_A), int((o + dur) * FS_A), len(x)
        if e - a < 2 or a >= n:
            continue
        ty = a + int(np.argmin(y[a:min(n, e + 60 * FS_A)]))
        tx = a + int(np.argmin(x[a:min(n, e)]))
        d.append((ty - tx) / FS_A)
    return (float(np.median(d)) if d else np.nan), len(d)


def _xc(x, y, lags):
    n = len(x)
    nf = 1 << int(np.ceil(np.log2(2 * n)))
    c = np.fft.irfft(np.conj(np.fft.rfft(x, nf)) * np.fft.rfft(y, nf), nf)
    return np.array([c[k] if k >= 0 else c[nf + k] for k in lags])


def _ref_b(x, y, mask):
    if mask.sum() < 10 * FS_A:
        return np.nan
    lags = np.arange(-REF_LAG_S * FS_A, REF_LAG_S * FS_A + 1)
    xm = np.where(mask, (x - x[mask].mean()) / x[mask].std(), 0.0)
    ym = np.where(mask, (y - y[mask].mean()) / y[mask].std(), 0.0)
    C = _xc(xm, ym, lags) / np.sqrt(np.sum(xm ** 2) * np.sum(ym ** 2))
    return float(lags[int(np.argmax(np.abs(C)))] / FS_A)


def load_apnea(data_dir, rec):
    from scipy.ndimage import uniform_filter1d
    from scipy.signal import butter, filtfilt
    flow, spo2, t0 = _read_edf(os.path.join(data_dir, rec + ".rec"))
    n = min(len(flow), len(spo2))
    flow, spo2 = flow[:n], spo2[:n].copy()
    if not np.isfinite(flow).all():
        return "non-finite flow"
    spo2[(spo2 < 50) | (spo2 > 100)] = np.nan
    s, gl, fr = fill_gaps(spo2, FS_A, MAX_GAP_S["apnea"])
    if s is None:
        return f"SpO2 invalid gap {gl:.0f} s > {MAX_GAP_S['apnea']:.0f} s"
    b, a = butter(2, [0.05 / (FS_A / 2), 2.0 / (FS_A / 2)], "band")
    f = filtfilt(b, a, flow)
    env = np.sqrt(np.maximum(uniform_filter1d(f ** 2, size=4 * FS_A, mode="nearest"), 0.0))
    k = 300 * FS_A
    x, y = env - uniform_filter1d(env, k, mode="nearest"), s - uniform_filter1d(s, k, mode="nearest")
    if not _ok(x, y):
        return "flat/non-finite signal"
    ev = [e for e in _read_events(os.path.join(data_dir, rec + "_respevt.txt"), t0) if e[0] * FS_A < n]
    mask = np.zeros(n, bool)
    for o, d, _ in ev:
        mask[max(0, int((o - PAD_S) * FS_A)):min(n, int((o + d + PAD_S) * FS_A))] = True
    ra, nev = _ref_a(x, y, ev)
    rb = _ref_b(x, y, mask)
    info = {"dur_s": n / FS_A, "n_events": len(ev), "n_events_ref": nev, "spo2_nan_longest_s": gl, "spo2_nan_frac": fr,
            "event_mask_frac": float(mask.mean())}
    return dict(x=x, y=y, ref=ra, ref2=rb, period=np.nan, group="", masks={"event": mask, "outside": ~mask}, info=info)


# ---------------------------------------------------------------- pair test (shared null; as physio.pair_job + masks)
def _key(p):
    return (p.window, p.overlap, p.max_lag, p.tolerance)


def pair_job(a):
    """All variants for one pair. Returns one row dict per variant."""
    rec, test, pair, x, y, plist, K, seed, fs, ref, ref2, period, masks = a
    n = len(x)
    rng = np.random.default_rng(seed)
    u = rng.random(K)
    keys = {}
    for v, p in plist.items():
        keys.setdefault(_key(p), p)
    res = {}
    for k, p in keys.items():
        tau, tv, _ = time_delay_interaction(x, y, p)
        lbl = stable_label(tau, p)
        st = tau[lbl == 1]
        s, lag, nw = tds_score(lbl, p), (float(np.median(st)) if len(st) else float("nan")), len(tau)
        xc, xl = xcorr_stat(x, y, p.max_lag)
        mrow = {}
        if masks:
            idx = np.clip(np.round(tv).astype(int), 0, n - 1)
            for mn, m in masks.items():
                inm = m[idx]
                mrow[f"stab_{mn}"] = float(100 * np.mean(lbl[inm])) if inm.any() else np.nan
        lo = min(max(2 * p.window, n // 10), n // 3)
        sh = lo + np.floor(u * (n - 2 * lo + 1)).astype(int)
        ns, nx = np.empty(K), np.empty(K)
        for i, s_ in enumerate(sh):
            yr = np.roll(y, int(s_))
            ns[i] = tds_stat(x, yr, p)[0]
            nx[i] = xcorr_stat(x, yr, p.max_lag)[0]
        res[k] = dict(score=s, lead_s=(-lag / fs) if np.isfinite(lag) else np.nan, n_windows=nw,
                      chance95=float(np.percentile(ns, 95)), p=float((1 + np.sum(ns >= s)) / (1 + K)),
                      xcorr=xc, xcorr_lead_s=-xl / fs, xcorr_chance95=float(np.percentile(nx, 95)),
                      xcorr_p=float((1 + np.sum(nx >= xc)) / (1 + K)), **mrow)
    return [dict(record=rec, test=test, pair=pair, variant=v, ref_s=ref, ref2_s=ref2, period_s=period, **res[_key(p)])
            for v, p in plist.items()]


# ---------------------------------------------------------------- extra summary columns
def _errs(sub, ref_col, xcol, per_col, modulo):
    e = sub[xcol] - sub[ref_col]
    if per_col is not None and modulo:
        per = sub[per_col]
        e = pd.Series(np.where(per.notna(), wrap(e.to_numpy(), per.fillna(1).to_numpy()), e), index=e.index)
    return e.abs().dropna()


def extra_summary(ds, rows, summ, cfg):
    tol, mods = cfg["tol"], cfg["masks"]
    new = []
    for _, srow in summ.iterrows():
        v = srow["variant"]
        w = rows[(rows.variant == v) & (rows.test == "within")]
        c = rows[(rows.variant == v) & (rows.test == "cross")]
        det = w[w.p < 0.05]
        o = {"ref_tol_s": tol, "ref_s_median": float(w.ref_s.median())}
        has_per = w.period_s.notna().any()
        for tag, sub in (("all", w), ("det", det)):
            e = _errs(sub, "ref_s", "lead_s", "period_s", cfg["modulo"])
            o[f"ref_err_median_{tag}"] = float(e.median()) if len(e) else np.nan
            o[f"frac_within_tol_{tag}"] = float((e <= tol).mean()) if len(e) else np.nan
            o[f"n_ref_{tag}"] = len(e)
            if has_per:  # the other convention (bidmc: modulo RR; gait: raw)
                e2 = _errs(sub, "ref_s", "lead_s", "period_s", not cfg["modulo"])
                o[f"ref_err_median_{tag}_alt"] = float(e2.median()) if len(e2) else np.nan
                o[f"frac_within_tol_{tag}_alt"] = float((e2 <= tol).mean()) if len(e2) else np.nan
        xe = _errs(w, "ref_s", "xcorr_lead_s", "period_s", cfg["modulo"])
        o["xcorr_ref_err_median_all"] = float(xe.median()) if len(xe) else np.nan
        o["xcorr_frac_within_tol_all"] = float((xe <= tol).mean()) if len(xe) else np.nan
        if has_per:
            o["period_s_median"] = float(w.period_s.median())
            xe2 = _errs(w, "ref_s", "xcorr_lead_s", "period_s", not cfg["modulo"])
            o["xcorr_frac_within_tol_all_alt"] = float((xe2 <= tol).mean()) if len(xe2) else np.nan
        if w.ref2_s.notna().any():
            for tag, sub in (("all", w), ("det", det)):
                e = _errs(sub, "ref2_s", "lead_s", None, False)
                o[f"ref2_err_median_{tag}"] = float(e.median()) if len(e) else np.nan
                o[f"frac_within_tol_ref2_{tag}"] = float((e <= tol).mean()) if len(e) else np.nan
            o["ref2_s_median"] = float(w.ref2_s.median())
        for mn in mods:
            col = f"stab_{mn}"
            o[f"{col}_within_mean"] = float(w[col].mean())
            o[f"{col}_cross_mean"] = float(c[col].mean())
        if len(mods) == 2:
            a, b = f"stab_{mods[0]}", f"stab_{mods[1]}"
            ok = w[[a, b]].dropna()
            o[f"n_{mods[0]}_vs_{mods[1]}"] = len(ok)
            o[f"n_{mods[0]}_gt_{mods[1]}"] = int((ok[a] > ok[b]).sum())
        for g in sorted(set(w.group.dropna()) - {""}):
            wg = w[w.group == g]
            dg = det[det.group == g]
            o[f"score_mean_{g}"] = float(wg.score.mean())
            o[f"lead_s_median_{g}"] = float(dg.lead_s.median()) if len(dg) else np.nan
            o[f"n_det_{g}"] = len(dg)
        new.append(o)
    return pd.concat([summ.reset_index(drop=True), pd.DataFrame(new)], axis=1)


# ---------------------------------------------------------------- main
LOADERS = {"bidmc": load_bidmc, "gait": load_gait, "cves": load_cves, "prcp": load_prcp, "apnea": load_apnea}


def _load_job(a):
    grp, data_dir, rec = a
    return rec, LOADERS[grp](data_dir, rec)


def select_and_fetch(grp, a, data_dir):
    """-> (record names, provenance {file: bytes}, selection info)."""
    n = a.n_records
    if grp == "bidmc":
        prov = fetch(data_dir, [(f"{PN}/bidmc/1.0.0/RECORDS", "RECORDS")])
        recs = open(os.path.join(data_dir, "RECORDS")).read().split()
        recs = recs[:n] if n else recs
        prov.update(fetch(data_dir, [(f"{PN}/bidmc/1.0.0/{r}.{e}", f"{r}.{e}") for r in recs for e in ("hea", "dat")]))
        return recs, prov, {"n_listed": 53}
    if grp == "gait":
        keys = [k.split("/")[-1][:-4] for k, _ in s3_list("gaitpdb/1.0.0/")
                if k.endswith("_01.txt") and k.split("/")[-1][:2] in ("Ga", "Ju", "Si")]
        keys = sorted(keys)
        sel = {"n_first_trials": len(keys)}
        if n:  # balanced smoke: half controls, half Parkinson's
            co = [k for k in keys if "Co" in k[:6]]
            pt = [k for k in keys if "Co" not in k[:6]]
            keys = sorted(co[:n // 2] + pt[:n - n // 2])
        prov = fetch(data_dir, [(f"{S3}/gaitpdb/1.0.0/{r}.txt", f"{r}.txt") for r in keys])
        return keys, prov, sel
    if grp == "cves":
        ks = [k for k, _ in s3_list("cves/1.0.0/data/transcranial-doppler/") if "-tcd-0." in k]
        recs = sorted({k.split("/")[-1].rsplit(".", 1)[0] for k in ks})
        sel = {"n_tcd0_records": len(recs), "cap": 40}
        recs = recs[:40]
        recs = recs[:n] if n else recs
        prov = fetch(data_dir, [(f"{S3}/cves/1.0.0/data/transcranial-doppler/{r}.{e}", f"{r}.{e}") for r in recs for e in ("hea", "dat", "marker")])
        return recs, prov, sel
    if grp == "prcp":
        recs = PRCP_IDS[:n] if n else list(PRCP_IDS)
        prov = fetch(data_dir, [(f"{S3}/prcp/1.0.0/{r}.{e}", f"{r}.{e}") for r in recs for e in ("hea", "dat", "wabp", "wqrs", "anI")])
        return recs, prov, {}
    if grp == "apnea":
        ks = [k.split("/")[-1][:-4] for k, _ in s3_list("ucddb/1.0.0/ucddb") if re.fullmatch(r"ucddb\d+\.rec", k.split("/")[-1])]
        recs = sorted(ks)
        sel = {"n_records_listed": len(recs)}
        recs = recs[:n] if n else recs
        prov = fetch(data_dir, [(f"{S3}/ucddb/1.0.0/{r}{s}", f"{r}{s}") for r in recs for s in (".rec", "_respevt.txt")])
        return recs, prov, sel
    raise ValueError(grp)


def run_core(ds, data, skipped, prov, sel, a, t0, extra_meta):
    cfg = DS[ds]
    fs, K = cfg["fs"], (19 if a.smoke else cfg["K"])
    recs = sorted(data)
    N = len(recs)
    print(f"[{ds}] {N} records, K={K}, loaded in {time.time() - t0:.0f}s, skipped {len(skipped)}", flush=True)
    if N < 3:
        raise RuntimeError(f"{ds}: only {N} usable records")
    t1 = time.time()
    vp = variant_params([[data[r]["x"], data[r]["y"]] for r in recs], fs, cfg["limit"], True, seed=stable_seed("physio_extra", ds))
    variants = [v for v in VARIANTS if v in vp]
    plist = {v: vp[v][0] for v in variants}
    prm = {}
    for v in variants:
        prm[v] = params_row(plist[v], fs)
        prm[v]["window_capped"] = bool(vp[v][1].get("window_capped", False))
        prm[v]["calibration_failed"] = bool(vp[v][1].get("calibration_failed", False))
    print(f"[{ds}] params ({time.time() - t1:.0f}s): " + "; ".join(
        f"{v}: L={prm[v]['window_s']:.4g}s lag={prm[v]['max_lag_s']:.4g}s tol={prm[v]['tolerance_s']:.4g}s" for v in variants), flush=True)
    jobs = []
    for i, r in enumerate(recs):
        nx = recs[(i + 1) % N]
        d, dn = data[r], data[nx]
        m = min(len(d["x"]), len(dn["y"]))
        jobs.append((r, "within", r, d["x"], d["y"], plist, K, stable_seed("physio_extra", ds, r, "within"), fs,
                     d["ref"], d["ref2"], d["period"], d["masks"]))
        jobs.append((r, "cross", f"{r}>{nx}", d["x"][:m], dn["y"][:m], plist, K, stable_seed("physio_extra", ds, r, "cross"), fs,
                     np.nan, np.nan, np.nan, {k: v[:m] for k, v in d["masks"].items()}))
    rows = []
    with ProcessPoolExecutor(a.jobs) as ex:
        for k, rr in enumerate(ex.map(pair_job, jobs)):
            rows += rr
            if (k + 1) % 10 == 0 or k + 1 == len(jobs):
                print(f"[{ds}] pairs {k + 1}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    rows = pd.DataFrame(rows)
    rows["group"] = rows.record.map({r: data[r]["group"] for r in recs})
    summ = summarize(ds, rows, prm, fs)
    summ = extra_summary(ds, rows, summ, cfg)
    wall = time.time() - t0
    os.makedirs(a.out, exist_ok=True)
    rows.to_csv(os.path.join(a.out, f"physio_{ds}_rows.csv"), index=False, float_format="%.6g")
    summ.to_csv(os.path.join(a.out, f"physio_{ds}_summary.csv"), index=False, float_format="%.6g")
    meta = {"dataset": ds, "git_head": git_head(), "command": " ".join(sys.argv), "wall_time_s": wall, "K": K, "fs": fs,
            "limit_s": cfg["limit"], "x": cfg["x"], "y": cfg["y"], "reference": cfg["ref"], "ref_tol_s": cfg["tol"],
            "records": recs, "skipped": skipped, "selection": sel, "record_info": {r: data[r]["info"] for r in recs},
            "params": prm, "files": prov, "total_bytes": int(sum(prov.values())), "bootstrap": BOOT,
            "null": "rotation of y; shifts shared across variants with equal params", **extra_meta}
    with open(os.path.join(a.out, f"physio_{ds}_meta.json"), "w") as f:
        json.dump(meta, f, indent=1, default=str)
    with pd.option_context("display.width", 250, "display.max_columns", 80, "display.float_format", "{:.3f}".format):
        print(f"\n=== {ds} summary ({N} records, K={K}, wall {wall:.0f}s, data {sum(prov.values()) / 1e6:.1f} MB) ===")
        print(summ.dropna(axis=1, how="all").T.to_string(header=False) if a.smoke else summ.to_string(index=False))
    return wall


PREPROC = {
    "bidmc": "wfdb read of bidmcNN (II, PLETH), first 8 min, 125 Hz; NaN gaps <= 2 s interpolated; ECG band-pass 1-40 Hz, PPG 0.5-10 Hz (4th order Butterworth, filtfilt)",
    "gait": "z-score only, 100 Hz, first trial _01 of every subject (Ga/Ju/Si); heel/toe sensor = earliest/latest rise after left heel strike (median over subjects)",
    "cves": "tcd-0 records (50 Hz): 0.5 Hz low-pass (2nd order), end-tidal CO2 from capnogram peaks, resample 4 Hz, 120-s moving average removed; segment = 300 s before hyperventilation to end of rebreathing; CBFV = mean of good L/R sides",
    "prcp": "SBP per pulse (wabp onsets), RR from wqrs, outlier rejection, interpolated to 4 Hz, 60-s moving average removed",
    "apnea": f"Flow band-pass 0.05-2 Hz, envelope sqrt(movmean(flow^2, 4 s)); SpO2 <50 or >100 -> NaN -> linear interpolation of gaps <= {MAX_GAP_S['apnea']:.0f} s (longer: record dropped); 300-s moving average removed from both; 8 Hz; events +-30 s",
}


def run_group(grp, a):
    t0 = time.time()
    data_dir = os.path.join(a.data_dir, DS[GROUPS[grp][0]]["dir"])
    recs, prov, sel = select_and_fetch(grp, a, data_dir)
    print(f"[{grp}] {len(recs)} records downloaded/available, {sum(prov.values()) / 1e6:.1f} MB", flush=True)
    bundles, skipped = {}, {}
    with ProcessPoolExecutor(a.jobs) as ex:
        for rec, r in ex.map(_load_job, [(grp, data_dir, r) for r in recs]):
            if isinstance(r, str):
                skipped[rec] = r
                print(f"[{grp}] skip {rec}: {r}", flush=True)
            else:
                bundles[rec] = r
    extra, per_skip = {"preprocessing": PREPROC[grp]}, {}
    if grp == "gait":
        built, per_skip, ginfo = build_gait(bundles, DS["gait_lr"]["fs"])
        extra.update(ginfo)
    elif grp == "cves":
        built = build_cves(bundles)
    else:
        built = {GROUPS[grp][0]: bundles}
    for ds in GROUPS[grp]:
        sk = {**skipped, **per_skip.get(ds, {})}
        run_core(ds, built[ds], sk, prov, sel, a, t0, extra)
        t0 = time.time()  # wall of the following pair data sets excludes the shared download/load


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", default="bidmc,gait,cves,prcp,apnea")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    ap.add_argument("--data-dir", default=DATA_ROOT)
    a = ap.parse_args()
    a.n_records = None
    if a.smoke:
        a.n_records = 4
        if a.out == os.path.join(HERE, "results"):
            a.out = os.path.join(HERE, "results", "smoke")
    for g in a.datasets.split(","):
        run_group(g.strip(), a)


if __name__ == "__main__":
    main()
