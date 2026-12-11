"""
P2-P5 of the aTDS review (SPEC.md v1 section 3): physiological pairs with a known direction/delay.

  fantasia   P2  resp -> HR, 4 Hz, limit 300 s     (young vs elderly extra)
  cebs       P3  ECG -> SCG, 250 Hz, limit 60 s    (reference: R peak -> SCG maximum 20-150 ms)
  ptt        P4  ECG -> PPG, 125 Hz, limit 60 s    (reference: R peak -> PPG foot 100-500 ms)
  treadmill  P5  speed -> HR, 0.5 Hz, limit 180 s  (linear detrend only; direction-correct detection)

Design (all four): physiological=True, variants from common.variant_params derived ONCE per dataset from all
within-subject systems [x_i, y_i] (cohort mode, outcome-blind; same params for within and cross pairs).
Within pairs (x_i, y_i) vs cross pairs (x_i, y_{i+1}), records in sorted order with wrap-around, truncated to the
common length. Per pair and variant: TDS score, rotation null (chance95, p), median stable lag, whole-record xcorr
baseline at that variant's max lag with its own null.

Notes / choices:
- Null = circular rotation of y, shift range as common._null_pairs("rot") (lo = min(max(2*window, n//10), n//3),
  shift in [lo, n-lo]). To share work across variants the shift is drawn as lo + floor(u*(n-2*lo+1)) with one
  common uniform u_k per null index (same distribution as rng.integers). Variants with identical
  (window, step, max_lag, tolerance) share one null.
- Treadmill preprocessing follows the old script (drop rows with NaN HR/Speed/VO2, dedupe time stamps, 2-s grid)
  but replaces the 120-s high-pass by a linear detrend (SPEC v1).
- Fantasia preprocessing is the old fantasia.py unchanged (RR median filter etc.).
- Raw data: --data-dir (default /home/claude/data_atds/physio/<db>/), downloaded from the physionet-open S3 mirror.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=DeprecationWarning)  # wfdb rdrecord/rdann legacy names

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from common import (VARIANTS, auc, params_row, stable_seed, tds_stat, variant_params,  # noqa: E402
                    wilson, xcorr_stat)

BASE = "https://physionet-open.s3.amazonaws.com"
DATA_ROOT = "/home/claude/data_atds/physio"
BOOT = 5000
DS = {
    "fantasia": dict(db="fantasia/1.0.0", fs=4.0, limit=300.0, K=199, x="resp", y="HR"),
    "cebs": dict(db="cebsdb/1.0.0", fs=250.0, limit=60.0, K=99, x="ECG (lead II)", y="SCG"),
    "ptt": dict(db="pulse-transit-time-ppg/1.1.0", fs=125.0, limit=60.0, K=99, x="ecg", y="pleth_1"),
    "treadmill": dict(db="treadmill-exercise-cardioresp/1.0.1", fs=0.5, limit=180.0, K=199, x="Speed", y="HR"),
}


# ---------------------------------------------------------------- download
def fetch(ds: str, data_dir: str, names: list[str]) -> dict[str, int]:
    os.makedirs(data_dir, exist_ok=True)
    prov = {}
    for fn in names:
        dst = os.path.join(data_dir, fn)
        if not os.path.exists(dst):
            subprocess.run(["curl", "-sSf", "--retry", "3", "-o", dst, f"{BASE}/{DS[ds]['db']}/{fn}"], check=True)
        prov[fn] = os.path.getsize(dst)
    return prov


def _bp(x, lo, hi, fs):
    from scipy.signal import butter, filtfilt
    b, a = butter(4, [lo, hi], btype="band", fs=fs)
    return filtfilt(b, a, x)


def _rpeaks(ecg, fs):
    from scipy.signal import find_peaks
    pk, _ = find_peaks(ecg, distance=max(1, int(round(0.33 * fs))), height=0.5 * np.percentile(ecg, 99))
    return pk


def _natkey(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


# ---------------------------------------------------------------- loaders: -> list of record dicts
# Each loader function takes (data_dir, rec) and returns dict(x, y, ref, info) or raises/returns reason string.

def load_fantasia(data_dir, rec):
    """Old fantasia.py preprocessing, verbatim logic: HR from beat annotations at 4 Hz, RESP low-pass 1 Hz -> 4 Hz."""
    import wfdb
    from fractions import Fraction
    from scipy.signal import butter, filtfilt, resample_poly
    from wfdb.io import annotation as an
    FS = 4.0
    MAX_SAMPLES, MIN_SAMPLES = 110 * 60 * 4, 60 * 60 * 4
    t_ = an.ann_label_table
    beats = {t_.loc[c, "symbol"] for c in t_.index if an.is_qrs[c]}

    def longest(mask):
        best = cur = 0
        for m in mask:
            cur = cur + 1 if m else 0
            best = max(best, cur)
        return best

    path = os.path.join(data_dir, rec)
    r = wfdb.rdrecord(path)
    ann = wfdb.rdann(path, "ecg")
    fs = float(r.fs)
    afs = float(getattr(ann, "fs", None) or fs)
    info = {"fs": fs}
    resp = r.p_signal[:, r.sig_name.index("RESP")].astype(float)
    nan = ~np.isfinite(resp)
    info["resp_nan_longest_s"] = longest(nan) / fs
    if info["resp_nan_longest_s"] > 60:
        return f"RESP NaN gap {info['resp_nan_longest_s']:.0f} s > 60 s"
    if nan.any():
        if nan.all():
            return "RESP all NaN"
        idx = np.arange(len(resp))
        resp[nan] = np.interp(idx[nan], idx[~nan], resp[~nan])
    sel = np.array([s in beats for s in ann.symbol], bool)
    bt = ann.sample[sel] / afs
    rr = np.diff(bt)
    tt, hh, acc, rej = [], [], [], []
    for k, v in enumerate(rr):
        ok = 0.3 <= v <= 2.0
        if ok and acc:
            ref = float(np.median(acc[-5:]))
            ok = abs(v - ref) / ref <= 0.20
        if ok:
            tt.append(bt[k + 1]); hh.append(60.0 / v); acc.append(v); rej = []
        else:
            rej.append(v)
            if len(rej) >= 5:
                acc = [float(np.median(rej[-5:]))]; rej = []
    tt, hh = np.array(tt), np.array(hh)
    if len(tt) < 2:
        return "too few accepted beats"
    grid_hr = np.arange(np.ceil(tt[0] * FS), np.floor(tt[-1] * FS) + 1) / FS
    hr = np.interp(grid_hr, tt, hh)
    b, a = butter(4, 1.0, btype="low", fs=fs)
    fr = Fraction(FS).limit_denominator(10000) / Fraction(fs).limit_denominator(10000)
    rs = resample_poly(filtfilt(b, a, resp), fr.numerator, fr.denominator)
    grid_rs = np.arange(len(rs)) / FS
    lo, hi = max(grid_hr[0], grid_rs[0]), min(grid_hr[-1], grid_rs[-1])
    tg = np.arange(int(np.ceil(lo * FS - 1e-9)), int(np.floor(hi * FS + 1e-9)) + 1) / FS
    resp_c = np.interp(tg, grid_rs, rs)[:MAX_SAMPLES]
    hr_c = np.interp(tg, grid_hr, hr)[:MAX_SAMPLES]
    if len(resp_c) < MIN_SAMPLES:
        return f"{len(resp_c) / FS / 60:.1f} min < 60 min"
    t_end = tg[len(resp_c) - 1]
    pts = np.concatenate([[tg[0]], tt[(tt > tg[0]) & (tt < t_end)], [t_end]])
    info["hr_gap_longest_s"] = float(np.max(np.diff(pts)))
    if info["hr_gap_longest_s"] > 60:
        return f"interpolated HR gap {info['hr_gap_longest_s']:.0f} s > 60 s"
    txt = open(path + ".hea").read()
    m = re.search(r"Age:\s*(\S+)\s+Sex:\s*(\S+)", txt)
    info["age"], info["sex"] = (m.group(1), m.group(2)) if m else ("", "")
    return dict(x=resp_c, y=hr_c, ref=np.nan, group="young" if rec[2] == "y" else "elderly", info=info)


def load_cebs(data_dir, rec):
    import wfdb
    from scipy.signal import resample_poly
    FS0, FS = 5000, 250
    r = wfdb.rdrecord(os.path.join(data_dir, rec))
    lead = "II" if "II" in r.sig_name else "I"
    ecg = r.p_signal[:300 * FS0, r.sig_name.index(lead)].astype(float)
    scg = r.p_signal[:300 * FS0, r.sig_name.index("SCG")].astype(float)
    if not (np.isfinite(ecg).all() and np.isfinite(scg).all()):
        return "non-finite samples"
    ecg = _bp(resample_poly(ecg, FS, int(r.fs)), 1, 40, FS)
    scg = _bp(resample_poly(scg, FS, int(r.fs)), 1, 40, FS)
    pk = _rpeaks(ecg, FS)
    lo, hi = int(round(0.020 * FS)), int(round(0.150 * FS))
    d = [(int(np.argmax(np.abs(scg[p + lo:p + hi + 1]))) + lo) / FS for p in pk if p + hi < len(scg)]
    ref = float(np.median(d)) if len(d) >= 20 else np.nan
    return dict(x=ecg, y=scg, ref=ref, group=rec[0],
                info={"lead": lead, "fs0": float(r.fs), "n_beats": len(d), "dur_s": len(ecg) / FS})


def load_ptt(data_dir, rec):
    import wfdb
    from scipy.signal import resample_poly
    FS = 125
    path = os.path.join(data_dir, rec)
    h = wfdb.rdheader(path)
    ie, ip = h.sig_name.index("ecg"), h.sig_name.index("pleth_1")
    r = wfdb.rdrecord(path, channels=[ie, ip])
    ecg, ppg = r.p_signal[:, 0].astype(float), r.p_signal[:, 1].astype(float)
    if not (np.isfinite(ecg).all() and np.isfinite(ppg).all()):
        return "non-finite samples"
    ecg = _bp(resample_poly(ecg, FS, int(r.fs)), 1, 40, FS)
    ppg = _bp(resample_poly(ppg, FS, int(r.fs)), 0.5, 10, FS)
    pk = _rpeaks(ecg, FS)
    lo, hi = int(round(0.100 * FS)), int(round(0.500 * FS))
    d = [(int(np.argmin(ppg[p + lo:p + hi + 1])) + lo) / FS for p in pk if p + hi < len(ppg)]
    ref = float(np.median(d)) if len(d) >= 20 else np.nan
    return dict(x=ecg, y=ppg, ref=ref, group=rec.split("_")[1],
                info={"channels": ["ecg", "pleth_1"], "fs0": float(r.fs), "n_beats": len(d), "dur_s": len(ecg) / FS})


# ---------------------------------------------------------------- treadmill
def treadmill_select(df: pd.DataFrame, n: int | None):
    keep = []
    for tid, g in df.groupby("ID_test", sort=True):
        t = g["time"].to_numpy(float)
        if len(g) < 2 or t.max() - t.min() < 600:
            continue
        if g["HR"].notna().mean() < 0.95:
            continue
        if g["Speed"].dropna().nunique() < 3:
            continue
        keep.append((str(tid), g["ID"].iloc[0]))
    n_qual = len(keep)
    seen, uniq = set(), []
    for tid, sid in sorted(keep):
        if sid not in seen:
            seen.add(sid)
            uniq.append(tid)
    target = 200 if n is None else n
    if len(uniq) > target:
        idx = np.unique(np.floor(np.arange(target) * len(uniq) / target).astype(int))
        uniq = [uniq[i] for i in idx]
    return uniq, {"n_tests": int(df["ID_test"].nunique()), "n_qualifying": n_qual, "n_selected": len(uniq)}


def treadmill_prep(g: pd.DataFrame):
    from scipy.signal import detrend
    FS = 0.5
    g = g.sort_values("time").drop_duplicates("time")
    g = g[g["HR"].notna() & g["Speed"].notna() & g["VO2"].notna()]
    if len(g) < 10:
        return "fewer than 10 rows"
    t = g["time"].to_numpy(float)
    grid = np.arange(t[0], t[-1] + 1e-9, 1 / FS)
    sp = detrend(np.interp(grid, t, g["Speed"].to_numpy(float)), type="linear")
    hr = detrend(np.interp(grid, t, g["HR"].to_numpy(float)), type="linear")
    if len(grid) < 300 or not (np.isfinite(sp).all() and np.isfinite(hr).all()):
        return "grid < 300 samples"
    return dict(x=sp, y=hr, ref=np.nan, group="", info={"dur_s": float(len(grid) / FS)})


def _load_job(a):
    ds, data_dir, rec = a
    return rec, {"fantasia": load_fantasia, "cebs": load_cebs, "ptt": load_ptt}[ds](data_dir, rec)


# ---------------------------------------------------------------- pair test (shared across variants)
def _key(p):
    return (p.window, p.overlap, p.max_lag, p.tolerance)


def pair_job(a):
    """All variants for one pair. Returns list of row dicts (one per variant)."""
    rec, test, pair, x, y, plist, K, seed, fs, ref = a
    n = len(x)
    rng = np.random.default_rng(seed)
    u = rng.random(K)
    keys = {}
    for v, p in plist.items():
        keys.setdefault(_key(p), p)
    res = {}
    for k, p in keys.items():
        s, lag, nw = tds_stat(x, y, p)
        xc, xl = xcorr_stat(x, y, p.max_lag)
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
                      xcorr_p=float((1 + np.sum(nx >= xc)) / (1 + K)))
    return [dict(record=rec, test=test, pair=pair, variant=v, ref_s=ref, **res[_key(p)]) for v, p in plist.items()]


# ---------------------------------------------------------------- statistics
def _auc_boot(W, C, idx):
    """AUC(W>C) for each bootstrap index row (resample records jointly). Vectorised, chunked."""
    out = np.empty(len(idx))
    for s in range(0, len(idx), 250):
        i = idx[s:s + 250]
        w, c = W[i][:, :, None], C[i][:, None, :]
        out[s:s + 250] = ((w > c).mean((1, 2)) + 0.5 * (w == c).mean((1, 2)))
    return out


def _ci(v):
    v = v[np.isfinite(v)]
    return (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) if len(v) else (np.nan, np.nan)


def cohen_d(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 2 or len(b) < 2:
        return np.nan
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return float((a.mean() - b.mean()) / sp) if sp > 0 else np.nan


def summarize(ds: str, rows: pd.DataFrame, prm: dict, fs: float, seed: int = 0) -> pd.DataFrame:
    recs = sorted(rows.record.unique(), key=_natkey if ds == "ptt" else None)
    n = len(recs)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, (BOOT, n))
    mats = {}
    for v in VARIANTS:
        r = rows[rows.variant == v]
        if r.empty:
            continue
        w = r[r.test == "within"].set_index("record").loc[recs]
        c = r[r.test == "cross"].set_index("record").loc[recs]
        mats[v] = (w, c)
    # bootstrap AUC vectors
    ab = {}
    for v, (w, c) in mats.items():
        ab[v, "score"] = _auc_boot(w.score.to_numpy(), c.score.to_numpy(), idx)
        ab[v, "excess"] = _auc_boot((w.score - w.chance95).to_numpy(), (c.score - c.chance95).to_numpy(), idx)
        ab[v, "xcorr"] = _auc_boot(w.xcorr.to_numpy(), c.xcorr.to_numpy(), idx)
    out = []
    for v, (w, c) in mats.items():
        pm = prm[v]
        det = w[w.p < 0.05]
        nd, nf = int((w.p < 0.05).sum()), int((c.p < 0.05).sum())
        row = {"dataset": ds, "variant": v, "n_records": n}
        a_s, a_e = auc(w.score, c.score), auc(w.score - w.chance95, c.score - c.chance95)
        a_x = auc(w.xcorr, c.xcorr)
        row.update(auc_score=a_s, auc_score_lo=_ci(ab[v, "score"])[0], auc_score_hi=_ci(ab[v, "score"])[1],
                   auc_excess=a_e, auc_excess_lo=_ci(ab[v, "excess"])[0], auc_excess_hi=_ci(ab[v, "excess"])[1],
                   auc_xcorr=a_x, auc_xcorr_lo=_ci(ab[v, "xcorr"])[0], auc_xcorr_hi=_ci(ab[v, "xcorr"])[1])
        for base in ("published", "rescaled"):
            if base in mats:
                bw, bc = mats[base]
                pt = {"score": auc(bw.score, bc.score), "excess": auc(bw.score - bw.chance95, bc.score - bc.chance95)}
                for m, cur in (("score", a_s), ("excess", a_e)):
                    row[f"dauc_{m}_vs_{base}"] = cur - pt[m]
                    row[f"dauc_{m}_vs_{base}_lo"], row[f"dauc_{m}_vs_{base}_hi"] = _ci(ab[v, m] - ab[base, m])
        d = ab[v, "score"] - ab[v, "xcorr"]
        row["dauc_score_vs_xcorr"] = a_s - a_x
        row["dauc_score_vs_xcorr_lo"], row["dauc_score_vs_xcorr_hi"] = _ci(d)
        wl, wh = wilson(nd, n)
        fl, fh = wilson(nf, n)
        xl, xh = wilson(int((w.xcorr_p < 0.05).sum()), n)
        row.update(detect=nd / n, detect_lo=wl, detect_hi=wh, fpr=nf / n, fpr_lo=fl, fpr_hi=fh,
                   xcorr_detect=float((w.xcorr_p < 0.05).mean()), xcorr_fpr=float((c.xcorr_p < 0.05).mean()),
                   lead_s_median=float(det.lead_s.median()) if len(det) else np.nan,
                   lead_s_q25=float(det.lead_s.quantile(.25)) if len(det) else np.nan,
                   lead_s_q75=float(det.lead_s.quantile(.75)) if len(det) else np.nan, n_lead=int(det.lead_s.notna().sum()),
                   xcorr_lead_s_median=float(w.xcorr_lead_s.median()),
                   window_s=pm["window_s"], max_lag_s=pm["max_lag_s"], tolerance_s=pm["tolerance_s"],
                   window_capped=bool(pm["window_capped"]), n_windows_median=float(w.n_windows.median()))
        if ds in ("cebs", "ptt"):
            tol = 0.050 if ds == "cebs" else 0.100
            for tag, sub in (("all", w), ("det", det)):
                e = (sub.lead_s - sub.ref_s).abs().dropna()
                row[f"ref_err_median_{tag}"] = float(e.median()) if len(e) else np.nan
                row[f"frac_within_tol_{tag}"] = float((e <= tol).mean()) if len(e) else np.nan
                row[f"n_ref_{tag}"] = len(e)
            row["ref_s_median"] = float(w.ref_s.median())
            row["ref_tol_s"] = tol
            xe = (w.xcorr_lead_s - w.ref_s).abs().dropna()
            row["xcorr_ref_err_median_all"] = float(xe.median()) if len(xe) else np.nan
            row["xcorr_frac_within_tol_all"] = float((xe <= tol).mean()) if len(xe) else np.nan
        if ds == "ptt":
            for act in ("sit", "walk", "run"):
                m = w.group == act
                d_ = det[det.group == act] if "group" in det else det.iloc[0:0]
                row[f"ref_s_median_{act}"] = float(w[m].ref_s.median())
                row[f"lead_s_median_{act}"] = float(d_.lead_s.median()) if len(d_) else np.nan
                row[f"n_det_{act}"] = len(d_)
        if ds == "treadmill":
            sig = w.p < 0.05
            ok = sig & (w.lead_s >= 10) & (w.lead_s <= 60)
            wrong = sig & (w.lead_s <= 0)
            csig = c.p < 0.05
            row.update(dir_correct=float(ok.mean()), wrong_dir=float(wrong.mean()),
                       dir_correct_cross=float((csig & (c.lead_s >= 10) & (c.lead_s <= 60)).mean()),
                       wrong_dir_cross=float((csig & (c.lead_s <= 0)).mean()))
            row["dir_correct_lo"], row["dir_correct_hi"] = wilson(int(ok.sum()), n)
        if ds == "fantasia":
            e = (w.score - w.chance95)
            yv, ov = e[w.group == "young"].to_numpy(), e[w.group == "elderly"].to_numpy()
            row.update(yo_n_young=len(yv), yo_n_elderly=len(ov), yo_excess_d=cohen_d(yv, ov), yo_excess_auc=auc(yv, ov))
            r2 = np.random.default_rng(seed + 1)
            dd, aa = [], []
            for _ in range(BOOT):
                yb, ob = yv[r2.integers(0, len(yv), len(yv))], ov[r2.integers(0, len(ov), len(ov))]
                dd.append(cohen_d(yb, ob)); aa.append(auc(yb, ob))
            row["yo_excess_d_lo"], row["yo_excess_d_hi"] = _ci(np.array(dd))
            row["yo_excess_auc_lo"], row["yo_excess_auc_hi"] = _ci(np.array(aa))
        out.append(row)
    return pd.DataFrame(out)


# ---------------------------------------------------------------- main
def git_head():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    except Exception:
        return ""


def list_records(ds, data_dir, n):
    if ds == "fantasia":
        recs = sorted(f"f{g}{a}{i:02d}" for g in (1, 2) for a in ("y", "o") for i in range(1, 11))
        if n:  # balanced young/elderly, as old script
            y = [r for r in recs if r[2] == "y"]
            o = [r for r in recs if r[2] == "o"]
            recs = sorted((y if k % 2 == 0 else o)[k // 2] for k in range(n))
        return recs, []
    if ds == "cebs":
        recs = [f"{p}{i:03d}" for p in "bp" for i in range(1, 21)]
        if n:
            recs = [recs[0], recs[1], recs[20], recs[21]][:n]
        return recs, ["RECORDS"]
    if ds == "ptt":
        fetch("ptt", data_dir, ["RECORDS"])
        recs = sorted(open(os.path.join(data_dir, "RECORDS")).read().split(), key=_natkey)
        if n:
            recs = recs[:n]
        return recs, ["RECORDS"]
    raise ValueError(ds)


def run_dataset(ds, a):
    cfg = DS[ds]
    fs, K = cfg["fs"], (19 if a.smoke else cfg["K"])
    data_dir = os.path.join(a.data_dir, {"fantasia": "fantasia", "cebs": "cebsdb", "ptt": "ptt", "treadmill": "treadmill"}[ds])
    t0 = time.time()
    n_rec = a.n_records
    sel_info, skipped, rinfo = {}, {}, {}
    if ds == "treadmill":
        prov = fetch(ds, data_dir, ["test_measure.csv", "subject-info.csv"])
        df = pd.read_csv(os.path.join(data_dir, "test_measure.csv"))
        df["ID_test"] = df["ID_test"].astype(str)
        ids, sel_info = treadmill_select(df, n_rec)
        print(f"[treadmill] tests {sel_info['n_tests']}, qualifying {sel_info['n_qualifying']}, selected {sel_info['n_selected']}", flush=True)
        data = {}
        for tid in sorted(ids):  # string sort
            r = treadmill_prep(df[df.ID_test == tid])
            if isinstance(r, str):
                skipped[tid] = r
            else:
                data[tid] = r
        recs = sorted(data)
    else:
        recs, extra = list_records(ds, data_dir, n_rec)
        exts = {"fantasia": ("hea", "dat", "ecg"), "cebs": ("hea", "dat"), "ptt": ("hea", "dat", "atr")}[ds]
        prov = fetch(ds, data_dir, extra + [f"{r}.{e}" for r in recs for e in exts])
        data = {}
        with ProcessPoolExecutor(a.jobs) as ex:
            for rec, r in ex.map(_load_job, [(ds, data_dir, r) for r in recs]):
                if isinstance(r, str):
                    skipped[rec] = r
                    print(f"[{ds}] skip {rec}: {r}", flush=True)
                else:
                    data[rec] = r
        recs = sorted(data, key=_natkey if ds == "ptt" else None)
    for r in recs:
        rinfo[r] = data[r]["info"]
    N = len(recs)
    print(f"[{ds}] {N} records, K={K}, loaded in {time.time() - t0:.0f}s", flush=True)
    # cohort-mode params, once, from the within-subject systems
    t1 = time.time()
    vp = variant_params([[data[r]["x"], data[r]["y"]] for r in recs], fs, cfg["limit"], True,
                        seed=stable_seed("physio", ds))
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
        m = min(len(data[r]["x"]), len(data[nx]["y"]))
        jobs.append((r, "within", r, data[r]["x"], data[r]["y"], plist, K, stable_seed("physio", ds, r, "within"), fs, data[r]["ref"]))
        jobs.append((r, "cross", f"{r}>{nx}", data[r]["x"][:m], data[nx]["y"][:m], plist, K, stable_seed("physio", ds, r, "cross"), fs, np.nan))
    rows = []
    with ProcessPoolExecutor(a.jobs) as ex:
        for k, rr in enumerate(ex.map(pair_job, jobs)):
            rows += rr
            if (k + 1) % 10 == 0 or k + 1 == len(jobs):
                print(f"[{ds}] pairs {k + 1}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    rows = pd.DataFrame(rows)
    rows["group"] = rows.record.map({r: data[r]["group"] for r in recs})
    summ = summarize(ds, rows, prm, fs)
    wall = time.time() - t0
    os.makedirs(a.out, exist_ok=True)
    rows.to_csv(os.path.join(a.out, f"physio_{ds}_rows.csv"), index=False, float_format="%.6g")
    summ.to_csv(os.path.join(a.out, f"physio_{ds}_summary.csv"), index=False, float_format="%.6g")
    meta = {"dataset": ds, "git_head": git_head(), "command": " ".join(sys.argv), "wall_time_s": wall, "K": K,
            "fs": fs, "limit_s": cfg["limit"], "x": cfg["x"], "y": cfg["y"], "records": recs, "skipped": skipped,
            "selection": sel_info, "record_info": rinfo, "params": prm, "files": prov,
            "total_bytes": int(sum(prov.values())), "source": f"{BASE}/{cfg['db']}/", "bootstrap": BOOT,
            "null": "rotation of y; shifts shared across variants with equal params"}
    with open(os.path.join(a.out, f"physio_{ds}_meta.json"), "w") as f:
        json.dump(meta, f, indent=1, default=str)
    with pd.option_context("display.width", 250, "display.max_columns", 60, "display.float_format", "{:.3f}".format):
        print(f"\n=== {ds} summary ({N} records, K={K}, wall {wall:.0f}s, data {sum(prov.values()) / 1e6:.1f} MB) ===")
        print(summ.dropna(axis=1, how="all").T.to_string(header=False) if a.smoke else summ.to_string(index=False))
    return wall


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", default="fantasia,cebs,ptt,treadmill")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    ap.add_argument("--data-dir", default=DATA_ROOT)
    a = ap.parse_args()
    a.n_records = None
    if a.smoke:
        a.n_records = 4
        a.out = os.path.join(HERE, "results", "smoke")
    for ds in a.datasets.split(","):
        run_dataset(ds.strip(), a)


if __name__ == "__main__":
    main()
