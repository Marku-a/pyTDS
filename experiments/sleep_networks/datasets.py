"""Loaders: raw PSG -> 1-Hz network signals + per-second stages (0 W, 1 LS, 2 DS, 3 REM, -1 other).

Every loader returns a dict with
    X       (T, N) float32, 1 Hz, columns = NAMES[dataset]
    stages  (T,) int8
    events  (T,) bool  -- second inside a scored respiratory event (apnea/hypopnea), if available
    meta    dict (subject id, crop, HR coverage, covariates if known)

Datasets
--------
sleepedf : PhysioNet Sleep-EDF Expanded, sleep-cassette (open). EEG Fpz-Cz, Pz-Oz; EOG; chin EMG
           (1-Hz envelope); oro-nasal breathing (1 Hz). No ECG.  13 nodes.
ucddb    : PhysioNet St. Vincent's / UCD Sleep Apnea Database (open). EEG C3-A2, C4-A1; left EOG;
           chin EMG; ECG -> HR; rib-cage belt.  14 nodes.
shhs     : NSRR Sleep Heart Health Study (needs an NSRR data-access token; not run here).
           EEG C4-A1 ("EEG"), C3-A2 ("EEG(sec)"); EOG(L); chin EMG; ECG -> HR; THOR RES.  14 nodes,
           same as ucddb.
cinc2018 : PhysioNet/CinC Challenge 2018 "You Snooze You Win" (open; MGH sleep clinic, training set with
           scored stages, apneas/hypopneas and arousals; age and sex in age-sex.csv). EEG C3-M2, C4-M1; E1-M2;
           chin EMG; ECG -> HR; chest belt.  14 nodes, same as shhs. Open stand-in for SHHS.
"""
from __future__ import annotations

import os
import re
import xml.etree.ElementTree as ET

import numpy as np

import features as F

BAND_NAMES = [b for b, _, _ in F.BANDS]
NAMES = {
    "sleepedf": [f"Fpz_{b}" for b in BAND_NAMES] + [f"Pz_{b}" for b in BAND_NAMES] + ["EOG", "Chin", "Resp"],
    "ucddb": [f"C3_{b}" for b in BAND_NAMES] + [f"C4_{b}" for b in BAND_NAMES] + ["EOG", "Chin", "HR", "Resp"],
    "shhs": [f"C3_{b}" for b in BAND_NAMES] + [f"C4_{b}" for b in BAND_NAMES] + ["EOG", "Chin", "HR", "Resp"],
    "cinc2018": [f"C3_{b}" for b in BAND_NAMES] + [f"C4_{b}" for b in BAND_NAMES] + ["EOG", "Chin", "HR", "Resp"],
    # Bashan et al. 2012 (NComm) cohort as prepared in the MSc project (prepare_ncom.py); column order of
    # All_data_clean.mat. One EEG channel (5 band powers), as in the 10-node network of the paper.
    "ncom": ["HR", "Resp", "Chin", "Leg", "Eye", "EEG_delta", "EEG_theta", "EEG_alpha", "EEG_sigma", "EEG_beta"],
}


def _edf_signals(path: str, wanted: dict[str, list[str]]) -> dict[str, tuple[np.ndarray, float]]:
    """Read selected EDF channels at native rate: {key: (signal, fs)}; wanted = {key: [label aliases]}."""
    import pyedflib
    f = pyedflib.EdfReader(path)
    try:
        labels = [l.strip() for l in f.getSignalLabels()]
        out = {}
        for key, aliases in wanted.items():
            idx = next((labels.index(a) for a in aliases if a in labels), None)
            if idx is None:
                low = [l.lower() for l in labels]
                idx = next((low.index(a.lower()) for a in aliases if a.lower() in low), None)
            if idx is None:
                raise KeyError(f"{path}: none of {aliases} in {labels}")
            out[key] = (f.readSignal(idx).astype(float), float(f.getSampleFrequency(idx)))
        return out
    finally:
        f.close()


def _assemble(name: str, parts: list[np.ndarray], stages: np.ndarray, events=None, meta=None):
    n = min([len(p) for p in parts] + [len(stages)])
    X = np.column_stack([F.interp_nan(p[:n]) for p in parts]).astype(np.float32)
    st = stages[:n].astype(np.int8)
    ev = np.zeros(n, bool) if events is None else events[:n]
    X, st, ev, crop = F.crop_to_sleep(X, st, ev)
    meta = dict(meta or {})
    meta["crop_seconds"] = [int(crop[0]), int(crop[1])]
    assert X.shape[1] == len(NAMES[name])
    return {"X": X, "stages": st, "events": ev, "meta": meta}


# ── Sleep-EDF Expanded (sleep cassette) ──────────────────────────────────────

SLEEPEDF_STAGE = {"Sleep stage W": 0, "Sleep stage 1": 1, "Sleep stage 2": 1, "Sleep stage 3": 2,
                  "Sleep stage 4": 2, "Sleep stage R": 3}


def load_sleepedf(psg: str, hyp: str, meta=None) -> dict:
    import pyedflib
    sig = _edf_signals(psg, {"fpz": ["EEG Fpz-Cz"], "pz": ["EEG Pz-Oz"], "eog": ["EOG horizontal"],
                             "emg": ["EMG submental"], "resp": ["Resp oro-nasal"]})
    h = pyedflib.EdfReader(hyp)
    on, du, de = h.readAnnotations()
    h.close()
    n_sec = int(len(sig["fpz"][0]) / sig["fpz"][1])
    st = np.full(n_sec, -1, dtype=np.int8)
    for o, d, s in zip(on, du, de):
        c = SLEEPEDF_STAGE.get(str(s).strip(), -1)
        st[int(round(o)):int(round(o + d))] = c
    parts = list(F.eeg_bands(*sig["fpz"])) + list(F.eeg_bands(*sig["pz"]))
    parts += [F.amplitude(*sig["eog"])]
    emg, fs_emg = sig["emg"]
    parts += [F.envelope_1hz(emg) if fs_emg <= 1.0 else F.amplitude(emg, fs_emg, highpass=10)]
    parts += [F.resp_amplitude(*sig["resp"])]
    return _assemble("sleepedf", parts, st, meta=meta)


# ── UCDDB ────────────────────────────────────────────────────────────────────

UCDDB_STAGE = {0: 0, 1: 3, 2: 1, 3: 1, 4: 2, 5: 2}  # 6 artifact, 7 indeterminate -> -1


def _read_edf_raw(path: str, keys: list[str]) -> dict[str, tuple[np.ndarray, float]]:
    """Minimal EDF reader tolerant of a wrong record count in the header (some UCDDB files)."""
    with open(path, "rb") as f:
        h = f.read(256)
        ns = int(h[252:256])
        dur = float(h[244:252])
        hh = f.read(256 * ns)

        def fld(off, w):
            return [hh[off * ns + i * w: off * ns + (i + 1) * w].decode(errors="ignore").strip() for i in range(ns)]
        label = fld(0, 16)
        pmin, pmax = fld(104, 8), fld(112, 8)
        dmin, dmax = fld(120, 8), fld(128, 8)
        nsamp = [int(v) for v in fld(216, 8)]
        raw = np.fromfile(f, dtype="<i2")
    per = sum(nsamp)
    nrec = len(raw) // per
    raw = raw[: nrec * per].reshape(nrec, per)
    out = {}
    for k in keys:
        i = label.index(k)
        o = sum(nsamp[:i])
        d = raw[:, o:o + nsamp[i]].reshape(-1).astype(float)
        g = (float(pmax[i]) - float(pmin[i])) / (float(dmax[i]) - float(dmin[i]))
        out[k] = ((d - float(dmin[i])) * g + float(pmin[i]), nsamp[i] / dur)
    return out


def _ucddb_events(path: str, t0: int, n_sec: int) -> np.ndarray:
    ev = np.zeros(n_sec, bool)
    for line in open(path, errors="ignore"):
        m = re.match(r"^\s*(\d\d):(\d\d):(\d\d)\s+((?:APNEA|HYP)-\S+)\s+(?:[A-Za-z]\S*\s+)?(\d+(?:\.\d+)?)", line)
        if not m:
            continue
        t = (int(m[1]) * 3600 + int(m[2]) * 60 + int(m[3]) - t0) % 86400
        ev[t:min(n_sec, t + int(round(float(m[5]))))] = True
    return ev


def load_ucddb(rec: str, stage_txt: str, respevt: str, meta=None) -> dict:
    keys = ["C3A2", "C4A1", "Lefteye", "EMG", "ECG", "ribcage"]
    sig = _read_edf_raw(rec, keys)
    with open(rec, "rb") as f:
        start = f.read(256)[176:184].decode().strip()
    hms = [int(v) for v in start.split(".")]
    t0 = hms[0] * 3600 + hms[1] * 60 + hms[2]
    n_sec = int(len(sig["C3A2"][0]) / sig["C3A2"][1])
    codes = [int(l) for l in open(stage_txt).read().split()]
    st = F.epochs_to_seconds([UCDDB_STAGE.get(c, -1) for c in codes], n_sec)
    parts = list(F.eeg_bands(*sig["C3A2"])) + list(F.eeg_bands(*sig["C4A1"]))
    parts += [F.amplitude(*sig["Lefteye"]), F.amplitude(*sig["EMG"], highpass=10)]
    hr, cov = F.heart_rate(*sig["ECG"], n_sec=n_sec)
    parts += [hr, F.resp_amplitude(*sig["ribcage"])]
    meta = dict(meta or {})
    meta["hr_coverage"] = cov
    return _assemble("ucddb", parts, st, _ucddb_events(respevt, t0, n_sec), meta)


# ── SHHS (NSRR) ──────────────────────────────────────────────────────────────

SHHS_STAGE = {"0": 0, "1": 1, "2": 1, "3": 2, "4": 2, "5": 3}
SHHS_CHANNELS = {
    "c4": ["EEG", "EEG1", "EEG 1"],
    "c3": ["EEG(sec)", "EEG(SEC)", "EEG2", "EEG 2", "EEG sec", "EEG(sec)"],
    "eog": ["EOG(L)", "EOGL", "EOG L"],
    "emg": ["EMG", "EMG1"],
    "ecg": ["ECG", "ECG1"],
    "resp": ["THOR RES", "THOR RES.", "Thor", "THOR"],
}


def _nsrr_xml(path: str, n_sec: int) -> tuple[np.ndarray, np.ndarray]:
    """NSRR XML (…-nsrr.xml): per-second stages and a respiratory-event mask."""
    root = ET.parse(path).getroot()
    st = np.full(n_sec, -1, dtype=np.int8)
    ev = np.zeros(n_sec, bool)
    for e in root.iter("ScoredEvent"):
        typ = (e.findtext("EventType") or "")
        con = (e.findtext("EventConcept") or "")
        a = float(e.findtext("Start") or 0)
        d = float(e.findtext("Duration") or 0)
        i0, i1 = int(round(a)), min(n_sec, int(round(a + d)))
        if typ.startswith("Stages"):
            code = con.split("|")[-1].strip()
            st[i0:i1] = SHHS_STAGE.get(code, -1)
        elif typ.startswith("Respiratory") and re.search(r"apnea|hypopnea", con, re.I):
            ev[i0:i1] = True
    return st, ev


def load_shhs(edf: str, xml: str, meta=None) -> dict:
    sig = _edf_signals(edf, SHHS_CHANNELS)
    n_sec = int(len(sig["c4"][0]) / sig["c4"][1])
    st, ev = _nsrr_xml(xml, n_sec)
    parts = list(F.eeg_bands(*sig["c3"])) + list(F.eeg_bands(*sig["c4"]))
    parts += [F.amplitude(*sig["eog"]), F.amplitude(*sig["emg"], highpass=10)]
    hr, cov = F.heart_rate(*sig["ecg"], n_sec=n_sec)
    parts += [hr, F.resp_amplitude(*sig["resp"])]
    meta = dict(meta or {})
    meta["hr_coverage"] = cov
    return _assemble("shhs", parts, st, ev, meta)


# ── PhysioNet/CinC Challenge 2018 ────────────────────────────────────────────

CINC_STAGE = {"W": 0, "N1": 1, "N2": 1, "N3": 2, "R": 3}
CINC_RESP = re.compile(r"^resp_(centralapnea|obstructiveapnea|mixedapnea|hypopnea)$")
CINC_CHANNELS = {"c3": "C3-M2", "c4": "C4-M1", "eog": "E1-M2", "emg": "Chin1-Chin2", "ecg": "ECG", "resp": "CHEST"}


def cinc_annotations(base: str, n_sec: int, fs: float) -> tuple[np.ndarray, np.ndarray, int]:
    """<base>.arousal: per-second stages, respiratory-event mask and the number of apneas + hypopneas.

    Stage labels (W, N1, N2, N3, R; anything else -> -1) mark stage changes; '(name' / 'name)' mark the start
    and end of an event. Seconds before the first stage label are -1."""
    import wfdb
    a = wfdb.rdann(base, "arousal")
    st = np.full(n_sec, -1, dtype=np.int8)
    ev = np.zeros(n_sec, bool)
    cur, t_cur, opened, n_ev = -1, 0, {}, 0
    for smp, lab in zip(a.sample, a.aux_note):
        t = min(n_sec, int(smp // fs))
        lab = lab.strip()
        if lab.startswith("("):
            opened[lab[1:]] = t
        elif lab.endswith(")"):
            t0 = opened.pop(lab[:-1], None)
            if t0 is not None and CINC_RESP.match(lab[:-1]):
                ev[t0:max(t0 + 1, t)] = True
                n_ev += 1
        else:
            st[t_cur:t] = cur
            cur, t_cur = CINC_STAGE.get(lab, -1), t
    st[t_cur:] = cur
    return st, ev, n_ev


def load_cinc2018(base: str, meta=None) -> dict:
    """base = path without extension (…/tr03-0005/tr03-0005); needs .hea, .mat and .arousal."""
    import wfdb
    rec = wfdb.rdrecord(base, channel_names=list(CINC_CHANNELS.values()))
    fs = float(rec.fs)
    sig = {k: (rec.p_signal[:, rec.sig_name.index(v)].astype(float), fs) for k, v in CINC_CHANNELS.items()}
    n_sec = int(rec.sig_len / fs)
    st, ev, n_ev = cinc_annotations(base, n_sec, fs)
    parts = list(F.eeg_bands(*sig["c3"])) + list(F.eeg_bands(*sig["c4"]))
    parts += [F.amplitude(*sig["eog"]), F.amplitude(*sig["emg"], highpass=10)]
    hr, cov = F.heart_rate(*sig["ecg"], n_sec=n_sec)
    parts += [hr, F.resp_amplitude(*sig["resp"])]
    meta = dict(meta or {})
    meta["hr_coverage"] = cov
    sleep_h = float((st >= 1).sum()) / 3600
    meta["n_resp_events"] = n_ev
    meta["ahi"] = n_ev / sleep_h if sleep_h > 0 else None
    return _assemble("cinc2018", parts, st, ev, meta)


def save(d: dict, path: str) -> None:
    import json
    np.savez_compressed(path, X=d["X"], stages=d["stages"], events=d["events"], meta=json.dumps(d["meta"]))


def load_cached(path: str) -> dict:
    import json
    z = np.load(path)
    valid = z["valid"].astype(bool) if "valid" in z.files else np.ones(len(z["stages"]), bool)
    return {"X": z["X"].astype(float), "stages": z["stages"].astype(int), "events": z["events"],
            "valid": valid, "meta": json.loads(str(z["meta"]))}
