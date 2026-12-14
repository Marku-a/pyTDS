"""
Experiment F of SPEC.md v1: other fields of science (SPEC section 2 rows other than sleep/physiology/synthetic).
physiological=False (published = pyTDS defaults in samples); limit_s from the SPEC table (None = no limit).

  python experiments/atds_v030/fields.py [--smoke] [--jobs 4] [--only hydro_hourly,...] [--out DIR]

Sign: pyTDS tau < 0 means x leads y; lead = -lag * dt (positive = x leads). Raw data are downloaded with curl to
/home/claude/data_atds/fields/ (outside the repo), untouched afterwards.
"""
import runutil  # noqa: F401  (sets thread env first)

import argparse
import hashlib
import io
import subprocess
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import detrend

from common import check_finite, params_row, stable_seed, variant_params
from runutil import REPO, pmap, shared_test, table, write_csv, write_meta

DATA = Path("/home/claude/data_atds/fields")
RAW = "https://raw.githubusercontent.com"
FILES = {
    "L0123003.rda": f"{RAW}/cran/airGR/master/data/L0123003.rda",
    "L0123001.rda": f"{RAW}/cran/airGR/master/data/L0123001.rda",
    "vic_elec.csv": f"{RAW}/vincentarelbundock/Rdatasets/master/csv/tsibbledata/vic_elec.csv",
    "pollution.csv": f"{RAW}/jbrownlee/Datasets/master/pollution.csv",
    "jena_climate_2009_2016.csv.zip": "https://storage.googleapis.com/tensorflow/tf-keras-datasets/jena_climate_2009_2016.csv.zip",
    "ONI_NINO34_1854-2022.txt": f"{RAW}/skeydan/nao/master/data/ONI_NINO34_1854-2022.txt",
    "LOTI.csv": f"{RAW}/vincentarelbundock/Rdatasets/master/csv/stevedata/LOTI.csv",
    "GAS_FURNACE.DAT": f"{RAW}/usnistgov/dataplot/master/lib/data/GAS_FURNACE.DAT",
    "wti-weekly.csv": f"{RAW}/datasets/oil-prices/main/data/wti-weekly.csv",
    "Retail.csv": f"{RAW}/mihirpat98/Gas-Price-Prediction-Time-Series/13bdd4671572326737b484b1570bec37b9921877/data_raw/Retail.csv",
}
FIELD_FILES = {"hydro_hourly": ["L0123003.rda"], "hydro_daily": ["L0123001.rda"], "energy": ["vic_elec.csv"],
               "air": ["pollution.csv"], "jena": ["jena_climate_2009_2016.csv.zip"],
               "climate": ["ONI_NINO34_1854-2022.txt", "LOTI.csv"], "furnace": ["GAS_FURNACE.DAT"],
               "wti_gasoline": ["wti-weekly.csv", "Retail.csv"],
               "energy_summer": ["vic_elec.csv"], "air_log": ["pollution.csv"], "eeg": []}
H, D, MONTH, WEEK = 3600.0, 86400.0, 365.25 / 12 * 86400, 7 * 86400.0
SEASON = 91 * D


def fetch(names):
    DATA.mkdir(parents=True, exist_ok=True)
    prov = {}
    for n in names:
        f = DATA / n
        if not f.exists() or f.stat().st_size == 0:
            subprocess.run(["curl", "-sSf", "--retry", "3", "-o", str(f), FILES[n]], check=True)
        prov[n] = {"url": FILES[n], "bytes": f.stat().st_size, "sha256": hashlib.sha256(f.read_bytes()).hexdigest()}
    return prov


# ── preprocessing: gaps <= 6 interpolated, else longest gap-free segment ────

def prepare(x, y, times, max_gap=6):
    x, y = np.asarray(x, float).copy(), np.asarray(y, float).copy()
    info = {"n_raw": len(x), "n_nan_raw": int(np.isnan(x).sum() + np.isnan(y).sum()), "n_interp": 0}
    for a in (x, y):
        bad = np.isnan(a)
        i, n = 0, len(a)
        while i < n:
            if bad[i]:
                j = i
                while j < n and bad[j]:
                    j += 1
                if j - i <= max_gap and i > 0 and j < n:  # interior short gap
                    a[i:j] = np.interp(np.arange(i, j), [i - 1, j], [a[i - 1], a[j]])
                    info["n_interp"] += j - i
                i = j
            else:
                i += 1
    ok = np.isfinite(x) & np.isfinite(y)
    best, bs, i, n = 0, 0, 0, len(ok)
    while i < n:
        if ok[i]:
            j = i
            while j < n and ok[j]:
                j += 1
            if j - i > best:
                best, bs = j - i, i
            i = j
        else:
            i += 1
    sl = slice(bs, bs + best)
    info.update({"n_used": best, "seg_start": str(times[bs]), "seg_end": str(times[bs + best - 1]),
                 "n_dropped": len(x) - best})
    return x[sl], y[sl], info


# ── loaders: -> dict(x, y, times, fs, unit, unit_s, lo, hi, limit_s, x_name, y_name, detrend) ────

def _read_rda(name):
    import pyreadr
    return pyreadr.read_r(str(DATA / name))["BasinObs"]


def load_hydro_hourly():
    d = _read_rda("L0123003.rda")
    return dict(x=d.P.values, y=d.Qmm.values, times=d.DatesR.values, fs=1 / H, unit="h", unit_s=H, lo=1, hi=24,
                limit_s=SEASON, x_name="P", y_name="Qmm")


def load_hydro_daily():
    d = _read_rda("L0123001.rda")
    return dict(x=d.P.values, y=d.Qmm.values, times=d.DatesR.values, fs=1 / D, unit="d", unit_s=D, lo=0, hi=3,
                limit_s=SEASON, x_name="P", y_name="Qmm")


def load_energy():
    d = pd.read_csv(DATA / "vic_elec.csv", parse_dates=["Time"]).sort_values("Time")
    d = d.set_index("Time").reindex(pd.date_range(d.Time.iloc[0], d.Time.iloc[-1], freq="30min"))
    return dict(x=d.Temperature.values, y=d.Demand.values, times=d.index.values, fs=1 / 1800, unit="h", unit_s=H,
                lo=0, hi=2, limit_s=SEASON, x_name="Temperature", y_name="Demand")


def load_air():
    d = pd.read_csv(DATA / "pollution.csv")
    t = pd.to_datetime(d[["year", "month", "day", "hour"]])
    return dict(x=d.Iws.values, y=d["pm2.5"].values, times=t.values, fs=1 / H, unit="h", unit_s=H, lo=0, hi=12,
                limit_s=SEASON, x_name="Iws", y_name="pm2.5")


def load_jena():
    with zipfile.ZipFile(DATA / "jena_climate_2009_2016.csv.zip") as z:
        d = pd.read_csv(io.BytesIO(z.read("jena_climate_2009_2016.csv")), usecols=["Date Time", "T (degC)", "rh (%)"])
    d.index = pd.to_datetime(d["Date Time"], format="%d.%m.%Y %H:%M:%S")
    h = d[["T (degC)", "rh (%)"]].resample("1h").mean()
    return dict(x=h["T (degC)"].values, y=h["rh (%)"].values, times=h.index.values, fs=1 / H, unit="h", unit_s=H,
                lo=-1, hi=1, limit_s=SEASON, x_name="T (degC)", y_name="rh (%)")


def load_climate():
    lines = (DATA / "ONI_NINO34_1854-2022.txt").read_text().splitlines()
    k = next(i for i, l in enumerate(lines) if l.split()[:1] == ["YEAR"])
    o = pd.read_csv(io.StringIO("\n".join(lines[k:])), sep=r"\s+")
    o["date"] = pd.to_datetime(dict(year=o.YEAR, month=o["MON/MMM"], day=1))
    o = o.set_index("date")["ONI"].where(lambda s: s > -90)
    g = pd.read_csv(DATA / "LOTI.csv", parse_dates=["date"]).set_index("date")["value"]
    c = pd.concat([o, g], axis=1, join="inner")
    c.columns = ["oni", "gistemp"]
    return dict(x=c.oni.values, y=c.gistemp.values, times=c.index.values, fs=1 / MONTH, unit="month", unit_s=MONTH,
                lo=1, hi=6, limit_s=None, x_name="ONI", y_name="GISTEMP", detrend=True)


def load_furnace():
    a = np.loadtxt(DATA / "GAS_FURNACE.DAT", skiprows=25)
    return dict(x=a[:, 0], y=a[:, 1], times=np.arange(len(a)), fs=1 / 9, unit="sample", unit_s=9.0, lo=2, hi=6,
                limit_s=None, x_name="gas rate", y_name="CO2")


def load_wti():
    w = pd.read_csv(DATA / "wti-weekly.csv", parse_dates=["Date"]).sort_values("Date")
    r = pd.read_csv(DATA / "Retail.csv", skiprows=2)
    r = pd.DataFrame({"Date": pd.to_datetime(r.iloc[:, 0]), "ret": r.iloc[:, 1]}).sort_values("Date")
    grid = pd.DataFrame({"Date": pd.date_range(r.Date.iloc[0], r.Date.iloc[-1], freq="7D")})
    tol = pd.Timedelta(days=3)
    g = pd.merge_asof(grid, r, on="Date", direction="nearest", tolerance=tol)
    g = pd.merge_asof(g, w.rename(columns={"Price": "wti"}), on="Date", direction="nearest", tolerance=tol)
    lg = lambda v: np.log(np.where(v > 0, v, np.nan))
    x, y = np.diff(lg(g.wti.values)), np.diff(lg(g.ret.values))
    return dict(x=x, y=y, times=g.Date.values[1:], fs=1 / WEEK, unit="week", unit_s=WEEK, lo=1, hi=2, limit_s=None,
                x_name="dlog WTI", y_name="dlog retail gasoline")


def load_energy_summer():
    """SPEC §6: as the explainer video. Summer only, weekly half-hour profile removed, summers concatenated."""
    d = pd.read_csv(DATA / "vic_elec.csv")
    t = pd.to_datetime(d.Time, utc=True).dt.tz_convert("Australia/Melbourne")
    df = pd.DataFrame({"T": d.Temperature.values, "D": d.Demand.values, "month": t.dt.month.values,
                       "wk": (t.dt.weekday.values >= 5).astype(int), "hh": t.dt.hour.values * 2 + t.dt.minute.values // 30})
    df = df[df.month.isin([12, 1, 2])].reset_index(drop=True)
    for c in ("T", "D"):
        df[c] = df[c] - df.groupby(["wk", "hh"])[c].transform("mean")
    times = pd.date_range("2000-01-01", periods=len(df), freq="30min").values  # concatenated: contiguous index
    return dict(x=df["T"].values, y=df["D"].values, times=times, fs=1 / 1800, unit="h", unit_s=H,
                lo=0, hi=2, limit_s=SEASON, x_name="Temperature (deseasonalised)", y_name="Demand (deseasonalised)")


def load_air_log():
    """SPEC §6: as the explainer video. log1p(PM2.5), all NaNs interpolated."""
    d = pd.read_csv(DATA / "pollution.csv")
    t = pd.to_datetime(d[["year", "month", "day", "hour"]])
    pm = d["pm2.5"].interpolate(limit_direction="both")
    return dict(x=d.Iws.values, y=np.log1p(pm.values), times=t.values, fs=1 / H, unit="h", unit_s=H, lo=0, hi=12,
                limit_s=SEASON, x_name="Iws", y_name="log1p pm2.5")


def load_eeg():
    """SPEC §6: benchmark delta/sigma EEG power pair, 1 Hz, sleep limit 120 s."""
    x = np.loadtxt(REPO / "data" / "data-delta.txt")[:, 1]
    y = np.loadtxt(REPO / "data" / "data-sigma.txt")[:, 1]
    times = pd.date_range("2000-01-01", periods=len(x), freq="1s").values
    return dict(x=x, y=y, times=times, fs=1.0, unit="s", unit_s=1.0, lo=-1, hi=1, limit_s=120.0,
                x_name="delta power", y_name="sigma power")


LOADERS = {"hydro_hourly": load_hydro_hourly, "hydro_daily": load_hydro_daily, "energy": load_energy,
           "air": load_air, "jena": load_jena, "climate": load_climate, "furnace": load_furnace,
           "wti_gasoline": load_wti, "energy_summer": load_energy_summer,
           "air_log": load_air_log, "eeg": load_eeg}


# ── one field ────────────────────────────────────────────────────────────────

def run_field(t):
    name, K_rot, K_ia, smoke = t
    F = LOADERS[name]()
    x, y, info = prepare(F["x"], F["y"], F["times"])
    if smoke:
        x, y = x[:2500], y[:2500]
    if F.get("detrend"):
        x, y = detrend(x), detrend(y)
    check_finite(x, y)
    fs, lim = F["fs"], F["limit_s"]
    t0 = time.time()
    vp = variant_params([[x, y]], fs=fs, limit_s=lim, physiological=False, seed=stable_seed("F", name))
    plist = {v: p for v, (p, _) in vp.items()}
    xl = plist["atds_nolimit"].max_lag
    rot = shared_test(x, y, plist, xl, K_rot, "rot", stable_seed("Frot", name))
    ia = shared_test(x, y, plist, xl, K_ia, "iaaft", stable_seed("Fia", name))
    cap = int(lim * fs) if lim is not None else None
    rows = []
    for v in rot:
        r, ri = rot[v], ia[v]
        lead_s = -r["lag"] / fs + 0.0
        lead_nat = lead_s / F["unit_s"]
        base = {"field": name, "x": F["x_name"], "y": F["y_name"], "variant": v, "n_samples": len(x),
                "n_windows": r["n_windows"], "score": r["score"], "chance95": r["chance95"],
                "chance_mean": r["chance_mean"], "p_rot": r["p"], "p_iaaft": ri["p"], "K_rot": K_rot,
                "K_iaaft": K_ia, "detected": bool(r["p"] < 0.05), "detected_iaaft": bool(ri["p"] < 0.05),
                "lag_samples": r["lag"], "lead": lead_nat, "lead_unit": F["unit"], "lead_s": lead_s,
                "known_lo": F["lo"], "known_hi": F["hi"],
                "lag_correct": bool(np.isfinite(lead_nat) and F["lo"] - 1e-9 <= lead_nat <= F["hi"] + 1e-9),
                "limit_s": lim, "limit_samples": cap, "fs_hz": fs,
                "xcorr_max_lag": xl if v == "xcorr" else ""}
        if v != "xcorr":
            base.update(params_row(plist[v], fs))
            base["window_unit"] = plist[v].window / fs / F["unit_s"]
            base["window_capped"] = bool(v == "atds_limit" and plist["atds_limit"].window < plist["atds_nolimit"].window)
        base.update({f"prep_{k}": val for k, val in info.items()})
        rows.append(base)
    return rows, time.time() - t0


COLS = ["field", "variant", "score", "chance95", "p_rot", "p_iaaft", "detected", "lead", "lead_unit", "lag_correct",
        "window", "max_lag", "tolerance", "window_capped"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO / "experiments/atds_v030/results"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    out = Path(a.out) / ("smoke" if a.smoke else "")
    only = [s for s in a.only.split(",") if s] or list(LOADERS)
    t0 = time.time()
    prov = fetch(sorted({f for n in only for f in FIELD_FILES[n]}))
    K_rot, K_ia = (9, 9) if a.smoke else (199, 99)
    res = pmap(run_field, [(n, K_rot, K_ia, a.smoke) for n in only], a.jobs)
    rows = [r for rs, _ in res for r in rs]
    write_csv(out / "fields.csv", rows)
    write_meta(out / "fields_meta.json", t0, {
        "experiment": "F", "smoke": a.smoke, "fields": only, "K_rot": K_rot, "K_iaaft": K_ia, "physiological": False,
        "seeds": "variant_params seed stable_seed(F,field); nulls stable_seed(Frot|Fia,field)",
        "xcorr_baseline": "max |circular xcorr| within atds_nolimit max_lag; same nulls",
        "field_time_s": {n: round(s, 1) for n, (_, s) in zip(only, res)}, "provenance": prov,
        "preprocessing": "gaps<=6 interpolated, else longest gap-free segment; climate: linear detrend; "
                         "wti: weekly dlog price, weeks aligned within 3 days"})
    table(rows, COLS, "F fields")


if __name__ == "__main__":
    main()
