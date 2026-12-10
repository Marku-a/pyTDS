"""Rebuild experiments/adaptive/data_fields/*.csv (not committed in the old branch; recipe = MANIFEST.json notes)
from the raw downloads in /home/user/data_atds/fields (same source URLs as the manifest)."""
import io, sys, zipfile
from pathlib import Path
import numpy as np, pandas as pd, pyreadr

RAW = Path("/home/user/data_atds/fields")
OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)

a = np.loadtxt(RAW / "GAS_FURNACE.DAT", skiprows=25)
pd.DataFrame({"gas_rate": a[:, 0], "co2_pct": a[:, 1]}).to_csv(OUT / "engineering_gas_furnace.csv", index=False)

lines = (RAW / "ONI_NINO34_1854-2022.txt").read_text().splitlines()
k = next(i for i, l in enumerate(lines) if l.split()[:1] == ["YEAR"])
o = pd.read_csv(io.StringIO("\n".join(lines[k:])), sep=r"\s+")
o["date"] = pd.to_datetime(dict(year=o.YEAR, month=o["MON/MMM"], day=1))
o = o.set_index("date")["NINO34_ANOM"].where(lambda s: s > -90)
g = pd.read_csv(RAW / "LOTI.csv", parse_dates=["date"]).set_index("date")["value"]
c = pd.concat([o, g], axis=1, join="inner")
c.columns = ["NINO34_ANOM", "gistemp_loti"]
c.reset_index().to_csv(OUT / "climate_nino34_gistemp.csv", index=False)

for rda, name in (("L0123003", "hydrology_airgr_L0123003_hourly.csv"), ("L0123001", "hydrology_airgr_L0123001_daily.csv")):
    d = pyreadr.read_r(str(RAW / f"{rda}.rda"))["BasinObs"]
    pd.DataFrame({"datetime": d.DatesR.values, "precip_mm": d.P.values, "temp_c": d["T"].values,
                  "pet_mm": d.E.values, "q_ls": d.Qls.values, "q_mm": d.Qmm.values}).to_csv(OUT / name, index=False)

pd.read_csv(RAW / "vic_elec.csv").to_csv(OUT / "energy_vic_elec.csv", index=False)
pd.read_csv(RAW / "pollution.csv").to_csv(OUT / "atmosphere_beijing_pm25.csv", index=False)

with zipfile.ZipFile(RAW / "jena_climate_2009_2016.csv.zip") as z:
    j = pd.read_csv(io.BytesIO(z.read("jena_climate_2009_2016.csv")))
j.iloc[5::6].to_csv(OUT / "weather_jena_climate_hourly.csv", index=False)

w = pd.read_csv(RAW / "wti-weekly.csv", parse_dates=["Date"]).sort_values("Date")
r = pd.read_csv(RAW / "Retail.csv", skiprows=2)
r = pd.DataFrame({"Date": pd.to_datetime(r.iloc[:, 0]), "retail_gasoline_usd_gal": r.iloc[:, 1]}).sort_values("Date")
m = pd.merge_asof(r, w.rename(columns={"Price": "wti_usd_bbl"}), on="Date", direction="backward")
m[["Date", "wti_usd_bbl", "retail_gasoline_usd_gal"]].to_csv(OUT / "economics_wti_vs_us_retail_gasoline_weekly.csv", index=False)
for f in sorted(OUT.glob("*.csv")):
    print(f.name, len(pd.read_csv(f)))
