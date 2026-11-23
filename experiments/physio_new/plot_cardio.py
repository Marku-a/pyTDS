"""Figure: ECG -> seismocardiogram (cebsdb) and pulse transit during exercise (pulse-transit-time-ppg); fixed TDS vs aTDS.

    python experiments/physio_new/plot_cardio.py <out_png>
Reads results/cebs.csv and results/ptt.csv only.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

R = Path(__file__).resolve().parent / "results"
COL = {"fixed": "#2a78d6", "atds": "#eb6834"}; MUTED = "#8a8a85"; INK = "#262624"
plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.titlesize": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.grid": True, "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "savefig.bbox": "tight",
                     "legend.frameon": False})
rng = np.random.default_rng(0)


def strip(ax, df, groups, title):
    xt, xl = [], []
    for g, (gname, sub) in enumerate(groups):
        for k, m in enumerate(("fixed", "atds")):
            x0 = g * 2.6 + k * 1.2
            for j, (is_true, col) in enumerate(((True, COL[m]), (False, MUTED))):
                v = sub[sub["true"] == is_true][f"{m}_score"].values
                xx = x0 + j * 0.5
                ax.scatter(xx + rng.uniform(-0.15, 0.15, v.size), v, s=5, lw=0, color=col, alpha=0.85)
                ax.plot([xx - 0.2, xx + 0.2], [np.median(v)] * 2, color=INK, lw=1.1)
            xt.append(x0 + 0.25); xl.append(("fixed\nTDS" if m == "fixed" else "aTDS") + (f"\n{gname}" if gname else ""))
    ax.set_xticks(xt, xl, fontsize=7); ax.set_ylabel("TDS score (%)"); ax.set_ylim(-3, 103)
    ax.set_title(title, loc="left")


c = pd.read_csv(R / "cebs.csv"); p = pd.read_csv(R / "ptt.csv")
for df in (c, p):
    df["true"] = df["true"].astype(str).str.lower() == "true"
fig, axes = plt.subplots(1, 3, figsize=(6.9, 2.5), gridspec_kw={"width_ratios": [0.8, 0.8, 1.6], "wspace": 0.5})
strip(axes[0], c, [("", c)], "(a) ECG → SCG")
ax = axes[1]
t = c[c["true"]]
for k, m in enumerate(("fixed", "atds")):
    ok = t[f"{m}_delay_s"].notna()
    e = ((t[f"{m}_delay_s"][ok] - t["ref_delay_s"][ok] + t["rr_s"][ok] / 2) % t["rr_s"][ok]) - t["rr_s"][ok] / 2
    e = (e * 1000).values
    ax.scatter(k + rng.uniform(-0.18, 0.18, e.size), e, s=6, lw=0, color=COL[m])
    ax.plot([k - 0.25, k + 0.25], [np.median(e)] * 2, color=INK, lw=1.1)
    ax.text(k, 205, f"{int((np.abs(e) <= 50).sum())}/{int(ok.sum())}", ha="center", fontsize=7, color=COL[m])
ax.axhspan(-50, 50, color="#e6e5e0", alpha=0.6, lw=0, zorder=0)
ax.set_xticks([0, 1], ["fixed\nTDS", "aTDS"], fontsize=7); ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("delay error (ms); band: ±50 ms"); ax.set_ylim(-260, 240)
ax.set_title("(b) delay error", loc="left")
strip(axes[2], p, [(a, p[p["activity"] == a]) for a in ("sit", "walk", "run")], "(c) ECG → finger pulse, exercise")
out = Path(sys.argv[1]); fig.savefig(out, dpi=200); print("wrote", out)
