"""Figures for the aTDS paper draft (v0.3.0, episode rule "any") from experiments/atds_v030/results.

python experiments/atds_v030/make_figures.py --out DIR
Field delay traces recompute tau per window from the cached public data with the parameters in fields.csv.
The sleep figure takes its numbers from /mnt/project-files/ncom_mission1 (passed with --ncom; not in the repo).
"""
import argparse
import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
RES = HERE / "results"

from pyTDS.core import stable_label, time_delay_interaction  # noqa: E402
from pyTDS.params import TDSParams  # noqa: E402

C = {"published": "#7f7f7f", "rescaled": "#9467bd", "atds": "#1f77b4", "xcorr": "#ff7f0e", "win_only": "#2ca02c"}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out / f"{name}.pdf")
    fig.savefig(out / f"{name}.png", dpi=200)
    plt.close(fig)


# ── Part I: simulations ─────────────────────────────────────────────────────
def fig_slowdown(out):
    d = pd.read_csv(RES / "S1_slowdown.csv")
    fig, ax = plt.subplots(1, 2, figsize=(7, 2.6))
    for v, lab, col in [("published", "published", C["published"]), ("rescaled", "rescaled", C["rescaled"]),
                        ("win_only", "window only", C["win_only"]), ("atds_nolimit", "aTDS", C["atds"]),
                        ("xcorr", "whole-record xcorr", C["xcorr"])]:
        g = d[d.variant == v].sort_values("r")
        ax[0].errorbar(g.r, g.auc, yerr=[g.auc - g.auc_lo, g.auc_hi - g.auc], marker="o", ms=3, capsize=2,
                       label=lab, color=col)
        ax[1].plot(g.r, 100 * g.delay_hit, marker="o", ms=3, color=col, label=lab)
    for a in ax:
        a.set_xscale("log", base=2)
        a.set_xticks([1, 2, 4, 8, 16], ["1", "2", "4", "8", "16"])
        a.set_xlabel("slow-down factor $r$")
    ax[0].set_ylabel("AUC coupled vs uncoupled")
    ax[0].axhline(0.5, ls=":", c="k", lw=0.7)
    ax[1].set_ylabel("coupled pairs with true delay (%)")
    ax[0].legend(fontsize=6.5, frameon=False)
    save(fig, out, "fig_slowdown")


def fig_designs(out):
    rows = []
    def add(lab, f, key, val):
        d = pd.read_csv(RES / f)
        d = d[d[key] == val]
        rows.append((lab, {v: float(d[d.variant == v].auc.iloc[0]) for v in
                           ("published", "rescaled", "atds_nolimit", "xcorr")}))
    add("fGn $H$=0.9", "S7_fgn.csv", "H", 0.9)
    add("rhythm, $d$=8", "S8_rhythm.csv", "d", 8)
    add("rhythm, $d$=30", "S8_rhythm.csv", "d", 30)
    add("mixed, slow pair", "S9_mixed.csv", "pair", "slow")
    add("Rulkov, $d$=8", "S3_rulkov.csv", "delay", 8)
    add("Rulkov, $d$=16", "S3_rulkov.csv", "delay", 16)
    add("Rulkov, $d$=32", "S3_rulkov.csv", "delay", 32)
    add("memory changes", "S11_memory.csv", "part", "all")
    fig, ax = plt.subplots(figsize=(7, 2.6))
    w = 0.2
    x = np.arange(len(rows))
    for k, (v, lab) in enumerate([("published", "published"), ("rescaled", "rescaled"), ("atds_nolimit", "aTDS"),
                                  ("xcorr", "whole-record xcorr")]):
        ax.bar(x + (k - 1.5) * w, [r[1][v] for r in rows], w, label=lab,
               color=C["atds" if v == "atds_nolimit" else v])
    ax.axhline(0.5, ls=":", c="k", lw=0.7)
    ax.set_xticks(x, [r[0] for r in rows], rotation=20, ha="right")
    ax.set_ylabel("AUC")
    ax.legend(fontsize=6.5, frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    save(fig, out, "fig_designs")


def fig_fpr(out):
    d = pd.read_csv(RES / "S2_fpr.csv")
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    for v, lab in [("published", "published"), ("rescaled", "rescaled"), ("atds_nolimit", "aTDS"), ("xcorr", "xcorr")]:
        g = d[d.variant == v].sort_values("phi")
        ax.plot(range(len(g)), g.fpr_rot, marker="o", ms=3, label=lab, color=C["atds" if v == "atds_nolimit" else v])
    ax.axhline(0.05, ls=":", c="k", lw=0.7)
    ax.set_xticks(range(5), ["0.5", "0.9", "0.99", "0.995", "0.999"])
    ax.set_xlabel("AR(1) coefficient $\\phi$ (no coupling)")
    ax.set_ylabel("false-positive rate (rotation)")
    ax.legend(fontsize=6.5, frameon=False)
    save(fig, out, "fig_fpr")


def fig_example(out):
    """One coupled AR(1) pair (tau_c 8, delay 20, c 0.6) under published params and aTDS set on a training pair."""
    import pyTDS
    from pyTDS.params import TDSParams as P
    def pair(seed, T=30000, tc=8, d=20, c=0.6):
        rng = np.random.default_rng(seed)
        ph = np.exp(-1 / tc)
        def ar():
            e = rng.standard_normal(T + d + 500)
            z = np.zeros_like(e)
            for i in range(1, len(z)):
                z[i] = ph * z[i - 1] + e[i]
            return (z - z.mean()) / z.std()
        x, n = ar(), ar()
        y = c * np.roll(x, d) + np.sqrt(1 - c * c) * n
        return x[500 + d:], y[500 + d:]
    xt, yt = pair(1)
    pa, info = pyTDS.adaptive_params(np.column_stack([xt, yt]), base=P(stability_anchor="any"), return_info=True)
    x, y = pair(2)
    fig, ax = plt.subplots(1, 2, figsize=(7, 2.4), sharey=True)
    for a, (p, lab, col) in zip(ax, [(P(stability_anchor="any"), "published (60 / 30 / $\\pm$30 / $\\pm$1)", C["published"]),
                                     (pa, f"aTDS ({pa.window} / {pa.overlap} / $\\pm${pa.max_lag} / $\\pm${pa.tolerance})", C["atds"])]):
        tau, _, _ = time_delay_interaction(x, y, p)
        lbl = stable_label(tau, p)
        tc_ = np.arange(len(tau)) * p.overlap + p.window / 2
        m = tc_ < 12000
        a.scatter(tc_[m & (lbl == 0)], tau[m & (lbl == 0)], s=4, color="#cccccc")
        a.scatter(tc_[m & (lbl == 1)], tau[m & (lbl == 1)], s=5, color=col)
        a.axhline(-20, ls="--", c="k", lw=0.7)
        from pyTDS.core import tds_score
        a.set_title(f"{lab}: score {tds_score(lbl, p):.1f} %", fontsize=7)
        a.set_xlabel("sample")
    ax[0].set_ylabel("$\\tau_0$ per window (samples)")
    save(fig, out, "fig_example")
    return pa


def fig_window(out):
    """Independent samples per window, L/B, for the published 60 samples and the aTDS window, against tau_c."""
    from pyTDS.adaptive import bartlett_factor
    tcs = [1, 2, 4, 8, 16, 32, 64]
    rng = np.random.default_rng(0)
    B = []
    for tc in tcs:
        ph = np.exp(-1 / tc)
        bs = []
        for _ in range(5):
            e = rng.standard_normal(30000)
            z = np.zeros_like(e)
            for i in range(1, len(z)):
                z[i] = ph * z[i - 1] + e[i]
            bs.append(bartlett_factor(z))
        B.append(np.median(bs))
    B = np.array(B)
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    ax.plot(tcs, 60 / B, marker="o", ms=3, color=C["published"], label="published window (60)")
    ax.plot(tcs, np.maximum(61, np.round(30 * B)) / B, marker="o", ms=3, color=C["atds"], label="aTDS window (30$B$)")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xlabel("correlation time $\\tau_c$ (samples)")
    ax.set_ylabel("independent samples per window")
    ax.legend(fontsize=6.5, frameon=False)
    save(fig, out, "fig_window")
    return dict(zip(tcs, B.round(2).tolist()))


# ── Part II: sleep (numbers from ncom_mission1 REPORT tables; file passed in) ──
def fig_sleep(out, ncom):
    if not ncom:
        return
    j = json.loads(Path(ncom).read_text())
    stages = ["Wake", "Light", "Deep", "REM"]
    pub, atd = j["links_published"], j["links_atds120"]
    fig, ax = plt.subplots(1, 2, figsize=(7, 2.6))
    x = np.arange(4)
    ax[0].bar(x - 0.2, pub, 0.4, color=C["published"], label="published (60 s)")
    ax[0].bar(x + 0.2, atd, 0.4, color=C["atds"], label="aTDS ($W_{max}$ = 120 s)")
    ax[0].set_xticks(x, stages)
    ax[0].set_ylabel("significant links (of 45)")
    ax[0].legend(fontsize=6.5, frameon=False)
    lim = j["limit_sweep"]
    xs = np.arange(len(lim["labels"]))
    for key, lab in [("LS-DS", "LS$-$DS"), ("W-DS", "W$-$DS"), ("REM-DS", "REM$-$DS"), ("LS-REM", "LS$-$REM")]:
        ax[1].plot(xs, lim[key], marker="o", ms=3, label=lab)
    ax[1].set_xticks(xs, lim["labels"])
    ax[1].set_xlabel("window limit $W_{max}$")
    ax[1].set_ylabel("stage contrast $d_z$ (significant links)")
    ax[1].legend(fontsize=6.5, frameon=False)
    save(fig, out, "fig_sleep")


# ── Part II: physiology ───────────────────────────────────────────────────────
PHYSIO = [("fantasia", "Fantasia: resp $\\to$ HR"), ("cebs", "CEBS: ECG $\\to$ SCG"), ("ptt", "PTT: ECG $\\to$ PPG"),
          ("treadmill", "Treadmill: speed $\\to$ HR"), ("gait_lr", "Gait: left $\\to$ right"),
          ("gait_heeltoe", "Gait: heel $\\to$ toe"), ("cves_abp", "CVES: ABP $\\to$ CBFV"),
          ("cves_co2", "CVES: CO$_2$ $\\to$ CBFV"), ("prcp", "prcp: SBP $\\to$ RR"),
          ("apnea", "UCDDB: breathing $\\to$ SpO$_2$")]


def atds_variant(df):
    return "atds_limit" if "atds_limit" in set(df.variant) else "atds_nolimit"


def fig_physio_scores(out):
    fig, axs = plt.subplots(2, 5, figsize=(7.2, 3.8), sharey=False)
    rng = np.random.default_rng(0)
    for ax, (ds, title) in zip(axs.ravel(), PHYSIO):
        d = pd.read_csv(RES / f"physio_{ds}_rows.csv")
        av = atds_variant(d)
        for k, (v, col) in enumerate([("published", C["published"]), (av, C["atds"])]):
            for t, off, mk in [("within", -0.18, "o"), ("cross", 0.18, "x")]:
                s = d[(d.variant == v) & (d.test == t)].score.to_numpy()
                ax.scatter(k + off + rng.uniform(-0.07, 0.07, len(s)), s, s=4, marker=mk, color=col,
                           alpha=0.6, lw=0.6)
        ax.set_xticks([0, 1], ["publ.", "aTDS"])
        ax.set_title(title, fontsize=6.5)
        ax.set_ylim(-3, 103)
    axs[0, 0].set_ylabel("TDS score (%)")
    axs[1, 0].set_ylabel("TDS score (%)")
    fig.text(0.5, 0.005, "dots: same subject (coupled); crosses: different subjects (control)", ha="center",
             fontsize=6.5)
    save(fig, out, "fig_physio_scores")


def fig_physio_forest(out):
    v = pd.read_csv(RES / "verdict_physio.csv")
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    labs = []
    for i, (ds, title) in enumerate(PHYSIO):
        g = v[v.dataset == ds]
        g = g[g.variant == ("atds_limit" if "atds_limit" in set(g.variant) else "atds_nolimit")].iloc[0]
        ax.errorbar(g.d_published, i, xerr=[[g.d_published - g.d_published_lo], [g.d_published_hi - g.d_published]],
                    fmt="o", ms=3, color=C["atds"], capsize=2)
        labs.append(title)
    ax.axvline(0, c="k", lw=0.7)
    ax.set_yticks(range(len(labs)), labs, fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("AUC difference aTDS $-$ published (95 % CI)")
    save(fig, out, "fig_physio_forest")


# ── Part II: fields ───────────────────────────────────────────────────────────
FIELD_TITLES = {"hydro_hourly": "Rainfall $\\to$ river flow, hourly", "hydro_daily": "Rainfall $\\to$ river flow, daily",
                "energy": "Temperature $\\to$ electricity demand", "air": "Wind speed $\\to$ PM2.5",
                "jena": "Temperature and humidity (Jena)", "climate": "ENSO $\\to$ global temperature",
                "furnace": "Gas furnace: input $\\to$ CO$_2$", "wti_gasoline": "Crude oil $\\to$ gasoline price"}


NICE = {"hydro_hourly": ("rainfall", "river flow"), "hydro_daily": ("rainfall", "river flow"),
        "energy": ("temperature", "demand"), "air": ("wind speed", "PM2.5"), "jena": ("temperature", "rel. humidity"),
        "climate": ("ONI (Nino 3.4)", "GISTEMP"), "furnace": ("gas rate", "CO$_2$"),
        "wti_gasoline": ("WTI (weekly change)", "gasoline (weekly change)")}


def fig_fields(out):
    import fields as F
    from common import check_finite
    tab = pd.read_csv(RES / "fields.csv")
    for name, title in FIELD_TITLES.items():
        L = F.LOADERS[name]()
        x, y, _ = F.prepare(L["x"], L["y"], L["times"])
        if L.get("detrend"):
            x, y = F.detrend(x), F.detrend(y)
        check_finite(x, y)
        unit, us, fs = L["unit"], L["unit_s"], L["fs"]
        rows = tab[tab.field == name].set_index("variant")
        av = "atds_limit" if "atds_limit" in rows.index else "atds_nolimit"
        fig = plt.figure(figsize=(7, 3.6))
        gs = fig.add_gridspec(3, 1, height_ratios=[1, 1.2, 1.2])
        a0 = fig.add_subplot(gs[0])
        n = min(len(x), int(round(rows.loc[av, "window"])) * 3, 5000)
        t = np.arange(n) / fs / us
        z = lambda s: (s - s.mean()) / (s.std() + 1e-12)
        a0.plot(t, z(x[:n]), lw=0.6, label=NICE.get(name, (L["x_name"], L["y_name"]))[0])
        a0.plot(t, z(y[:n]), lw=0.6, label=NICE.get(name, (L["x_name"], L["y_name"]))[1])
        a0.set_ylabel("z-score")
        a0.set_xlabel(f"time ({unit})")
        a0.legend(fontsize=6, frameon=False, ncol=2, loc="upper right")
        a0.set_title(title, fontsize=8)
        for k, (v, lab) in enumerate([("published", "default parameters"), (av, "aTDS")]):
            r = rows.loc[v]
            p = TDSParams(window=int(r.window), overlap=int(r.step), max_lag=int(r.max_lag),
                          tolerance=int(r.tolerance), stability_anchor="any")
            tau, _, _ = time_delay_interaction(x, y, p)
            lbl = stable_label(tau, p)
            lead = -tau / fs / us
            tc = (np.arange(len(tau)) * p.overlap + p.window / 2) / fs / us
            ax = fig.add_subplot(gs[k + 1])
            ax.axhspan(L["lo"], L["hi"], color="#2ca02c", alpha=0.15, lw=0)
            ym = max(L["hi"], 1) * 3 + 1
            lc = np.clip(lead, -ym * 0.97, ym * 0.97)
            ax.scatter(tc[lbl == 0], lc[lbl == 0], s=3, color="#cccccc", label="not stable")
            ax.scatter(tc[lbl == 1], lc[lbl == 1], s=4, color=C["atds"] if k else C["published"], label="stable")
            ax.set_ylabel(f"delay ({unit})")
            ax.set_ylim(-ym, ym)
            if k == 0:
                ax.legend(fontsize=6, frameon=False, loc="lower right", ncol=2, markerscale=2)
            ax.set_title(f"{lab}: window {r.window_unit:.0f} {unit}, tol $\\pm${r.tolerance:.0f} samples, "
                         f"score {r.score:.1f} % (null95 {r.chance95:.1f} %), IAAFT p = {r.p_iaaft:.2f}",
                         fontsize=6.5, loc="left")
        ax.set_xlabel(f"time ({unit})")
        save(fig, out, f"fig_field_{name}")


def fig_fields_grid(out):
    """One compact figure: delay per window for all eight field records."""
    import fields as F
    from common import check_finite
    tab = pd.concat([pd.read_csv(RES / "fields.csv"), pd.read_csv(RES / "video" / "fields.csv")])
    titles = {k: v for k, v in FIELD_TITLES.items() if k not in ("energy", "air")}
    titles.update({"energy_summer": "Temperature $\\to$ demand (summer, daily profile removed)",
                   "air_log": "Wind speed $\\to$ log PM2.5", "eeg": "Sleep EEG: $\\delta$ and $\\sigma$ power"})
    order = ["hydro_hourly", "hydro_daily", "energy_summer", "air_log", "jena", "climate", "furnace", "wti_gasoline", "eeg"]
    fig, axes = plt.subplots(3, 3, figsize=(10, 7.8))
    for ax, name in zip(axes.ravel(), order):
        title = titles[name]
        L = F.LOADERS[name]()
        x, y, _ = F.prepare(L["x"], L["y"], L["times"])
        if L.get("detrend"):
            x, y = F.detrend(x), F.detrend(y)
        check_finite(x, y)
        unit, us, fs = L["unit"], L["unit_s"], L["fs"]
        rows = tab[tab.field == name].set_index("variant")
        av = "atds_limit" if "atds_limit" in rows.index else "atds_nolimit"
        ax.axhspan(L["lo"], L["hi"], color="#2ca02c", alpha=0.15, lw=0)
        ym = max(L["hi"], 1) * 3 + 1
        marks = []
        for v, lab, col, sz in [("published", "default", C["published"], 5), (av, "aTDS", C["atds"], 3)]:
            r = rows.loc[v]
            p = TDSParams(window=int(r.window), overlap=int(r.step), max_lag=int(r.max_lag),
                          tolerance=int(r.tolerance), stability_anchor="any")
            tau, _, _ = time_delay_interaction(x, y, p)
            lbl = stable_label(tau, p)
            lead = np.clip(-tau / fs / us, -ym * 0.97, ym * 0.97)
            tc = (np.arange(len(tau)) * p.overlap + p.window / 2) / fs / us
            ax.scatter(tc[lbl == 1], lead[lbl == 1], s=sz, color=col, label=f"{lab} (stable windows)")
            ok = bool(r.lag_correct) and r.p_iaaft < 0.05
            marks.append(f"{lab} {r.score:.0f}% ({'found' if ok else 'not found'})")
        ax.set_ylim(-ym, ym)
        ax.set_xlim(0, len(x) / fs / us)
        ax.set_title(title + "\n" + ",  ".join(marks), fontsize=6.5, loc="left")
        ax.set_ylabel(f"delay ({unit})", fontsize=7)
        ax.set_xlabel(f"time ({unit})", fontsize=7)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=2, frameon=False, fontsize=7, markerscale=2.5)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out / "fig_fields_grid.pdf")
    fig.savefig(out / "fig_fields_grid.png", dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--ncom", default="")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = {"example": fig_example, "window": fig_window, "slowdown": fig_slowdown, "designs": fig_designs, "fpr": fig_fpr, "physio": fig_physio_scores,
            "forest": fig_physio_forest, "fields": fig_fields, "fieldsgrid": fig_fields_grid}
    for k, f in jobs.items():
        if not a.only or k in a.only.split(","):
            r = f(out)
            print("done", k, r if r is not None else "", flush=True)
    if not a.only or "sleep" in a.only.split(","):
        fig_sleep(out, a.ncom)
        print("done sleep")


if __name__ == "__main__":
    main()
