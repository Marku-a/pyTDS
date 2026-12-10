"""Build paper figures from results/*.csv (skips any figure whose CSV is missing)."""
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(HERE, "paper", "figures")
os.makedirs(OUT, exist_ok=True)

COL = {"published": "#4C72B0", "tol_only": "#8C8C8C", "win_only": "#55A868",
       "rescaled": "#64B5CD", "atds_nolimit": "#C44E52", "atds_limit": "#DD8452",
       "atds": "#937860", "xcorr": "#000000"}
ORDER = list(COL)
DPI = 200
CAPTIONS = []


def style(v):
    return dict(color=COL.get(v, "#333333"), ls="--" if v == "xcorr" else "-")


def load(name):
    p = os.path.join(RES, name)
    if not os.path.exists(p):
        return None
    return pd.read_csv(p)


def variants(df):
    return [v for v in ORDER if v in set(df["variant"])] + \
           [v for v in df["variant"].unique() if v not in ORDER]


def save(fig, name, caption):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=DPI)
    plt.close(fig)
    CAPTIONS.append(f"- `{name}`: {caption}")
    print("wrote", name)


def yerr(lo, hi, y):
    return np.vstack([np.clip(y - lo, 0, None), np.clip(hi - y, 0, None)])


def fig1():
    df = load("S1_slowdown.csv")
    if df is None:
        return print("skip fig1_slowdown: S1_slowdown.csv missing")
    fig, ax = plt.subplots(figsize=(6, 4))
    vs = variants(df)
    for i, v in enumerate(vs):
        d = df[df.variant == v].groupby("r", as_index=False).mean(numeric_only=True).sort_values("r")
        x = d["r"].values * 2 ** ((i - (len(vs) - 1) / 2) * 0.02)
        ax.errorbar(x, d.auc, yerr=yerr(d.auc_lo.values, d.auc_hi.values, d.auc.values),
                    marker="o", ms=4, capsize=2, label=v, **style(v))
    ax.set_xscale("log", base=2)
    ticks = sorted(df["r"].unique())
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_xlabel("Slowdown factor r (dimensionless)")
    ax.set_ylabel("AUC (coupled vs uncoupled)")
    ax.set_title("Detection under slowdown")
    ax.legend(fontsize=7)
    save(fig, "fig1_slowdown.png", "AUC vs slowdown factor r (log2 axis) per variant; error bars are the CI columns auc_lo/auc_hi (S1_slowdown.csv).")


def fig2():
    df = load("S2_fpr.csv")
    if df is None:
        return print("skip fig2_fpr: S2_fpr.csv missing")
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharey=True)
    phis = sorted(df["phi"].unique())
    pos = {p: i for i, p in enumerate(phis)}
    for ax, key, ttl in zip(axes, ["fpr_rot", "fpr_iaaft"], ["Rotation surrogate", "IAAFT surrogate"]):
        if key not in df:
            ax.set_title(f"{ttl}: n/a")
            continue
        for v in variants(df):
            d = df[df.variant == v].sort_values("phi")
            x = np.array([pos[p] for p in d.phi])
            y = d[key].values
            if key + "_lo" in df and key + "_hi" in df:
                ax.errorbar(x, y, yerr=yerr(d[key + "_lo"].values, d[key + "_hi"].values, y),
                            marker="o", ms=4, capsize=2, label=v, **style(v))
            else:
                ax.plot(x, y, marker="o", ms=4, label=v, **style(v))
        ax.axhline(0.05, color="k", ls=":", lw=1)
        ax.set_xticks(range(len(phis)))
        ax.set_xticklabels([f"{p:g}" for p in phis])
        ax.set_xlabel("AR coefficient phi (dimensionless)")
        ax.set_title(ttl)
    axes[0].set_ylabel("False-positive rate")
    axes[0].legend(fontsize=7)
    save(fig, "fig2_fpr.png", "False-positive rate on uncoupled AR(1) signals vs phi (categorical), for rotation and IAAFT nulls; dotted line = nominal 0.05; error bars = fpr_*_lo/hi (S2_fpr.csv).")


def fig3():
    parts = []  # (label, df)
    spec = [("S3_rulkov.csv", "delay", "Rulkov d={}", None),
            ("S7_fgn.csv", "H", "fGn H={}", None),
            ("S8_rhythm.csv", "d", "rhythm d={}", None),
            ("S9_mixed.csv", "pair", "mixed {}", None),
            ("S11_memory.csv", None, "memory", ("part", "all"))]
    for fn, key, fmt, filt in spec:
        df = load(fn)
        if df is None:
            print(f"skip fig3 part {fn}: missing")
            continue
        if filt:
            df = df[df[filt[0]] == filt[1]]
        if key is None:
            parts.append((fmt, df))
        else:
            for k in df[key].unique():
                parts.append((fmt.format(f"{k:g}" if isinstance(k, (int, float, np.number)) else k),
                              df[df[key] == k]))
    if not parts:
        return print("skip fig3_synthetic_auc: no input CSVs")
    allv = [v for v in ORDER if any(v in set(d.variant) for _, d in parts)]
    w = 0.8 / len(allv)
    fig, ax = plt.subplots(figsize=(max(8, 0.9 * len(parts)), 4.5))
    for j, v in enumerate(allv):
        xs, ys, lo, hi = [], [], [], []
        for i, (_, d) in enumerate(parts):
            r = d[d.variant == v]
            if len(r):
                r = r.iloc[0]
                xs.append(i + (j - (len(allv) - 1) / 2) * w)
                ys.append(r.auc); lo.append(r.auc_lo); hi.append(r.auc_hi)
        ys = np.array(ys)
        ax.bar(xs, ys, w, color=COL[v], label=v, hatch="//" if v == "xcorr" else None,
               yerr=yerr(np.array(lo), np.array(hi), ys), error_kw=dict(lw=0.8, capsize=1))
    ax.axhline(0.5, color="k", ls=":", lw=1)
    ax.set_xticks(range(len(parts)))
    ax.set_xticklabels([p[0] for p in parts], rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("AUC (coupled vs uncoupled)")
    ax.set_title("Synthetic benchmarks")
    ax.legend(fontsize=7, ncol=1, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, "fig3_synthetic_auc.png", "AUC per variant across synthetic benchmarks (Rulkov S3, fGn S7, rhythm S8, mixed S9, memory S11 part=all); error bars = auc_lo/auc_hi; dotted line = chance.")


def fig4():
    files = sorted(glob.glob(os.path.join(RES, "physio_*_summary.csv")))
    if not files:
        return print("skip fig4_physio_auc: no physio_*_summary.csv")
    data = {}
    for f in files:
        df = pd.read_csv(f)
        print(os.path.basename(f), "columns:", list(df.columns))
        name = os.path.basename(f)[len("physio_"):-len("_summary.csv")]
        df = df[df["auc_score"].notna()].drop_duplicates("variant", keep="first")
        data[name] = df
        # xcorr reference AUC comes from auc_xcorr columns (same in all rows)
        if "auc_xcorr" in df and len(df):
            r = df.iloc[0]
            data[name] = pd.concat([df, pd.DataFrame([dict(variant="xcorr", auc_score=r.auc_xcorr,
                                     auc_score_lo=r.auc_xcorr_lo, auc_score_hi=r.auc_xcorr_hi)])],
                                   ignore_index=True)
    allv = [v for v in ORDER if any(v in set(d.variant) for d in data.values())]
    names = list(data)
    w = 0.8 / len(allv)
    fig, ax = plt.subplots(figsize=(max(8, 1.1 * len(names)), 4.5))
    for j, v in enumerate(allv):
        xs, ys, lo, hi = [], [], [], []
        for i, n in enumerate(names):
            r = data[n][data[n].variant == v]
            if len(r):
                r = r.iloc[0]
                xs.append(i + (j - (len(allv) - 1) / 2) * w)
                ys.append(r.auc_score); lo.append(r.auc_score_lo); hi.append(r.auc_score_hi)
        ys = np.array(ys)
        ax.bar(xs, ys, w, color=COL[v], label=v, hatch="//" if v == "xcorr" else None,
               yerr=yerr(np.array(lo), np.array(hi), ys), error_kw=dict(lw=0.8, capsize=1))
    ax.axhline(0.5, color="k", ls=":", lw=1)
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("AUC (score)")
    ax.set_title("Physiological datasets")
    ax.legend(fontsize=7, ncol=1, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, "fig4_physio_auc.png", "AUC (auc_score, CI = auc_score_lo/hi) per variant, one group per physio dataset; xcorr bar from auc_xcorr(_lo/_hi). Rows kept: auc_score non-null, first row per variant. Dotted line = chance.")


def fig5():
    df = load("fields.csv")
    if df is None:
        return print("skip fig5_fields: fields.csv missing")
    fields = list(dict.fromkeys(df.field))
    vs = variants(df)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.5))
    for i, f in enumerate(fields):
        d = df[df.field == f]
        lo, hi = d.known_lo.iloc[0], d.known_hi.iloc[0]
        s = max(abs(lo), abs(hi), 1e-9)
        a1.plot([i, i], [lo / s, hi / s], color="#BBBBBB", lw=6, solid_capstyle="butt", zorder=0)
        a1.plot(i, (lo + hi) / 2 / s, marker="*", ms=12, color="k", ls="", zorder=3)
        for j, v in enumerate(vs):
            r = d[d.variant == v]
            if len(r) and pd.notna(r.lead.iloc[0]):
                a1.plot(i + (j - (len(vs) - 1) / 2) * 0.09, r.lead.iloc[0] / s, marker="o", ms=4,
                        ls="", color=COL[v], label=v if i == 0 or v not in a1.get_legend_handles_labels()[1] else None)
    a1.set_xticks(range(len(fields)))
    a1.set_xticklabels([f"{f}\n[{df[df.field == f].lead_unit.iloc[0]}]" for f in fields], rotation=45, ha="right", fontsize=7)
    a1.set_ylabel("Estimated lead / max |expected| (dimensionless)")
    a1.set_title("Estimated lag vs expected")
    a1.axhline(0, color="k", lw=0.5)
    h, l = a1.get_legend_handles_labels()
    u = dict(zip(l, h))
    a1.legend(u.values(), u.keys(), fontsize=7)
    for j, v in enumerate(vs):
        for i, f in enumerate(fields):
            r = df[(df.field == f) & (df.variant == v)]
            if len(r):
                a2.plot(i + (j - (len(vs) - 1) / 2) * 0.09, max(r.p_rot.iloc[0], 1e-3), marker="o", ms=4,
                        ls="", color=COL[v])
    a2.set_yscale("log")
    a2.axhline(0.05, color="k", ls=":", lw=1)
    a2.set_xticks(range(len(fields)))
    a2.set_xticklabels(fields, rotation=45, ha="right", fontsize=7)
    a2.set_ylabel("Rotation-surrogate p-value (floored at 1e-3)")
    a2.set_title("Significance")
    save(fig, "fig5_fields.png", "Left: estimated lead per variant (columns `lead`, in the field's own unit, divided by max(|known_lo|,|known_hi|) so fields share an axis); grey bar = expected range known_lo..known_hi, star = its midpoint; missing markers = no lag estimated. Right: p_rot per variant (log y), dotted line at 0.05.")


def fig6():
    df = load("S5_samplerate.csv")
    if df is None:
        return print("skip fig6_samplerate: S5_samplerate.csv missing")
    fig, ax = plt.subplots(figsize=(6, 4))
    for v in variants(df):
        d = df[df.variant == v].sort_values("fs")
        ax.plot(d.fs, d.score, marker="o", ms=4, label=v, **style(v))
        ax.plot(d.fs, d.chance95, ls=":", color=COL.get(v, "#333333"), lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("Sampling rate fs (Hz)")
    ax.set_ylabel("TDS score (% stable windows)")
    ax.set_title("Score vs sampling rate")
    ax.legend(fontsize=7)
    save(fig, "fig6_samplerate.png", "Score vs sampling rate fs (log x) per variant; dotted line same colour = chance95 (95th percentile of surrogate null) (S5_samplerate.csv).")


for fn in (fig1, fig2, fig3, fig4, fig5, fig6):
    try:
        fn()
    except Exception as e:  # keep going so later figures still render
        print(f"skip {fn.__name__}: error {e!r}")

with open(os.path.join(OUT, "README.md"), "w") as fh:
    fh.write("# Figures\n\nGenerated by `experiments/atds_review/figures.py` (dpi 200).\n\n")
    fh.write("\n".join(CAPTIONS) + "\n")
