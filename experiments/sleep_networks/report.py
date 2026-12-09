"""HTML report for Ronny Bartsch's aTDS requests, built from results/*.json.

    python report.py results [--out results/report.html]

Reads every cohort file that exists among results/{shhs_stage,shhs_apnea,cinc2018_stage,cinc2018_apnea,sleepedf,
ucddb}.json and
results/brief_check.json. All numbers and figures come from those files; the short "Reading" paragraphs
in NOTES are hand-written for the runs of 2026-11-26 (Sleep-EDF, UCDDB) and must be revised when the
results change (e.g. once SHHS is run).
"""
from __future__ import annotations

import argparse
import html
import json
import math
import os

STAGES = ["W", "LS", "DS", "REM"]
CONTRASTS = ["LS-DS", "W-DS", "REM-DS", "LS-REM"]
COHORTS = [("shhs_stage", "SHHS (stage, age)"), ("shhs_apnea", "SHHS (apnea)"),
           ("cinc2018_stage", "Challenge 2018, AHI < 5 (stage, age)"), ("cinc2018_apnea", "Challenge 2018, AHI groups (apnea)"),
           ("sleepedf", "Sleep-EDF SC"), ("ucddb", "UCDDB")]
ABL = ["published", "pub_caltol", "atds_tol1", "atds"]
ABL_LABEL = {"published": "published", "pub_caltol": "published window, calibrated tol.",
             "atds_tol1": "aTDS window, tol. 1", "atds": "aTDS"}
METRIC_LABEL = {"n_links_sm": "significant links (stage-matched null)",
                "n_links_rot": "significant links (rotation null)",
                "mean_tds": "mean TDS over all links (%)", "excess_sm": "mean TDS minus stage-matched null mean (%)"}

# Hand-written interpretation (see module docstring). Keys: chapter ids. Filled for the 2026-11-26 runs.
NOTES: dict[str, str] = {}
NOTES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "report_notes.json")


# ───────────────────────────────────────────────────────────── formatting

def isnum(x):
    return isinstance(x, (int, float)) and not (isinstance(x, float) and math.isnan(x))


def f(x, d=2):
    return f"{x:.{d}f}" if isnum(x) else "–"


def fci(c, d=2):
    return f"[{f(c[0], d)}, {f(c[1], d)}]" if c and len(c) == 2 else "–"


def fp(p):
    if not isnum(p):
        return "–"
    return "< 0.001" if p < 0.001 else f"{p:.3f}"


def esc(s):
    return html.escape(str(s))


def table(head, rows, num_from=1, caption=None):
    h = "".join(f"<th{' class=n' if i >= num_from else ''}>{esc(c)}</th>" for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f"<td{' class=n' if i >= num_from else ''}>{c}</td>" for i, c in enumerate(r)) + "</tr>"
                for r in rows)
    cap = f"<caption>{caption}</caption>" if caption else ""
    return f'<div class="tw"><table>{cap}<thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


def pstr(r, s):
    p = r["params"][s]
    return f"{p['window']}/{p['overlap']}/{p['max_lag']}/{p['tolerance']}"


def legend(items):
    return '<div class="legend">' + "".join(
        f'<span><i style="background:var(--{c})"></i>{esc(t)}</span>' for c, t in items) + "</div>"


def figure(svg, cap):
    return f'<figure>{svg}<figcaption>{cap}</figcaption></figure>'


# ───────────────────────────────────────────────────────────── svg

def ticks(lo, hi, n=5):
    if hi <= lo:
        hi = lo + 1
    raw = (hi - lo) / n
    mag = 10 ** math.floor(math.log10(raw))
    step = min((m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw), default=10 * mag)
    a = math.floor(lo / step) * step
    end = math.ceil(hi / step - 1e-9) * step
    out = []
    while a <= end + 1e-9:
        out.append(round(a, 10))
        a += step
    return out


class Lin:
    def __init__(self, d0, d1, r0, r1, log=False):
        self.log = log
        if log:
            d0, d1 = math.log(d0), math.log(d1)
        self.d0, self.d1, self.r0, self.r1 = d0, d1, r0, r1

    def __call__(self, v):
        if self.log:
            v = math.log(v)
        return self.r0 + (v - self.d0) / ((self.d1 - self.d0) or 1) * (self.r1 - self.r0)


def svg_open(w, h, label):
    return f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{esc(label)}" class="chart" style="max-width:{w * 1.25:.0f}px">'


def yaxis(y, x0, x1, tk, fmt=lambda v: f"{v:g}"):
    s = ""
    for t in tk:
        yy = y(t)
        s += f'<line x1="{x0}" x2="{x1}" y1="{yy:.1f}" y2="{yy:.1f}" class="grid"/>'
        s += f'<text x="{x0 - 6}" y="{yy + 4:.1f}" class="tick" text-anchor="end">{fmt(t)}</text>'
    return s


def stage_profile(r, metric, settings, title):
    """Mean ± SE per stage, one series per setting."""
    W, H, L, R, T, B = 340, 230, 46, 10, 30, 30
    sm = r["stage_means"][metric]
    vals = [v for s in settings for m, e in zip(sm[s]["mean"], sm[s]["se"]) for v in (m - e, m + e) if isnum(m) and isnum(e)]
    lo, hi = min(0, min(vals)), max(vals) * 1.08
    tk = ticks(lo, hi, 4)
    y = Lin(tk[0], tk[-1], H - B, T)
    xs = {st: L + (W - L - R) * (k + 0.5) / 4 for k, st in enumerate(STAGES)}
    out = svg_open(W, H, title) + f'<text x="{L}" y="16" class="ct">{esc(title)}</text>' + yaxis(y, L, W - R, tk)
    for st in STAGES:
        out += f'<text x="{xs[st]:.1f}" y="{H - 10}" class="tick" text-anchor="middle">{st}</text>'
    lines, marks = "", ""
    for k, s in enumerate(settings):
        col = f"s{k + 1}"
        off = (k - (len(settings) - 1) / 2) * 10
        pts = []
        for i, st in enumerate(STAGES):
            m, e, n = sm[s]["mean"][i], sm[s]["se"][i], sm[s]["n"][i]
            if not isnum(m):
                continue
            x = xs[st] + off
            pts.append((x, y(m)))
            marks += (f'<g class="mk"><title>{esc(s)} · {st}: {f(m, 1)} ± {f(e, 1)} (SE, n = {n})</title>'
                      f'<rect x="{x - 9:.1f}" y="{T}" width="18" height="{H - B - T}" class="hit"/>'
                      f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{y(m - e):.1f}" y2="{y(m + e):.1f}" stroke="var(--{col})" stroke-width="2"/>'
                      f'<circle cx="{x:.1f}" cy="{y(m):.1f}" r="4.5" fill="var(--{col})" stroke="var(--surface)" stroke-width="2"/></g>')
        if len(pts) > 1:
            d = " ".join(f"{'M' if j == 0 else 'L'}{px:.1f},{py:.1f}" for j, (px, py) in enumerate(pts))
            lines += f'<path d="{d}" fill="none" stroke="var(--{col})" stroke-width="2" opacity=".55"/>'
    return out + lines + marks + "</svg>"


def forest(rows, title, xlab="paired Cohen's dz"):
    """rows: (group, series_index, label, value, lo, hi)."""
    rowh, L, R, T = 22, 150, 20, 34
    W = 640
    H = T + rowh * len(rows) + 34
    vals = [v for *_, v, lo, hi in rows for v in (v, lo, hi) if isnum(v)]
    tk = ticks(min(0, min(vals)), max(vals), 6)
    x = Lin(tk[0], tk[-1], L, W - R)
    out = svg_open(W, H, title) + f'<text x="4" y="16" class="ct">{esc(title)}</text>'
    for t in tk:
        out += f'<line x1="{x(t):.1f}" x2="{x(t):.1f}" y1="{T - 6}" y2="{H - 30}" class="grid{" zero" if t == 0 else ""}"/>'
        out += f'<text x="{x(t):.1f}" y="{H - 16}" class="tick" text-anchor="middle">{t:g}</text>'
    out += f'<text x="{(L + W - R) / 2:.0f}" y="{H - 2}" class="tick" text-anchor="middle">{esc(xlab)}</text>'
    last = None
    for k, (g, si, lab, v, lo, hi) in enumerate(rows):
        yy = T + rowh * k + rowh / 2
        if g != last:
            out += f'<text x="4" y="{yy + 4:.1f}" class="lab b">{esc(g)}</text>'
            last = g
        out += f'<text x="{L - 8}" y="{yy + 4:.1f}" class="tick" text-anchor="end">{esc(lab)}</text>'
        if not isnum(v):
            continue
        col = f"s{si}"
        out += (f'<g class="mk"><title>{esc(g)} · {esc(lab)}: {f(v)} [{f(lo)}, {f(hi)}]</title>'
                f'<rect x="{L}" y="{yy - rowh / 2:.1f}" width="{W - L - R}" height="{rowh}" class="hit"/>'
                + (f'<line x1="{x(lo):.1f}" x2="{x(hi):.1f}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="var(--{col})" stroke-width="2"/>'
                   if isnum(lo) and isnum(hi) else "")
                + f'<circle cx="{x(v):.1f}" cy="{yy:.1f}" r="5" fill="var(--{col})" stroke="var(--surface)" stroke-width="2"/></g>')
    return out + "</svg>"


def sweep(series, title, ylab):
    """series: list of (series_index, name, [(window, value, lo, hi, note)])."""
    W, H, L, R, T, B = 340, 240, 46, 14, 30, 40
    allp = [p for _, _, pts in series for p in pts if isnum(p[1])]
    if not allp:
        return ""
    vals = [v for p in allp for v in (p[1], p[2], p[3]) if isnum(v)]
    tk = ticks(min(vals) * 0.9 if min(vals) > 0 else min(vals), max(vals) * 1.05, 4)
    y = Lin(tk[0], tk[-1], H - B, T)
    wins = sorted({p[0] for p in allp})
    x = Lin(wins[0] * 0.85, wins[-1] * 1.15, L, W - R, log=True)
    out = svg_open(W, H, title) + f'<text x="{L}" y="16" class="ct">{esc(title)} ({esc(ylab)})</text>' + yaxis(y, L, W - R, tk)
    for w in wins:
        out += f'<text x="{x(w):.1f}" y="{H - 24}" class="tick" text-anchor="middle">{w}</text>'
    out += f'<text x="{(L + W - R) / 2:.0f}" y="{H - 8}" class="tick" text-anchor="middle">window (s, log scale)</text>'
    for si, name, pts in series:
        pts = [p for p in pts if isnum(p[1])]
        col = f"s{si}"
        if len(pts) > 1:
            d = " ".join(f"{'M' if j == 0 else 'L'}{x(p[0]):.1f},{y(p[1]):.1f}" for j, p in enumerate(pts))
            out += f'<path d="{d}" fill="none" stroke="var(--{col})" stroke-width="2" opacity=".6"/>'
        for w, v, lo, hi, note in pts:
            out += (f'<g class="mk"><title>{esc(name)} · window {w}: {f(v)}'
                    + (f' [{f(lo)}, {f(hi)}]' if isnum(lo) else "") + f' · {esc(note)}</title>'
                    f'<rect x="{x(w) - 10:.1f}" y="{T}" width="20" height="{H - B - T}" class="hit"/>'
                    + (f'<line x1="{x(w):.1f}" x2="{x(w):.1f}" y1="{y(lo):.1f}" y2="{y(hi):.1f}" stroke="var(--{col})" stroke-width="2" opacity=".5"/>'
                       if isnum(lo) and isnum(hi) else "")
                    + f'<circle cx="{x(w):.1f}" cy="{y(v):.1f}" r="4.5" fill="var(--{col})" stroke="var(--surface)" stroke-width="2"/></g>')
    return out + "</svg>"


def scatter(xv, yv, title, xlab, ylab, si=1):
    W, H, L, R, T, B = 300, 220, 44, 12, 28, 36
    pts = [(a, b) for a, b in zip(xv, yv) if isnum(a) and isnum(b)]
    if len(pts) < 3:
        return ""
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    tx, ty = ticks(min(xs), max(xs), 4), ticks(min(0, min(ys)), max(ys), 4)
    x, y = Lin(tx[0], tx[-1], L, W - R), Lin(ty[0], ty[-1], H - B, T)
    out = svg_open(W, H, title) + f'<text x="{L}" y="16" class="ct">{esc(title)}</text>' + yaxis(y, L, W - R, ty)
    for t in tx:
        out += f'<text x="{x(t):.1f}" y="{H - 20}" class="tick" text-anchor="middle">{t:g}</text>'
    out += f'<text x="{(L + W - R) / 2:.0f}" y="{H - 4}" class="tick" text-anchor="middle">{esc(xlab)}</text>'
    for a, b in pts:
        out += (f'<g class="mk"><title>{esc(xlab)} {f(a, 0)}: {f(b, 1)}</title>'
                f'<circle cx="{x(a):.1f}" cy="{y(b):.1f}" r="9" class="hit"/>'
                f'<circle cx="{x(a):.1f}" cy="{y(b):.1f}" r="4" fill="var(--s{si})" stroke="var(--surface)" stroke-width="1.5" opacity=".85"/></g>')
    return out + "</svg>"


def slopes(per_subject, title, si):
    """Paired clean -> event values per subject."""
    W, H, L, R, T, B = 240, 230, 44, 20, 28, 30
    pts = [p for p in per_subject if isnum(p[0]) and isnum(p[1])]
    if not pts:
        return ""
    vals = [v for p in pts for v in p]
    ty = ticks(min(0, min(vals)), max(vals), 4)
    y = Lin(ty[0], ty[-1], H - B, T)
    x0, x1 = L + 30, W - R - 30
    out = svg_open(W, H, title) + f'<text x="{L}" y="16" class="ct">{esc(title)}</text>' + yaxis(y, L, W - R, ty)
    out += (f'<text x="{x0}" y="{H - 10}" class="tick" text-anchor="middle">event-free</text>'
            f'<text x="{x1}" y="{H - 10}" class="tick" text-anchor="middle">event</text>')
    for k, (a, b) in enumerate(pts):
        out += (f'<g class="mk"><title>subject {k + 1}: event-free {f(a, 1)}, event {f(b, 1)}</title>'
                f'<line x1="{x0}" x2="{x1}" y1="{y(a):.1f}" y2="{y(b):.1f}" stroke="var(--s{si})" stroke-width="1.5" opacity=".55"/>'
                f'<circle cx="{x0}" cy="{y(a):.1f}" r="3.5" fill="var(--s{si})"/><circle cx="{x1}" cy="{y(b):.1f}" r="3.5" fill="var(--s{si})"/></g>')
    return out + "</svg>"


# ───────────────────────────────────────────────────────────── chapters

def crow(r, metric, contrast, s):
    for row in r["contrasts"].get(metric, []):
        if row["contrast"] == contrast and row["setting"] == s:
            return row
    return None


def note(key):
    t = NOTES.get(key)
    return f'<div class="note"><b>Reading.</b> {t}</div>' if t else ""


def ch_overview(R):
    rows = []
    for key, name in COHORTS:
        if key not in R:
            continue
        r = R[key]
        ages = sorted(s["age"] for s in r["subjects"] if isnum(s.get("age")))
        ahis = sorted(s["ahi"] for s in r["subjects"] if isnum(s.get("ahi")))
        fem = [s.get("female") for s in r["subjects"] if s.get("female") is not None]
        mins = list(zip(*r["stage_minutes"]))
        med = lambda v: sorted(v)[len(v) // 2]
        rows.append([esc(name), r["n_subjects"], len(r["nodes"]), r["n_pairs"],
                     f"{med(ages):.0f} ({ages[0]:.0f}–{ages[-1]:.0f})" if ages else "–",
                     f"{100 * sum(fem) / len(fem):.0f} %" if fem else "–",
                     f"{med(ahis):.0f} ({ahis[0]:.0f}–{ahis[-1]:.0f})" if ahis else "not scored",
                     " / ".join(f"{med(m):.0f}" for m in mins), pstr(r, "published"), pstr(r, "atds")])
    return table(["cohort", "subjects", "nodes", "links", "age, median (range)", "female", "AHI, median (range)",
                  "median min W / LS / DS / REM", "published L/step/lag/tol", "aTDS L/step/lag/tol"], rows,
                 caption="Cohorts analysed. Parameters in samples at 1 Hz (= seconds).")


def ch_shhs():
    return f"""
<p>Ronny asked for aTDS on SHHS. <b>It has not been run.</b> SHHS is controlled-access NSRR data: it needs an
approved data-access request, which requires an institutional (university) account, and a personal NSRR token.
Instead, the same pipeline (same channels, same selection rules as planned for SHHS) was run on the open
PhysioNet/CinC Challenge 2018 training set, the closest open dataset: 994 full PSGs from the MGH sleep clinic
with C3/C4 EEG, ECG, chest belt, scored stages and apneas, and age and sex. It differs from SHHS in being a
clinical sample (median AHI 17), not a community cohort. The pipeline for SHHS is written and was tested only on synthetic files with SHHS channel
labels, sampling rates and NSRR XML annotations, not on real SHHS recordings. Every result below comes from
<b>open stand-in cohorts</b> (Challenge 2018, Sleep-EDF Expanded and UCDDB, all from PhysioNet). They are much smaller than SHHS and
differ from it in montage and population (chapter&nbsp;7 lists the differences), so they can show whether the
method behaves sensibly. They cannot replace the SHHS analysis.</p>
<p>To run it on a machine covered by your NSRR data-use agreement:</p>
<pre>gem install nsrr --no-document
mkdir -p ~/nsrr &amp;&amp; cd ~/nsrr
nsrr download shhs/datasets --shallow                      # asks for the NSRR token
nsrr download shhs/polysomnography/annotations-events-nsrr/shhs1
cd /path/to/pyTDS/experiments/sleep_networks
python select_shhs.py ~/nsrr/shhs/datasets/shhs1-dataset-*.csv ids
for id in $(cat ids/ids_stage.txt ids/ids_apnea.txt | sort -u); do
  (cd ~/nsrr &amp;&amp; nsrr download shhs/polysomnography/edfs/shhs1/$id.edf); done
python prepare.py shhs ~/nsrr/shhs cache/shhs_stage --ids ids/ids_stage.txt
python prepare.py shhs ~/nsrr/shhs cache/shhs_apnea --ids ids/ids_apnea.txt
python analysis.py cache/shhs_stage results/shhs_stage.json   # stage differences + age
python analysis.py cache/shhs_apnea results/shhs_apnea.json   # apnea
python report.py results                                      # this report, with the SHHS chapters filled in</pre>
<p><code>select_shhs.py</code> picks SHHS-1 subjects with AHI &lt; 5 spread over age (stage and age analysis) and
AHI groups matched on age and sex (apnea analysis). Only the derived <code>results/*.json</code> should leave
that machine; raw signals and the <code>cache/</code> folder stay under the data-use agreement.</p>"""


def ch_stages(R):
    out = f"""
<p><b>Question.</b> Do the stage differences of Bashan et al. (Nat. Commun. 2012) appear with the published
parameters, and do they become sharper or weaker with aTDS? As we recall the paper, networks are sparsest in deep
sleep (DS), densest in light sleep (LS) and wake (W), with REM in between (this summary was not re-checked against
the paper text here, because the journal site was not reachable from the analysis machine). Per subject and stage the score is the
number of links whose TDS exceeds the 95th percentile of the stage-matched cross-subject null (as in the paper),
and the mean TDS over all links. Stage contrasts are paired over subjects with both stages (≥ 3 windows each,
windows ≥ 80&nbsp;% one stage). <b>Effect size</b> is Cohen's dz (mean paired difference / SD of the differences),
with a 95&nbsp;% percentile-bootstrap CI over subjects (5000 resamples). <b>Gain</b> = dz(aTDS) − dz(published) on
the same subjects, with a paired bootstrap CI. Nothing here is corrected for the number of contrasts, metrics and
settings, except the link-level FDR.</p>"""
    out += """
<p><b>Same algorithm, same data.</b> “Published” means the TDS algorithm of the papers, not just their parameters:
window 60 s, step 30 s, max lag 30 s, tolerance 1, and the stability rule of the original MATLAB code (a delay
is labeled stable when it ends a run of 5 consecutive delays of which at least 4 agree within the tolerance). On the delta/sigma benchmark
pyTDS gives 43.5 % with this rule (434 of 997 windows), against 43.6 % from the MATLAB code; a test pins this
(<code>tests/test_core.py::test_benchmark_matches_matlab</code>). The previous version of this report used the
package default rule (any 5-point run containing the delay), which gives 58.1 % on the benchmark. All settings were
rerun with the MATLAB rule, so published and aTDS now differ only in their parameters. Both are run by the same code
on the same recordings, and no number here is compared with a number from the paper.</p>"""
    out += note("params_vs_published")
    prow = []
    for key, name in COHORTS:
        if key not in R:
            continue
        r = R[key]
        prow.append([esc(name), pstr(r, "published"), pstr(r, "pub_caltol"), pstr(r, "atds"),
                     f"{r['params']['atds_nocap']['window']} ({r['params']['atds_nocap']['window'] / 60:.0f} min)"])
    out += table(["cohort", "published", "published window, calibrated tolerance", "aTDS (with upper limit)",
                  "aTDS window without limit"], prow,
                 caption="Parameters as window/step/max lag/tolerance in seconds (1 Hz). aTDS derives them from the "
                         "data; it was not tuned to reproduce the published values.")
    for key, name in COHORTS:
        if key not in R or key.endswith("_apnea"):
            continue
        r = R[key]
        out += f"<h3>{esc(name)}</h3>"
        out += legend([("s1", f"published {pstr(r, 'published')}"), ("s2", f"aTDS {pstr(r, 'atds')}")])
        out += '<div class="row">' + "".join(
            figure(stage_profile(r, m, ["published", "atds"], METRIC_LABEL[m]), "mean ± SE over subjects")
            for m in ["n_links_sm", "mean_tds"]) + "</div>"
        rows = []
        for c in CONTRASTS:
            for s, si in [("published", 1), ("atds", 2)]:
                row = crow(r, "n_links_sm", c, s)
                if row:
                    rows.append((c, si, s if s == "published" else "aTDS", row["dz"], *row["ci"]))
        out += figure(forest(rows, "Stage contrasts, significant links: dz with 95 % CI"),
                      "Each row: paired dz over subjects with both stages; whisker = bootstrap 95 % CI.")
        trs = []
        for m in ["n_links_sm", "mean_tds"]:
            for c in CONTRASTS:
                a, b = crow(r, m, c, "published"), crow(r, m, c, "atds")
                if not a or not b:
                    continue
                g, gc = b.get("gain_vs_published"), b.get("gain_ci")
                verdict = ("sharper" if gc and isnum(gc[0]) and gc[0] > 0 else
                           "weaker" if gc and isnum(gc[1]) and gc[1] < 0 else "no clear difference")
                trs.append([esc(METRIC_LABEL[m].split(" (")[0]), c, a["n"], f(a["mean_diff"], 1), f(b["mean_diff"], 1),
                            f"{f(a['dz'])} {fci(a['ci'])}", f"{f(b['dz'])} {fci(b['ci'])}",
                            f"{f(a['frac_positive'])} / {f(b['frac_positive'])}", f"{f(g)} {fci(gc)}", verdict])
        out += table(["metric", "contrast", "n", "mean diff. published", "mean diff. aTDS", "dz published",
                      "dz aTDS", "fraction of subjects > 0", "gain (aTDS − published)", "gain CI says"], trs, num_from=2,
                     caption="Mean differences are in links (significant links) or TDS percentage points (mean TDS); the two settings "
                             "have different null levels, so compare mean differences within a row only with care.")
        trs = []
        for c in CONTRASTS:
            cells = [c]
            for s in ["published", "atds"]:
                ll = r["link_level"][s][c]
                cells.append(f"{ll['n_links_fdr05']} of {ll['n_tested']} ({ll['n_pos']} up, {ll['n_neg']} down)")
            trs.append(cells)
        out += table(["contrast", "published", "aTDS"], trs,
                     caption="Link level: links whose TDS differs between the two stages (paired Wilcoxon over subjects, "
                             "Benjamini–Hochberg FDR 5 %). 'Up' = higher in the first stage.")
        sc = r["stage_classification"]
        out += table(["setting", "L/step/lag/tol", "subjects with all 4 stages", "accuracy (chance 25 %)"],
                     [[ABL_LABEL[s], pstr(r, s), sc[s]["n_subjects"], f"{100 * sc[s]['accuracy']:.0f} %"] for s in ABL],
                     caption="Stage classification from the 4-stage link-TDS vectors: leave-one-subject-out nearest centroid "
                             "(z-scored on the training subjects). No CI computed; the n differs between settings.")
        out += decomposition(r)
        out += note(f"stages_{key}")
    return out


def decomposition(r):
    trs = []
    for c in ["LS-DS", "W-DS", "REM-DS", "LS-REM"]:
        cells = [c]
        for s in ABL:
            row = crow(r, "n_links_sm", c, s)
            g = "" if s == "published" else f" <span class=m>gain {f(row.get('gain_vs_published'))} {fci(row.get('gain_ci'))}</span>"
            cells.append(f"{f(row['dz'])}{g}")
        trs.append(cells)
    head = ["contrast (significant links, dz)"] + [f"{ABL_LABEL[s]} {pstr(r, s)}" for s in ABL]
    return ("<h4>Window or tolerance? Ablations</h4>" +
            table(head, trs, caption="The aTDS change has two parts: a longer window and a calibrated tolerance. "
                                     "The two middle columns change one part at a time. Gains are relative to published, same subjects."))


def ch_nulls(R):
    out = """
<p><b>Question.</b> Ronny asked for stage-matched surrogates across subjects in addition to the rotation null.
<b>Stage-matched null</b> (<code>pyTDS.stage_matched_null</code>): for a link (x, y) and a random pair of different
subjects (a, b), y of subject b is rebuilt on a's hypnogram, segment by segment, from b's own stretches of the same
stage. So coupling is destroyed and the stage-specific statistics of y are kept. 200 draws per link and setting.
<b>Rotation null</b>: y circularly rotated within the same subject by at least max(L, 10 % of the record); 10
rotations per link and subject, pooled over subjects. For both, the per-link, per-stage threshold is the 95th
percentile.</p>"""
    for key, name in COHORTS:
        if key not in R:
            continue
        r = R[key]
        trs = []
        for s in ["published", "pub_caltol", "atds_tol1", "atds"]:
            nm, p95 = r["null_mean"], r["null_p95_median_over_links"]
            trs.append([ABL_LABEL[s], pstr(r, s)] +
                       [f"{f(nm['sm'][s][i], 1)} / {f(nm['rot'][s][i], 1)}" for i in range(4)] +
                       [f"{f(p95['sm'][s][i], 1)} / {f(p95['rot'][s][i], 1)}" for i in range(4)])
        out += f"<h3>{esc(name)}</h3>" + table(
            ["setting", "L/step/lag/tol"] + [f"null mean {st}" for st in STAGES] + [f"p95 {st}" for st in STAGES], trs, num_from=2,
            caption="Null TDS (%), stage-matched / rotation. p95 = median over links of the 95th-percentile threshold.")
        trs = []
        for c in CONTRASTS:
            cells = [c]
            for s in ["published", "atds"]:
                a, b = crow(r, "n_links_sm", c, s), crow(r, "n_links_rot", c, s)
                cells += [f"{f(a['dz'])} {fci(a['ci'])}", f"{f(b['dz'])} {fci(b['ci'])}"]
            trs.append(cells)
        out += table(["contrast", "published, stage-matched", "published, rotation", "aTDS, stage-matched", "aTDS, rotation"],
                     trs, caption="Stage contrasts (dz, significant links) under each null.")
        sm, ro = r["stage_means"]["n_links_sm"], r["stage_means"]["n_links_rot"]
        trs = [[ABL_LABEL[s]] + [f"{f(sm[s]['mean'][i], 1)} / {f(ro[s]['mean'][i], 1)}" for i in range(4)]
               for s in ["published", "atds"]]
        out += table(["setting"] + [f"{st}: stage-matched / rotation" for st in STAGES], trs,
                     caption=f"Mean number of significant links per subject (of {r['n_pairs']}).")
    out += note("nulls")
    return out


def ch_window(R):
    out = """
<p><b>Question.</b> The aTDS window rule (window = 30 × Bartlett factor of the slowest signal, at most 10 % of the
record) gave 11 minutes for delta–sigma. Ronny asked for an upper limit. Two changes, both in pyTDS:</p>
<ol><li><b>Bartlett factor inside stage bouts</b> (<code>adaptive_params(..., hypnograms=H)</code>): the factor is the
median over bouts of one stage of ≥ 300 s, so the slow stage cycle no longer counts as the signal's memory.</li>
<li><b>Hypnogram cap</b> (<code>pyTDS.stage_window_cap(H)</code>, passed as <code>max_window</code>): the largest
window L for which, in every stage, at least half of the stage's time lies in bouts of at least L + 4·(L // 2)
samples, i.e. bouts long enough for the 5 consecutive windows of the stability rule. The cap wins over the 61-s
floor.</li></ol>"""
    trs = []
    for key, name in COHORTS:
        if key not in R:
            continue
        r = R[key]
        pi = r["param_info"]
        sw = r["subjects_with_stage"]["atds_nocap"]
        trs.append([esc(name), f(pi["atds_nocap"]["bartlett_system"], 0), pi["atds_nocap"]["window"],
                    " / ".join(str(v) for v in sw),
                    f(pi["atds"]["bartlett_system"], 1), pi["atds"]["window_uncapped"], pi["stage_window_cap"],
                    pstr(r, "atds")])
    out += table(["cohort", "Bartlett factor, whole night", "window, brief's rule (s)",
                  "subjects with ≥ 3 windows W/LS/DS/REM at that window", "Bartlett factor, within bouts",
                  "window, within-bout rule (s)", "hypnogram cap (s)", "aTDS used L/step/lag/tol"], trs,
                 caption="Bartlett factor: slowest signal per subject, median over subjects.")
    out += """<p><b>Cap sweep.</b> The cap was also fixed at 90, 120, 300 and 600 s (the tolerance is re-calibrated
at each window; at 600 s the window stops at the uncapped within-bout value). Below, the orange line is this sweep
plus aTDS and the published window with calibrated tolerance; the blue points use tolerance 1 (published, and the
aTDS window with tolerance 1). The vertical distance between blue and orange at the same window is the effect of
the tolerance, the slope along a line that of the window.</p>"""
    for key, name in COHORTS:
        if key not in R:
            continue
        r = R[key]
        caps = sorted([s for s in r["params"] if s.startswith("atds_cap")] + ["atds", "pub_caltol"],
                      key=lambda s: r["params"][s]["window"])
        tol1 = ["published", "atds_tol1"]
        figs = []

        def pts(sets, getter):
            o = []
            for s in sets:
                v = getter(s)
                if v:
                    o.append((r["params"][s]["window"], *v, f"tol {r['params'][s]['tolerance']}, {s}"))
            return o

        for c in ["LS-DS", "W-DS", "REM-DS"]:
            g = lambda s, c=c: (lambda row: (row["dz"], *row["ci"]) if row else None)(crow(r, "n_links_sm", c, s))
            figs.append(sweep([(1, "tolerance 1", pts(tol1, g)), (2, "calibrated tolerance", pts(caps, g))],
                              f"{c}, significant links", "dz"))
        acc = lambda s: (100 * r["stage_classification"][s]["accuracy"], None, None)
        figs.append(sweep([(1, "tolerance 1", pts(tol1, acc)), (2, "calibrated tolerance", pts(caps, acc))],
                          "Stage classification", "accuracy, %"))
        if "apnea_events" in r:
            ap = lambda s: (r["apnea_events"][s]["dz_event_minus_clean"], *r["apnea_events"][s]["ci"])
            figs.append(sweep([(1, "tolerance 1", pts(tol1, ap)), (2, "calibrated tolerance", pts(caps, ap))],
                              "Apnea events vs event-free (LS)", "dz"))
        out += f"<h3>{esc(name)}</h3>" + legend([("s1", "tolerance 1"), ("s2", "calibrated tolerance")])
        out += '<div class="row">' + "".join(figure(s, "") for s in figs if s) + "</div>"
        trs = []
        for s in ["published", "atds_tol1"] + caps:
            row = crow(r, "n_links_sm", "LS-DS", s)
            sc = r["stage_classification"][s]
            ap = r.get("apnea_events", {}).get(s)
            trs.append([esc(s), pstr(r, s), f"{f(row['dz'])} {fci(row['ci'])}", f(row["mean_diff"], 1),
                        f"{100 * sc['accuracy']:.0f} % (n {sc['n_subjects']})",
                        f"{f(ap['dz_event_minus_clean'])} (n {ap['n']})" if ap else "–"])
        out += table(["setting", "L/step/lag/tol", "LS-DS dz", "LS-DS mean diff. (links)", "classification",
                      "apnea dz"], trs, num_from=2)
    out += note("window")
    return out


def corr_tables(trs, rho_label):
    head = ["metric", "stage", "setting", "n", rho_label, "95 % CI", "p"]
    main = [t for t in trs if t[0] in ("n_links_sm", "mean_tds")]
    rest = [t for t in trs if t[0] not in ("n_links_sm", "mean_tds")]
    out = table(head, main, num_from=3)
    if rest:
        out += ("<details><summary>By link type (brain–brain, brain–organ, organ–organ significant links)</summary>"
                + table(head, rest, num_from=3) + "</details>")
    return out


def ch_age(R):
    out = """
<p><b>Question.</b> How do the stage networks depend on age? Spearman ρ of each per-subject, per-stage score with
age, 95 % bootstrap CI (1000 resamples), p from the t approximation. Uncorrected for the 4 stages × metrics ×
settings.</p>"""
    for key, name in COHORTS:
        if key not in R or key.endswith("_apnea"):
            continue
        r = R[key]
        rows = [x for x in r["correlations"] if x["covariate"] == "age" and x["setting"] in ("published", "atds")
                and x["metric"] in ("n_links_sm", "mean_tds", "n_links_sm_brain-brain", "n_links_sm_brain-organ",
                                    "n_links_sm_organ-organ")]
        trs = [[esc(x["metric"]), x["stage"], "aTDS" if x["setting"] == "atds" else "published", x["n"], f(x["rho"]),
                fci(x["ci"]), fp(x["p"])] for x in rows]
        ages = [s.get("age") for s in r["subjects"]]
        out += f"<h3>{esc(name)}</h3>"
        figs = []
        for st in ["LS", "DS"]:
            k = STAGES.index(st)
            for s, si in [("published", 1), ("atds", 2)]:
                y = [v[k] for v in r["metrics"]["n_links_sm"][s]]
                figs.append(figure(scatter(ages, y, f"{st}, {'aTDS' if si == 2 else 'published'}", "age (years)",
                                           "significant links", si), ""))
        out += legend([("s1", "published"), ("s2", "aTDS")]) + '<div class="row">' + "".join(figs) + "</div>"
        out += corr_tables(trs, "ρ")
        out += note(f"age_{key}")
    return out


def ch_apnea(R):
    out = """
<p><b>Question.</b> How does sleep apnea change the networks? Two analyses, run only where respiratory events are
scored (UCDDB here; SHHS once run): (a) between subjects, Spearman ρ of the per-stage scores with AHI, partial on
age; (b) within subjects, light-sleep windows with ≥ 10 s of scored apnea/hypopnea against event-free light-sleep
windows. For (b) the score is the TDS excess over the rotation null in the same window class, averaged over links,
and the effect is the paired dz (event − event-free) over subjects.</p>"""
    found = False
    for key, name in COHORTS:
        if key not in R or "apnea_events" not in R[key] or key.endswith("_stage"):
            continue
        found = True
        r = R[key]
        rows = [x for x in r["correlations"] if x["covariate"] == "ahi" and x["setting"] in ("published", "atds")
                and x["metric"] in ("n_links_sm", "mean_tds", "n_links_sm_brain-brain", "n_links_sm_brain-organ",
                                    "n_links_sm_organ-organ")]
        out += f"<h3>{esc(name)}: AHI between subjects</h3>"
        out += corr_tables([[esc(x["metric"]), x["stage"], "aTDS" if x["setting"] == "atds" else "published", x["n"],
                             f(x["rho"]), fci(x["ci"]), fp(x["p"])] for x in rows], "partial ρ (age)")
        ahi = [s.get("ahi") for s in r["subjects"]]
        k = STAGES.index("LS")
        out += legend([("s1", "published"), ("s2", "aTDS")]) + '<div class="row">' + "".join(
            figure(scatter(ahi, [v[k] for v in r["metrics"]["n_links_sm"][s]], f"LS, {lab}", "AHI (events/h)",
                           "significant links", si), "")
            for s, si, lab in [("published", 1, "published"), ("atds", 2, "aTDS")]) + "</div>"
        ev = r["apnea_events"]
        out += f"<h3>{esc(name)}: event vs event-free light-sleep windows</h3>"
        out += '<div class="row">' + "".join(
            figure(slopes(ev[s]["per_subject"], f"{lab}: TDS excess over rotation null (%)", si), "one line per subject")
            for s, si, lab in [("published", 1, "published"), ("atds", 2, "aTDS")]) + "</div>"
        out += table(["setting", "L/step/lag/tol", "n", "TDS event-free / event (%)", "excess event-free / event (%)",
                      "dz (event − event-free)", "95 % CI", "Wilcoxon p"],
                     [[ABL_LABEL.get(s, s), pstr(r, s), v["n"], f"{f(v['tds_clean'], 1)} / {f(v['tds_event'], 1)}",
                       f"{f(v['excess_clean'], 1)} / {f(v['excess_event'], 1)}", f(v["dz_event_minus_clean"]),
                       fci(v["ci"]), fp(v["p_wilcoxon"])]
                      for s, v in sorted(ev.items(), key=lambda kv: r["params"][kv[0]]["window"])], num_from=2)
    if not found:
        out += "<p>No cohort with scored respiratory events in the results.</p>"
    out += note("apnea")
    return out


def ch_impl(R):
    bc = R.get("brief_check")
    out = """
<p>aTDS is an option of the package, not a separate script:</p>
<pre>import pyTDS
p = pyTDS.adaptive_params(signals)                       # brief's rule, one system (T x N) or a cohort (list of T_k x N)
r = pyTDS.tds(x, y, params="adaptive")                   # derive from the pair, then run TDS
M = pyTDS.tds_matrix(X, params="adaptive")               # one parameter set for all links of X
cap = pyTDS.stage_window_cap(hypnograms)                 # upper limit for stage-wise networks
p = pyTDS.adaptive_params(cohort, hypnograms=hypnograms, max_window=cap)
null = pyTDS.stages.stage_matched_null(systems, hypnograms, p)   # stage-matched cross-subject null</pre>
<p>The code in <code>pyTDS/adaptive.py</code> is the brief's <code>adaptive.py</code> (Bartlett rule) plus its
<code>calib()</code> (tolerance: largest t with mean + 2 SE of the rotation-null score ≤ 5 %), with four
additions: (a) <code>max_window</code>, a hard upper limit that wins over the 61-sample floor; (b)
<code>stage_window_cap()</code>, that limit computed from the hypnograms; (c) <code>hypnograms=</code>, the
Bartlett factor measured inside stage bouts; (d) for a cohort, one parameter set from the median over subjects, and a
rhythm caps the max lag only if it is found in at least half of the subjects (for one recording this is the
brief's rule).</p>
<p><b>Check that pyTDS reproduces the brief.</b> With the additions off (no <code>max_window</code>, no
<code>hypnograms</code>, one recording) the brief's code and <code>pyTDS.adaptive_params</code> were run with the
same settings. Three variants: pyTDS; the brief's code on the current pyTDS core; the brief's code on the core of
the brief's own branch (the core has since been vectorized).</p>"""
    if bc:
        trs = []
        for sysname, vals in bc["systems"].items():
            trs.append([esc(sysname)] + ["/".join(str(vals[v][k]) for k in ("window", "step", "max_lag", "tolerance"))
                                         for v in ("pytds", "brief_current_core", "brief_own_core")]
                       + ["identical" if len({json.dumps(vals[v], sort_keys=True) for v in vals}) == 1 else "<b>DIFFERENT</b>"])
        out += table(["recording", "pyTDS", "brief, current core", "brief, own core", "result"], trs,
                     caption=esc(bc.get("note", "")))
    out += """<p>The check is in the test suite: <code>tests/test_brief_reproduction.py</code> runs a verbatim copy of
the brief's functions (<code>tests/_brief_reference.py</code>) against pyTDS on the delta/sigma benchmark (expected
1760/880/879/103) and on three synthetic systems covering the unclipped Bartlett window, the rhythm cap on the max
lag with a failed calibration, and calibration-pair subsampling (more than 50 pairs). On the Sleep-EDF nights the
window hits the 10 % ceiling, so there the check covers max lag and tolerance but not the Bartlett window
itself.</p>"""
    return out


def ch_limits(R):
    return """
<ul>
<li><b>Stand-ins, not SHHS.</b> Challenge 2018: MGH sleep-clinic patients (referred, so few are fully
healthy: only 112 of 771 eligible have AHI &lt; 5), C3-M2/C4-M1, E1-M2, chin EMG, ECG, chest belt; AHI here is the
dataset's scored apneas + hypopneas per hour of sleep, which need not match SHHS's AHI definitions. Sleep-EDF SC: 78 mostly healthy subjects aged 25–101, 2 EEG derivations
(Fpz-Cz, Pz-Oz), EOG, chin EMG and oro-nasal breathing, <b>no ECG</b> (no heart-rate node), hypnograms in R&amp;K
(S3+S4 = DS). UCDDB: 25 adults referred for suspected sleep-disordered breathing (AHI 2–91), C3/C4, EOG, chin EMG,
heart rate, breathing. SHHS has C3/C4, ECG, airflow and a far larger, older, community sample; its numbers can
differ.</li>
<li><b>Small samples.</b> n = 25 (UCDDB) is small for between-subject correlations; bootstrap CIs are wide and
uncorrected. Treat single p-values below 0.05 as leads, not findings.</li>
<li><b>dz near the ceiling.</b> In light sleep most links are significant under both settings, which shrinks the SD
of the differences. A larger dz with an unchanged mean difference reflects lower between-subject variance, not a
larger stage effect. Both are reported.</li>
<li><b>Different scales.</b> Mean TDS is not comparable between settings in absolute terms (longer window and wider
tolerance raise both the real and the null scores); use the excess over the null or the dz.</li>
<li><b>Tolerance-1 ablation.</b> With the aTDS window and tolerance 1 the null TDS is almost always 0, so its 95th
percentile is 0 and every link with any stable window counts as significant. Its link counts are therefore not a
calibrated test.</li>
<li><b>Same nulls used to calibrate and to test.</b> The aTDS tolerance is calibrated on rotations, and the rotation
null then tests the links. The stage-matched null is independent of the calibration.</li>
<li><b>Apnea windows.</b> Event windows contain the large, quasi-periodic swings in breathing, heart rate and
arousal-related EEG power that the events cause. Higher TDS there may reflect this common drive as much as a
change of network coupling. With longer windows, fewer event-free light-sleep windows remain in severe subjects.</li>
<li><b>Deep-sleep coverage.</b> A stage counts for a subject only with ≥ 3 windows that are ≥ 80 % that stage. Longer
windows lose short DS bouts: on Sleep-EDF 56 of 78 subjects have DS at 60 s, 42 at 220 s. Contrasts are paired on
subjects that have both stages under every setting compared (37 for DS contrasts on Sleep-EDF), and older subjects
drop out first, which matters for the age analysis in DS.</li>
<li><b>Stage classification</b> has no CI, and the number of subjects with all four stages differs between settings.</li>
</ul>
<p>Data: PhysioNet/CinC Challenge 2018 1.0.0 (training set; selection by <code>select_cinc2018.py</code>), Sleep-EDF
Expanded 1.0.0 (sleep-cassette, first available night per subject) and UCDDB 1.0.0;
every file matched PhysioNet's SHA-256 list. Seeds fixed (0). 200 stage-matched draws per link, 10 rotations per
link and subject, 5000 bootstrap resamples for dz. The derived numbers are in <code>results/*.json</code>. This
page is generated by <code>experiments/sleep_networks/report.py</code>.</p>"""


VERDICT_CLASS = {"good": "v-good", "mixed": "v-mixed", "negative": "v-neg", "blocked": "v-block", "done": "v-good"}


def bottom_line():
    rows = NOTES.get("bottom_line")
    if not rows:
        return ""
    body = "".join(
        f'<tr><td><b>{r["n"]}. {r["request"]}</b></td><td>{r["did"]}</td><td>{r["result"]}</td>'
        f'<td><span class="verdict {VERDICT_CLASS.get(r["verdict"].split()[0].lower().strip(":"), "v-mixed")}">{r["verdict"]}</span></td></tr>'
        for r in rows)
    return ('<h2 id="bottom">Bottom line, request by request</h2><div class="tw"><table class="bl"><thead><tr>'
            '<th>Ronny asked</th><th>What we did</th><th>Result</th><th>Verdict</th></tr></thead>'
            f'<tbody>{body}</tbody></table></div>')


def summary(R):
    t = NOTES.get("summary")
    return bottom_line() + (f'<div class="summary">{t}</div>' if t else "")


CSS = """
:root{color-scheme:light;--surface:#ffffff;--bg:#fafaf9;--text:#191919;--text2:#5f5f5f;--grid:#e6e6e6;--rule:#d9d9d9;
--s1:#257de0;--s2:#f47230;--note:#f3f6fb;--warn:#fff6e8;--code:#f2f2f0;--good:#0b7a2a;--mixed:#9a6700;--neg:#b42318}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){color-scheme:dark;--surface:#191919;--bg:#121212;
--text:#efefef;--text2:#a3a3a3;--grid:#2e2e2e;--rule:#3a3a3a;--s1:#338ced;--s2:#e76624;--note:#1c2330;--warn:#2b2317;--code:#222;--good:#4ac26b;--mixed:#e3b341;--neg:#f47067}}
:root[data-theme="dark"]{color-scheme:dark;--surface:#191919;--bg:#121212;--text:#efefef;--text2:#a3a3a3;--grid:#2e2e2e;
--rule:#3a3a3a;--s1:#338ced;--s2:#e76624;--note:#1c2330;--warn:#2b2317;--code:#222;--good:#4ac26b;--mixed:#e3b341;--neg:#f47067}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--text);font:15px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
main{max-width:980px;margin:0 auto;padding:24px 16px 64px;background:var(--surface)}
h1{font-size:1.6rem;margin:.2em 0 .1em}h2{font-size:1.25rem;margin:2.2em 0 .4em;padding-top:.6em;border-top:1px solid var(--rule)}
h3{font-size:1.05rem;margin:1.6em 0 .4em}h4{font-size:.95rem;margin:1.4em 0 .3em}
.sub{color:var(--text2);margin:0 0 1em}
.banner{background:var(--warn);border-radius:8px;padding:10px 14px;margin:1em 0}
.summary{background:var(--note);border-radius:8px;padding:6px 16px;margin:1em 0}
.note{background:var(--note);border-radius:8px;padding:10px 14px;margin:1em 0}
nav ol{columns:2;margin:.4em 0}
code,pre{font:13px/1.45 ui-monospace,SFMono-Regular,Menlo,monospace;background:var(--code);border-radius:4px}
code{padding:1px 4px}pre{padding:10px 12px;overflow-x:auto}
.tw{overflow-x:auto;margin:.8em 0}
table{border-collapse:collapse;font-size:13px;min-width:100%}
caption{caption-side:bottom;text-align:left;color:var(--text2);font-size:12.5px;padding-top:4px}
th,td{padding:4px 8px;border-bottom:1px solid var(--grid);text-align:left;vertical-align:top}
th{font-weight:600;border-bottom:1px solid var(--rule)}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
.m{color:var(--text2);font-size:12px;display:block}
.row{display:flex;flex-wrap:wrap;gap:8px 18px}
figure{margin:.6em 0;flex:0 1 300px;min-width:0}figure:has(svg[viewBox^="0 0 640"]){flex:1 1 100%}
figcaption{color:var(--text2);font-size:12.5px}
svg.chart{width:100%;height:auto;display:block;overflow:visible}
.chart .grid{stroke:var(--grid);stroke-width:1}.chart .zero{stroke:var(--text2)}
.chart .tick{fill:var(--text2);font-size:11px}.chart .ct{fill:var(--text);font-size:12.5px;font-weight:600}
.chart .lab{fill:var(--text);font-size:12px}.chart .b{font-weight:600}
.chart .hit{fill:transparent}.chart .mk:hover circle{stroke:var(--text)}
details{margin:.6em 0}summary{cursor:pointer;color:var(--text2)}
.bl td{font-size:13.5px;line-height:1.45}.bl td:first-child{width:18%}.bl td:last-child{white-space:nowrap}
.verdict{display:inline-block;padding:2px 8px;border-radius:10px;font-size:12px;font-weight:600;border:1px solid currentColor}
.v-good{color:var(--good)}.v-mixed{color:var(--mixed)}.v-neg{color:var(--neg)}.v-block{color:var(--text2)}
.legend{display:flex;flex-wrap:wrap;gap:4px 16px;font-size:13px;color:var(--text);margin:.4em 0}
.legend i{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:6px;vertical-align:-1px}
"""


def build(R):
    chapters = [
        ("shhs", "1. SHHS (NSRR): not run here", ch_shhs()),
        ("stages", "2. Sleep-stage differences: published vs aTDS", ch_stages(R)),
        ("nulls", "3. Two nulls: stage-matched cross-subject surrogates and rotations", ch_nulls(R)),
        ("window", "4. Upper limit for the window, and the cap sweep", ch_window(R)),
        ("age", "5. Age", ch_age(R)),
        ("apnea", "6. Sleep apnea", ch_apnea(R)),
        ("impl", "7. aTDS inside pyTDS", ch_impl(R) + "<h3>Limitations, data and methods</h3>" + ch_limits(R)),
    ]
    nav = "<nav><ol>" + "".join(f'<li><a href="#{k}">{esc(t.split(". ", 1)[1])}</a></li>' for k, t, _ in chapters) + "</ol></nav>"
    body = "".join(f'<h2 id="{k}">{esc(t)}</h2>{c}' for k, t, c in chapters)
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>aTDS sleep networks</title>
<style>{CSS}</style></head><body><main>
<h1>aTDS on sleep networks: answers to Ronny Bartsch's requests</h1>
<p class="sub">pyTDS, stage-wise physiological networks, published TDS parameters vs adaptive TDS (aTDS).
Generated by <code>experiments/sleep_networks/report.py</code> from <code>results/*.json</code>.</p>
<div class="banner"><b>Open stand-ins, not SHHS.</b> SHHS could not be used: NSRR access needs an institutional
account. The main stand-in is the open PhysioNet/CinC Challenge 2018 set (MGH sleep clinic, SHHS-like montage with
C3/C4, ECG and chest belt, scored stages and apneas, age and sex): 112 subjects with AHI &lt; 5 for stages and age, 157 in
four AHI groups for apnea. Sleep-EDF (78) and UCDDB (25) are smaller additional cohorts. CIs are wide and nothing is
corrected across the many comparisons. Read the numbers as a first look, not as SHHS results.</div>
{summary(R)}
{ch_overview(R)}
{nav}{body}
</main></body></html>"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    R = {}
    for key, _ in COHORTS + [("brief_check", "")]:
        p = os.path.join(a.results, f"{key}.json")
        if os.path.exists(p):
            with open(p) as fh:
                R[key] = json.load(fh)
    if os.path.exists(NOTES_FILE):
        with open(NOTES_FILE) as fh:
            NOTES.update(json.load(fh))
    out = a.out or os.path.join(a.results, "report.html")
    with open(out, "w") as fh:
        fh.write(build(R))
    print("wrote", out, "cohorts:", [k for k in R if k != "brief_check"])


if __name__ == "__main__":
    main()
