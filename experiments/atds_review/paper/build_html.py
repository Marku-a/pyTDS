"""Build atds_review.html and atds_review_embedded.html from atds_review.tex.

Usage (from the repo root or anywhere):
    python experiments/atds_review/paper/build_html.py

Needs pandoc on PATH. The tex is the single source; this script converts it with
pandoc (MathML, numbered sections), resolves \\cite keys to numbered references,
numbers figure/table captions, applies inline CSS, adds the HTML-only author
notes box, and writes a second copy with figures embedded as base64 data URIs.
"""
import base64
import html
import pathlib
import re
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
TEX = HERE / "atds_review.tex"
OUT = HERE / "atds_review.html"
OUT_EMB = HERE / "atds_review_embedded.html"

CSS = """
body { font-family: Georgia, 'Times New Roman', 'DejaVu Serif', serif; font-size: 17px; line-height: 1.55;
       color: #1a1a1a; background: #fdfdfd; max-width: 780px; margin: 0 auto; padding: 2em 1.2em 4em; }
h1.title { font-size: 1.7em; line-height: 1.25; text-align: center; margin-bottom: .3em; }
p.author { text-align: center; font-style: italic; margin-top: 0; }
h1 { font-size: 1.35em; margin-top: 2em; border-bottom: 1px solid #ccc; padding-bottom: .15em; }
h2 { font-size: 1.12em; margin-top: 1.6em; }
.abstract { background: #f4f4f0; border-left: 4px solid #8a8a7a; padding: .6em 1em; margin: 1.5em 0; }
.abstract-title { font-weight: bold; font-variant: small-caps; margin-bottom: .3em; }
.header-section-number { margin-right: .5em; color: #555; }
code { font-family: 'DejaVu Sans Mono', Menlo, Consolas, monospace; font-size: .86em; background: #f0f0f0;
       padding: 0 .2em; border-radius: 2px; }
.tablewrap { overflow-x: auto; margin: 1.2em 0; }
table { border-collapse: collapse; width: 100%; font-size: .78em; line-height: 1.35;
        border-top: 2px solid #333; border-bottom: 2px solid #333; }
caption { caption-side: top; text-align: left; font-size: 1.05em; padding: .4em 0; }
th { border-bottom: 1px solid #333; text-align: left; padding: .35em .45em; vertical-align: bottom; }
td { padding: .3em .45em; vertical-align: top; border-top: 1px solid #e3e3e3; }
tr:nth-child(even) td { background: #fafaf7; }
figure { margin: 1.8em 0; text-align: center; }
figure img { max-width: 100%; height: auto; border: 1px solid #ddd; }
figcaption { text-align: left; font-size: .9em; margin-top: .5em; }
.fignote { font-size: .9em; background: #f6f6f6; border: 1px dashed #aaa; padding: .5em .8em; }
.citation a, a.cite { text-decoration: none; }
ol.refs { font-size: .88em; padding-left: 2.2em; }
ol.refs li { margin-bottom: .35em; }
.authornotes { border: 2px solid #555; background: #fbfaf4; padding: .4em 1.2em 1em; margin: 2.5em 0; }
.authornotes h1 { border: none; margin-top: .6em; }
.authornotes h2 { margin-top: 1em; }
a { color: #1f4e8c; }
math { font-size: 1.05em; }
"""

FIG_NOTE = ("<p class=\"fignote\">Figures are referenced by relative path "
            "(<code>figures/fig1_slowdown.png</code> &hellip; <code>figures/fig6_samplerate.png</code>). "
            "They live in the repository folder <code>experiments/atds_review/paper/figures/</code>; open this file "
            "from that folder, or use <code>atds_review_embedded.html</code>, which embeds them.</p>")

AUTHOR_NOTES = """
<section class="authornotes" id="author-notes">
<h1>Author notes (not part of the manuscript)</h1>
<h2>Target venues, ranked by fit</h2>
<ol>
<li><strong>Physiological Measurement</strong> &mdash; best fit: methods evaluation of a physiological coupling
measure on public PhysioNet data, with negative findings stated plainly. The weak point for this venue is that the
physiological controls (cross-subject pairs of periodic signals) are trivial, which reviewers there will notice.</li>
<li><strong>Frontiers in Network Physiology</strong> &mdash; the community that uses TDS; the sleep-network result
(calibrated tolerance at 60&nbsp;s, 7/9) and the S12 negative result matter most to it. Risk: a negative result
about the field's own measure may meet resistance.</li>
<li><strong>PLOS ONE</strong> &mdash; publishes sound methods and negative results without a novelty bar;
fits the low originality. Requires full data and code availability, which is already in place.</li>
<li><strong>Chaos</strong> &mdash; fits the synthetic and multi-field parts (Rulkov maps, long-memory noise,
climate and process data); weaker fit for the physiology and sleep material, and the originality is low for it.</li>
<li><strong>A negative-results or methods-reproducibility venue</strong> (a journal or article type dedicated to
negative or replication results) &mdash; honest fit for the "then vs now" reversal table and the pre-registered
design; lower visibility in network physiology.</li>
</ol>
<p>No impact factors, acceptance rates or acceptance chances are claimed here.</p>
<h2>What reviewers would still demand</h2>
<ul>
<li>Rate-matched and all-pairs cross-subject controls, so that physiological AUCs measure coupling rather than
heart-rate or cadence mismatch.</li>
<li>A pre-registered (not post-hoc) false-positive criterion that is feasible at the available sample sizes, and a
matched-FPR ROC comparison (E10).</li>
<li>IAAFT null size on nonlinear generators, not only Gaussian AR data.</li>
<li>An <i>n</i><sub>eff</sub> sweep for the 30-independent-samples constant (E8), and a pair-specific Bartlett factor
(&Sigma; r<sub>x</sub> r<sub>y</sub>) instead of the slowest signal's.</li>
<li>Field-limit sweeps outside sleep, and sourced limits for the fields that have none; a blind test of the 120&nbsp;s
sleep limit on a cohort not used to choose it.</li>
<li>Link-level drivers, stage purity and null size for the sleep networks (E13).</li>
<li><code>xcorr</code> with a variant-independent maximum lag in S1&ndash;S11 (done only in S12).</li>
<li>A physiological ceiling on the calibrated tolerance, and delay references that are independent and agree
(PTT polarity, the two apnea references).</li>
<li>A fix for the pyTDS NaN issue (windows with NaN labelled stable) before any further use of the code on gappy data.</li>
<li>The network experiment with a common driver (S10), pre-registered in v1.3, run and reported.</li>
<li>SHHS or another large independent sleep cohort.</li>
</ul>
</section>
"""


def bib_order(tex: str) -> dict:
    keys = re.findall(r"\\bibitem\{([^}]+)\}", tex)
    return {k: i + 1 for i, k in enumerate(keys)}


def compress(nums):
    nums = sorted(set(nums))
    out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        if j - i >= 2:
            out.append((nums[i], nums[j]))
        else:
            out.extend((n, n) for n in nums[i:j + 1])
        i = j + 1
    parts = []
    for a, b in out:
        if a == b:
            parts.append(f'<a class="cite" href="#ref-{a}">{a}</a>')
        else:
            parts.append(f'<a class="cite" href="#ref-{a}">{a}</a>&ndash;<a class="cite" href="#ref-{b}">{b}</a>')
    return "[" + ", ".join(parts) + "]"


def build() -> str:
    tex = TEX.read_text()
    order = bib_order(tex)
    raw = subprocess.run(["pandoc", str(TEX), "-f", "latex", "-t", "html5", "--mathml",
                          "--number-sections", "-s"], capture_output=True, text=True, check=True).stdout

    # citations
    def cite(m):
        keys = m.group(1).split()
        missing = [k for k in keys if k not in order]
        if missing:
            raise SystemExit(f"unknown cite keys {missing}")
        return '<span class="citation">' + compress([order[k] for k in keys]) + "</span>"
    raw = re.sub(r'<span\s+class="citation"\s+data-cites="([^"]*)"\s*></span>', cite, raw)

    # bibliography -> numbered list
    m = re.search(r'<div class="thebibliography">(.*?)</div>', raw, re.S)
    paras = re.findall(r"<p>(.*?)</p>", m.group(1), re.S)
    paras = [p for p in paras if not re.fullmatch(r"\s*<span>99</span>\s*", p)]
    if len(paras) != len(order):
        raise SystemExit(f"bib mismatch {len(paras)} vs {len(order)}")
    items = "\n".join(f'<li id="ref-{i + 1}">{p}</li>' for i, p in enumerate(paras))
    refs = f'<h1 class="unnumbered" id="references">References</h1>\n<ol class="refs">\n{items}\n</ol>'
    raw = raw[:m.start()] + AUTHOR_NOTES + refs + raw[m.end():]

    # caption numbering (pandoc's ref numbers follow document order, so do these)
    n = [0]
    def figcap(mm):
        n[0] += 1
        return f"<figcaption><strong>Figure {n[0]}.</strong> "
    raw = re.sub(r"<figcaption>", figcap, raw)
    t = [0]
    def tabcap(mm):
        t[0] += 1
        return f"<caption><strong>Table {t[0]}.</strong> "
    raw = re.sub(r"<caption>", tabcap, raw)
    raw = re.sub(r"(<table>.*?</table>)", r'<div class="tablewrap">\1</div>', raw, flags=re.S)

    # appendix heading: letter instead of the running section number
    raw = re.sub(r'(<h1\s+data-number="[^"]*"\s+id="app:thenvsnow"><span\s+class="header-section-number">)[^<]*(</span>)',
                 r"\1Appendix A\2", raw)

    # figures note before the figure section
    raw = raw.replace('<h1 class="unnumbered" id="figures">Figures</h1>',
                      '<h1 class="unnumbered" id="figures">Figures</h1>\n' + FIG_NOTE, 1)

    # replace pandoc default CSS
    raw = re.sub(r"<style>.*?</style>", "<style>" + CSS + "</style>", raw, count=1, flags=re.S)
    raw = raw.replace("<title>", "<title>", 1)
    return raw


def embed(doc: str) -> str:
    def rep(m):
        p = HERE / m.group(1)
        b64 = base64.b64encode(p.read_bytes()).decode()
        return f'src="data:image/png;base64,{b64}"'
    return re.sub(r'src="(figures/[^"]+\.png)"', rep, doc)


if __name__ == "__main__":
    doc = build()
    OUT.write_text(doc)
    OUT_EMB.write_text(embed(doc))
    print("wrote", OUT, "and", OUT_EMB)
