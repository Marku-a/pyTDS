"""P1 sleep-stage networks: rerun the old experiments/sleep_networks pipeline on current master with the
SPEC v1 variants (experiments/atds_review/SPEC.md §1, §2, §3 P1). The old modules are imported unchanged
(sys.path) and wrapped: `analysis.make_settings` is replaced, the null-setting list is overridden, the
cohort -> node-name lookup is patched. Nothing in experiments/sleep_networks, pyTDS or tests is edited.

    python sleep.py fetch   <sleepedf|ucddb|cinc2018> [--smoke] [--max N]
    python sleep.py prepare <sleepedf|ucddb|cinc2018> [--smoke] [--max N] [--workers 4] [--keep-raw]
    python sleep.py analyse <sleepedf|ucddb|cinc_stage|cinc_apnea> [--smoke] [--workers 4]
    python sleep.py smoke                      # fetch+prepare+analyse, 4 Sleep-EDF + 3 UCDDB subjects

Data (never in git): raw in /home/user/data_atds/sleep/<dataset>/, caches in .../sleep/cache/<cohort>/
(smoke: .../sleep/smoke/...). Only the PhysioNet S3 mirror is used (physionet.org is blocked).
Results: results/sleep_<cohort>.json (same structure as the old results/*.json) + sleep_<cohort>_meta.json;
smoke: results/smoke/.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OLD = os.path.join(REPO, "experiments", "sleep_networks")
sys.path.insert(0, OLD)
sys.path.insert(0, REPO)

import analysis as A  # noqa: E402  (old pipeline)
import datasets as D  # noqa: E402
import prepare as P  # noqa: E402
import pyTDS  # noqa: E402
from pyTDS import TDSParams  # noqa: E402
from pyTDS.stages import stage_window_cap  # noqa: E402

DATA = "/home/user/data_atds/sleep"
S3 = "https://physionet-open.s3.amazonaws.com"
RESULTS = os.path.join(HERE, "results")
LIMIT_S = 120          # SPEC §2 sleep limit (seconds)
CAPS = (60, 90, 180, 300, 600)   # sweep; 120 is atds_limit
MAIN_NULL = ["published", "pub_caltol", "atds", "atds_nolimit", "atds_limit", "win_only"]
OLD_TO_NEW = {"published": "published", "pub_caltol": "pub_caltol", "atds": "atds (stage cap, same rule)",
              "atds_nocap": "atds_nolimit (NOT identical: old = whole-night Bartlett, tol 1, real scores only; "
                            "new = hypnogram-bout Bartlett, calibrated tol, both nulls)",
              "atds_tol1": "win_only (NOT identical: old = stage-cap window, tol 1; new = 120 s limit window, tol 1)",
              "atds_cap90": "atds_cap90", "atds_cap120": "atds_limit (same rule via max_window_seconds=120)",
              "atds_cap300": "atds_cap300", "atds_cap600": "atds_cap600",
              "(new)": "atds_cap60, atds_cap180"}
CINC = {"stage": "cinc_stage", "apnea": "cinc_apnea"}


# ───────────────────────────────────────────────────────────── S3 helpers

def _curl(url, dest=None):
    cmd = ["curl", "-sSf", "--retry", "3"] + (["-o", dest] if dest else []) + [url]
    r = subprocess.run(cmd, capture_output=True)
    if r.returncode:
        raise RuntimeError(f"curl {url}: {r.stderr.decode()[:200]}")
    return r.stdout


def s3_list(prefix):
    """[(key, size)] under prefix (paginated)."""
    from urllib.parse import quote
    out, token = [], None
    ns = "{http://s3.amazonaws.com/doc/2006-03-01/}"
    while True:
        url = f"{S3}/?list-type=2&prefix={quote(prefix)}" + (f"&continuation-token={quote(token)}" if token else "")
        root = ET.fromstring(_curl(url))
        out += [(c.findtext(ns + "Key"), int(c.findtext(ns + "Size"))) for c in root.iter(ns + "Contents")]
        if root.findtext(ns + "IsTruncated") == "true":
            token = root.findtext(ns + "NextContinuationToken")
        else:
            return out


def s3_get(key, dest, size=None):
    """Download S3 key to dest (skip if present with the right size); returns bytes."""
    if os.path.exists(dest) and (size is None or os.path.getsize(dest) == size):
        return os.path.getsize(dest)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + ".part"
    _curl(f"{S3}/{key}", tmp)
    os.replace(tmp, dest)
    return os.path.getsize(dest)


def _pget(items, workers=4):
    """items: [(key, dest, size)] -> [(dest, bytes)] downloaded in parallel."""
    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(lambda t: (t[1], s3_get(*t)), items))


# ───────────────────────────────────────────────────────────── paths / manifests

def base_dir(smoke):
    return os.path.join(DATA, "smoke") if smoke else DATA


def raw_dir(dataset, smoke):
    return os.path.join(base_dir(smoke), dataset)


def cache_dir(cohort, smoke):
    return os.path.join(base_dir(smoke), "cache", cohort)


def manifest_add(raw, entries):
    p = os.path.join(raw, "manifest.json")
    m = json.load(open(p)) if os.path.exists(p) else {}
    m.update({os.path.relpath(f, raw): b for f, b in entries})
    json.dump(m, open(p, "w"), indent=0)


# ───────────────────────────────────────────────────────────── fetch

def fetch_sleepedf(raw, max_n=None):
    pre = "sleep-edfx/1.0.0/sleep-cassette/"
    files = {k[len(pre):]: s for k, s in s3_list(pre)}
    first = {}                                       # subject -> (night, psg, hyp): first available night
    for f in sorted(files):
        if f.startswith("SC4") and f.endswith("-PSG.edf"):
            subj, night = f[3:5], int(f[5])
            hyp = [h for h in files if h.startswith(f[:6]) and h.endswith("-Hypnogram.edf")]
            if hyp and (subj not in first or night < first[subj][0]):
                first[subj] = (night, f, hyp[0])
    subjects = sorted(first)[:max_n] if max_n else sorted(first)
    items = [(f"sleep-edfx/1.0.0/SC-subjects.xls", os.path.join(raw, "SC-subjects.xls"), None)]
    for s in subjects:
        for f in first[s][1:]:
            items.append((pre + f, os.path.join(raw, f), files[f]))
    return len(subjects), _pget(items)


def fetch_ucddb(raw, max_n=None):
    pre = "ucddb/1.0.0/"
    files = {k[len(pre):]: s for k, s in s3_list(pre)}
    ids = sorted(f[:-4] for f in files if f.endswith(".rec") and "_" not in f)
    ids = ids[:max_n] if max_n else ids
    items = [(pre + "SubjectDetails.xls", os.path.join(raw, "SubjectDetails.xls"), None)]
    for i in ids:
        for e in (".rec", "_stage.txt", "_respevt.txt"):
            items.append((pre + i + e, os.path.join(raw, i + e), files[i + e]))
    return len(ids), _pget(items)


def cinc_meta(raw):
    """age-sex.csv + .hea + .arousal of every training record (small), then the selection as select_cinc2018."""
    pre = "challenge-2018/1.0.0/"
    listing = s3_list(pre + "training/")
    items = [(pre + "age-sex.csv", os.path.join(raw, "age-sex.csv"), None)]
    for k, s in listing:
        r = k.split("/")
        if len(r) == 5 and (k.endswith(".hea") or k.endswith(".arousal")):
            items.append((k, os.path.join(raw, r[3], r[4]), s))
    got = _pget(items, workers=8)
    mat = {k.split("/")[3]: s for k, s in listing if k.endswith(".mat") and not k.endswith("-arousal.mat")}
    json.dump(mat, open(os.path.join(raw, "mat_sizes.json"), "w"))
    return len(mat), got


def cinc_select(raw):
    import select_cinc2018 as SEL
    out = os.path.join(raw, "ids")
    argv, sys.argv = sys.argv, ["select_cinc2018.py", raw, out]   # defaults: n_stage 200, n_per_group 40, seed 0
    try:
        SEL.main()
    finally:
        sys.argv = argv
    return {c: sorted(open(os.path.join(out, f"ids_{c}.txt")).read().split()) for c in CINC}


def cmd_fetch(a):
    raw = raw_dir(a.dataset, a.smoke)
    os.makedirs(raw, exist_ok=True)
    t0 = time.time()
    n = a.max or (4 if a.smoke and a.dataset == "sleepedf" else 3 if a.smoke else None)
    if a.dataset == "sleepedf":
        k, got = fetch_sleepedf(raw, n)
    elif a.dataset == "ucddb":
        k, got = fetch_ucddb(raw, n)
    else:
        k, got = cinc_meta(raw)
        sel = cinc_select(raw)
        print("CinC selection:", {c: len(v) for c, v in sel.items()}, "union", len(set(sel["stage"]) | set(sel["apnea"])))
    manifest_add(raw, got)
    tot = sum(b for _, b in got)
    print(f"fetch {a.dataset}: {k} subjects/records, {len(got)} files, {tot / 1e6:.1f} MB, {time.time() - t0:.0f}s"
          f" ({tot / 1e6 / max(k, 1):.1f} MB per {'subject' if a.dataset != 'cinc2018' else 'record (meta only)'})")


# ───────────────────────────────────────────────────────────── prepare

def _timed_job(job):
    t = time.time()
    out, status = P._job(job)
    return out, status, time.time() - t


def _run_jobs(jobs, workers):
    done = {}
    with Pool(workers) as pool:
        for out, status, dt in pool.imap_unordered(_timed_job, jobs):
            done[out] = (status, dt)
            if status != "cached":
                print(os.path.basename(out), status, f"{dt:.0f}s", flush=True)
    return done


def cmd_prepare(a):
    raw = raw_dir(a.dataset, a.smoke)
    t0 = time.time()
    if a.dataset in ("sleepedf", "ucddb"):
        cache = cache_dir(a.dataset, a.smoke)
        os.makedirs(cache, exist_ok=True)
        jobs = (P.jobs_sleepedf if a.dataset == "sleepedf" else P.jobs_ucddb)(raw, cache)
        done = _run_jobs(jobs, a.workers)
        ok = [o for o, (s, _) in done.items() if s in ("ok", "cached")]
        _report_prepare(a.dataset, done, time.time() - t0, a.workers)
        if not a.keep_raw:                       # raw deleted once cached (small .xls kept)
            freed = 0
            for j in jobs:
                if j[3] in ok:
                    for f in j[1]:
                        if os.path.exists(f):
                            freed += os.path.getsize(f)
                            os.remove(f)
            print(f"deleted raw: {freed / 1e6:.0f} MB")
    else:
        prepare_cinc(a, raw, t0)


def _report_prepare(name, done, wall, workers):
    dts = [dt for s, dt in done.values() if s == "ok"]
    print(f"prepare {name}: {len(done)} jobs, ok {len(dts)}, failed {sum(s.startswith('FAILED') for s, _ in done.values())}; "
          f"wall {wall:.0f}s ({workers} workers) = {wall / max(len(done), 1):.1f}s per subject wall, "
          f"{np.mean(dts) if dts else float('nan'):.1f}s per subject CPU")


def prepare_cinc(a, raw, t0):
    sel = json.load(open(os.path.join(raw, "ids", "cohorts.json"))) if os.path.exists(os.path.join(raw, "ids", "cohorts.json")) \
        else {c: sorted(open(os.path.join(raw, "ids", f"ids_{c}.txt")).read().split()) for c in CINC}
    json.dump(sel, open(os.path.join(raw, "ids", "cohorts.json"), "w"))
    ids = sorted(set(sel["stage"]) | set(sel["apnea"]))
    if a.smoke or a.max:
        ids = ids[:(a.max or 1)]
    allc = os.path.join(base_dir(a.smoke), "cache", "cinc_all")
    os.makedirs(allc, exist_ok=True)
    sizes = json.load(open(os.path.join(raw, "mat_sizes.json")))
    done, dl_t, batch = {}, 0.0, max(2, a.workers)
    pre = "challenge-2018/1.0.0/training/"
    for b in range(0, len(ids), batch):
        recs = [r for r in ids[b:b + batch] if not os.path.exists(os.path.join(allc, r + ".npz"))]
        for r in ids[b:b + batch]:
            if r not in recs:
                done[os.path.join(allc, r + ".npz")] = ("cached", 0.0)
        if not recs:
            continue
        t = time.time()
        got = _pget([(f"{pre}{r}/{r}.mat", os.path.join(raw, r, r + ".mat"), sizes[r]) for r in recs], a.workers)
        dl_t += time.time() - t
        manifest_add(raw, got)
        jobs = P.jobs_cinc2018(raw, allc, ids=_tmp_ids(raw, recs))
        done.update(_run_jobs(jobs, a.workers))
        for r in recs:                            # keep disk use small
            if os.path.exists(os.path.join(allc, r + ".npz")) and not a.keep_raw:
                os.remove(os.path.join(raw, r, r + ".mat"))
        print(f"  batch {b // batch + 1}/{-(-len(ids) // batch)} done, {time.time() - t0:.0f}s", flush=True)
    for c, name in CINC.items():                  # cohort dirs = symlinks into cinc_all
        d = cache_dir(name, a.smoke)
        os.makedirs(d, exist_ok=True)
        for r in sel[c]:
            src = os.path.join(allc, r + ".npz")
            if os.path.exists(src) and not os.path.lexists(os.path.join(d, r + ".npz")):
                os.symlink(src, os.path.join(d, r + ".npz"))
    _report_prepare("cinc2018", done, time.time() - t0, a.workers)
    print(f"download time {dl_t:.0f}s of {time.time() - t0:.0f}s ({dl_t / max(len(ids), 1):.1f}s per record wall)")


def _tmp_ids(raw, recs):
    p = os.path.join(raw, "ids", "_batch.txt")
    open(p, "w").write("\n".join(recs) + "\n")
    return p


# ───────────────────────────────────────────────────────────── analyse (wraps old analysis.py)

def make_settings(subs, caps=CAPS, stability_anchor="end"):
    """Replacement for analysis.make_settings: SPEC v1 variants (see module docstring / OLD_TO_NEW)."""
    X = [s["X"] for s in subs]
    H = [s["stages"] for s in subs]
    seed = A.SEED
    cap = stage_window_cap(H, codes=A.CODES)
    base = TDSParams(stability_anchor=stability_anchor, fs=1.0)
    lim = replace(base, max_window_seconds=LIMIT_S)
    pub = base
    pc, ic = pyTDS.calibrate_tolerance(pub, A._calib_pairs(X), seed=seed)
    pa, ia = pyTDS.adaptive_params(X, hypnograms=H, max_window=cap, seed=seed, base=base, return_info=True)
    pn, inn = pyTDS.adaptive_params(X, hypnograms=H, seed=seed, base=base, return_info=True)
    pl, il = pyTDS.adaptive_params(X, hypnograms=H, seed=seed, base=lim, return_info=True)
    pw, iw = pyTDS.adaptive_params(X, hypnograms=H, calibrate=False, seed=seed, base=lim, return_info=True)
    settings = {"published": pub, "pub_caltol": pc, "atds": pa, "atds_nolimit": pn, "atds_limit": pl,
                "win_only": replace(pw, tolerance=1)}
    infos = {"pub_caltol": ic, "atds": ia, "atds_nolimit": inn, "atds_limit": il, "win_only": iw}
    for c in caps:
        p_, i_ = pyTDS.adaptive_params(X, hypnograms=H, seed=seed, base=replace(base, max_window_seconds=int(c)),
                                       return_info=True)
        settings[f"atds_cap{int(c)}"] = p_
        infos[f"atds_cap{int(c)}"] = i_
    info = {"stage_window_cap": cap, **{k: A._clean(v) for k, v in infos.items()}}
    return settings, info


class _G(dict):
    """analysis.G with the null-setting list replaced (analysis.main hard-codes it)."""
    null_settings: list = []

    def update(self, *a, **k):
        super().update(*a, **k)
        self["null_settings"] = list(self.null_settings)


_orig_w_sm = A.w_sm


def w_sm_main_only(k):
    """Stage-matched null only for MAIN_NULL (cap sweep: NaN) when --caps-null rot."""
    full = A.G["null_settings"]
    A.G["null_settings"] = [s for s in full if s in MAIN_NULL]
    try:
        k, out = _orig_w_sm(k)
    finally:
        A.G["null_settings"] = full
    for s in full:
        out.setdefault(s, np.full((A.G["n_draws"], 4), np.nan))
    return k, out


def cmd_analyse(a):
    cohort = a.cohort
    cache = cache_dir(cohort, a.smoke)
    out_dir = os.path.join(RESULTS, "smoke") if a.smoke else RESULTS
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"sleep_{cohort}.json")
    dataset = {"sleepedf": "sleepedf", "ucddb": "ucddb"}.get(cohort, "cinc2018")
    A._dataset_of = lambda cache_, subs: dataset
    G = _G()
    G.null_settings = MAIN_NULL + [f"atds_cap{c}" for c in CAPS]
    A.G = G
    if a.caps_null == "rot":
        A.w_sm = w_sm_main_only
    n_draws, n_rot = (a.n_draws or (20 if a.smoke else 200)), (a.n_rot or (2 if a.smoke else 10))
    A.make_settings = make_settings
    argv = [OLD + "/analysis.py", cache, out, "--n-draws", str(n_draws), "--n-rot", str(n_rot),
            "--workers", str(a.workers), "--caps", ",".join(map(str, CAPS)), "--stability-anchor", "end"]
    if a.smoke:
        argv += ["--max-subjects", "4"]
    t0 = time.time()
    sys.argv = argv
    A.main()
    wall = time.time() - t0
    res = json.load(open(out))
    n_sub = res["n_subjects"]
    print(f"analyse {cohort}: {n_sub} subjects, wall {wall:.0f}s = {wall / n_sub:.1f}s per subject "
          f"({a.workers} workers; n_draws {n_draws}, n_rot {n_rot})")
    print_tables(res)
    write_meta(a, res, out, wall, cache, n_draws, n_rot)
    _shrink(out)


def _shrink(out, limit=2_000_000):
    """Keep the json under 2 MB: round floats (only if needed)."""
    if os.path.getsize(out) <= limit:
        return
    def rnd(o):
        if isinstance(o, float):
            return float(f"{o:.5g}")
        if isinstance(o, list):
            return [rnd(v) for v in o]
        if isinstance(o, dict):
            return {k: rnd(v) for k, v in o.items()}
        return o
    json.dump(rnd(json.load(open(out))), open(out, "w"))
    print(f"rounded floats: {os.path.getsize(out) / 1e6:.2f} MB")


def print_tables(res):
    print("\nparams (window / step / max_lag / tolerance, 1-Hz samples)")
    print(f"{'variant':14s}{'window':>8s}{'step':>6s}{'lag':>6s}{'tol':>5s}  capped  uncapped_window")
    for k, p in res["params"].items():
        i = res["param_info"].get(k, {})
        print(f"{k:14s}{p['window']:8d}{p['overlap']:6d}{p['max_lag']:6d}{p['tolerance']:5d}  "
              f"{str(i.get('window_capped', '-')):6s}  {i.get('window_uncapped', '-')}")
    print("stage_window_cap", res["param_info"]["stage_window_cap"])
    for metric in ("n_links_sm", "mean_tds"):
        rows = res["contrasts"].get(metric, [])
        print(f"\ncontrasts [{metric}]: paired dz (95 % boot CI), gain vs published")
        print(f"{'contrast':8s}{'variant':14s}{'n':>4s}{'dz':>7s}  {'CI':>16s}{'gain':>7s}")
        for r in rows:
            if r["contrast"] not in ("LS-DS", "W-DS", "REM-DS", "LS-REM"):
                continue
            g = r.get("gain_vs_published")
            print(f"{r['contrast']:8s}{r['setting']:14s}{r['n']:4d}{r['dz']:7.2f}  "
                  f"[{r['ci'][0]:6.2f},{r['ci'][1]:6.2f}]{'' if g is None else f'{g:7.2f}'}")
    print("\nstage classification (LOSO acc):",
          {k: round(v["accuracy"], 3) for k, v in res["stage_classification"].items()})


def _git_head():
    return subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()


def write_meta(a, res, out, wall, cache, n_draws, n_rot):
    dataset = {"sleepedf": "sleepedf", "ucddb": "ucddb"}.get(a.cohort, "cinc2018")
    rawd = raw_dir(dataset, a.smoke)
    man = json.load(open(os.path.join(rawd, "manifest.json"))) if os.path.exists(os.path.join(rawd, "manifest.json")) else {}
    sub_ids = {s["subject"] for s in res["subjects"]}
    files = man                                  # every raw file fetched for this dataset (bytes)
    params = {}
    for k, p in res["params"].items():
        i = res["param_info"].get(k, {})
        params[k] = {"window": p["window"], "step": p["overlap"], "max_lag": p["max_lag"], "tolerance": p["tolerance"],
                     "fs": p["fs"], "max_window_seconds": p["max_window_seconds"], "window_s": p["window"],
                     "window_capped": i.get("window_capped"), "window_uncapped": i.get("window_uncapped"),
                     "window_ceiling": i.get("window_ceiling")}
    meta = {"git_head": _git_head(), "command": a.command,
            "wall_time_s": wall, "analysis_runtime_s": res.get("runtime_s"), "workers": a.workers,
            "n_draws": n_draws, "n_rot": n_rot, "caps_null": a.caps_null, "smoke": a.smoke,
            "nulls": {"both (stage-matched + rotation)": [s for s in res["params"] if s in MAIN_NULL or a.caps_null == "both"],
                      "rotation only": [] if a.caps_null == "both" else [s for s in res["params"] if s not in MAIN_NULL]},
            "variants": params, "stage_window_cap": res["param_info"]["stage_window_cap"],
            "old_to_new_names": OLD_TO_NEW, "limit_s": LIMIT_S, "stability_anchor": "end",
            "subjects": [s["subject"] for s in res["subjects"]], "n_subjects": res["n_subjects"],
            "files": files, "files_total_bytes": int(sum(files.values())),
            "cache_files": {os.path.basename(f): os.path.getsize(f) for f in sorted(glob.glob(os.path.join(cache, "*.npz")))
                            if os.path.basename(f)[:-4] in sub_ids}}
    p = out.replace(".json", "_meta.json")
    json.dump(meta, open(p, "w"), indent=1, default=str)
    print(f"wrote {out} ({os.path.getsize(out) / 1e6:.2f} MB), {p} ({os.path.getsize(p) / 1e6:.2f} MB)")


# ───────────────────────────────────────────────────────────── CLI

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for c in ("fetch", "prepare"):
        s = sub.add_parser(c)
        s.add_argument("dataset", choices=["sleepedf", "ucddb", "cinc2018"])
        s.add_argument("--max", type=int, default=None, help="first N subjects/records only")
        s.add_argument("--smoke", action="store_true")
        s.add_argument("--workers", type=int, default=4)
        s.add_argument("--keep-raw", action="store_true")
    s = sub.add_parser("analyse")
    s.add_argument("cohort", choices=["sleepedf", "ucddb", "cinc_stage", "cinc_apnea"])
    s.add_argument("--smoke", action="store_true")
    s.add_argument("--workers", type=int, default=4)
    s.add_argument("--n-draws", type=int, default=None)
    s.add_argument("--n-rot", type=int, default=None)
    s.add_argument("--caps-null", choices=["both", "rot"], default="both",
                   help="nulls for the cap sweep: both (as old pipeline) or rotation only (faster)")
    sub.add_parser("smoke")
    a = ap.parse_args()
    cmd = " ".join(["python", "experiments/atds_review/sleep.py"] + sys.argv[1:])
    if a.cmd == "smoke":
        for ds, co in (("sleepedf", "sleepedf"), ("ucddb", "ucddb")):
            for c in ("fetch", "prepare", "analyse"):
                sys.argv = ["sleep.py", c, co if c == "analyse" else ds, "--smoke"]
                print(f"\n===== {' '.join(sys.argv)} =====", flush=True)
                b = ap.parse_args(sys.argv[1:])
                b.command = " ".join(["python", "experiments/atds_review/sleep.py"] + sys.argv[1:])
                {"fetch": cmd_fetch, "prepare": cmd_prepare, "analyse": cmd_analyse}[c](b)
        return
    a.command = cmd
    {"fetch": cmd_fetch, "prepare": cmd_prepare, "analyse": cmd_analyse}[a.cmd](a)


if __name__ == "__main__":
    main()
