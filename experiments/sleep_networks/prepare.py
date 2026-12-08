"""Build the 1-Hz cache (one .npz per subject) for a cohort.

    python prepare.py sleepedf <raw_dir> <cache_dir>     # raw_dir: SC4ssN*-PSG.edf, *-Hypnogram.edf, SC-subjects.xls
    python prepare.py ucddb    <raw_dir> <cache_dir>     # raw_dir: ucddbNNN.rec, _stage.txt, _respevt.txt, SubjectDetails.xls
    python prepare.py shhs     <raw_dir> <cache_dir> [--visit shhs1] [--max N] [--ids ids.txt]
        # raw_dir laid out as the NSRR download: polysomnography/edfs/shhs1/*.edf,
        # polysomnography/annotations-events-nsrr/shhs1/*-nsrr.xml, datasets/shhs1-dataset-*.csv

Raw data stay where they are; only derived 1-Hz signals are written to <cache_dir> (keep it outside git;
for SHHS this is still NSRR data and is covered by your data-use agreement).
"""
from __future__ import annotations

import argparse
import glob
import os
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import datasets as D  # noqa: E402


def _job(args):
    kind, files, meta, out = args
    if os.path.exists(out):
        return out, "cached"
    try:
        d = {"sleepedf": D.load_sleepedf, "ucddb": D.load_ucddb, "shhs": D.load_shhs,
             "cinc2018": D.load_cinc2018}[kind](*files, meta=meta)
        D.save(d, out)
        return out, "ok"
    except Exception as e:  # keep going; report at the end
        return out, f"FAILED {type(e).__name__}: {e}"


def jobs_sleepedf(raw, cache):
    import pandas as pd
    info = pd.read_excel(os.path.join(raw, "SC-subjects.xls"))
    out = []
    for psg in sorted(glob.glob(os.path.join(raw, "SC4*-PSG.edf"))):
        b = os.path.basename(psg)
        subj, night = int(b[3:5]), int(b[5])
        hyp = glob.glob(os.path.join(raw, b[:6] + "*-Hypnogram.edf"))
        row = info[(info.subject == subj) & (info.night == night)]
        if not hyp or row.empty:
            continue
        meta = {"subject": f"SC{subj:02d}", "night": night, "age": int(row.age.iloc[0]),
                "female": int(row["sex (F=1)"].iloc[0] == 1)}
        out.append(("sleepedf", (psg, hyp[0]), meta, os.path.join(cache, f"SC{subj:02d}.npz")))
    return out


def jobs_ucddb(raw, cache):
    import pandas as pd
    info = pd.read_excel(os.path.join(raw, "SubjectDetails.xls"))
    out = []
    for _, r in info.iterrows():
        sid = str(r["Study Number"]).lower()
        files = tuple(os.path.join(raw, sid + e) for e in (".rec", "_stage.txt", "_respevt.txt"))
        if not all(os.path.exists(f) for f in files):
            continue
        meta = {"subject": sid, "ahi": float(r["PSG AHI"]), "age": float(r["Age"]), "bmi": float(r["BMI"]),
                "female": int(str(r["Gender"]).strip().upper() == "F")}
        out.append(("ucddb", files, meta, os.path.join(cache, sid + ".npz")))
    return out


SHHS_COVARIATES = ["age_s1", "gender", "bmi_s1", "ahi_a0h3a", "ahi_a0h4", "race"]


def jobs_shhs(raw, cache, visit="shhs1", max_n=None, ids=None):
    import pandas as pd
    csv = sorted(glob.glob(os.path.join(raw, "datasets", f"{visit}-dataset-*.csv")))
    cov = pd.read_csv(csv[-1], low_memory=False).set_index("nsrrid") if csv else None
    edfs = sorted(glob.glob(os.path.join(raw, "polysomnography", "edfs", visit, "*.edf")))
    keep = set(open(ids).read().split()) if ids else None
    out = []
    for edf in edfs:
        sid = os.path.basename(edf)[:-4]                      # shhs1-200001
        nid = int(sid.split("-")[1])
        if keep is not None and sid not in keep and str(nid) not in keep:
            continue
        xml = os.path.join(raw, "polysomnography", "annotations-events-nsrr", visit, sid + "-nsrr.xml")
        if not os.path.exists(xml):
            continue
        meta = {"subject": sid}
        if cov is not None and nid in cov.index:
            for c in SHHS_COVARIATES:
                if c in cov.columns:
                    v = cov.loc[nid, c]
                    meta[c] = None if pd.isna(v) else float(v)
            meta["age"] = meta.get("age_s1")
            meta["ahi"] = meta.get("ahi_a0h3a")
            meta["female"] = None if meta.get("gender") is None else int(meta["gender"] == 2)
        out.append(("shhs", (edf, xml), meta, os.path.join(cache, sid + ".npz")))
        if max_n and len(out) >= max_n:
            break
    return out


def jobs_cinc2018(raw, cache, ids=None):
    """raw/<id>/<id>.{hea,mat,arousal} plus raw/age-sex.csv. A record is listed if its cache exists or its
    .mat is present (so raw files can be deleted after preparing, batch by batch)."""
    import pandas as pd
    info = pd.read_csv(os.path.join(raw, "age-sex.csv")).set_index("Record")
    rec = sorted(open(ids).read().split()) if ids else sorted(
        d for d in os.listdir(raw) if os.path.isdir(os.path.join(raw, d)))
    out = []
    for r in rec:
        base, npz = os.path.join(raw, r, r), os.path.join(cache, r + ".npz")
        if not (os.path.exists(npz) or os.path.exists(base + ".mat")):
            continue
        meta = {"subject": r}
        if r in info.index:
            meta["age"] = float(info.loc[r, "Age"])
            meta["female"] = int(str(info.loc[r, "Sex"]).strip().upper() == "F")
        out.append(("cinc2018", (base,), meta, npz))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", choices=["sleepedf", "ucddb", "shhs", "cinc2018"])
    ap.add_argument("raw")
    ap.add_argument("cache")
    ap.add_argument("--visit", default="shhs1")
    ap.add_argument("--max", type=int, default=None)
    ap.add_argument("--ids", default=None)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.cache, exist_ok=True)
    jobs = {"sleepedf": lambda: jobs_sleepedf(a.raw, a.cache), "ucddb": lambda: jobs_ucddb(a.raw, a.cache),
            "shhs": lambda: jobs_shhs(a.raw, a.cache, a.visit, a.max, a.ids),
            "cinc2018": lambda: jobs_cinc2018(a.raw, a.cache, a.ids)}[a.dataset]()
    print(f"{len(jobs)} recordings")
    with Pool(a.workers) as p:
        for out, status in p.imap_unordered(_job, jobs):
            if status != "cached":
                print(os.path.basename(out), status, flush=True)


if __name__ == "__main__":
    main()
