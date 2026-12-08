# Stage-wise sleep networks: published TDS vs aTDS

These scripts answer Ronny Bartsch's comments on the aTDS brief. Everything runs through this repository's
`pyTDS` (aTDS is `pyTDS.adaptive`; stage tools are `pyTDS.stages`).

| Script | What it does |
|---|---|
| `features.py` | Turns raw PSG channels into 1-Hz signals: EEG band powers (δ θ α σ β, Bashan et al. 2012 bands), EOG and chin-EMG amplitude, heart rate from R peaks, breathing amplitude |
| `datasets.py` | Loaders for Sleep-EDF Expanded (open), UCDDB (open) and SHHS (NSRR); stages 0 W, 1 LS (N1+N2), 2 DS (N3/S3+S4), 3 REM |
| `prepare.py` | Builds one cached `.npz` of 1-Hz signals per subject (raw data never enter git) |
| `select_cinc2018.py` | Picks PhysioNet/CinC Challenge 2018 records the same way as `select_shhs.py` (open stand-in for SHHS) |
| `select_shhs.py` | Picks SHHS-1 ids for the stage/age analysis (AHI < 5, spread over age) and the apnea analysis (AHI groups matched on age and sex) |
| `analysis.py` | Per-stage TDS for all links under each parameter setting, stage-matched cross-subject surrogates, rotation null, stage contrasts, link-level tests, stage classification, age/AHI correlations, within-subject apnea-event analysis |
| `report.py` | Figures and tables for the report from `results/*.json` |

## Parameter settings (one set per cohort)

| Setting | Window / step / max lag / tolerance |
|---|---|
| `published` | 60 / 30 / 30 / 1 samples (1 Hz) |
| `atds` | `pyTDS.adaptive_params(cohort, hypnograms=H, max_window=pyTDS.stage_window_cap(H))`: Bartlett window measured inside stage bouts, capped by the hypnogram rule, tolerance calibrated on rotations |
| `atds_nocap` | the brief's rule (whole-night Bartlett factor, 10 % ceiling); real scores only |
| `pub_caltol`, `atds_tol1` | ablations: published window with calibrated tolerance; aTDS window with tolerance 1 |
| `atds_capN` | sensitivity sweep of the window cap (N = 90, 120, 300, 600 s) |

## Running on SHHS (needs your NSRR access)

SHHS is not open data. You need an approved NSRR data-access request for SHHS and your NSRR token
(sleepdata.org → your profile → token). Keep the data and the cache on a machine covered by the data-use agreement.

```bash
gem install nsrr --no-document                    # NSRR downloader (Ruby)
mkdir -p ~/nsrr && cd ~/nsrr
nsrr download shhs/datasets --shallow             # asks for your token
nsrr download shhs/polysomnography/annotations-events-nsrr/shhs1
cd /path/to/pyTDS/experiments/sleep_networks
python select_shhs.py ~/nsrr/shhs/datasets/shhs1-dataset-*.csv ids
# download only the selected EDFs (each ~ 30-40 MB):
for id in $(cat ids/ids_stage.txt ids/ids_apnea.txt | sort -u); do
  (cd ~/nsrr && nsrr download shhs/polysomnography/edfs/shhs1/$id.edf); done
python prepare.py shhs ~/nsrr/shhs cache/shhs_stage --ids ids/ids_stage.txt
python prepare.py shhs ~/nsrr/shhs cache/shhs_apnea --ids ids/ids_apnea.txt
python analysis.py cache/shhs_stage results/shhs_stage.json      # stage differences + age
python analysis.py cache/shhs_apnea results/shhs_apnea.json      # apnea
python report.py results                                         # figures + tables
```

`prepare.py shhs` expects the NSRR folder layout (`polysomnography/edfs/shhs1`,
`polysomnography/annotations-events-nsrr/shhs1`, `datasets/`). The SHHS code path was tested on synthetic files
with SHHS channel labels, sampling rates and NSRR XML, not on real SHHS recordings.

## Open SHHS stand-in: PhysioNet/CinC Challenge 2018

SHHS needs an NSRR account with an institutional email. The closest open dataset is the training set of the
PhysioNet/CinC Challenge 2018 ("You Snooze You Win", https://physionet.org/content/challenge-2018/1.0.0/,
ODC-BY): 994 MGH sleep-clinic PSGs with the SHHS-like montage (C3-M2, C4-M1, EOG, chin EMG, ECG, chest belt),
scored stages, apneas/hypopneas and arousals, and age/sex. It is a clinical, not a community sample.

```bash
pip install wfdb
# raw/: age-sex.csv, SHA256SUMS.txt and training/<id>/<id>.hea + .arousal for all 994 records (small)
python select_cinc2018.py raw ids_cinc            # summary.csv, ids_stage.txt (AHI < 5), ids_apnea.txt
# download <id>/<id>.mat only for the selected ids (~134 MB each), then
python prepare.py cinc2018 raw cache/cinc2018_all --ids ids_cinc/ids_stage.txt
python prepare.py cinc2018 raw cache/cinc2018_all --ids ids_cinc/ids_apnea.txt
# link the two id lists into cache/cinc2018_stage and cache/cinc2018_apnea, then
python analysis.py cache/cinc2018_stage results/cinc2018_stage.json
python analysis.py cache/cinc2018_apnea results/cinc2018_apnea.json
```

## Open stand-ins run here

```bash
# Sleep-EDF Expanded, sleep cassette: 78 healthy subjects aged 25-101, first available night
#   https://physionet.org/content/sleep-edfx/1.0.0/   (SC4ssN*-PSG.edf, *-Hypnogram.edf, SC-subjects.xls)
# UCDDB: 25 adults with suspected sleep apnea, AHI 2-91
#   https://physionet.org/content/ucddb/1.0.0/         (ucddbNNN.rec, _stage.txt, _respevt.txt, SubjectDetails.xls)
python prepare.py sleepedf <raw>/sleepedf cache/sleepedf
python prepare.py ucddb    <raw>/ucddb    cache/ucddb
python analysis.py cache/sleepedf results/sleepedf.json
python analysis.py cache/ucddb    results/ucddb.json
```

Defaults: 200 stage-matched surrogate draws per link, 10 rotations per link and subject, 5 000 bootstrap
resamples, seed 0, 4 worker processes.
