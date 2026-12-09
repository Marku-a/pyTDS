# Handoff: Ronny Bartsch's requests on aTDS (status 2026-11-26, evening)

Branch: `ccr-c5014f09-j2n4fg`. Raw data and 1-Hz caches are never committed (rerun the download/prepare steps below).
**Cohort results exist now:** `results/cinc2018_stage.json` (112, AHI < 5) and `results/cinc2018_apnea.json` (157,
AHI groups) from the open PhysioNet/CinC Challenge 2018 set (main SHHS stand-in; NSRR needs an institutional account),
`results/sleepedf.json` (78 subjects), `results/ucddb.json` (25 subjects),
`results/brief_check.json`; the report is `results/report.html` (`python report.py results`), with the
hand-written readings in `report_notes.json` (revise them when the numbers change, e.g. after SHHS).

## Ronny's requests and status

| # | Request | Status |
|---|---|---|
| 1 | Run aTDS on SHHS (NSRR) | **Blocked here**: sleepdata.org is refused by the cloud network, and an NSRR data-access token is needed. Pipeline is ready (`prepare.py shhs`, `select_shhs.py`); tested only on synthetic SHHS-layout files. Run it locally, see README. |
| 2 | Does aTDS reproduce the NComm 2012 sleep-stage differences, sharper or weaker than published params? | Code done (`analysis.py`: contrasts LS-DS, W-DS, REM-DS, LS-REM; paired dz + bootstrap CI; gain vs published; link-level FDR; stage classification). Done on Sleep-EDF SC (78) and UCDDB (25); see report ch. 2. |
| 3 | Stage-matched surrogates across subjects + rotation null | Done: `pyTDS.stages.stage_matched_surrogate` / `stage_matched_null` (y of subject b rebuilt on a's hypnogram). Both nulls are in `analysis.py`. |
| 4 | Upper limit for the window (11-min delta-sigma example) | Done: `pyTDS.stage_window_cap(hypnograms)` (largest L for which, in every stage, >= 50 % of the stage's time lies in bouts >= L + 4*(L//2)); `adaptive_params(..., max_window=)`; `hypnograms=` option measures the Bartlett factor inside stage bouts. Cap sweep 90/120/300/600 s in `analysis.py`. |
| 5 | Age dependence | Code done (Spearman with age per stage, with bootstrap CI). Done on Sleep-EDF (ages 25-101); report ch. 5. |
| 6 | Sleep apnea | Code done (Spearman with AHI, partial on age; within-subject LS windows with vs without events, excess over rotation null). Done on UCDDB (25 subjects, AHI 2-91); report ch. 6. |
| 7 | aTDS as an option inside the package (pyTDS, per the user) | Done: `pyTDS.adaptive`, `pyTDS.stages`, `tds(..., params="adaptive")`, `tds_matrix(..., params="adaptive")`. Core vectorized (~10x), identical to the loop reference (`tests/_loop_reference.py`). Reproduces the brief exactly with the additions off (`tests/test_brief_reproduction.py`). 123 tests pass. |

## Earlier notes (parameter derivation and smoke test; superseded by the report)

- The whole-night Bartlett factor of the slowest channel is ~1000 samples on Sleep-EDF and ~350 on UCDDB, because
  sleep-stage cycling dominates the ACF. That is the source of the too-long window. The brief's rule gives
  L = 3387 s (Sleep-EDF) and 2461 s (UCDDB), which is useless for stage-wise networks.
- Within stage bouts (>= 300 s) B is 12-15 for the slowest channels (EMG/resp/HR) and about 2-3 for the EEG bands,
  so the within-bout rule gives L of about 360-435 s.
- The hypnogram cap gives 220 s (Sleep-EDF) and 200 s (UCDDB). So the cap decides the aTDS window:
  UCDDB aTDS = window 200, step 100, max lag 99, tolerance 10 (calibrated); published = 60/30/30/1.
- Smoke test (8 UCDDB subjects, tiny nulls, not reportable): LS-DS contrast in significant links, dz 2.7 (published)
  vs 5.1 (aTDS); stage classification 41 % vs 56 % (chance 25 %). Must be confirmed by the full runs.

## To continue

```bash
pip install -e ".[dev]" scipy mne pyedflib pandas xlrd openpyxl
python -m pytest tests -q                         # expect 119 passed
cd experiments/sleep_networks
# download (PhysioNet is reachable from the cloud container, ~40 MB/s):
#   Sleep-EDF SC: first available night per subject + matching Hypnogram + SC-subjects.xls
#   from https://physionet.org/files/sleep-edfx/1.0.0/sleep-cassette/
#   UCDDB: ucddbNNN.rec/_stage.txt/_respevt.txt + SubjectDetails.xls from https://physionet.org/files/ucddb/1.0.0/
python prepare.py sleepedf <raw>/sleepedf <cache>/sleepedf
python prepare.py ucddb    <raw>/ucddb    <cache>/ucddb
python -u analysis.py <cache>/ucddb    results/ucddb.json      # about 20-30 min with 4 workers
python -u analysis.py <cache>/sleepedf results/sleepedf.json   # longer
```

Then: write `report.py` (figures and tables from `results/*.json`) and a report with one chapter per request above
(an HTML artifact). Show SHHS as blocked, with the run instructions. Commit `results/*.json` (derived numbers only,
no raw signals).
