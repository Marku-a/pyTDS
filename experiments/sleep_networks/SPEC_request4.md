# SPEC — Request 4: age dependence of the networks and effect of sleep apnea

Pre-registered 2026-12-11, before any data for this request were downloaded or run.

## Ronny's request (verbatim)

> "If this works, there are two natural extensions: the age dependence of the networks and the effect
> of sleep apnea."

## Data

The NComm 2012 files have no ages and no apnea scoring (healthy, 20–40 y), so this uses the open PhysioNet
cohorts already prepared by this pipeline, with the same subject selections as the earlier runs
(`results/*.json` on master list the subjects):

| Cohort | n | Used for |
|---|---|---|
| CinC 2018 (MGH), AHI < 5, spread over age decades (`select_cinc2018.py`, seed 0) | 112 | age (primary) |
| Sleep-EDF Expanded SC, healthy, ages 25–101 | 78 | age (second cohort; no ECG, so no HR node) |
| CinC 2018, AHI groups <5 / 5–15 / 15–30 / ≥30, matched on age decade and sex | 157 | apnea (primary) |
| UCDDB, suspected apnea, AHI 2–91 | 25 | apnea (second cohort) |

Raw data and 1-Hz caches stay outside git.

## Methods (same as requests 1–3)

- pyTDS 0.3.0, default stability rule; 1-Hz signals from `prepare.py`; stages W, LS (N1+N2), DS (N3), REM;
  a window belongs to a stage if ≥ 80 % of its seconds are in it.
- Two settings, as in request 1:
  - **published**: window 60, step 30, max lag 30, tolerance ±1 (samples = s).
  - **aTDS 120 s**: `adaptive_params(cohort, hypnograms=H, base=TDSParams(fs=1, max_window_seconds=120))`
    (window from the data, limited to 120 s; tolerance calibrated). Parameters are derived per cohort.
- Significant links: per subject and stage, a link counts if its %TDS exceeds the 95th percentile of
  stage-matched cross-subject surrogates for that link and stage (200 draws per link), each method its own.
- Command: `python analysis.py <cache> <out.json> --stability-anchor any --caps "" --max-window-seconds 120
  --null-settings published,atds_mws120 --save-raw` (200 draws, 10 rotations, 5 000 bootstrap, seed 0).

## Outcomes

Network measures per subject and stage: (a) number of significant links, (b) mean link strength (%TDS),
also split into brain–brain and brain–organ links.

**Age.** Spearman ρ between age and each measure, per stage, with 95 % bootstrap CI (subjects resampled).
Primary: CinC AHI < 5. Check: Sleep-EDF.

**Apnea.** (1) Spearman ρ between AHI and each measure, per stage, partial on age, 95 % bootstrap CI.
Primary: CinC apnea set. Check: UCDDB. (2) Mean of each measure per AHI group (CinC). (3) Within subjects:
light-sleep windows containing ≥ 10 s of scored apnea/hypopnea vs event-free light-sleep windows; %TDS excess
over the rotation null, paired d_z over subjects with bootstrap CI.

**Published vs aTDS 120 s.** For each ρ, the paired bootstrap 95 % CI of ρ(aTDS) − ρ(published) (same
resampled subjects). Called "stronger"/"weaker" only if that CI excludes 0 and the two ρ have the same sign;
otherwise "no change".

An effect is reported as present if its 95 % CI excludes 0. No multiple-comparison correction beyond
reporting all stages; the primary cells are number of significant links and mean link strength in the
primary cohort.

## Addendum (2026-12-11, before any result was seen): replication of request 1

Asaf asked for one full aTDS run on these PhysioNet subjects, to check that the NComm request-1 results are
reflected on different data. The same run serves both (aTDS 120 s vs published, stage-matched null). Same
definitions as the NComm report: 1a group-pooled networks (all subjects' windows pooled), links above each
method's per-link stage-matched 95th percentile; 1b paired d_z of the five stage contrasts (LS-DS, W-DS,
REM-DS, LS-REM, W-REM) in significant links and in mean link strength, published vs aTDS 120 s, with
bootstrap 95 % CI of the change. Main replication cohort: CinC 2018 AHI < 5 (closest to the healthy NComm
cohort); Sleep-EDF as second cohort. Output: `REPORT_physionet_replication.md`.

## Deliverables

`/mnt/project-files/ncom_mission1/REPORT_request4.md` (Ronny-facing, request 1–3 style) and
`INTERNAL_NOTES_request4.md`. Code on branch `claude/project-thread-3o2qyw`; derived numbers only.
