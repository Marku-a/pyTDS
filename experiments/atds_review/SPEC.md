# SPEC — Pre-registered re-evaluation of adaptive TDS (aTDS)

Status: **DRAFT v0.1, not yet approved.** No full run may start before the owner approves this file and it is
committed as `SPEC v1`. Any later change is a new version with a dated changelog entry at the bottom; results
are reported against the version they were run under.

Code under test: `pyTDS` at master `7563b97` (pinned; recorded in every results file via `git rev-parse HEAD`).
pyTDS itself is not modified. All new code lives in `experiments/atds_review/`.

## 0. Definitions

- **Pair test.** For any method M and pair (x, y): statistic s_M(x, y); p-value from a null of K surrogates of the
  same pair, p = (1 + #{s_null >= s_obs}) / (K + 1). K = 99 (synthetic), 199 (physiological, per pair or pooled
  per subject as stated per dataset). Decision: p < 0.05.
- **Nulls.**
  - `rot`: y circularly rotated by a uniform shift in [max(L, T/10), T − max(L, T/10)] (the aTDS calibration null).
  - `iaaft`: x and y replaced by independent IAAFT surrogates (Schreiber & Schmitz 1996), 1 000 iterations max;
    keeps each signal's amplitude distribution and power spectrum, destroys cross-dependence.
  - `xsubj`: y taken from another subject (physiology only), truncated to common length.
  - `stage`: stage-matched cross-subject surrogate (`pyTDS.stages.stage_matched_surrogate`), sleep only.
  - Synthetic data additionally has the **true null**: independently generated uncoupled realisations.
- **FPR** = fraction of truly uncoupled pairs with p < 0.05. Reported with a Wilson 95 % CI.
- **AUC** = area under ROC of s_M between coupled and uncoupled realisations at matched marginal dynamics
  (Mann–Whitney estimator; CI by DeLong or bootstrap of realisations, 2 000 resamples).

## 1. Variants (all from the public pyTDS API; nothing re-implemented)

| id | name | window L | step | max lag | tolerance |
|---|---|---|---|---|---|
| V0 | `published` | 60 s | 30 s | 30 s | ±1 s (Bashan 2012), converted to samples at the data's fs |
| V1 | `published_samples` | 60 / 30 / 30 / 1 samples regardless of fs (pyTDS defaults) |||
| V2 | `win_only` | `adaptive_params(..., calibrate=False)` | L//2 | aTDS rule | V0 tolerance |
| V3 | `tol_only` | 60 s | 30 s | 30 s | `calibrate_tolerance` on rotations |
| V4 | `atds` | `adaptive_params(...)` defaults (n_eff 30, cap 10 % of record) — full aTDS |||
| V5 | `atds_cap{S}` | V4 with `TDSParams(fs=fs, max_window_seconds=S)`, S ∈ {60, 120, 180, 300, 600} |||
| V6 | `atds_neff{n}` | V4 with n_eff ∈ {10, 20, 30, 60} (sensitivity only) |||

Stability rule 4-of-5, anchors as pyTDS defaults, in every variant. Parameters are derived **without looking at
the outcome**: synthetic — from an independent calibration realisation of the same generator; physiology —
leave-subject-out (cohort parameters from all *other* subjects, applied to the held-out subject).

## 2. Baselines (strong, each with its own surrogate-calibrated test)

| id | name | statistic |
|---|---|---|
| B1 | `wxcorr` | windowed cross-correlation over the **same** windows as V0 (and, separately, V4): mean over windows of max_|lag|≤max_lag |r(lag)| |
| B2 | `xcorr` | whole-record max_|lag|≤max_lag |r(lag)| after prewhitening each series with its own AR(p), p by BIC ≤ 20 |
| B3 | `granger` | bivariate Granger F statistic x→y (VAR order by BIC ≤ 20 at the working fs), both directions reported |
| B4 | `rescaled` | fixed TDS with every parameter scaled by r̂ (60r̂/30r̂/30r̂/±r̂), r̂ = B(data)/B(reference 1-Hz sleep) estimated on **independent** calibration data (answers LEDGER E1/E2) |
| B5 | `gccphat` | whole-record generalised cross-correlation with phase transform, peak height (as in the old paper) |
| B6 | `te`, `ccm` (optional) | transfer entropy (KSG) and CCM from the old benchmark design (LEDGER B16) — only if the owner wants them (needs packages from PyPI) |

All baselines are tested with the same nulls (`iaaft` primary, `rot` secondary). numpy/scipy only, unless a
package is named in v1.

## 3. Phase 1 — synthetic and known-lag experiments (known ground truth)

Unless stated, T = 10 000 samples, fs = 1 Hz, 200 coupled + 200 uncoupled realisations per cell, seeds
`hash(experiment, cell, rep)` fixed in code.

| id | system | ground truth | grid |
|---|---|---|---|
| E1 | Rulkov maps, delay-coupled (`examples/rulkov_validation.py` generator) | coupled iff g > 0; delay 16 | g ∈ {0, 0.03, 0.06, 0.12} |
| E2 | bivariate AR(1)/VAR(1): y_t = φ y_{t−1} + c x_{t−d} + e; x AR(1) with φ | coupled iff c > 0; delay d | φ ∈ {0.5, 0.9, 0.99}, d ∈ {1, 5, 15}, c ∈ {0, 0.05, 0.1, 0.2} (c scaled to give fixed cross-corr) |
| E3 | **uncoupled** independent AR(1), both φ | no coupling | φ ∈ {0, 0.5, 0.9, 0.99, 0.995, 0.999}; FPR only |
| E4 | nonstationary: coupling on/off in blocks of 600/1 800/5 400 s; delay step 5→15 at T/2; delay ramp 5→15 | per-window coupled label and delay | time resolution metrics |
| E5 | sweeps on E2 (φ 0.9, d 5, c 0.1): SNR {−10, −5, 0, 5, 10, 20 dB} white measurement noise; fs factor {1, 2, 4, 10} (same physical system, resampled); T {1 000, 3 000, 10 000, 30 000} | as E2 | |
| E0 | benchmark: data/ delta–sigma with master defaults and anchor "end" | MATLAB 43.6 % | reproduction check only |
| E6 | real known-lag controls from LEDGER C1–C9 that are reachable (airGR rain→flow hourly/daily via raw.githubusercontent.com; others only from a reachable mirror) | documented physical lag | V0 expressed in **physical units** (60 s ↔ the field's equivalent is *not* assumed: V0 = pyTDS defaults in samples, plus B4 rescaled), as the owner's objection LEDGER C10 requires |
| E7 | 8-node network with direct, indirect (common-driver / chain) and absent edges (LEDGER B6, B8) | direct edges true; indirect edges counted as false links | edge AUC, FDP after BH |
| E4b | exploratory: equal run-span stability (300 s 2-of-3 vs 150 s 4-of-5), LEDGER A5 | as E4 | exploratory only |
| E5d | d_max mis-specified (×0.5, ×1, ×2 of the true delay), LEDGER B10 | as E2 | |

Metrics per variant/baseline and cell: AUC; **power at matched FPR** (each method's threshold set at its own
5 % point on the true null, so wide tolerances cannot buy power — LEDGER E3/E10); FPR under each null (`rot`, `iaaft`, true null); power at FPR 0.05;
delay bias and SD (median stable τ vs truth, over detected realisations); time resolution (E4: delay in seconds
from a block or delay change to the first correct window label; per-window balanced accuracy); calibrated
tolerance (samples and seconds) and window/max lag chosen; window cap and n_eff sensitivity (V5, V6).

## 4. Phase 2 — physiological experiments (new data) — **to be filled after the owner names the new data**

For each dataset: the known effect (with citation), subject selection rule fixed in advance, preprocessing, the
variants V0–V5, baselines B1–B3 (+B4…), nulls `rot`, `xsubj`, `stage` (sleep), `iaaft`. Statistics: paired
effect (Cohen's dz) with 5 000-resample subject bootstrap 95 % CI; gain = dz(variant) − dz(V0), paired bootstrap
CI; leave-subject-out for every derived parameter; window-cap sweep V5.

Candidate datasets (LEDGER D), reachable on the PhysioNet S3 mirror unless marked:

| id | data | known effect / ground truth | primary outcome |
|---|---|---|---|
| P1 | Sleep-EDF SC (78 subj) | TDS links LS > DS, W > DS, REM > DS (Bashan 2012) | gain in paired dz per contrast |
| P2 | UCDDB (25) | same + apnea events | as P1; apnea within-subject dz |
| P3 | CinC 2018 (≤ 150 subj, selection rule fixed in v1 before download) | stage contrasts; age decline; AHI | as P1; Spearman ρ age |
| P4 | Fantasia (40) | resp→HR coupling weaker in elderly | group d young vs elderly |
| P5 | CEBS ECG→SCG (40 rec) | electromechanical delay ~ 50 ms | AUC vs xsubj null; delay error |
| P6 | PTT-PPG sit/walk/run (66 rec) | ECG→PPG pulse arrival | AUC; delay error vs beat-wise PAT |
| P7 | Treadmill CPET | speed (imposed) leads HR by 10–60 s | direction-correct detection; **design fixed**: no 120-s high-pass that removes the ramp (old flaw, LEDGER D12) |
| P8 | owner-provided (if given): new data, SHHS, Bashan cohort, Garmin, BIDMC | as LEDGER D13, D17–D20 | defined in v1 once known |

Apnea control (LEDGER G5): event-locked shuffle — event windows of subject A paired with event-free windows
time-aligned to A's event times in subject B, to separate coupling from a shared response to events.

## 5. Hypotheses (primary, confirmatory)

- **H1 (calibration).** Under every null family and for φ up to 0.999 (E3), the FPR of V4 with a surrogate
  test is ≤ 0.05 (Wilson upper CI ≤ 0.075). Same reported for V0–V3 and baselines.
- **H2 (sensitivity, slow dynamics).** In E2 with φ ≥ 0.9, AUC(V4) > AUC(V0) (paired bootstrap CI of the
  difference excludes 0).
- **H3 (no free lunch, fast dynamics).** In E2 with φ = 0.5, |AUC(V4) − AUC(V0)| < 0.02 (equivalence).
- **H4 (vs strong baselines).** AUC(V4) is compared with the best of B1–B3 in each E2 cell; pre-registered as
  two-sided, no expected direction.
- **H5 (time resolution).** In E4, V4 detects block/delay changes later than V0, in proportion to L.
- **H6 (ablation).** The gain in H2 is carried mainly by the window (V2) and needs the calibrated tolerance (V3)
  to keep FPR ≤ 0.05; tested as AUC(V2) vs AUC(V4) and FPR(V2) vs FPR(V4).
- **P1…Pk (physiology).** One per known effect in §4; primary outcome = gain dz(V4) − dz(V0).

Secondary/exploratory: everything in V5/V6, delay accuracy, E5 sweeps, E6.

## 6. Multiple comparisons

- Primary hypotheses: Holm–Bonferroni across H1–H6 and P1…Pk together (family-wise α = 0.05).
- Within a hypothesis spanning many cells (e.g. H2 over φ × d × c): Holm across cells; the hypothesis holds if
  it holds in the majority of cells after correction, and the per-cell table is always reported.
- Exploratory (sweeps, link-level tests): Benjamini–Hochberg FDR 0.05, labelled exploratory.

## 7. Pass / fail — what "aTDS works" means

aTDS **works on a data class** iff (a) H1 holds there, (b) its primary sensitivity/effect gain over V0 is positive
with a Holm-corrected CI excluding 0, and (c) it is not clearly worse than the best strong baseline (AUC deficit
< 0.02, or physiological dz deficit with CI including 0). If (a) fails, nothing else counts. If (b) holds but (c)
fails, the verdict is "improves TDS but is not competitive". The report says per data class which of these holds.

## 8. Caps (compute)

4 CPU cores, 15 GB RAM in this container. Each experiment script has `--smoke` (≤ 2 min) and a full mode;
a full run must fit in 6 h wall time; if a cell would not, reps are cut to 100 (logged) before any result is seen.
No raw data is committed; results/ holds csv/json only (< 2 MB per file).

## 9. Reporting

Every number in REPORT.md comes from a results file produced in this session, named with the command that made it.
Old numbers appear only in the "then vs now" column with their source.

## Changelog
- v0 (2026-12-09): draft for owner review.
- v0.1 (2026-12-09): baselines B4–B6, E0/E4b/E5d/E6/E7, matched-FPR power, physiology datasets P1–P8 from LEDGER.
