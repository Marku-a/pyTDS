# SPEC v1 — Re-evaluation of adaptive TDS (aTDS) with field-specific window limits

Pre-registered before any run in this review (commit of this file precedes every results file). Owner's
direction (2026-12-09): redo all past aTDS research — physiological data and other fields of science — on
current master, with a **maximum window that is reasonable for each field; no limit where none is reasonable**.

Code under test: pyTDS master `7563b97`, unchanged. Shared definitions: `common.py` (variants, pair test,
nulls, baseline, statistics). Every results file records `git rev-parse HEAD` and the command that made it.

## 1. Variants (one parameter set per system, or per cohort for multi-subject data)

| id | what |
|---|---|
| `published` | physiology: 60 s / 30 s / ±30 s / ±1 s at the data's fs (Bashan et al. 2012). Other fields: pyTDS defaults in samples (60/30/30/1) — what a user gets without choosing |
| `rescaled` | one-factor baseline: window 30·B (B = Bartlett factor of slowest signal, same ceiling as `atds_limit`), step L/2, lag (L−1)/2, tolerance max(1, L/60) |
| `tol_only` | `published` + tolerance calibrated on rotations (`pyTDS.calibrate_tolerance`) |
| `win_only` | aTDS window/step/lag with the field limit, `published` tolerance |
| `atds_nolimit` | `pyTDS.adaptive_params` defaults (ceiling 10 % of record) |
| `atds_limit` | `adaptive_params` with `TDSParams(fs=fs, max_window_seconds=LIMIT)` — **the new option**; only where §2 gives a limit |
| sleep only: `atds_stagecap` | master's hypnogram rule (`stage_window_cap`), as in the old sleep report |
| sweep (sleep, EEG): `atds_cap{S}` | `max_window_seconds` = 60, 90, 120, 180, 300, 600 (sensitivity, exploratory) |

Stability rule 4-of-5 with `stability_anchor="end"` (reproduces the MATLAB 43.6 % benchmark) for every variant.
Baseline `xcorr`: whole-record max |cross-correlation| within the same max lag, tested with the same null.

## 2. Field limits (fixed now, before any result)

Rule: the window is the time over which the delay is assumed constant. A field limit is set only where the field
has a standard time scale over which the coupling state is treated as constant; it is never derived from TDS output.

| field | data (source) | fs | known coupling (ground truth) | limit | reason |
|---|---|---|---|---|---|
| Sleep-stage networks | Sleep-EDF SC, UCDDB, CinC 2018 (PhysioNet S3 mirror); `data/` δ–σ | 1 Hz | TDS links LS > DS, W > DS, REM > DS (Bashan 2012); age decline; apnea | **120 s** | stage-wise networks need the 5-window stable run (span 3L = 6 min) inside one stage episode; Ronny: 11 min "too long for stage-wise networks". *Disclosure:* the old sweep (RONNY) favoured 1–2 min, so this choice is not blind; the full sweep is reported |
| Cardio-respiratory, rest | Fantasia (PhysioNet) resp → HR | 4 Hz | coupling (RSA) weaker in elderly | **300 s** | 5-min short-term segment is the standard stationarity unit in HRV (Task Force 1996) |
| Beat-level cardiac timing | CEBS ECG → SCG; PTT-PPG ECG → PPG (sit/walk/run) | 250 / 125 Hz | ECG leads SCG (~50 ms) and PPG (pulse arrival ~0.2–0.4 s) | **60 s** | pulse arrival tracks blood pressure, which changes within a minute; 60 s ≈ 60–100 beats |
| Exercise | Treadmill CPET (PhysioNet) speed → HR | 0.5 Hz | speed imposed, HR follows by 10–60 s | **180 s** | ≥ 2·60 s + 1 (longest plausible delay) and ≤ a 3-min protocol stage |
| Hydrology | airGR L0123003 hourly, L0123001 daily rain → flow | 1/h, 1/d | rain leads flow; hourly few h (1–24 h), daily 0–3 d | **91 d** | one season: catchment response changes with season |
| Energy | vic_elec temperature → demand (half-hourly) | 2/h | temperature leads demand, 0–2 h | **91 d** | heating vs cooling regime changes with season |
| Air quality | Beijing wind speed → PM2.5 (hourly) | 1/h | wind leads PM2.5 (negative), 0–12 h | **91 d** | heating season changes emission sources |
| Micro-meteorology | Jena temperature ↔ humidity (10-min → hourly means) | 1/h | strong negative coupling, lag ≈ 0 | **91 d** | seasonal regime |
| Climate | ONI Niño3.4 → GISTEMP global temperature (monthly, linear detrend) | 1/month | ENSO leads global temperature by ~3 months (1–6) | **none** | ENSO cycle 2–7 yr; no shorter stationary unit |
| Process control | NIST gas furnace input → CO2 (296 samples) | 1/9 s | input leads output, dead time ≈ 3 samples | **none** | stationary lab experiment |
| Energy markets | WTI → retail gasoline, weekly log-differences | 1/week | crude leads retail 1–2 weeks | **none** | no agreed regime length |
| Synthetic (stationary) | AR/VAR, Rulkov | — | by construction | **none** | stationary by construction |

Blocked (owner data or blocked host, not run): SHHS (NSRR), Bashan 35-subject cohort, Charité apnea inputs,
Garmin runs, BIDMC ICU (not on the mirror), market known-lag controls (Yahoo/Stooq/FRED blocked).

## 3. Experiments

**S — synthetic (known answer)**
- S1 slow-down (old E1): x AR(1) with time constant tc = 2r samples; y_t = φ y_{t−1} + c·x_{t−d} + e, d = 5r,
  r ∈ {1, 2, 4, 8, 16}, c tuned to a fixed lagged correlation 0.3; T = 30 000; 100 coupled + 100 uncoupled (c = 0).
  Metric: AUC of the score, coupled vs uncoupled; delay found (median stable τ within ±max(1, r) of −d).
- S2 false positives: independent AR(1) pairs, φ ∈ {0.5, 0.9, 0.99, 0.995, 0.999}, T = 10 000, 100 reps.
  FPR at p < 0.05 with rotation null and IAAFT null (K = 99), every variant and xcorr.
- S3 Rulkov (`examples/rulkov_validation.py` generator), delay ∈ {8, 16, 32}, g = 0.12 vs 0, 50 reps: AUC, delay.
- S4 time-varying: (a) coupling on/off in blocks of 2 000 samples (T = 20 000, φ 0.95, d 5): per-window
  balanced accuracy of stable labels vs truth; (b) delay step 5 → 15 at T/2: windows to track the new delay.
- S5 sampling rate: `data/` δ–σ resampled ×0.5, 1, 2, 4 (fs 0.5–4 Hz), sleep limit 120 s in seconds; score, p
  (rotation, K = 199).
- S7–S11 (added v1.3; the old paper's other signal classes, definitions from `paper/simple/atds_simple.tex`
  App. E on branch ccr-e180a963-0ftaji; no field limit; same variants/metrics as S1; parameters per cell from 10
  independent calibration realisations; T = 20 000 unless stated):
  - S7 fGn (circulant embedding), H ∈ {0.6, 0.75, 0.9}; y = 0.2·x_{t−20} + √(1−0.04)·z (z independent fGn, same H);
    40 coupled + 40 uncoupled.
  - S8 rhythms: AR(2) with period 40, pole radius 0.97; y = 0.3·x_{t−d} + √(1−0.09)·z, d ∈ {8, 30}; 30 + 30. Delay
    beyond half a period (d = 30) is expected to be reported wrong (rhythm lag cap).
  - S9 mixed speeds: one system of 4 signals, slow pair (τc 32, d 40) and fast pair (τc 2, d 5), a = 0.3; one parameter
    set per system; AUC and tolerance per pair type; 40 + 40 systems.
  - S10 networks: 6 AR(1) nodes (τc 8, T = 10 000), 15 candidate links, coupling 0.4; designs (a) 3 disjoint driven
    links, (b) common driver 0→1 (d 10), 0→2 (d 20) with indirect 1–2; 10 coupled + 10 uncoupled networks per design;
    rotation null K = 199 per link, BH q = 0.05; true links found, FDP, indirect link reported, false links in
    uncoupled networks.
  - S11 changing memory: τc 4 → 16 at T/2, a = 0.3, d = 5; 40 + 40; AUC and delay hit per half.
- S6 benchmark: `data/` δ–σ with `published` → expect 43.5 % (MATLAB 43.6 %).

**F — other fields** (§2 table): per field, every variant: score, chance95, p (rotation K = 199; IAAFT K = 99),
detected (p < 0.05), lag in physical units, `lag_correct` (sign and value inside the known range), xcorr baseline.
Preprocessing fixed in §2; missing values: linear interpolation of gaps ≤ 6 samples, longer gaps → longest
gap-free segment.

**P — physiology**
- P1 sleep (Sleep-EDF 78, UCDDB 25, CinC stage ≤ 112 + CinC apnea ≤ 157, selection as `select_cinc2018.py`):
  the `experiments/sleep_networks` pipeline (unchanged; wrapped) with variants published, tol_only (pub_caltol),
  atds_stagecap, atds_nolimit, atds_limit (120 s), win_only, and the cap sweep. Outputs: per-stage link counts vs
  stage-matched and rotation nulls; paired dz LS−DS, W−DS, REM−DS, LS−REM with 5 000-resample bootstrap CIs;
  gain vs published; stage classification (leave-one-subject-out); age (Spearman); apnea within- and
  between-subject.
- P2 Fantasia: resp → HR within subject vs cross-subject pairs (subject i resp, subject i+1 HR): AUC, detection,
  FPR; young vs elderly effect d on (score − chance95), bootstrap CI.
- P3 CEBS ECG → SCG: b001–b020, p001–p020, first 300 s, 250 Hz; within-record vs cross-record: AUC, detection;
  delay vs beat-wise reference (R peak → SCG maximum 20–150 ms after R).
- P4 PTT-PPG: all records (sit/walk/run), ECG → PPG at 125 Hz; within vs cross-record AUC; delay vs beat-wise
  pulse arrival (R peak → PPG foot).
- P6 BIDMC ICU (added v1.1, physionet.org became reachable): 53 records, ECG (lead II) → PPG (PLETH), 125 Hz,
  first 8 min; field "beat-level cardiac timing", limit 60 s; design and metrics identical to P4 (within vs
  cross-record AUC, detection, FPR, delay vs beat-wise R → PPG foot). Old reference: PAPER AUC 0.686 vs 0.96.
- P7–P10 (added v1.2; the old paper's "other physiology" sets, preprocessing and references exactly as the old
  SPECs on branch ccr-e180a963-0ftaji `experiments/physio_new/SPEC_{gait,cves,prcp,apnea}.md`; variants, nulls and
  metrics as P4: within vs cross-subject AUC, detection, FPR, delay vs the old SPEC's reference):
  - P7 Gait (gaitpdb): left → right total force; heel → toe (left foot); 100 Hz; limit **60 s** (stride-level timing,
    ~50 strides).
  - P8 Cerebral vasoregulation (cves): CO2 → CBFV, ABP → CBFV; 4 Hz; limit **300 s** (5-min segments are the standard
    unit for dynamic autoregulation analysis).
  - P9 Posture change / baroreflex (prcp): SBP → RR; 4 Hz; limit **120 s** (one posture lasts a few minutes; a 6-min
    stable run must not span posture changes).
  - P10 Apnea (UCDDB): breathing envelope → SpO2; 8 Hz; limit **120 s** (sleep field); event vs non-event stable fraction.
- P5 Treadmill: up to 200 tests (selection as the old GT SPEC), speed → HR at 0.5 Hz, **linear detrend only**
  (the old 120-s high-pass removed the ramp — old design flaw); direction-correct detection; cross-test control.

### S12 — time-varying delay, TDS vs windowed baselines (added v1.4, after reviews, before running)
Reviewer-requested decisive test (LEDGER E14). Can windowed TDS track a delay that changes, better than
simpler windowed estimators? Generator: AR(1) driver x (φ = 0.9, T = 20 000), y(t) = c·x(t − d(t)) + noise,
SNR set by c ∈ {0.3, 0.6}. Scenarios: (a) step d 5→15 at T/2; (b) ramp d 5→25 linear; (c) intermittent:
coupling on/off in blocks of 2 000 samples, d = 10; 50 reps each.
Methods (each on its own window/step, same windows for the paired comparisons):
`published`, `rescaled`, `atds_nolimit` TDS (τ per window + stability label), and baselines on the SAME
windows as each TDS variant: `swxc` = sliding-window xcorr argmax (|r|, same max lag), `swxc_med` = swxc
followed by a 5-window running median; plus `xcorr` whole record. Common max lag for all methods = 40
(independent of aTDS's rhythm cap).
Metrics (fixed now): per-window delay error |τ̂ − d(t_centre)|; hit = error ≤ 2 samples (common tolerance for
every method, not each variant's own tolerance); (a,b) fraction of windows hit, median error, and tracking
lag after the step (windows until 3 consecutive hits); (c) window-level AUC of coupled vs uncoupled blocks
using the stability label for TDS and |r| for swxc. Primary contrast: TDS variant vs its own-window swxc_med
(paired over reps, bootstrap CI). Holm over scenarios × c within each variant. Interpretation: TDS "adds
value" only if it beats swxc_med with CI excluding 0.

## 4. Hypotheses

- H1 (false positives): every aTDS variant has FPR ≤ 0.05 (Wilson upper bound ≤ 0.075) in S2 for φ ≤ 0.999
  under both nulls, and on cross-subject controls in P2–P5.
- H2 (slow signals): AUC(atds_nolimit) > AUC(published) for r ≥ 4 in S1 (bootstrap CI of the difference > 0).
- H3 (fair baselines): AUC(atds) − AUC(rescaled) and AUC(atds) − AUC(xcorr) in S1, S3, P2–P4: two-sided, no
  expected direction.
- H4 (the field limit, sleep): gain dz(atds_limit) − dz(published) for LS−DS, W−DS, REM−DS in each sleep cohort.
- H5 (other physiology): AUC(atds_limit) − AUC(published) in P2–P4; young > elderly in P2; direction-correct
  detection in P5.
- H6 (other fields): descriptive — fields where each variant detects coupling with the correct lag (n = 8, no test).

## 5. Statistics and corrections

Bootstrap: resample subjects/records (5 000 for physiology, 2 000 for synthetic). Holm–Bonferroni within each
family: H4 (cohorts × 3 contrasts), H5 (datasets), H2 (r values). Sweeps and link-level tests: BH-FDR 0.05,
labelled exploratory. Parameters for multi-subject data are set per cohort (pyTDS cohort mode, outcome-blind);
for P1 the stage classification is leave-one-subject-out.

## 6. Verdict rule

aTDS "works" for a field/data class iff (a) H1 holds there, (b) its gain over `published` is positive with a
Holm-corrected CI excluding 0 (or, for H6, it finds the correct lag where `published` does not), and (c) it is
not worse than `rescaled` and `xcorr` by > 0.02 AUC. Fails (a) → "does not work"; (b) without (c) → "improves
TDS but a simpler method does as well".

## 7. Compute

4 cores, 15 GB RAM, ~60 GB disk. Raw data outside the repo, deleted after features are cached. Each script has
`--smoke`. If a full run would exceed 6 h, reps are cut (logged) before results are seen.

## Changelog
- v1.4 (2026-12-10, after Phase 3 reviews, before running): S12 time-varying delay vs windowed xcorr baselines (E14).
- v0 / v0.1 (2026-12-09): drafts (strong-baseline plan, LEDGER datasets).
- v1.3 (2026-12-09, before running them): S7–S11 added (old paper's other synthetic signal classes).
- v1.2 (2026-12-09, before any download of these sets): P7–P10 added (old paper's other physiological datasets).
- v1.1 (2026-12-09, before any BIDMC data was downloaded): P6 BIDMC added (host now reachable).
- v1 (2026-12-09): owner redirected the scope to "redo all past aTDS research with a field-appropriate max window";
  field limits §2 fixed; TE/CCM and markets dropped (not reachable / not aTDS).
