# Extract: session_013wE9mqE2yrbUrTKhsQmPh1 ("TDS VS aTDS")

Coverage: all 28 list_events pages read (has_more reached false), from session start 2026-10-05 to the last event on 2026-10-11. Event uuids are given as 8-character prefixes. Reports 01–07 were written in an earlier session (branch claude/practical-mccarthy-n2mec6, folder "adaptive-TDS reports/"); this session only cites them or reads excerpts.

## Data sources and setup

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Data source | Thesis: "Identifying Physiological Network Topologies for Sleep-Apnea Patients Utilizing the TDS Analysis", Bar-Ilan 2023, supervisor Prof. Ronny Bartsch. Charité EMBLA PSG, 15 signals at 1 Hz. Not public; the Embla Tables input files are missing. Thresholds 7.8% (stage test) and 7% (healthy/sick test). | a83fc7e2, c2990c56, 04cc0882 |
| Clarification | The NCOM folder was a learning reproduction, not thesis work; the paper was reframed to match | 0ce245d5, d09d61d4 |
| Data source | 35-subject Bashan-2012 cohort taken from All_data_clean.mat: 10 signals at 1 Hz, about 271–272 h | c527e51f, 4e5d8ca6 |
| Data access need | Apnea cohort has only stored outputs, not the 1-Hz inputs, so aTDS cannot be run on it | 3f4e3dc1 |
| Method (TDS) | Published settings: 60 s window, 30 s step, ±30 lag, ±1 tolerance, 4-of-5 stability rule | 92446ccf |
| Method (aTDS v2) | Window L = 30·B, where B = Bartlett factor 1+2Σr(k)² up to the first zero crossing, from the slowest signal; cap 300 s on sleep data. Step L/2. Lag (L−1)/2, with a half-period cap for rhythmic signals. Tolerance = widest value whose mean chance score on circularly rotated copies is ≤5%. | 92446ccf, 260ff35f |

## Replication

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Experiment: replication | All 4,900/4,900 link strengths match exactly. Surrogates: KS median 0.020, max 0.049. Threshold 8.6% reproduced; the thesis text says 9%; 7.1% appears only when pooled from All_data_clean. | d09d61d4, 2d9d48d1 |
| Experiment: pyTDS vs MATLAB port | r = 0.95, pyTDS about 3 points lower (circular vs linear cross-correlation) | 2d9d48d1 |
| Claim check | The 43.6% benchmark is reproduced only with stability_anchor="end" (43.5%). The default gives 58.1%; the MATLAB port gives 61.79. | 2d9d48d1 |

## Review of the analysis plan

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Review, plan (FIXES REQUIRED) | Six objections: (1) aTDS surrogate null is empty (awake 39/40 empty at 300 s); (2) stage labels blur (60 s: DS 85% pure; 300 s: DS 46%); (3) H5 mixes different subjects; (4) GetSurPatient spec incomplete; (5) wrong mean_real; (6) the window always hits the 300 cap. No 1–10 score. | 336980a9 |

## Bashan cohort: TDS vs aTDS (R2)

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Settings | Variants: published 60/±30/±1. v2_calibrated 300/±149, tolerance median 15 (range 14–17). tol_only: 60 with tolerance 2. v2_cal_lag3: lag 100, tolerance 9. cap120: tolerance 5. cap600: tolerance 30. | 92446ccf |
| Result: H1–H4 dz (strict rule) | Published 1.95 / 1.16 / 1.40 / 0.74. v2 1.89 (n30) / 2.39 (n6) / 1.16 / 1.30 (n9). | 92446ccf, 260ff35f |
| Result: H5 gain | −0.20 [−0.91, 0.45]; 0.80 [0.08, 3.17]; −0.20; 0.62 [0.09, 1.68]. Verdict: inconclusive. | 92446ccf, 6ccb379d |
| Result: H6 | Mean AUC 0.778 (v2) vs 0.736 (published). Significant link-stage cells 114 vs 105 of 140; DS 17 vs 12. | 92446ccf |
| Result: stage means | Published LS 9.4, DS 3.8; v2 LS 30.6, DS 13.3 | 48a04ba7 |
| Cost | At 300 s, awake is undefined in 25/35 subjects. tol_only "supported" for excess_all45. Runtime 1.8 h. Worked example: subject #29, Resp–θ. | 92446ccf |
| Experiment: apnea (stored outputs) | 14+14 patients. Full-night links vs AHI: Spearman ρ=0.52, p=0.005. Wake: 81% of links stronger. LS p=0.15. | 3f4e3dc1 |

## Garmin, ground truth and synthetic tests

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Experiment: Garmin runs (speed→HR) | aTDS 8/30 vs fixed 4/30 detections (McNemar p=0.29). Held out: 2/4 vs 0/4. False links 1/30 vs 0/30. With lag limited to 80 s: 4/30. Example run: lag 12–18 s, median 16; 240 s windows. | bi1fzy (reader page id) |
| Experiment: Sleep-EDF, 18 nights | dz published vs v2: LS>DS 2.67 vs 3.97 (gain 1.30 [0.52, 2.50]); W>DS 1.40 vs 1.18 (−0.23); REM>DS 0.41 vs 1.13 (0.72 [0.31, 1.49]) | d2acab21 |
| Experiment: Fantasia, 40 people | d 1.25 vs 1.54 (gain 0.29 [−0.37, 1.07]). Cross-subject false links 4/40 vs 1/40. | d2acab21 |
| Experiment: Treadmill, 197 tests | Uninformative | d2acab21 |
| Experiment: synthetic E1, slowing r = 1, 2, 4, 8, 16 | AUC fixed 1.0, .89, .6, .349, .443; v2 1.0, .996, .97, .914, .786; oracle 1, 1, 1, 1, .925 | aa88eecf |

## Numbered reports

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Report 01 | method-system-adaptive-parameters: method definition | file list (git), 04cc0882 |
| Report 02 | Real data. R1, sampling rate: δ–σ pair TDS 75 / 58 / 41 / 27% at 0.5/1/2/4×; aTDS invariant (100%, saturated; a 5-min cap gives 90% with chance about 5%). R2, ECG→PPG: true delay 430 ms; all variants about −80 ms (half-period limit). R3, HR–breathing at 4 Hz: aTDS window 59, scores 31.6–75 vs 32.5–75. | bwyfoc, b0dfafa9 |
| Report 03 | Synthetic ground truth with the v1 (first) window rule; v1 rejected | b0dfafa9 |
| Report 04 | v2 window rule based on effective sample size | b0dfafa9 |
| Report 05 | Final verdict and review corrections, AUC/delay found, default / v1 / v2 / oracle. Fast: 1.00 / 0.90 / 1.00 / 1.00. 8× slower: 0.35/0% vs v2 0.91/95% vs oracle 1.00/100%. 16× slower: 0.44/0% vs 0.79/65% vs 0.92/85%. Mixed speeds: 0.76 / 0.50 / 1.00 / 1.00. On/off coupling: 0.53 vs 0.87. 8-signal network: 0.88/60% vs 1.00/100%. Rulkov d=32: 0.66/0% vs 1.00/100%. Rulkov d=16: default 1.00/20% vs v2 0.94/0%; oracle also 0% (a loss for v2). Window caps 2/5/10 min gave 79/90/94%. | b0dfafa9 |
| Report 06 | Instructions explaining how aTDS works | file list (git) |
| Report 07 | Nine fields; see the next table. Overall 4 better / 4 tie or mixed / 1 worse. Lessons: deseasonalise first; v3 candidate; tiny data; lags shorter than one sampling interval. | cdbfe756, 5d8c9d05 |

## Report 07: nine fields

Fixed setting: 60/30/30/±1, in samples. aTDS v2 with no cap, except 5 min for EEG. Chance score from 200 rotations.

| Field | Fixed: score / chance / delay | aTDS: score / chance / delay | Verdict | Source |
|---|---|---|---|---|
| Rain→river (hourly) | 1.2% / 1.1% / −9 h | 82% / 14% / −10 h ✓ | better | cdbfe756 |
| River (daily) | 59% / 2.6% | 98% / 20% | both fine | cdbfe756 |
| Heat→electricity | 12% / 3% / 0 ✗ | 100% / 26% / −1 h ✓ | better | cdbfe756 |
| Wind→PM2.5 | 5.4% / 1.6% | 57% / 12% | stronger detection | cdbfe756 |
| El Niño→temperature | 37% / 8% / −3 mo ✓ | 68% / 26% / −1 mo ✗ | mixed | cdbfe756 |
| Gas furnace (296 samples) | 100% / 0% | 55% / 25% | worse | cdbfe756 |
| Crude oil→petrol (1,746 weekly) | 86% / 7% / 0 | 94% / 19% / 0 | tie; neither finds the 1–2 week lag | cdbfe756 |
| Jena temperature↔humidity | 69% / 19% | 100% / 42% | tie; calibration warning | cdbfe756 |
| EEG δ↔σ | 58% / 2.5% | 90% / 10% | — | cdbfe756 |
| HR↔breathing | 65% / 6% | 79% / 21% | tie | cdbfe756 |

## Papers, discussions and open questions

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Paper draft | Artifact 9Vo74Gg7Rjb4ajrkEZJdE5. Reader page U8wxirrcjZfdadNMFZ253i (nine fields 4 better / 4 tie / 1 worse). | 260ff35f, 5d8c9d05 |
| Citations | Lin 2020 and the Fantasia paper were blocked (could not be fetched), so neither is cited | 260ff35f |
| Open question: regret test | Proposed, not run: grid search on the Bashan cohort with a train/test split, resampled to 0.5/2/4 Hz | 6ccb379d |
| Stability-rule discussion | A run spans (n+1)·L/2, so at 300 s the 4-of-5 rule spans 15 min. User decision: keep 4-of-5, no v3; "make the windows fit the run rule and not both of them together". Proposed optional test, not run: 300 s with 2-of-3 vs 150 s with 4-of-5. | 09a1083d through c226162f; 173fa4c1 |
| Idea: market known-lag controls (answer only, no code run) | Returns have B≈1, so aTDS≈TDS; volatility has long memory; use common-factor residuals. Known-lag controls: time zones (1 trading day), futures vs cash, S&P vs VIX as a negative control, null pairs. Data access: Yahoo/Stooq/FRED may be blocked. | 64fe0e22 |
