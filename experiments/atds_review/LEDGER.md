# LEDGER — old aTDS research and how it will be redone

Every row is an **old** experiment, claim, review point or suggestion. Old numbers are references only: none counts
as a result of this review. Sources are session IDs (short names below) + event uuid (8-char prefix; full uuids
in the condensed transcripts named in `phase0_extracts/`), or a file at a given commit/branch.

| short | session / file | topic | coverage of the reading |
|---|---|---|---|
| WIN | session_01Ug1LJ1tCEgiGbU3jttL5sd | auto-fitting window (v1→v2 rule, synthetic E1–E2, R1–R4, nine fields) | complete, 22 pages |
| VS | session_013wE9mqE2yrbUrTKhsQmPh1 | TDS vs aTDS (Bashan 35, Sleep-EDF, Fantasia, Garmin, Reports 01–07) | complete, 28 pages; Reports 01/03/04/06 only by title |
| BRIEF | session_01Empe9rcLcYiXGECfPw39EL | aTDS brief + 5 referee rounds (v2.1) | complete, 20 pages |
| PAPER | session_01Empe9ok9pKfqRnL89z96yG | aTDS paper, 7 PaperOrchestra review rounds | complete, 87 pages; raw reviewer JSON not in transcript |
| PO | session_01Empe9oK1EKoL72cPAHX3q4 | PaperOrchestra port | infra only; its review prompts were used in PAPER |
| MKT | session_01Q4UN4wD82smnGXm4JSp6tC (local) | TDS equity-markets paper (not aTDS) | complete in cloud |
| RONNY | session_01Empe9outTZutnrPfnJePJQ | Ronny's requests 2–6: Sleep-EDF / UCDDB / CinC2018 | complete, 20 pages |
| SHHS | session_01Empe9rLQuRVKyX6NzgkxQp | SHHS validation (stopped; UCDDB prelim) | complete, 5 pages |
| GAR | session_01MBYXu9v4HY7YJc4Nf9Rrcw (local) | Garmin runs | cloud copy ends 2026-09-24; **the all-runs / aTDS work was done locally and is missing** |
| BENCH | session_01TMe5cFH89jUrZquHJJkSox (local) | coupling-measure benchmark | **blocked**: an event > 16 MB stops paging; Stage 1–2 results unreadable; Stage 3 never ran |
| GT | branch claude/pytds-adaptive-parameters-760t3h `experiments/adaptive_groundtruth/` | Fantasia / Sleep-EDF / treadmill ablation | SPEC + README read; results files OLD |
| SN | master `experiments/sleep_networks/` | Ronny report (= RONNY) | HANDOFF/README/report_notes read; results OLD |

Status codes: **R1** = redo in Phase 1 (known answer), **R2** = redo in Phase 2 (physiology), **REV** = Phase 3
review check, **PAP** = Phase 4, **BLK** = blocked (needs owner; see bottom), **DROP** = not redone (reason).

## A. Method design decisions (context, not results)

| id | old item | source | redo |
|---|---|---|---|
| A1 | Rule v1: L = 10 × 1/e decorrelation time of slowest signal, [20, 0.1T]; rejected (fast signals → L=20 < 60; Rulkov bursting hidden) | WIN 934a8ffc, 66bc667f | DROP (superseded); v1 not in master |
| A2 | Rule v2: L = 30·B (Bartlett, to first ACF zero), step L/2, lag (L−1)/2 capped at half the shortest rhythm period, tolerance = widest with null mean ≤ 5 % | WIN; VS 92446ccf | = master `adaptive_params` core; tested as V4 |
| A3 | v2.1: min window 61, tolerance = mean + 2 SE ≤ 5 %, rotations pooled; optional d_max → max(61, 2·d_max+1); cap 10 % T | BRIEF 4b75ae77, 6653e230…dee36559 | = master; V4 |
| A4 | Master additions: max_window, hypnogram within-bout B, stage_window_cap, cohort rhythm cap; then fs + max_window_seconds | SHHS 895cdc8d; master 82f9940 | V4/V5 use them; cap sweep V5 |
| A5 | Keep 4-of-5 stability rule; no v3 (joint window/run/tolerance). Option 300 s 2-of-3 vs 150 s 4-of-5 proposed, never run | VS 2b265920, 4f653f31, c226162f | R1 exploratory E4b (equal run-span); flagged exploratory |
| A6 | Per-pair parameters dropped for one system-wide set (user decision) | WIN 8245620b | V4 uses one set per system/cohort |
| A7 | Benchmark 43.6 % reproduced only with stability_anchor="end" (43.53 %); default "any" gives 58.07 % | WIN; VS 2d9d48d1; RONNY b57c286b | R1 E0: recompute on data/ with master; physiology uses "end" (published) as in RONNY final |

## B. Synthetic / non-physiological experiments (→ Phase 1)

| id | old experiment | old result (reference only) | source | redo on master |
|---|---|---|---|---|
| B1 | E1 AR(1) slow-down sweep r=1,2,4,8,16 (tc=2r, delay 5r, n 30 000, 20+20 seeds, c 0.3) | AUC fixed 1.0/.89/.6/.349/.443; v2 1.0/.996/.97/.914/.786; oracle 1/1/1/1/.925 | WIN cd39491d; VS aa88eecf | R1 E2-slow: same generator, 200+200 reps, + rescaled baseline + strong baselines |
| B2 | Same, paper version | AUC fixed vs aTDS 0.590 vs 0.923 (4×), 0.541 vs 0.877 (8×); full-record xcorr and GCC-PHAT 1.0 at all r | PAPER (extract §b) | R1 E2-slow; GCC-PHAT added as baseline B5 |
| B3 | TOST AUC equivalence (±0.05): equivalent r=1–2, better r=8, undecided 4, 16; r=16 0.722→0.645 vs rescaled 0.688 | BRIEF 2d584ba6, e6c4704d | R1 E2-slow, TOST reported |
| B4 | E1c mixed time scales | v2 1/1 all; fixed .76/.75 on (30,2) | WIN | R1 E2-mixed |
| B5 | E1d on/off coupling | balanced acc. r=4: fixed .533, v2 .902; nonstationary .96/.98 vs .71 | WIN; BRIEF 2d584ba6 | R1 E4 |
| B6 | E1b 8-signal network (+ indirect edge at 15) | edge AUC fixed .882±.034 (hit .60), v2 1.000 | WIN | R1 E7 (network, indirect edge = false link) |
| B7 | Rulkov delay 8/16/32 | d=32 only v2 detects (AUC 1); d=16 v2 reports 19–20 (rhythm cap 20), default 1.00/20 % vs v2 0.94/0 %; d=8 nobody; brief: Rulkov AUC 1.00 vs 0.73/0.79, +3 offset | WIN; VS b0dfafa9; BRIEF e6c4704d, 381f0c49 | R1 E1 (Rulkov, g grid × delay 8/16/32) |
| B8 | Table 3 network with 999 rotations: true links 27/30, 26/30; FDP 8.3 %, 2.5 %; common driver indirect corr 0.16 | BRIEF 381f0c49 | R1 E7 |
| B9 | False alarms > 5 % in 7 cases (EEG 10.1 %, r=16 6.66 %) | BRIEF d6f216ae (N1) | R1 E3 (FPR, slow AR up to φ 0.999, IAAFT null) |
| B10 | d_max test only with a correct d_max (AUC 0.56→1.00) | BRIEF 381f0c49 | R1 E5d: d_max wrong ×0.5, ×2 |
| B11 | Brief Fig 2/3: fixed 5.2 % vs aTDS 88.2 %; chance crosses 5 % at ±14 | BRIEF e193fb37 | R1 (illustration only, recomputed) |
| B12 | Sampling-rate sweep on δ–σ: fixed 75/58/41/27 % at 0.5/1/2/4×; aTDS 100 % (saturated) | VS bwyfoc; WIN R4 | R1 E5-fs on data/ EEG **with a null**, + synthetic fs sweep |
| B13 | ECG→PPG/fs: with fixed ±1, chance 7→42 % as fs drops; calibrated 3–9 % | BRIEF e193fb37 | R1 E5-fs (chance score vs fs) |
| B14 | Window-cap on δ–σ: 2/5/10 min → 79/90/94 % (chance ≈5 %); uncapped L=1760 | WIN R1 | R1 E5-cap on data/ |
| B15 | Isolated calibrated tolerance: AUC .87/.83/.67 vs .83/.78/.58 | BRIEF ba4d23ef | R1 ablation V3 |
| B16 | Coupling-measure benchmark design (Granger, xcorr global/windowed, TE-KSG, CCM, PSI, DTF/PDC); H1 "Granger beats TDS at AR τ=3, c=0.2, N=500" | BENCH (design only; results unreadable) | R1 baselines B1–B5; TE/CCM only if owner wants them (packages) |
| B17 | Window sensitivity tds_w50 vs w20 (2/40, 14/40 pairs differ) | BENCH 7b0155e4 | DROP (context unknown) |
| B18 | Market positive control: TDS finds planted lag 1–5 at c ≥ 0.6; at c ≤ 0.15 detects 3–11 % | MKT 83ebd341 | R1 E2 covers coupling-strength floor |

## C. Real known-lag controls (→ Phase 1)

| id | old experiment | old result | source | redo / data status |
|---|---|---|---|---|
| C1 | Rain→river hourly, airGR L0123003 (lag ≈ 8 h) | fixed 1.2 %/1.1 % −9 h; aTDS 82 %/14 % −10 h | WIN f93fcb45; VS cdbfe756 | R1 E6 — raw.githubusercontent.com reachable ✓ |
| C2 | River daily L0123001 (0–3 d) | fixed 59 %/2.6 %; aTDS 98 %/20 % −2 d | same | R1 E6 ✓ |
| C3 | Heat→electricity (Victoria, ~1 h) | fixed 12 %, τ 0 ✗; aTDS 100 %/26 % −1 h | same | R1 E6 if the old source is a GitHub mirror (URL in WIN extract) |
| C4 | Wind→PM2.5 (Beijing) | 5.4 % vs 57 %/12 % | same | R1 E6 if GitHub mirror |
| C5 | El Niño→temperature (~3 mo) | fixed −3 mo ✓; aTDS −1 mo ✗ | same | R1 E6 if mirror (NOAA blocked) |
| C6 | NIST gas furnace (296 samples, dead time 3) | fixed 100 %/0 %; aTDS 55 %/25 % worse | same | R1 E6 if mirror (NIST blocked) |
| C7 | WTI→gasoline weekly (1–2 wk) | tie, neither finds lag | same | BLK unless mirror |
| C8 | Jena T↔humidity | calibration failed | same | BLK (bgc-jena blocked) unless mirror |
| C9 | ECG→PPG NeuroKit2 5-min (430 ms) | nobody recovered 430 ms (half-period cap) | WIN R2 | R1 E6 if NeuroKit2 data reachable via PyPI package |
| C10 | Nine fields as a whole: "4 better / 4 tie / 1 worse"; owner objection: unfair, defaults in samples | VS cdbfe756; BRIEF 3ae47b15 | R1 E6: compare against V0 **in seconds/physical units** and the rescaled baseline, not samples |
| C11 | Market known-lag controls (US close→Asia open, futures vs cash, S&P vs VIX, null pairs) — idea, never run | VS 64fe0e22 | BLK (Yahoo/Stooq/FRED blocked; needs owner data) |

## D. Physiological experiments (→ Phase 2)

| id | old experiment | old result | source | redo / data status |
|---|---|---|---|---|
| D1 | Sleep-EDF SC, 78 subj, 13 nodes; stage contrasts, "end" rule, stage-matched null | dz pub/aTDS LS-DS 3.57/4.60 (gain +1.03 [−0.02,2.28]); REM-DS 0.96/1.86 (+0.90 [0.43,1.41]); W-DS 2.64/2.70; pub_caltol LS-DS gain +1.63 [0.78,2.90] | RONNY 2997f2cc | R2 ✓ (S3 mirror) |
| D2 | Sleep-EDF 20 nights, 10 band powers (GT) | LS>DS 2.67→3.97; REM>DS 0.41→1.13; W>DS 1.40→1.18 | GT README; VS d2acab21 | R2 (same data as D1, GT pipeline as secondary) |
| D3 | UCDDB 25 subj | LS-DS 3.57/4.86 (+1.29 [−0.35,3.45]); classification .53/.72 | RONNY | R2 ✓ |
| D4 | CinC2018 stage cohort 112 (AHI<5) | aTDS **weaker**: LS-DS 3.19/2.51 (−0.68 [−1.16,−0.26]), W-DS 2.33/1.22, REM-DS 0.99/0.76; pub_caltol +0.41 | RONNY | R2 ✓ (large download; cap subjects in SPEC) |
| D5 | Window-cap sweep 90/120/300/600 | best ≈ 1–2 min; > 2 min weakens contrasts; long caps drop DS/REM subjects | RONNY | R2 V5 |
| D6 | Stage-matched vs rotation null | thresholds nearly identical; atds_tol1 null p95 = 0 % (not a calibrated test) | RONNY | R2 + IAAFT added |
| D7 | Stage classification (LOSO nearest centroid) | .71/.72, .69/.72, .75/.79, .53/.72 | RONNY | R2 |
| D8 | Age (Spearman) | CinC DS links −0.51/−0.44; Sleep-EDF LS −0.48/−0.49; UCDDB none | RONNY | R2 ✓ |
| D9 | Apnea within-subject (event vs event-free LS windows) | dz CinC 0.97/1.31; UCDDB 0.88/1.73; 97 % of people; caveat: events drive all signals | RONNY; SHHS 808c8310 | R2 ✓ + event-locked control (shared-drive null) |
| D10 | Apnea between subjects (AHI, partial on age) | CinC REM mean TDS −0.26/−0.36 | RONNY | R2 ✓ |
| D11 | Fantasia 20 young / 20 elderly, resp→HR, 4 Hz | d 1.25 → 1.54 (+0.29 [−0.37,1.07]); cross-subject FP 4/40 vs 1/40; all ~1.0 detection | GT; VS d2acab21; PAPER cec65bfd | R2 ✓ |
| D12 | Treadmill CPET 197 tests speed→HR | uninformative (design flaw: 120-s high-pass) | GT; PAPER | R2 with a fixed design (no high-pass that removes the ramp) — pre-registered fix |
| D13 | BIDMC ICU ECG→PPG 53 patients, 125 Hz (PAT 0.528 s) | AUC fixed 0.686, aTDS 0.96 (50/53), rescaled 0.962 (43/53); control p95 39 % vs 1.3 % | PAPER 1dc0e48b, 732339dc | R2 — **bidmc not on the S3 mirror** → BLK unless owner provides |
| D14 | CEBS ECG→SCG 40 records, 250 Hz | AUC 0.57 vs 0.97 (rescaled .968, xcorr 1.0); 38/39 within 50 ms | PAPER 9bf76b56 | R2 ✓ (cebsdb on mirror) |
| D15 | PTT-PPG sit/walk/run 66 records | AUC 0.67 vs 1.00 (xcorr 1.0); 18-ms shortening not detected | PAPER f71a0e1c | R2 ✓ |
| D16 | Negative/neutral sets: gait, baroreflex, CO2→CBFV, ABP→CBFV (fixed better) | see PAPER cec65bfd | PAPER | R2 secondary (only those on mirror) |
| D17 | Bashan-2012 35-subject cohort (All_data_clean.mat): H1–H6 | H6 AUC 0.778 vs 0.736; H5 inconclusive; wake undefined in 25/35 at 300 s | VS 92446ccf | **DROP** (owner 2026-12-09: not needed) — private data on owner's GitLab |
| D18 | Charité EMBLA apnea cohort (thesis) | stored outputs only; ρ=0.52 links vs AHI | VS 3f4e3dc1 | **DROP** (owner 2026-12-09: not needed) — no 1-Hz inputs |
| D19 | Garmin runs speed→HR | aTDS 8/30 vs fixed 4/30 (McNemar p 0.29); false links 1/30 vs 0/30; held-out 2/4 vs 0/4 | VS bi1fzy (local work, GAR cloud copy incomplete) | **DROP** (owner 2026-12-09: not needed) — needs owner's Garmin export |
| D20 | SHHS (NSRR) | never run (token / TLS / no university account) | RONNY; SHHS | **BLK**; open `shhpsgdb` on PhysioNet has 1 record only (format check) |

## E. Review points (→ Phase 3 check against new results)

| id | objection | first–last | status at end (old) | source | how the new work addresses it |
|---|---|---|---|---|---|
| E1 | Straw-man baseline (fixed TDS at wrong scale/rate) | BRIEF R1 → PAPER R7 | open | BRIEF 8eb45aea; PAPER ac1d4614 | V0 in seconds + rescaled baseline + B1–B5 strong baselines (H4) |
| E2 | Rescaled one-parameter baseline matches aTDS; in slow-down r̂ = r (columns identical, unstated) | PAPER R2–R7 | open | PAPER 517a2ada, ac1d4614 | report it explicitly; rescaled baseline with r̂ estimated on independent data |
| E3 | Wide tolerances (±13 to ±56) → scores not comparable to published TDS | PAPER R3–R7 | open | PAPER e1ffcb4b, ac1d4614 | report tolerance in s and as fraction of max lag; compare at **matched FPR** |
| E4 | Rotation null weak (heartbeat-like signals; "modulo one beat" circular) | BRIEF R1 (M6) → PAPER R7 | open | BRIEF 8eb45aea; PAPER ac1d4614 | IAAFT + cross-subject + stage-matched nulls (H1) |
| E5 | Originality 2/4 every round (standard ingredients) | PAPER R1–R7 | open | PAPER | Phase 4 novelty review |
| E6 | 5 % chance stability is not a significance level | BRIEF R1 (M7) | partly (p-values added) | BRIEF 8eb45aea | per-pair surrogate p-values for every method |
| E7 | No CIs / overstated verdicts | BRIEF R1 | resolved (CIs added) | BRIEF | bootstrap CIs everywhere |
| E8 | n_eff = 30 untested; constant 61 | BRIEF R1, R3 | partly (sensitivity table) | BRIEF; PAPER | V6 n_eff sweep |
| E9 | No gain on 1-Hz sleep; uncapped window cannot resolve stages | PAPER R3 | scoped, not resolved | PAPER e1ffcb4b | D1–D5 + cap sweep |
| E10 | Comparisons not at matched false-stability level; ECG reference delay correlation-based | PAPER R6 | open | PAPER b09bdf59 | matched-FPR ROC; independent delay ground truth (synthetic, river) |
| E11 | Ablation / train-test separation | PAPER R5 | resolved R6 | PAPER 24cd794b | V2/V3 + leave-subject-out |
| E12 | SE should be clustered; 0 false links built in with 99 rotations | BRIEF R3 | open | BRIEF e6c4704d | cluster bootstrap; K = 199+ |
| E13 | Plan review: aTDS null empty at 300 s; stage purity DS 85 % → 46 %; window always at cap | VS 336980a9 | partly (stage cap) | VS | D5/D6 report purity and null size |
| E14 | Suggested decisive test: known time-varying delay where simpler methods are wrong | PAPER R7 | never run | PAPER bf75b517 | R1 E4 (delay step/ramp) — the one experiment that could raise originality |
| E15 | Market paper objections (idiosyncratic premise, reproducibility, BH) | MKT round 3 | open | MKT e91a73a1 | DROP for aTDS (not aTDS); listed for completeness |

## F. Paper claims and venue suggestions (→ Phase 4)

| id | item | source | redo |
|---|---|---|---|
| F1 | Claim: "TDS you can use on any system without knowing the right settings" | BRIEF 6773ab29, dec0d02f | tested by Phase 1 + C10 |
| F2 | Claim (WIN/GT verdict): aTDS works for slow signals in long records; gain = enough independent samples per window; calibrated tolerance makes long windows safe; price = time resolution | GT README | tested by H2, H5, H6 |
| F3 | Claim (RONNY verdict): on sleep, aTDS not sharper; only calibrated tolerance at 60 s sharpens everywhere | RONNY 3ca21aa9 | tested by D1–D5 |
| F4 | Venues: Frontiers in Network Physiology or Physiological Measurement (~6/10; 7 with a > 1 Hz experiment); methods-focused applied journal; methods/software journal | PAPER 97b8ad43, 2956297d, 180d96ec | Phase 4, re-evaluated against new evidence |
| F5 | Citations named: Bashan 2012, Bartsch 2015, Bartlett 1946 (doi 10.2307/2983611), Bayley & Hammersley 1946 (10.2307/2983560), Pimentel 2017 (BIDMC), Goldberger 2000 | PAPER b83d6bd6, a96d7b4b | every citation re-verified by DOI in Phase 4 |
| F6 | Lin et al. 2020 never fetched/cited (blocked) | VS 260ff35f | Phase 4: verify DOI |

## G. Open questions carried forward

| id | question | source | where answered |
|---|---|---|---|
| G1 | Is a calibrated tolerance alone worth recommending? | BRIEF 3ed92595 | H6 / D1–D4 (V3) |
| G2 | One window per system when signals are fast and slow? | BRIEF | E2-mixed |
| G3 | Regret test (grid search with train/test split, resampled 0.5/2/4 Hz) | VS 6ccb379d | R1 E5-fs + oracle grid on training reps |
| G4 | MATLAB labelling code for the stability anchor (ask Ronny) | RONNY | not redone; owner |
| G5 | Apnea effect = shared response to events? | RONNY | D9 event-locked control |


Owner decision 2026-12-09: D17 (Bashan 35-subject cohort), D18 (Charité apnea), D19 (Garmin) are dropped; new
versions of briefs/reports mark their old claims as "not redone (owner decision)".
