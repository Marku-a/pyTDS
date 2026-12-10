# Phase 3: blind adversarial reviews and responses

Three independent reviewer agents each read REPORT.md (draft of 2026-12-10, sleep UCDDB/CinC pending),
SPEC.md, the result CSVs and the code. None saw the others' reviews. Full texts are in `reviews/`.

| Reviewer | Score | Recommendation | File |
|---|---|---|---|
| Statistician | 6/10 | major revision | reviews/statistician.md |
| Physiologist | 4/10 | major revision | reviews/physiologist.md |
| Signal processing | 4/10 | major revision | reviews/signal_processing.md |

Consensus: the study is honest and its negative conclusions mostly follow from the evidence. However:
(i) H1 and some nulls are not fit for purpose; (ii) the bottom line wrongly credits the tolerance;
(iii) several reported contrasts are artefacts (score ceiling, lag cap, window count); (iv) the one test that could
show TDS is worth more than cross-correlation, a time-varying delay against windowed xcorr, was missing.
I checked the two most consequential claims against the code myself: `stability_anchor="end"` leaves the
first 4 labels at 0 (verified: `stable_label(zeros(10))` → `0000111111`); synthetic xcorr uses
`atds_nolimit`'s max lag (synthetic.py:155, 216; synthetic_extra.py:149).

Response codes: **FIXED** = REPORT text or analysis changed; **NEW** = new pre-registered analysis (SPEC v1.4);
**LIMIT** = accepted and stated as a limitation; **DISAGREE** = argued below.

## Statistician

| # | Point | Response |
|---|---|---|
| S-M1 | H1 cannot be met at n = 10–40, and is applied unevenly (S2 atds_nolimit fpr_rot_hi 0.085; treadmill, Fantasia nolimit and gait are not small-n failures) | **FIXED.** REPORT now gives the literal S2 verdict (H1 fails narrowly for atds_nolimit at φ = 0.9 on the upper bound; point FPR 0.03). It separates "infeasible n" from "FPR > 0.05" (treadmill 0.127, Fantasia nolimit 0.100). All-pairs cross controls: **LIMIT** (not run). |
| S-M2 | Cross-subject and rotation nulls are invalid for protocol-locked data; IAAFT size checked only on Gaussian AR | **LIMIT**, stated. Treadmill is reframed as a misspecified negative control (see P-M4). |
| S-M3 | Sleep Holm family provisional | **FIXED.** Family frozen at 3 cohorts × 3 contrasts per variant (SPEC §5). p-values recomputed once all cohorts finish (sleep_verdict.py); labelled provisional until then. |
| S-M4 | LOSO accuracies on different subject sets | **FIXED** by removal. The LOSO comparison is dropped from the conclusions and reported only as "not comparable (n 56/46/36)". |
| S-M5 | Bottom line contradicts S1 (window, not tolerance, carries the synthetic gain) | **FIXED.** The bottom line is now scoped by setting: slow-signal gain = window (S1, S7, hydrology); sleep gain = tolerance (Sleep-EDF; pub_caltol ≥ atds_limit). |
| S-M6 | Rule (c) uses the point estimate; gait L/R is significantly worse than xcorr | **FIXED.** verdict.py adds a post-hoc CI non-inferiority rule; gait L/R becomes "improves TDS but xcorr does as well or better". |
| S-minor | Number mismatches (REPORT:51, :68, :135, :136); S4 tie with rescaled; xcorr better on UCDDB delay | **FIXED** in the text. |

## Physiologist

| # | Point | Response |
|---|---|---|
| P-M1 | Calibrated tolerances are wider than physiological delays and cycles (Fantasia ±27 s, PTT ±0.66 s vs 0.31 s) | **FIXED** (reporting): REPORT gives tolerance in seconds next to each reference delay and says plainly that "stable" under aTDS is not physiologically specific there. **LIMIT**: no physiological ceiling was pre-registered. |
| P-M2 | Cross-subject controls are trivial for periodic signals (rate mismatch alone gives AUC ≈ 1) | **AGREE / LIMIT.** This is the strongest physiological objection. It applies equally to published TDS and xcorr, so it does not change the aTDS-vs-published comparison. It does mean the absolute AUCs ≈ 1 are not evidence of coupling detection. Rate-matched controls were not run. |
| P-M3 | References: BIDMC lag cap < reference; `_alt` shows 54 % within 100 ms; PTT polarity checked on 2 subjects; apnea references disagree | **FIXED** (reporting): BIDMC alt-reference result and both apnea references are added. The PTT delay claim is withdrawn (polarity unresolved). |
| P-M4 | Treadmill does not fit a pure-delay model; the control shares the protocol | **FIXED.** Reframed as a model-misspecification negative control, not as "aTDS worse". |
| P-M5 | Gait is mechanics; the gain is due to published having 3 windows | **FIXED.** Gait is reported as a window-count/scale test only. Published TDS there scores 0 by construction (≤ 4 windows with anchor "end"; SP-M2). |
| P-M6 | Most field limits lack a source; several never bind | **FIXED** (table): each limit is marked sourced / unsourced / binding / non-binding. CVES cites Claassen 2016. **LIMIT**: no limit sweeps outside sleep. |
| P-M7 | Sleep gain matched by tolerance alone; 120 s tuned on Sleep-EDF; no link-level analysis | **FIXED** (wording). Replication on UCDDB/CinC is the test, reported in §5. The 120 s value came from the old sweep (RONNY), which is disclosed. Link-level and purity: **LIMIT**. |

## Signal processing

| # | Point | Response |
|---|---|---|
| SP-M1 | xcorr inherits the aTDS lag cap (S8 d = 30 "mislocation" is the cap) | **FIXED** (text) + **NEW**: S12 uses a common max lag of 40 for every method. The S8 sentence is corrected. |
| SP-M2 | Score ceiling (n − 4)/n with anchor "end"; several aTDS scores sit at the ceiling; published gait = 0 by construction | **FIXED** (reporting): window counts are reported, and scores from < 20 labelable windows are flagged. This is a property of the MATLAB-compatible rule, not a pyTDS bug. |
| SP-M3 | S4 "tracking" judged with each variant's own tolerance; no non-TDS comparator | **FIXED** (S4 claim withdrawn) + **NEW**: S12. |
| SP-M4 | Calibrated tolerance up to max_lag/4 turns stability into "any peak"; hydrology significance does not need it | **FIXED.** The hydrology attribution is corrected (win_only ±1 h already p_IAAFT 0.01). |
| SP-M5 | Rhythm lag cap mis-specified (|C| peak, antiphase) | **LIMIT** (algorithm property; reported as a failure mode with S3, S8 and BIDMC evidence). Changing pyTDS is out of scope (hard rule). |
| SP-M6 | Bartlett rule uses the slowest signal's Σr², not Σr_x r_y; the window hits the ceiling for long memory | **LIMIT**; recommended as future work. No n_eff sweep was run (E8 stays open). |
| SP-M7 | Circular windows at max_lag = (L − 1)/2 alias | **LIMIT** (shared by published TDS and pyTDS by design). |
| SP-minor | Six number mismatches (S5 71.5–73.7 %, L 2324 s at 0.5 Hz, IAAFT count 5 not 4, xcorr does not agree on every field) | **FIXED** in the text. |

## Old objections (LEDGER E1–E15), consolidated

| E | Objection | Status now |
|---|---|---|
| E1 | Straw-man baseline | Partly resolved: published is now in seconds, and the rescaled and xcorr baselines are included. Published is still degenerate where windows ≤ 4 (gait). |
| E2 | Rescaled matches aTDS | Confirmed: rescaled ≈ aTDS in S1, S3, S7–S9, sleep (win_only). Caveat: it uses aTDS's own B, not an independent estimate. |
| E3 | Wide tolerances | Open; now reported in physical units. |
| E4 | Rotation null weak | Partly: IAAFT and cross-subject nulls added; protocol-locked data remain a problem. |
| E5 | Originality | See paper §Novelty: low. |
| E6 | Chance stability is not a significance level | Resolved: per-pair surrogate p for every method. |
| E7 | No CIs | Resolved (except the cap sweep). |
| E8 | n_eff = 30 untested | Open. |
| E9 | No gain on 1-Hz sleep | Field limit gives a gain on Sleep-EDF; tolerance alone gives as much. Replication in §5. |
| E10 | Matched FPR; reference delays | Partly: independent references are used where they exist; no matched-FPR ROC. |
| E11 | Train/test separation | Partly: cohort-mode parameters are outcome-blind; the LOSO comparison was dropped. |
| E12 | Cluster SE | Resolved. |
| E13 | Stage purity, null size | Open. |
| E14 | Time-varying delay test | **NEW** S12 (result in REPORT §2). |
| E15 | Market paper | N/A. |
