# Review: statistician (nulls, multiplicity, inference)

## Summary
The study is honest and mostly negative: aTDS gains only where the published window is too short, and rescaled/xcorr match it. Most numbers match the CSVs; 4 of 15 spot checks show errors or contradictions. Inference problems: the H1 rule cannot be met at most sample sizes, the sleep Holm p-values are provisional, LOSO accuracies come from different subject sets, and the bottom line contradicts S1.

## MAJOR
1. **H1 cannot be met at the sample sizes used, and is applied unevenly.** There is one cross pair per record (physio_fantasia_rows.csv: 40/40). With 0 false positives, a Wilson upper bound ≤ 0.075 needs n ≥ 48, so Fantasia, CEBS, CVES, prcp and UCDDB fail by design. In S2, atds_nolimit also fails H1 (φ 0.9 rotation, fpr_rot_hi 0.085; S2_fpr.csv row 10), but REPORT:51 says H1 holds. REPORT:104 calls the failures "mostly sample-size", but treadmill (0.127, n 197), Fantasia nolimit (0.100) and gait L/R (hi 0.077, n 165) are not small-n failures. *Fix:* give the literal S2 verdict. Use all N(N−1) cross pairs with a two-way cluster CI. Separate "infeasible n" from "FPR > 0.05".
2. **Some nulls are invalid.** Treadmill and prcp share a protocol, so cross-subject pairs have a common driver, and rotating a ramp is not exchangeable. The treadmill FPR of 0.127 is partly a failure of the null. IAAFT size was checked only on Gaussian AR(1) (S2), where it is valid by construction. *Fix:* state these limits. Add a protocol-aware control, and an IAAFT size check on a nonlinear generator (Rulkov or ECG-like).
3. **Sleep Holm p-values are provisional.** verdict_sleep.csv has 3 tests per variant, but SPEC §5 sets the family at cohorts × contrasts (up to 9). LS−DS atds_limit has raw p 0.007 (row 0); multiplied by 8 that is 0.056, so the bolded 0.014 (REPORT:119) may not survive. There is no correction across the 5 variants, and the best ones are highlighted. *Fix:* label the p-values provisional, and freeze the family now.
4. **LOSO accuracies come from different subject sets.** sleep_sleepedf.json stage_classification: published 0.754 on n = 56, atds_limit 0.788 on n = 46, nolimit 0.833 on n = 36. Longer windows drop subjects with short DS episodes. REPORT:127 compares them with no CI. *Fix:* use a common subject set and give CIs.
5. **The bottom line contradicts S1.** REPORT:13–14 says the value of aTDS is "the null-calibrated tolerance, not the adaptive window". In S1, tol_only lowers AUC (r = 2: −0.097 [−0.158, −0.039]) and the window carries the gain (win_only 0.983 at r = 4). The claim rests on one sleep cohort, where atds_cap60 ≡ pub_caltol. *Fix:* scope the claim by setting.
6. **Rule (c) tests a point estimate only** (verdict.py:309–310). Gait L/R d_xcorr is −0.014 [−0.026, −0.005] (verdict_physio row 14): aTDS is significantly worse than xcorr, yet REPORT:106 says "works". *Fix:* use a non-inferiority CI (lower bound > −0.02).

## MINOR
- AUC is saturated (1.000) for published on beat-level data, so it can show only losses. Make delay accuracy, with CIs, co-primary there.
- Undisclosed deviations: the H5 Holm family covers 11 datasets (SPEC: P2–P4), and the CIs are unadjusted (SPEC §6). Floor bootstrap p = 0 at 1/(B+1). Crossed cluster membership is ignored.
- S4: rescaled and win_only also track 64 % (S4 rows 7–9), with a median of about 8 500 of 10 000 samples to track. E14 does not favour aTDS.
- calibrate_tolerance (adaptive.py:174–177) treats rotations of one pair as independent, so its SE is too small. It returns tolerance 0 on energy and Jena (fields.csv rows 18, 33).
- LS−REM and age (SPEC P1) are computed but not reported.
- On UCDDB, xcorr places the delay better (83 % within 5 s vs 72 % for aTDS; physio_apnea_summary.csv). Not mentioned.
- On hourly hydrology, rescaled is also significant, with ±32 h tolerance (fields.csv row 3). Not mentioned.

## Number check
| REPORT line | Claim | CSV | OK? |
|---|---|---|---|
| 47 | S1 r=4 Δ +0.30 [0.22, 0.38] | S1 row 16: 0.301 [0.216, 0.384] | ✓ |
| 51 | "every TDS variant FPR ≤ 0.05 … (max 0.07)" | S2 row 25: tol_only 0.07 | **contradiction within the sentence** |
| 57 | Rulkov aTDS 0.77/0.96/0.99 | S3: 0.765/0.961/0.994 | ✓ |
| 58 | Tracking 64 % vs 18 % | S4 rows 9, 5 | ✓ (rescaled also 0.64) |
| 62 | atds_limit 72–74 % | S5: 71.5–73.7 | ≈ (71.5 at 2 Hz) |
| 68 | "every method mislocates" at d = 30 | S8 row 9: rescaled delay_hit 0.233 | **mismatch** |
| 74 | Hydrology p_IAAFT 0.27, ±134 h | fields rows 0, 5 | ✓ |
| 83 | "published significant under IAAFT in 4" | 5 fields with p_iaaft < 0.05 (4 with correct lag) | ambiguous |
| 95 | Treadmill −0.092 [−0.154, −0.034], 0.025 | verdict_physio row 20 | ✓ |
| 96 | Gait L/R +0.482 [0.468, 0.493] | row 14 | ✓ |
| 101 | UCDDB 0.056/0.073, Holm 0.72/0.25 | rows 0–1 | ✓ |
| 103 | 10/11 fail H1 | H1_ok: only gait_heeltoe | ✓ |
| 119 | LS−DS +1.57 [0.56, 2.68], 0.014 | verdict_sleep row 0 | ✓ (provisional) |
| 127 | LOSO 0.754/0.788/0.833 | JSON: n 56/46/36 | ✓ numbers, invalid comparison |
| 135 | "0 of 30 cells > 0.07" | 25 TDS cells per null; xcorr rotation 4 cells > 0.07 | **count unclear** |
| 136 | Rulkov "only aTDS detects d=32 — reproduced" | S3: win_only 1.000, rescaled 0.996, xcorr 1.000 | **not reproduced** |

## Old objections
| id | Resolved? | Note |
|---|---|---|
| E1 | Partly | Physiology in seconds; rescaled and xcorr added. Fields use sample defaults; gait gets 3 windows. |
| E2 | Partly | Rescaled is reported and matches aTDS, but L is aTDS's own window (common.py:100), not estimated on independent data. |
| E3 | Partly | Tolerance in physical units; raw scores declared non-comparable; no matched-FPR comparison. |
| E4 | Partly | IAAFT and cross-subject nulls were added; see MAJOR 2. |
| E5 | No | Outside the statistics scope. |
| E6 | Yes | Per-pair surrogate p-values for every method. |
| E7 | Mostly | No CIs on LOSO or the cap sweep. |
| E8 | No | No n_eff sweep run. |
| E9 | Partly | Cap sweep done, but one cohort only. |
| E10 | Partly | Independent delay references exist (synthetic, CEBS, UCDDB); no matched-FPR ROC. |
| E11 | Partly | LOSO was run, but on unequal subject sets (MAJOR 4). |
| E12 | Yes | Record- and subject-cluster bootstrap; K = 199 for rotation. |
| E13 | No | Stage purity and null size are not reported; DS subjects fall from 56 to 37. |
| E14 | Run, negative | Rescaled ties aTDS; no xcorr or windowed-xcorr comparator. |
| E15 | N/A | Dropped. |

**Score: 6/10. Recommendation: major revision.** The conclusions are mostly appropriately negative, but the H1 rule, the provisional sleep Holm p-values, the LOSO comparison and the bottom line about the tolerance's value need fixing before the methods note can stand.
