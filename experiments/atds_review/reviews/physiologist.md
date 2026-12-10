# Review: physiologist (network physiology), aTDS vs published TDS

## Summary
1. Careful, honest re-run; the BIDMC/PTT/CEBS/Fantasia reversals must be reported.
2. Most within- vs cross-subject contrasts test "same rhythm?", not a stable coupling delay; calibrated tolerances (Fantasia ±27 s, apnea/prcp ±11 s, PTT ±0.66 s) exceed the delays tested.
3. Most field limits are uncited or never bind; the sleep gain equals the tolerance-only gain and is not yet interpretable.

## MAJOR

**M1. The tolerances and lag ranges are not physiological, so "stable" means nothing physiologically.**
Evidence from results/physio_*_summary.csv, `atds_limit` rows:
- Fantasia: tolerance_s 27, max_lag_s 149.75. A respiratory cycle is a few seconds, so ±27 s accepts any RSA phase.
- prcp SBP→RR: tolerance_s 11, max_lag_s 59.75. Reference 2.05 s.
- Apnea: tolerance_s 11.25. Under `atds_nolimit`, tolerance is 30.75 s against a 25.5 s reference.
- CVES ABP: tolerance_s 7.25.
- PTT: tolerance_s 0.656 and max_lag_s 3.736. The reference is 0.312 s and the tolerance is close to one RR interval during running.

**Fix:** express tolerance as a fraction of the reference delay and dominant cycle; pre-specify a ceiling (e.g. ≤ ¼ cycle); compare at matched FPR (E3, E10).

**M2. Cross-subject controls are trivial for periodic signals.**
ECG→PPG/SCG, L/R force, heel/toe and resp→HR are periodic: same-subject pairs share one rate, cross-subject pairs do not. That alone gives AUC ≈ 1 (BIDMC, CEBS published 1.000; gait_lr xcorr 0.999).

**Fix:** rate-matched cross-subject pairs (HR, cadence, breathing rate), within-subject time-shifted controls, and IAAFT surrogates of the driver.

**M3. Delay is only defined modulo the cycle, and the references are partly untrustworthy.**
- **BIDMC:** aTDS max_lag 0.336 s is below the 0.48 s reference, so the delay aliases by construction. The `_alt` columns show aTDS within 100 ms in 54 % (`frac_within_tol_all_alt` 0.54), but the REPORT row only says "−0.06 s". Fix: report error modulo RR and per-beat PAT/RR.
- **PTT:** the polarity check (notes/ptt_polarity_check.txt) covers only records s10_*, s11_* (~2 subjects). Fix: check all 66 with a pre-specified foot detector on polarity-corrected PPG, re-score or drop the delay claim. R→foot is pulse arrival time (includes pre-ejection period), not PTT.
- **Apnea:** references disagree (25.5 vs ref2 22.6 s); with ref2 the atds_limit error is 5.56 s, not 11.06 s, so "the limit hurts" depends on the reference. Report both.

**M4. Treadmill speed→HR does not fit a pure-delay model, and its control is invalid.**
- HR follows work rate with first-order kinetics (a time constant), not a fixed lag.
- All tests share the ramp protocol, so cross-test pairs share its shape: xcorr FPR 0.30–0.44.
- dir_correct is 0 for every TDS variant.

**Fix:** present it as a model-misspecification negative control (or fit response kinetics), not as evidence that aTDS is "worse".

**M5. Gait findings are mechanics, not coupling.**
- Heel→toe is single-step roll-over time; L/R force is half-stride antiphase. aTDS max_lag 0.54 s sits at about half a stride, and the median delay error is 0.52 s (gait_lr atds_limit). So aTDS detects periodicity but places the delay wrong.
- The "+0.48 AUC" comes mostly from published TDS getting 3 windows per record. That makes published a straw man (E1).

**Fix:** frame gait as a scale test only, or test L/R phase coordination in PD vs controls (both in gaitpdb).

**M6. Most field limits lack a source, and several never bind.**
- **Sourced:** Fantasia 300 s (Task Force 1996, about HRV spectral stationarity, not delay constancy). CVES 300 s could cite Claassen 2016 (in REFERENCES) but does not.
- **No source:** beat-level 60 s, treadmill 180 s, gait 60 s, prcp 120 s and apnea 120 s.
- **Sleep 120 s:** chosen from an earlier sweep of the same data (disclosed, not blind).
- **Never bind:** on beat-level and gait data the aTDS window is 0.7 to 7.5 s (findings_physio.md), so those limits are irrelevant there.
- **Apnea:** the limit is inherited from sleep. Apnea cycles are not sleep-stage episodes, and a 120 s window holds only about 1 to 2 cycles.

**Fix:** cite or drop each limit, mark binding ones, and sweep the limit on Fantasia, apnea and prcp as for sleep.

**M7. The sleep results have no physiological meaning yet.**
- The tolerance-only variant (pub_caltol, published 60 s window) matches or beats atds_limit on all three contrasts (verdict_sleep.csv: LS−DS +1.63 vs +1.57; W−DS +1.20 vs +0.31; REM−DS +1.12 vs +1.19).
- The 120 s limit was tuned on Sleep-EDF.
- `atds_nolimit` has worse dz but better LOSO classification (0.833). This suggests the uncapped windows straddle stage transitions, which leak stage information.
- No link-level result shows which organ-system links drive the gain, so it cannot be interpreted.
- Nights with all stages (37 of 78) may favour younger sleepers; check.

**Fix:**
- replicate on UCDDB and CinC with the same limit;
- report links per pair type, stage purity of the stable runs, and null size (E13);
- report the age distribution of included vs excluded nights;
- state the R&K → DS mapping used.

## MINOR
- prcp row: the "35 → 66 %" stable-fraction figure is from `atds_nolimit`. `atds_limit` gives 45 → 67 % (physio_prcp_summary.csv). Name the variant. The 0.1 Hz Mayer-wave amplitude rises on standing, which can raise stability without any baroreflex change.
- Fantasia: no resp→HR delay reference. The young>elderly d may track RSA amplitude rather than coupling; adjust for it.
- CVES: autoregulation is a frequency-dependent phase lead, not a lag (reference 0 s). Band-limit to VLF/LF. CO2→CBFV fails for all variants (reference 29.75 s).
- Apnea: 7 of 25 records dropped for SpO2 gaps; report AHI of included vs excluded. Add the event-vs-outside stable fraction (published 1.13 vs 0.37 %; atds_limit 26.2 vs 14.6 %) to the REPORT.
- PTT: a natural test of time-varying delay goes unused. Pulse arrival shortens from sit to run (E14).

## E-table (physiologically relevant)
| id | status | note |
|---|---|---|
| E1 straw man | partly | Using seconds fixed BIDMC, PTT and CEBS. Gait (3 windows) and apnea (published max lag 30 s vs 25.5 s reference) remain straw-man comparisons. |
| E2 rescaled | resolved | Rescaled is reported throughout. |
| E3 wide tolerances | **open** | See M1. |
| E4 weak null / modulo beat | **open** | The cross-subject null is trivial for periodic signals (M2). Aliasing is not handled (M3). |
| E6 p-values | partly | Per-pair p values are not shown for physiology. |
| E7 CIs | resolved | |
| E9 sleep cap | partly | The cap sweep was done, but the gain is explained by tolerance alone (M7). |
| E10 matched FPR / ECG reference | partly | References are now beat-wise, but PTT polarity and BIDMC aliasing remain. AUC is reported, not matched FPR. |
| E12 cluster SE | resolved | Record-cluster bootstrap is used. |
| E13 null size / stage purity | **open** | Purity is not reported. |
| E14 time-varying delay | partly | Tested in synthetic S4 only. No physiological test. |
| E5, E8, E11, E15 | n/a | Not physiological. |

## Score: 4/10
## Recommendation: major revision

A journal would require: physiological tolerance bounds, rate-matched controls, aliasing-aware and polarity-verified delays, reframed treadmill/gait, and link-level sleep results replicated on UCDDB/CinC. The honest negative framing is the right basis.
