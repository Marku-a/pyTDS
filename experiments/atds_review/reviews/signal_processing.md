# Signal-processing review of the aTDS re-evaluation (REPORT.md draft)

## Summary
Most §2–3 numbers reproduce from the CSVs.
Several headline contrasts are artefacts: score ceilings set by the window count, a tracking metric that uses each variant's own tolerance, and an xcorr baseline that inherits the aTDS lag cap.
Whole-record xcorr is never beaten, and the decisive time-varying-delay test against a windowed non-TDS tracker was not run.

## MAJOR
1. **The xcorr baseline inherits the aTDS lag cap.** xcorr uses `atds_nolimit`'s max lag (synthetic.py:149, :184; synthetic_extra.py:221, :269) or the variant's lag (common.py:177). S8 d=30: xcorr lag 20 < 30, so lag_median is −10 and delay_hit is 0. `rescaled` (lag 157) finds −30 (S8 rows 9–11). "Every method mislocates" (REPORT:68) is therefore caused by the cap, not by aliasing. Energy/Jena xcorr: lag 24. *Fix:* give xcorr a variant-independent max lag (SPEC d_max) and rerun.
2. **Score ceiling under `stability_anchor="end"`.** The first 4 labels are always 0 (core.py:187–189), so the maximum score is (n−4)/n. Scores sit at that ceiling: S5 aTDS 87.879 % = 29/33, Jena 78.947 % = 15/19, hydro daily 75.0 % = 15/20, furnace (all variants) 50 % = 4/8. Published gait has a mean of 2.48 windows (physio_gait_lr_rows.csv), so its score is 0 by construction. The S5 contrast of 83–88 % vs 41–55 % is mostly a window-count artefact. *Fix:* normalise by n−4, report n_windows, and exclude cells with fewer than about 20 labelable windows.
3. **S4 is not evidence of tracking.**
   - "Tracked" means |τ+15| ≤ the variant's *own* tolerance (synthetic.py:272): ±54 for aTDS against a 5→15 step.
   - The median time to track is 29.5 of 33 post-switch windows.
   - Mean |error| is 39 samples for aTDS vs 16 for published.
   - `rescaled` and `win_only` also reach 0.64.
   - There is no non-TDS comparator.
   *Fix:* see the proposed experiment below.
4. **Tolerance calibration turns stability into "any peak".**
   - The tolerance can go up to max_lag//4 (adaptive.py:173): ±134 h on hydrology against a 1–24 h expected lag, ±94 in S1 r=16, ±140 s in S5.
   - Hydrology significance does not need it: `win_only` (±1 h) has p_IAAFT 0.01 (fields.csv row 2), so REPORT:84 misattributes the gain.
   - Diurnal data: tolerance 0; rotations re-align the shared daily cycle, so the null is not coupling-free.
   *Fix:* bound the tolerance in physical units, and deseasonalise or use period-avoiding rotations.
5. **The rhythm lag cap is mis-specified.**
   - Peak picking uses |C| (core.py:93), so anti-phase aliases at P/2. Capping at P/2 (adaptive.py:319–320) does not remove the ambiguity, and it forces wrong answers for delays > P/2 (BIDMC, REPORT:94).
   - In S3 d=8 the delay lies inside the cap (13). The loss comes from spurious stability in uncoupled pairs: 11.03 % uncoupled score at cap 13 vs 2.34 % for `rescaled` (S3 rows 2–4).
   *Fix:* use the signed peak, or report delays modulo P; do not cap below d_max.
6. **The Bartlett window rule.**
   - It uses Σr² of the slowest signal, truncated at the first zero crossing (adaptive.py:76–78). The null variance of a cross-correlation is Σr_x r_y, so the rule overstates B when the signals' speeds differ, and truncation drops the oscillatory lobes.
   - For long-memory or near-unit-root data the window just hits the 10 % ceiling (S2 φ≥0.99 L=1000; S7 H=0.9 L=999; S5 1760–2324 s).
   - It ignores SNR.
   *Fix:* use the cross-ACF form, an n_eff sweep, and a ceiling flag.
7. **Circular windows at max_lag=(L−1)/2** (common.py:101, adaptive.py:306). Circular lag k mixes linear lags k and k−L, and the peak is scaled by (1−D/L). ±L/2 are the same shift. *Fix:* max_lag ≤ L/4, or overlap-normalised linear correlation or tapered GCC.

## MINOR
- Fields "published" uses sample defaults (60-month climate windows). Furnace (8 windows) cannot discriminate; drop it.
- No prewhitening; energy/Jena lags are phase lags of a shared diurnal cycle.
- S3: `delay_hit_x_leads` = 0 for every variant incl. xcorr, while ±3 on |τ| is high. Verify the Rulkov sign.
- S2: `win_only` null score is 0.000 at φ≥0.99, so FPR 0 means no power. xcorr rotation FPR is 0.10 already at φ=0.9. IAAFT on zero-inflated rain is questionable.
- S5: every p = 0.005 (floor for K=199), so the variants cannot be ranked.
- The xcorr sign convention OK (common.py:135–139).

## Number check (REPORT vs CSV)
| # | Claim (line) | CSV | OK? |
|---|---|---|---|
| 1 | S1 pub 0.63/0.54, aTDS 0.93/0.79 (46–47) | 0.631/0.537, 0.932/0.788 | ✓ |
| 2 | ΔAUC r=4 +0.30 [0.22,0.38] (47) | 0.301 [0.216,0.384] | ✓ |
| 3 | r=8 +0.26 [0.16,0.35]; r=16 +0.25 [0.15,0.35] | 0.257 [0.159,0.353]; 0.251 [0.147,0.348] | ✓ |
| 4 | tol_only r=2 −0.10 [−0.16,−0.04] (50) | −0.097 [−0.158,−0.039] | ✓ |
| 5 | S2 "every TDS variant FPR ≤ 0.05 … (max 0.07)" (51–52) | tol_only φ 0.999 rot = 0.07 | ✗ self-contradictory |
| 6 | S2 aTDS null 4–5 % (53) | 3.68–5.05 | ≈ (3.7 at φ 0.995) |
| 7 | xcorr rot FPR 0.13–0.17, φ≥0.99 (55) | 0.17/0.13/0.17 | ✓ |
| 8 | S3 0.44; aTDS 0.77/0.96/0.99; cap 13, −0.23 (56–57) | 0.444; 0.765/0.961/0.994; −0.235 | ✓ |
| 9 | S4 64 % vs 18 %; 0.51 vs 0.62 (58–59) | 0.64/0.18; 0.510/0.617 | ✓ |
| 10 | S5 L ≈ 1760 s (62) | 1760 at 1 Hz; 2324 s at 0.5 Hz | ✗ partial |
| 11 | S5 limit 72–74 % (63) | 72.49/73.70/71.49/71.69 | ✗ 71.5–73.7 |
| 12 | S6 43.531 / 58.07 | 43.5306 / 58.0742 | ✓ |
| 13 | S7–S9 0.89/0.43, 0.93/0.47, 0.77/0.62 | 0.888/0.429, 0.934/0.472, 0.765/0.622 | ✓ |
| 14 | Hydro hourly 10 h, p_IAAFT 0.27, aTDS p 0.01, ±134 h, xcorr 8 h | same | ✓ |
| 15 | Published significant under IAAFT in 4 (83) | 5 (WTI p_IAAFT 0.01, wrong lag) | ✗ unless "correct and significant" |
| 16 | aTDS correct and significant in 5/8 | 5 | ✓ |
| 17 | "xcorr agrees with TDS on every field" (85) | energy −1 h vs 0 h; air 0 h vs none; hydro 8 vs 10 h | ✗ |
| 18 | "0 of 30 cells > 0.07" (135) | the 30 cells include xcorr (0.10–0.17) | ✗ |

## E-table
| status | ids |
|---|---|
| resolved | E7 (CIs), E11 (independent calibration), E12 (K=199, cluster bootstrap), E2 (reported: rescaled ≥ aTDS in S1 r≥8, S3, S8) |
| partly | E1 (fields still in samples; xcorr lag tied to aTDS), E4 (IAAFT added; rotation weak for xcorr and diurnal data), E6 (p floored, S5), E10 (no matched FPR) |
| open | E3 (±134 h/±94/±140 s), E8 (no n_eff sweep), E13 (10 % ceiling in S2/S5/S7), E14 (S4 without comparator, flawed metric) |
| n/a | E5 (outside remit), E9 (sleep pending), E15 |

## Does TDS beat xcorr at anything?
On stationary linear-Gaussian fixed-delay generators (S1–S3, S7–S11), whole-record xcorr is near-optimal and always wins (AUC ≥ 0.98). TDS can only add value through time resolution.

Decisive test: step, ramp and intermittent delays across SNR levels. Metrics: tracking RMSE, latency, and false-stable rate, all with one common tolerance. Comparators: sliding-window xcorr/GCC-PHAT on the same windows plus a median filter, and a time-delay tracker (LMS or Kalman). If TDS does not beat the sliding-window xcorr, the 4-of-5 rule adds nothing.

## Score and recommendation
Score **4/10**. Recommendation: **major revision**.
