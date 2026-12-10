# Signal-processing review of the aTDS re-evaluation (REPORT.md draft)

## Summary
Most §2–3 numbers reproduce from the CSVs, and the report is honest that whole-record xcorr is never beaten. But several headline contrasts come from artefacts: score ceilings set by the window count, a tracking metric that uses each variant's own tolerance, and an xcorr baseline that inherits aTDS's rhythm lag cap.
The one experiment that could show TDS is worth having, a time-varying delay against a windowed non-TDS tracker, was not run.

## MAJOR
1. **The xcorr baseline inherits the aTDS lag cap.** In the synthetic runs, xcorr uses `atds_nolimit`'s max lag (synthetic.py:149, :184; synthetic_extra.py:4, :221, :269). In pair tests it uses each variant's `p.max_lag` (common.py:177). S8 d=30: xcorr max lag is 20 < 30, so xcorr lag_median is −10 and delay_hit is 0.00. `rescaled` (lag 157) gets −30 (S8 rows 9–11). The claim "every method mislocates the delay" (REPORT:68) is therefore induced by the cap, not by aliasing. Energy and Jena xcorr also run at lag 24 (fields.csv xcorr_max_lag). *Fix:* give xcorr a physically motivated max lag that does not depend on any variant (e.g. the SPEC d_max), and rerun S3, S8, the fields and physiology.
2. **The score ceiling under `stability_anchor="end"`.** The first 4 labels are always 0 (core.py:187–189), so the maximum score is (n−4)/n. With few windows, aTDS sits at that ceiling: S5 87.879 % = 29/33, Jena nolimit 78.947 % = 15/19, hydro daily nolimit 75.0 % = 15/20, and every furnace variant 50.000 % = 4/8. Published gait has 2.48 windows on average (physio_gait_lr_rows.csv), so its score is 0 by construction and its AUC of 0.503 is a tie, not a failure of TDS. The 83–88 % vs 41–55 % contrast in S5 (REPORT:62) is largely a window-count artefact. *Fix:* normalise by n−4, report n_windows next to every score, and exclude cells with fewer than about 20 labelable windows.
3. **S4 is not evidence of tracking.**
   - "Tracked" means |τ+15| ≤ *the variant's own tolerance* (synthetic.py:272). For aTDS that tolerance is ±54, against a 5→15 step, so the old delay also counts as "tracked". The 0.606 vs 0.005 "stable-correct" comparison uses ±54 vs ±1.
   - The median time to track is 29.5 of 33 post-switch windows (≈8 500 samples). Mean |error| is 39 samples for aTDS vs 16 for published.
   - `win_only` and `rescaled` also reach 0.64, so the 64 % (REPORT:58) is not an aTDS property.
   - There is no non-TDS comparator ("n/a").
   *Fix:* see the proposed experiment below.
4. **The tolerance calibration turns stability into "any peak".**
   - The search range goes up to max_lag//4 (adaptive.py:173). Hydrology hourly reaches ±134 h against a 1–24 h expected lag, i.e. the criterion cannot tell 1 h from 24 h. S1 r=16 reaches ±94, S5 ±140 s.
   - Significance on hydrology does not need the wide tolerance: `win_only` (±1 h) has p_IAAFT 0.01 (fields.csv row 2). So "at the cost of ±134 h" (REPORT:84) misattributes the gain; it comes from the window.
   - On diurnal or rhythmic data (energy, Jena), calibration falls to t=0. Uniform rotations partly re-align a shared daily cycle (a common driver), so the null is not coupling-free.
   *Fix:* cap the tolerance in physical units (e.g. a fraction of d_max). For periodic data, use rotations restricted to non-multiples of the period, or deseasonalise first.
5. **The rhythm lag cap is mis-specified.**
   - Peak picking uses |C| (core.py:93), so anti-phase gives an alias at P/2. Capping at P/2 (adaptive.py:319–320) therefore does not remove the ambiguity, and it guarantees wrong answers for any delay > P/2 (BIDMC −0.06 s vs ref 0.48 s, REPORT:94).
   - In S3 d=8 the true delay (8) lies *inside* the cap (13). The AUC loss instead comes from spurious stability in uncoupled pairs: the mean uncoupled score is 11.03 % at cap 13 vs 2.34 % for `rescaled` (lag 91) (S3 rows 2–4). The text's causal story (REPORT:57) needs this mechanism.
   *Fix:* use the signed peak, or report delays modulo P as ambiguous; do not cap below the physiological d_max.
6. **The Bartlett window rule.**
   - B uses Σr² of the *slowest* signal, truncated at the first zero crossing (adaptive.py:76–78). The null variance of a cross-correlation is Σ r_x(k) r_y(k), so the rule overstates B when the signals differ in speed. Truncation also drops the later ACF lobes of oscillatory signals.
   - For near-unit-root or long-memory data the ACF does not cross zero, and the window simply hits the 10 % ceiling: S2 φ≥0.99 L=1000, S7 H=0.9 L=999, S5 L≈1760–2324 s. That is a fixed fraction of the record, not adaptation (E13).
   - The rule ignores SNR, which governs delay variance.
   *Fix:* use the cross-ACF Bartlett form, run an n_eff sweep (E8), and flag ceiling hits.
7. **Circular windows at max_lag=(L−1)/2.** Circular lag k mixes linear lags k and k−L, and the true peak is scaled by (1−D/L). At |k|≈L/2 the two signs are the same circular shift. `rescaled`/aTDS use exactly that limit (common.py:101, adaptive.py:306). *Fix:* max_lag ≤ L/4, or zero-padded linear correlation normalised by overlap, or tapered GCC.

## MINOR
- Fields "published" uses sample defaults: 60-month climate windows, 60-h hydrology windows (E1 persists outside physiology). Furnace (296 samples, 8 windows) cannot discriminate and should be dropped.
- No prewhitening. Box–Jenkins furnace is the textbook case for it, and the energy/Jena lags are phase lags of a shared diurnal cycle.
- S3: `delay_hit_x_leads` = 0 for every variant, including xcorr, while ±3 on |τ| is high. Verify the sign convention of the Rulkov generator.
- S2: `win_only` has a null score of 0.000 at φ≥0.99, so its FPR of 0 means no power, not good size control. The xcorr rotation FPR is already 0.10 at φ=0.9 (not mentioned). IAAFT on zero-inflated rain is a questionable null; use end-matching.
- S5: every p is 0.005, the floor for K=199, so the test cannot rank the variants.
- The xcorr sign convention checks out (common.py:135–139 matches pyTDS).

## Number check (REPORT vs CSV)
| # | Claim (line) | CSV | OK? |
|---|---|---|---|
| 1 | S1 pub 0.63/0.54, aTDS 0.93/0.79 (46–47) | 0.631/0.537, 0.932/0.788 | ✓ |
| 2 | ΔAUC r=4 +0.30 [0.22,0.38] (47) | 0.301 [0.216,0.384] | ✓ |
| 3 | r=8 +0.26 [0.16,0.35]; r=16 +0.25 [0.15,0.35] | 0.257 [0.159,0.353]; 0.251 [0.147,0.348] | ✓ |
| 4 | tol_only r=2 −0.10 [−0.16,−0.04] (50) | −0.097 [−0.158,−0.039] | ✓ |
| 5 | S2 "every TDS variant FPR ≤ 0.05 … (max 0.07)" (51–52) | tol_only φ 0.999 rot = 0.07 | ✗ self-contradictory |
| 6 | S2 aTDS null 4–5 % (53) | 3.68–5.05 | ≈ (3.7 at φ 0.995) |
| 7 | xcorr rot FPR 0.13–0.17 at φ≥0.99 (55) | 0.17/0.13/0.17 | ✓ (φ 0.9 = 0.10 omitted) |
| 8 | S3 0.44; aTDS 0.77/0.96/0.99; cap 13, −0.23 (56–57) | 0.444; 0.765/0.961/0.994; −0.235 | ✓ |
| 9 | S4 64 % vs 18 %; 0.51 vs 0.62 (58–59) | 0.64/0.18; 0.510/0.617 | ✓ (rescaled/win_only also 0.64) |
| 10 | S5 L ≈ 1760 s (62) | 1760 at 1 Hz; 2324 s at 0.5 Hz | ✗ partial |
| 11 | S5 limit 72–74 % (63) | 72.49/73.70/71.49/71.69 | ✗ 71.5–73.7 |
| 12 | S6 43.531 / 58.07 | 43.5306 / 58.0742 | ✓ |
| 13 | S7–S9 0.89/0.43, 0.93/0.47, 0.77/0.62; xcorr ≥ 0.98 | 0.888/0.429, 0.934/0.472, 0.765/0.622; min 0.984 | ✓ |
| 14 | Hydro hourly 10 h, p_IAAFT 0.27, aTDS p 0.01, ±134 h, xcorr 8 h | same | ✓ |
| 15 | Published significant under IAAFT in 4 (83) | 5 (WTI p_IAAFT 0.01, wrong lag) | ✗ unless "correct and significant" |
| 16 | aTDS correct and significant in 5/8 | 5 | ✓ |
| 17 | "xcorr agrees with TDS on every field" (85) | energy xcorr −1 h vs pub 0 h; air xcorr 0 h vs TDS none; hydro 8 vs 10 h | ✗ |
| 18 | §6: "0 of 30 cells > 0.07" (135) | 30 cells include xcorr (0.10–0.17) | ✗ count/scope |

## E-table
| id | status after this round |
|---|---|
| E1 | partly (physiology in seconds; fields still in samples; xcorr lag tied to aTDS) |
| E2 | addressed: rescaled ≥ aTDS in S1 r≥8, S3, S8 d=30 |
| E3 | open: ±134 h, ±94, ±140 s; no matched-FPR comparison |
| E4 | partly: IAAFT added; rotation still weak for xcorr and diurnal data |
| E5 | not assessed (outside remit) |
| E6 | partly: p-values present but floored (S5) |
| E7 | resolved (synthetic CIs) |
| E8 | open: no n_eff sweep |
| E9 | pending (sleep) |
| E10 | partly: synthetic truth yes; matched FPR no |
| E11 | resolved (10 independent calibration realisations) |
| E12 | mostly resolved (K=199, cluster bootstrap) |
| E13 | confirmed open: window at the 10 % ceiling in S2, S5, S7 |
| E14 | open: S4 run without a comparator and with a flawed metric |
| E15 | n/a |

## Does TDS beat xcorr at anything? Decisive experiment
On stationary, linear, Gaussian, fixed-delay generators (all of S1–S3, S7–S11), whole-record xcorr is near-optimal, and it wins everywhere (AUC ≥ 0.98). These generators therefore structurally favour xcorr. TDS can only add value through time resolution.

Proposed experiment: delays that are piecewise-constant (steps of 2–20 samples), ramped, and intermittent, crossed with SNR levels. Report the ground-truth τ(t), tracking RMSE, latency, and a false-stable rate measured with **one common tolerance**. Compare against:
- sliding-window xcorr/GCC-PHAT argmax with the same windows, plus a median filter;
- a time-delay tracker (LMS or Kalman);
- whole-record xcorr, which should fail on bimodal delays.

If TDS does not beat the sliding-window xcorr, the 4-of-5 rule adds nothing.

## Score and recommendation
Score **4/10**. Recommendation: **major revision**.
