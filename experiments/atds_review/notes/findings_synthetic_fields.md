# Findings: synthetic known-answer experiments (S1–S9, S11) and non-physiological fields

All numbers are from `results/*.csv` produced in this session (commands in each `*_meta.json`).
AUC = coupled vs uncoupled pairs (Mann–Whitney), 95% bootstrap CI. "xcorr" = whole-record max |r| baseline.

## Synthetic
| Exp | Design | Published TDS | aTDS (nolimit) | Best TDS variant | xcorr | Reading |
|---|---|---|---|---|---|---|
| S1 slowdown | AR coupling, ACF timescale ×r | r=1: 1.00; r=4: 0.63; r=16: 0.54 | 1.00; 0.93; 0.79 | rescaled/win_only (r=4: 0.98) | 1.00 all | aTDS window rescue is real (ΔAUC +0.30 at r=4, CI [0.22,0.38]); calibrated tolerance *costs* AUC vs window-only |
| S2 null FPR | uncoupled AR(φ) | ≤0.05 rot & IAAFT | ≤0.05 | all ≤0.05 | rot FPR 0.17 at φ≥0.99; IAAFT 0.05 | all TDS variants keep size under both nulls; raw aTDS scores ~4–5% under null vs 0.2–1% published → raw scores not comparable across variants |
| S3 Rulkov | chaotic maps, delay 8/16/32 | 1.00 / 1.00 / 0.44 | 0.77 / 0.96 / 0.99 | rescaled | 1.00 | published fails only when delay > max_lag (30); aTDS rhythm lag cap (13) *hurts* at delay 8 |
| S4 time-varying | delay switch mid-record | bal.acc 0.51; tracked 18% | 0.62; tracked 64% | aTDS | n/a | aTDS tracks a switch better; all variants weak at per-window labelling |
| S5 sampling rate | benchmark EEG pair resampled 0.5–4 Hz | 55%→41% | 83–88% (window hits 10% cap) | — | — | everything p=0.005 vs rotation null; aTDS null mean 3–4% vs published 0.2–1.4% |
| S7 fGn | long memory H | H=0.6: 0.55; H=0.9: 0.43 | 0.59; 0.89 | rescaled 0.90 | 1.00/0.98 | weak coupling: windowed TDS near chance unless window grows |
| S8 rhythm | shared rhythm + delay 8/30 | 0.47 / 0.46 | 0.93 / 0.62 | aTDS | 1.00 | at d=30 every method mis-locates delay (aliasing/antiphase) |
| S9 mixed | one slow + one fast pair, one cohort window | slow 0.62, fast 1.00 | slow 0.77, fast 1.00 | rescaled | 1.00 | a cohort-wide window does not harm the fast pair here |
| S11 memory | coupling in half 1 only | all 0.87; half2 0.73 | 0.99; 0.69 | win_only | 1.00 | whole-record calibration fine; neither variant isolates the uncoupled half |

Key conclusions:
1. aTDS beats published TDS whenever the signals' autocorrelation time exceeds the fixed 60-sample window (S1, S3 d=32, S7 H=0.9, S8, S9 slow). The gain comes from the **window**; the calibrated tolerance adds false-positive mass and usually lowers AUC vs win_only/rescaled.
2. No TDS variant beats the whole-record cross-correlation baseline on stationary coupling (AUC 1.00 everywhere). TDS's distinctive value is temporal (S4: tracking a changing delay), and there aTDS helps but is still weak.
3. Size (FPR) is controlled for every TDS variant under rotation and IAAFT nulls (S2); xcorr's rotation FPR inflates with φ.
4. Failure modes: rhythm-based lag cap can exclude the true delay (S3 d=8, also BIDMC); raw aTDS scores have a higher chance floor and must be compared against a null, not to published thresholds.

## Non-physiological fields (results/fields.csv)
- Correct lag recovered by all methods on hydrology hourly (10 h), hydrology daily (2 d), Jena weather (0), gas furnace (5 samples), climate indices (1–3 months; win_only wrong).
- Hydro hourly: published not significant under IAAFT (p 0.27), aTDS significant — but aTDS tolerance ±134 h.
- Energy: no method recovered the expected lag (aTDS score 0) — old "aTDS 100% at −1 h" claim does not reproduce.
- Air quality: insufficient gap-free data (5410 samples) — no result.
- WTI oil: all methods lag 0 (expected lead not found).
- xcorr agrees with TDS lag in every field.
