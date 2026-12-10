# Working notes: physiology results (P2–P10), first read (not the report)

Source files: results/physio_<ds>_summary.csv (commands in *_meta.json). "published" = 60 s/30 s/±30 s/±1 s in seconds.

- BIDMC (53): AUC published 1.000, aTDS 0.968 [0.930,0.999] (dAUC −0.032 [−0.070,−0.001]); xcorr 1.000.
  Delay: ref R→PPG foot 0.48 s; published 0.416 s (54.7 % within 100 ms); aTDS −0.060 s (2.0 %) — rhythm lag cap
  max_lag 0.336 s < PAT. Old paper: AUC 0.686 vs 0.96, 38/50 delays (published = 60 SAMPLES then). Reversal.
- CEBS (40): published 1.000, aTDS 0.976; delay 0.048 s vs ref 0.046; within 50 ms: aTDS 1.000, published 0.875.
- PTT (66): published 1.000, aTDS 0.991; all TDS ~0.15 s vs ref 0.31 s; xcorr 0.012 s → reference/aliasing check needed.
- Gait L→R / heel→toe (165): published 0.503 (3 windows/121 s record), aTDS 0.985 / 0.976, rescaled 0.965/0.964,
  xcorr 0.999/1.0. Delays poor: L→R found 0 vs half-stride 0.55; heel→toe 0.35 vs 0.28 (23 % within 50 ms).
- CVES ABP→CBFV (23): published 0.880, aTDS 0.928 (CI incl. 0), xcorr 0.938. CO2→CBFV: all ≤0.62; xcorr 0.80.
- PRCP (10): published 0.945, aTDS 1.000 (CI incl. 0). Delay: all poor (ref 2.05 s).
  aTDS stable fraction before vs during standing 35→66 % (within) vs 0→6 % (cross).
- Apnea (18 of 25; 7 dropped for SpO2 gaps > 300 s): published 0.927, aTDS_nolimit 1.000 (dAUC +0.073
  [0.006,0.154]), atds_limit 0.983 (CI incl 0). Delay ref 25.5 s: nolimit 21.0 s (72 % within 5 s), limit 15.1 s
  (28 %), published 8.5 s (12 %). Field limit hurts delay here.
- Fantasia (40): all AUC ≥0.986. Young>elderly d: published 1.19 [0.62,1.94], tol_only 1.25, atds_limit 1.00,
  atds_nolimit 0.96. Old: 1.25 → 1.54. Reversed ordering. Cross FPR atds_nolimit 0.10 (CI to 0.23).
- Treadmill (197): nothing works (AUC 0.50–0.60), xcorr 0.90 but xcorr FPR 0.30–0.44 (protocol shape shared);
  aTDS cross FPR 0.127 → H1 fails here; dir_correct 0 for all TDS.
- Field limit binds only on Fantasia (300 s), apnea (120 s), prcp (120 s). On fast signals (BIDMC, CEBS, PTT, gait)
  aTDS picks 0.7–7.5 s windows: the limit is irrelevant there.
- PTT reference check (6 records, ad-hoc, command in notes/ptt_polarity_check.txt): PPG maximum precedes minimum
  after R (max 0.15–0.35 s, min 0.26–0.41 s) → pleth_1 is likely inverted; the TDS lead (~0.15 s) matches the
  inverted-signal foot (max). The pre-registered reference (R → minimum) is therefore ambiguous; report delay
  accuracy for PTT as "not interpretable", not as a TDS failure.

## Caveat: `win_only` ablation is degenerate on beat-level / gait data (found 2026-12-10)
`win_only` = aTDS window/step/lag with the *published* tolerance. On physiological data, published tolerance is ±1 s,
which in samples (e.g. 250 at CEBS 250 Hz) is ≥ the aTDS max_lag (< 1 s, rhythm cap). Every window is then "stable":
CEBS win_only mean score 99.55% for true pairs and 99.55% for cross-subject nulls (results/physio_cebs_rows.csv), so AUC ≈ 0.5.
Same pattern on BIDMC (AUC 0.500) and gait (scores ~84% in both groups). This is a design flaw of the ablation, not of
pyTDS or aTDS; the pre-registered analysis is kept unchanged and win_only is reported as "not interpretable" for these datasets.
Consequence: on beat-level data the component attribution "window vs tolerance" cannot be made from win_only; use `rescaled`
(aTDS window + tolerance max(1, L/60)) instead, which behaves like full aTDS (CEBS 0.976, BIDMC 0.970).

## Verdict rule applied (verdict.py → results/verdict_physio.csv), 2026-12-10
Literal pre-registered rule (H1 = Wilson upper bound of cross-subject FPR ≤ 0.075): every dataset except gait_heeltoe fails H1.
This mostly reflects **sample size**, not false positives. With n = 10–66 cross pairs, even 0 false positives gives a Wilson upper bound of 0.06–0.28 (prcp: 0/10 → 0.278).
The literal verdict is reported as pre-registered. A **post-hoc** reading (H1 = point FPR ≤ 0.05, labelled post hoc) gives:
- Significant Holm-corrected gain over published: only gait (ΔAUC +0.47/+0.48). Published there has only 3 windows per record and is degenerate.
  gait_lr then counts as "works" (within 0.02 of xcorr). gait_heeltoe counts as "improves TDS but xcorr does as well" (−0.024).
- Treadmill: aTDS significantly *worse* than published (−0.092, Holm p 0.025) and FPR 0.127.
- All other datasets: no significant gain (BIDMC, CEBS, PTT: small losses whose CIs exclude 0 before correction; apnea nolimit +0.073, Holm p 0.245).
