# aTDS re-evaluation: report (branch `ccr-ad593f4c-l8ax8p`, pyTDS master code)

Revised after three blind reviews (REVIEWS.md). Every number below was computed in this session on master's
pyTDS (`adaptive_params`, `TDSParams(fs, max_window_seconds)`); the command is given in §1. Old numbers appear
only in the then-vs-now table (§7), with their source.

## Bottom line

**aTDS does not work as a general improvement on TDS. It works only when the published window is too short
for the signals' memory**: slow synthetic signals, long-memory noise, slow pairs in mixed cohorts, and gait
records where published TDS gets ≤ 4 windows and scores 0 by construction. **In each of those cases, a
one-parameter rescaled window or plain cross-correlation does as well.** When the published settings
already fit the signals, aTDS is equal or slightly worse: beat-level cardiac data, Fantasia, PTT, the non-physiological
fields. It is clearly worse on treadmill exercise (a misspecified negative control) and on the energy series.

In sleep networks, the field-specific 120 s limit is needed: without it aTDS is significantly worse on
UCDDB and CinC. Even with the limit, aTDS improves stage contrasts in only 1 of 9 Holm-corrected tests
and loses in 1. The component that holds up in sleep is the **null-calibrated tolerance on its own, at the
published 60 s window: 7 of 9 tests improve**. On synthetic data the same tolerance lowers AUC, so its value
is setting-specific.

One positive exception: in a common-driver network (S10), every TDS variant rejects the indirect links, while
whole-record cross-correlation reports all of them (FDP 0.40). The rescaled window does as well as aTDS there.

The decisive test of whether windowed TDS adds anything over simpler estimators gives a negative answer
(S12, time-varying delay). Sliding-window cross-correlation with a 5-window median filter tracks a changing
delay better than every TDS variant in 18 of 18 cells. Windowed |r| detects intermittent coupling better than
the TDS stability label in 6 of 6.

**Publishable?** Not as "aTDS improves TDS". The evidence supports at most a methods/negative-results note
(Paper, §8): (i) TDS needs a window long enough for the signals' memory, and a Bartlett-scaled window is a
sufficient rule; (ii) a null-calibrated tolerance sharpens sleep-stage contrasts at fixed window; (iii)
whole-record and sliding-window cross-correlation match or beat TDS on every known-answer test here.

## 1. What ran on which data

| Block | Data | Command | Result files |
|---|---|---|---|
| Synthetic S1–S6 | AR slow-down, null AR(φ), Rulkov maps, delay switch, δ–σ EEG pair resampled, MATLAB benchmark (data/) | `python experiments/atds_review/synthetic.py --jobs 4 [--only Sx]` | results/S1–S6_*.csv |
| Synthetic S7–S11 | fGn long memory, shared rhythm, mixed time scales, common-driver network (S10), changing memory | `python experiments/atds_review/synthetic_extra.py --jobs 2/4 [--only Sx]` | results/S7–S11_*.csv |
| Synthetic S12 | time-varying delay (step, ramp, intermittent), TDS vs sliding-window xcorr (SPEC v1.4, added after review, before running) | `python experiments/atds_review/synthetic_s12.py --jobs 2` | results/S12_timevarying*.csv |
| Fields | 8 non-physiological systems (hydrology hourly/daily, electricity–temperature, Beijing air, Jena weather, ENSO–temperature, Box–Jenkins gas furnace, WTI–gasoline) | `python experiments/atds_review/fields.py --jobs 4` | results/fields.csv |
| Physiology P2–P5 | Fantasia, CEBS, PTT-PPG, treadmill CPET | `python experiments/atds_review/physio.py --datasets fantasia,cebs,ptt,treadmill --jobs 4` | results/physio_{fantasia,cebs,ptt,treadmill}_* |
| Physiology P6–P10 | BIDMC, gait in PD, CVES, prcp, UCDDB apnea | `python experiments/atds_review/physio_extra.py --datasets bidmc,gait,cves,prcp,apnea --jobs 2` | results/physio_*_* |
| Sleep networks | Sleep-EDF SC (78 nights), UCDDB (25), CinC 2018 stage cohort (AHI < 5) | `python experiments/atds_review/sleep.py analyse <cohort> --workers 4` | results/sleep_*.json |
| Verdicts | SPEC §6 rule, Holm | `python experiments/atds_review/verdict.py`; `python experiments/atds_review/sleep_verdict.py` | results/verdict_physio.csv, verdict_sleep.csv |
| Figures | all | `python experiments/atds_review/figures.py` | paper/figures/*.png |

**Variants.**
- `published`: physiology uses 60/30/30 s window/step/lag and a ±1 s tolerance; fields use the pyTDS defaults.
- `tol_only` / `pub_caltol`: published window with the calibrated tolerance.
- `win_only`: aTDS window with the published tolerance.
- `rescaled`: window 30·B, tolerance max(1, L/60). B is aTDS's own Bartlett factor, so this is not an independent estimate.
- `atds_nolimit`; `atds_limit` (aTDS with the field's `max_window_seconds`).
- `xcorr`: whole-record max |r|. Caveat: in the synthetic scripts it used `atds_nolimit`'s max lag (fixed in S12).

**Stability rule.** `stability_anchor="end"` reproduces MATLAB. It leaves the first 4 windows unlabelled, so the score can be at most (n − 4)/n, and a record with ≤ 4 windows scores 0.

**Field limits** were set in SPEC §2 before any results:

| Setting | Limit | Source | Binds? |
|---|---|---|---|
| Sleep | 120 s | old cap sweep on Sleep-EDF (RONNY; disclosed, not blind) | yes |
| Fantasia | 300 s | Task Force 1996 (short-term HRV stationarity; not delay-specific) | yes |
| CVES | 300 s | Claassen 2016 (TFA segment length) | yes |
| Beat-level cardiac | 60 s | none | no (aTDS window 0.7–7.5 s) |
| Gait | 60 s | none | no |
| Treadmill | 180 s | none | yes |
| prcp | 120 s | none | yes |
| Apnea | 120 s | none (inherited from sleep) | yes |
| Hydrology, energy, air, Jena | 91 d | none | partly |
| Climate, furnace, WTI | no limit | — | — |

## 2. Synthetic known-answer results (AUC coupled vs uncoupled, 95 % bootstrap CI)

- **Slow signals (S1, H2 holds):**
  - Published AUC falls from 1.00 (r = 1) to 0.63 (r = 4) and 0.54 (r = 16). aTDS gives 1.00 / 0.93 / 0.79.
  - Gain vs published: +0.30 [0.22, 0.38] at r = 4, +0.26 [0.16, 0.35] at r = 8, +0.25 [0.15, 0.35] at r = 16.
  - The window carries the gain: win_only and rescaled reach 0.98 at r = 4.
  - The calibrated tolerance *lowers* AUC: tol_only at r = 2 is −0.10 [−0.16, −0.04].
  - xcorr = 1.00 at every r.
- **False positives (S2, H1):**
  - Point FPR ≤ 0.05 for every TDS variant, for φ = 0.5–0.999 under both nulls. The one exception is tol_only, rotation null, φ = 0.999: 0.07.
  - Literal H1 (Wilson upper ≤ 0.075) fails narrowly for several variants, e.g. atds_nolimit at φ = 0.9: upper bound 0.085, point 0.03.
  - Raw aTDS scores under the null are 4–5 %, vs 0.2–1 % for published. They must be read against a null, not against published thresholds.
  - xcorr's rotation FPR is 0.13–0.17 at φ ≥ 0.99.
  - IAAFT size was checked only on Gaussian AR data.
- **Rulkov (S3):**
  - Published = 1.00 at delays 8 and 16, but 0.44 at delay 32, which is outside its ±30 lag.
  - aTDS = 0.77 / 0.96 / 0.99; xcorr, rescaled and win_only also detect delay 32.
  - At delay 8 the true delay is inside aTDS's rhythm lag cap (13). The AUC loss comes from uncoupled pairs scoring as stable (11.0 % vs 2.3 % for rescaled).
- **Delay switch (S4):** no evidence of tracking. "Tracked" was judged against each variant's own tolerance (±54 samples for aTDS). rescaled and win_only tie aTDS at 64 %. Superseded by S12.
- **Time-varying delay (S12, new; common max lag 40, common hit tolerance ±2):**
  - TDS per-window τ is, by construction, the windowed xcorr argmax.
  - A 5-window running median of windowed xcorr beats TDS's per-window delay in all 18 scenario × c × variant cells (Holm p = 0.006 each). Example, step at c = 0.6: aTDS 0.963 vs median-filtered xcorr 0.997 of windows within ±2.
  - Restricted to stable windows, TDS is accurate (rescaled 0.999 at c = 0.6), but it covers only 0.89 of windows.
  - Intermittent coupling, coupled vs uncoupled windows: AUC with the stability label is 0.50–0.86. Windowed |r| gives 0.52–0.95 and is better in all 6 tests (Holm p = 0.002).
  - **TDS adds no detectable value over sliding-window xcorr on this test (E14).**
- **Sampling rate (S5, δ–σ EEG):**
  - Every variant is significant vs rotation (p = 0.005).
  - Published (in seconds) gives 55.1 / 43.5 / 40.9 / 40.5 % at 0.5 / 1 / 2 / 4 Hz.
  - aTDS without the limit hits the 10 % record cap (L = 2324 s at 0.5 Hz, about 1760–1790 s at 1–4 Hz). It scores 83.3–87.9 %, at or near the (n − 4)/n ceiling of 29/33 windows, so the contrast is largely a window-count artefact. Its null 95th percentile is 8.3–12.5 %.
  - With the 120 s limit, aTDS scores 71.5–73.7 %.
- **Benchmark (S6):** 43.531 % with anchor "end" (MATLAB 43.6 %); 58.07 % with "any".
- **Networks (S10; 6-node networks, 10 reps, BH over the 15 pairs per network):**
  - Disjoint coupled pairs: true links found 10/30 published, 29/30 aTDS, 30/30 rescaled, 30/30 xcorr; tol_only 4/30.
  - Common driver (10 indirect pairs per design): xcorr reports all 10 indirect links (FDP 0.40) and 2 false links in uncoupled networks. Every TDS variant reports 0 indirect links; aTDS finds 14/20 true links and rescaled 20/20 (FDP 0.03).
  - **This is the one test where windowed TDS beats whole-record xcorr: it rejects common-driver links.** The rescaled window does at least as well as aTDS, and sliding-window xcorr was not tested here.
- **S7–S9, S11:** aTDS beats published only when the window must grow: fGn H = 0.9 0.89 vs 0.43; rhythm d = 8 0.93 vs 0.47; slow pair 0.77 vs 0.62. rescaled matches aTDS, and xcorr ≥ 0.98 everywhere. At rhythm d = 30, xcorr and the aTDS variants mislocate the delay because their max lag (20) is below 30; rescaled (lag 157) finds 30 in 23 % of runs.

## 3. Non-physiological fields (H6, descriptive)

| Field | Expected lag | Published | aTDS (limit if any) | xcorr | Note |
|---|---|---|---|---|---|
| Hydrology hourly | 1–24 h | 10 h; p_IAAFT 0.27 (n.s.) | 10 h; p 0.01; tolerance ±134 h | 8 h | win_only (±1 h) is already significant (p 0.01): the window, not the tolerance, gives significance |
| Hydrology daily | 0–3 d | 2 d ✓ | 2 d ✓ | 2 d ✓ | aTDS score 75–81 %, close to the (n − 4)/n ceiling |
| Electricity–temperature | 0–2 h | 0 h, n.s. | no stable windows (tolerance calibrated to 0) | −1 h, n.s. | diurnal cycle; rotation null not coupling-free |
| Air (wind→PM2.5) | 0–12 h | none | none | 0 h, n.s. | 5410 gap-free samples only |
| Jena weather | −1..1 h | 0 ✓ | 0 ✓ | 0 ✓ | — |
| Climate ENSO→temperature | 1–6 mo | 3 mo ✓ | 1 mo ✓ | 2 mo ✓ | win_only 0 mo ✗ |
| Gas furnace | 2–6 samples | 5 ✓ | 5 ✓ | 5 ✓ | every variant at the 4/8-window ceiling (50 %) |
| WTI→gasoline | 1–2 wk | 0 ✗ (significant) | 0 ✗ | 0 ✗ | all significant at the wrong lag |

**Reading:**
- Published has the right lag in 6 of 8 fields. It is significant under IAAFT in 5, one of them (WTI) at the wrong lag.
- aTDS is right and significant in 5 of 8, and never finds a correct lag that published misses.
- xcorr's lag differs from TDS by 1–2 units in hydrology hourly, energy and climate.

## 4. Physiology (H1, H5; record-cluster bootstrap B = 5000, Holm over 11 datasets)

| Dataset (n) | Published AUC | aTDS AUC | Δ vs published [95 % CI], Holm p | aTDS FPR (cross) | aTDS tolerance | Delay vs reference |
|---|---|---|---|---|---|---|
| Fantasia resp→HR (40) | 0.998 | 1.000 (300 s) | +0.002, 1.0 | 0.000 (nolimit 0.100) | ±27 s | young > elderly d: published 1.19 [0.62, 1.94]; limit 1.00; nolimit 0.96 |
| CEBS ECG→SCG (40) | 1.000 | 0.976 | −0.024 [−0.075, 0.000], 1.0 | 0.025 | — | aTDS 100 % within 50 ms; published 87.5 % |
| PTT ECG→PPG (66) | 1.000 | 0.991 | −0.009 [−0.021, −0.001], 0.23 | 0.015 | ±0.66 s (ref 0.31 s) | not interpretable: PPG polarity unresolved (checked on 2 subjects) |
| BIDMC ECG→PPG (53) | 1.000 | 0.968 | −0.032 [−0.072, −0.001], 0.23 | 0.038 | — | ref 0.48 s: aTDS lag cap 0.34 s < ref; within 100 ms 2 % (54 % on the alternate reference); published 55 % (64 %) |
| Treadmill speed→HR (197) | 0.589 | 0.497 | −0.092 [−0.154, −0.034], 0.025 | 0.127 | — | misspecified: HR follows first-order kinetics, and the shared ramp protocol invalidates the cross-test null (xcorr FPR 0.30–0.44) |
| Gait L/R (165) | 0.503 | 0.985 | +0.482 [0.468, 0.493], < 0.001 | 0.036 | — | published scores 0 by construction (2.5 windows); aTDS delay wrong (median error 0.52 s) |
| Gait heel/toe (165) | 0.503 | 0.976 | +0.473 [0.455, 0.489], < 0.001 | 0.024 | — | as above; xcorr 1.00 |
| CVES ABP→CBFV (23) | 0.880 | 0.928 | +0.048 [−0.050, 0.153], 1.0 | 0.000 | ±7 s | xcorr 0.938 |
| CVES CO2→CBFV (23) | 0.587 | 0.619 | +0.032, 1.0 | 0.087 | — | all poor |
| prcp posture (10) | 0.945 | 1.000 | +0.055 [0.000, 0.195], 1.0 | 0.000 | ±11 s (ref 2 s) | shared protocol; stable fraction 35 → 66 % on standing |
| UCDDB breathing→SpO2 (18) | 0.927 | 0.983 limit / 1.000 nolimit | +0.056 / +0.073 [0.003, 0.154]; Holm 0.72 / 0.25 | 0.056 / 0.000 | ±11 s / ±31 s | ref 25.5 s: within 5 s nolimit 72 %, limit 28 %, published 12 % (ref 2 22.6 s: 72 / 33 / 35 %); the field limit hurts; xcorr 83 % |

**Verdict (SPEC §6).**
- **Literal rule:** 10 of 11 datasets fail H1 (Wilson upper ≤ 0.075). For n ≤ 47 this cannot be met even with 0 false positives, so for Fantasia, CEBS, CVES, prcp and UCDDB the rule was infeasible by design. Treadmill (0.127), Fantasia nolimit (0.100) and gait L/R (0.077) are genuine FPR or near-FPR failures.
- **Post hoc** (point FPR ≤ 0.05; non-inferiority by CI):
  - No dataset reaches "works".
  - Gait L/R and heel/toe: "improves TDS but xcorr does as well or better".
  - Every other dataset: no significant gain.
- **Physiological caveats** (physiologist review, accepted):
  - Cross-subject controls are trivial for periodic signals, so AUCs ≈ 1 do not show coupling detection.
  - Calibrated tolerances are often wider than the physiological delay.
  - `win_only` is degenerate on beat-level and gait data (tolerance ≥ max lag).

## 5. Sleep networks (H4; gain in paired dz over published, metric n_links_sm, Holm over 3 cohorts × 3 contrasts per variant)

| Cohort | Contrast (n) | Published dz | aTDS limit 120 s: gain [CI], Holm p | aTDS stage cap | aTDS no limit | Calibrated tolerance only, 60 s window |
|---|---|---|---|---|---|---|
| Sleep-EDF | LS−DS (37) | 3.57 | +1.57 [0.56, 2.68], 0.050 | +1.03, 0.27 | −0.18 | **+1.63, 0.013** |
| Sleep-EDF | W−DS (37) | 2.64 | +0.31, 0.60 | +0.06 | −0.73, 0.12 | **+1.20, 0.014** |
| Sleep-EDF | REM−DS (36) | 0.96 | **+1.19 [0.67, 1.99], < 0.001** | **+0.90, 0.01** | +0.55 | **+1.12, < 0.001** |
| UCDDB | LS−DS (21) | 3.57 | +1.27 [0.35, 3.38], 0.050 | +1.29, 0.42 | +0.09 | **+0.92, 0.028** |
| UCDDB | W−DS (20) | 2.40 | +0.40, 0.47 | −0.55 | **−1.81, 0.03** | **+0.91, 0.028** |
| UCDDB | REM−DS (20) | 1.26 | +0.45, 0.45 | +0.10 | −0.21 | **+0.32, 0.028** |
| CinC 2018 | LS−DS (92) | 3.19 | +0.16, 0.60 | **−0.68, 0.01** | **−1.03, < 0.001** | **+0.41, 0.024** |
| CinC 2018 | W−DS (60) | 2.33 | **−0.66 [−1.06, −0.37], < 0.001** | **−1.11, < 0.001** | **−1.50, < 0.001** | −0.09, 1.0 |
| CinC 2018 | REM−DS (82) | 0.99 | +0.18, 0.45 | −0.23 | −0.20 | +0.01, 1.0 |

Bold = Holm p < 0.05.

**Reading:**
- The calibrated tolerance at the published window improves stage contrasts in 7 of 9 tests and never hurts.
- aTDS with the 120 s limit improves 1 of 9 and hurts 1 of 9.
- Without the limit, aTDS is significantly worse in 3 of 9 tests (UCDDB W−DS, CinC LS−DS, CinC W−DS).

**Cap sweep and other notes:**
- Sleep-EDF LS−DS gain by window cap: 60 s +1.63, 90 s +1.43, 180 s +0.15, 300 s +0.31, uncapped −0.18. Longer windows straddle stage bouts.
- Published and aTDS dz on Sleep-EDF and UCDDB reproduce the old RONNY results exactly.
- The LOSO stage-classification accuracies (published 0.754, atds_limit 0.788, nolimit 0.833) come from different subject sets (n 56/46/36) and are not compared.
- Not done: link-level drivers, stage purity, null size (E13).

**Apnea within sleep (CinC 2018 apnea cohort, 157 subjects; UCDDB 25).** Effect of an event on stage-matched
link counts, events vs event-free LS windows (paired dz, 95 % CI):
- CinC: published 0.97 [0.84, 1.16], aTDS stage cap 1.31 [1.18, 1.48], aTDS 120 s limit 1.28 [1.15, 1.44], calibrated tolerance only 1.19 [1.05, 1.35].
- UCDDB: published 0.88 [0.68, 1.50], aTDS stage cap 1.76 [1.37, 2.60], aTDS 120 s limit 1.51 [1.17, 2.86].

These are larger with aTDS, but events drive every signal at once (shared response). No shared-drive control was run, so this is not evidence of coupling (G5 open).

AHI vs REM link count, CinC: published ρ −0.15 [−0.31, 0.03]; aTDS 120 s ρ −0.30 [−0.45, −0.14].

On the CinC apnea cohort LS−DS: published dz 4.68; aTDS 120 s +1.20; calibrated tolerance only +0.93. This cohort is not part of the pre-registered H4 family.

## 6. Blocked / not done

- SHHS (NSRR access) and market data (Yahoo/Stooq blocked): not run.
- Bashan private cohort, Charité apnea, Garmin runs: dropped by the owner (2026-12-09).
- Not run (stated as limitations):
  - rate-matched controls;
  - all-pairs cross controls;
  - IAAFT size on nonlinear generators;
  - n_eff sweep (E8);
  - limit sweeps outside sleep;
  - xcorr with a variant-independent lag in S1–S11 (done in S12 only).
- pyTDS issue reported to the owner and not fixed: windows containing NaN get τ ≈ −max_lag and are labelled stable. The experiments guard against it with `check_finite`.
- No LaTeX compiler in the container: the paper is delivered as .tex + HTML.

## 7. Then vs now

| Claim | Then (source) | Now (this session) | Status |
|---|---|---|---|
| MATLAB benchmark 43.6 % | 43.53 % "end" (LEDGER A7; WIN/VS sessions) | 43.531 % "end", 58.07 % "any" (S6) | reproduced |
| Slow-down AUC fixed vs aTDS, r = 4/8/16 | 0.60/0.349/0.443 vs 0.97/0.914/0.786 (LEDGER B1; WIN cd39491d) | 0.63/0.57/0.54 vs 0.93/0.82/0.79 (S1) | direction reproduced; rescaled = aTDS (E2) |
| False alarms > 5 % in 7 cases | BRIEF d6f216ae (B9) | point FPR ≤ 0.05 in all TDS cells except one (0.07) (S2) | not reproduced |
| Rulkov: only aTDS detects d = 32 | WIN; VS b0dfafa9 (B7) | aTDS 0.99, but rescaled, win_only and xcorr also detect it; aTDS worse at d = 8 | partly reproduced; "only aTDS" false |
| 8-signal network: fixed hit .60, v2 1.000; indirect link (B6, B8) | WIN; BRIEF 381f0c49 | S10: true links 10/30 published, 29/30 aTDS, 30/30 rescaled; 0 indirect links for TDS vs 10/10 for xcorr | reproduced; rescaled ≥ aTDS |
| On/off coupling balanced acc. 0.533 → 0.902 | WIN; BRIEF 2d584ba6 (B5) | S4 0.51 → 0.62; S12: windowed xcorr beats TDS | not reproduced |
| Sampling-rate sweep fixed 75/58/41/27 %, aTDS 100 % | VS bwyfoc (B12; defaults in samples) | published in seconds 55/44/41/41 %; aTDS 83–88 % at the window ceiling | old collapse was a units artefact |
| Rain→river hourly fixed 1.2 %, aTDS 82 % at −10 h | WIN f93fcb45 (C1) | published 0.41 % (10 h, n.s.); aTDS 52 % (10 h, p 0.01, ±134 h) | direction reproduced; gain is from the window |
| Heat→electricity aTDS 100 % at −1 h | WIN f93fcb45 (C3) | aTDS 0 %; nobody detects | **reversed** |
| ENSO: fixed ✓, aTDS ✗ | WIN (C5) | both within 1–6 mo | changed |
| Gas furnace: aTDS worse | WIN (C6) | all equal, 5 samples | not reproduced |
| WTI: nobody finds the lag | WIN (C7) | same | reproduced |
| Jena: calibration failed | WIN (C8) | all lag 0 ✓ | now runs |
| Nine fields "4 better / 4 tie / 1 worse" | VS cdbfe756 (C10) | 0 better (lag), 5 tie, 1 worse (energy), 2 nobody | **reversed** |
| Fantasia young > elderly d 1.25 → 1.54 | GT; PAPER cec65bfd (D11) | published 1.19; aTDS 1.00 / 0.96 | **reversed** |
| BIDMC AUC 0.686 vs 0.96 | PAPER 1dc0e48b (D13) | 1.000 vs 0.968 | **reversed** (old fixed used sample defaults) |
| CEBS AUC 0.57 vs 0.97 | PAPER 9bf76b56 (D14) | 1.000 vs 0.976; aTDS delay better within 50 ms | AUC gain gone |
| PTT AUC 0.67 vs 1.00 | PAPER f71a0e1c (D15) | 1.000 vs 0.991 | **reversed** |
| Treadmill uninformative | GT; PAPER (D12) | still uninformative (misspecified) | confirmed |
| Sleep-EDF LS−DS dz 3.57/4.60; pub_caltol +1.63 | RONNY 2997f2cc (D1) | 3.57/4.60; +1.63 (Holm 0.013) | reproduced exactly |
| UCDDB LS−DS 3.57/4.86 (+1.29) | RONNY (D3) | 3.57/4.86 (+1.29, Holm 0.42) | reproduced; n.s. |
| CinC LS−DS 3.19/2.51 (−0.68) | RONNY (D4) | 3.19/2.51 (−0.68, Holm 0.01) | reproduced |
| Apnea events vs clean LS windows dz, CinC 0.97/1.31; UCDDB 0.88/1.73 | RONNY; SHHS 808c8310 (D9) | CinC 0.97/1.31 (limit 1.28); UCDDB 0.88/1.76 (limit 1.51); no shared-drive control | reproduced; interpretation open |
| AHI vs REM, CinC −0.26/−0.36 (mean TDS) | RONNY (D10) | links: ρ −0.15 / −0.30 (aTDS 120 s) | direction reproduced (different metric) |
| Cap sweep: best ≈ 1–2 min | RONNY (D5) | 60–90 s best on Sleep-EDF | reproduced |
| RONNY verdict: only the calibrated tolerance at 60 s sharpens | RONNY 3ca21aa9 (F3) | 7/9 significant gains | **confirmed** |
| Bashan cohort, Charité, Garmin (D17–D19) | VS sessions | not redone (owner decision) | — |
