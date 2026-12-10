# aTDS re-evaluation: report (branch `ccr-ad593f4c-l8ax8p`, pyTDS master code)

## Bottom line

**aTDS does not work as a general replacement for published TDS. It helps in one situation: when the
signals change more slowly than the fixed published window can resolve.** That covers slow synthetic
signals, gait stride series where published TDS gets only 3 windows, and the hydrology record. Even
there, a one-parameter rescaled window (window = 30 × Bartlett factor) does as well, and whole-record
cross-correlation (xcorr) does as well or better. When the published settings already fit the signal
(beat-level cardiac data, Fantasia, PTT), aTDS is equal or slightly worse. aTDS is worse on treadmill
exercise and on the energy dataset. In sleep networks, the field-specific window limit (120 s) makes
aTDS sharpen stage contrasts on Sleep-EDF. The calibrated tolerance alone, at the published 60 s
window, does as well or better. The part of aTDS that carries its value is therefore the
**null-calibrated tolerance**, not the adaptive window.

Publishable? Not as "aTDS outperforms TDS". Possibly as an honest methods note: "When is windowed TDS
needed, and how to set its scale". The main claims would be the scale rule and the calibrated tolerance
as a significance-aware stability criterion, with the negative results reported (see §6).

Everything below was computed in this session on master's pyTDS (`adaptive_params`, `TDSParams`), with
the command shown. Old numbers appear only in the then-vs-now table, with their source.

## 1. What ran on which data

| Block | Data | Command | Result files |
|---|---|---|---|
| Synthetic S1–S6 | AR slow-down, null AR(φ), Rulkov maps, delay switch, δ–σ EEG pair resampled, MATLAB benchmark (data/) | `python experiments/atds_review/synthetic.py --jobs 4 [--only Sx]` | results/S1–S6_*.csv |
| Synthetic S7–S11 | fGn long memory, shared rhythm, mixed time scales, coupling-memory halves (S10 network: running) | `python experiments/atds_review/synthetic_extra.py --jobs 2/4 [--only Sx]` | results/S7–S11_*.csv |
| Fields | 8 non-physiological systems: hydrology hourly + daily (airGR), electricity vs temperature (Victoria), Beijing air quality, Jena weather, ENSO→temperature (climate), Box–Jenkins gas furnace, WTI→gasoline | `python experiments/atds_review/fields.py --jobs 4` | results/fields.csv |
| Physiology P2–P5 | Fantasia (resp→HR), CEBS (ECG→SCG), PTT-PPG (ECG→PPG), treadmill CPET (speed→HR) | `python experiments/atds_review/physio.py --datasets ...` | results/physio_{fantasia,cebs,ptt,treadmill}_* |
| Physiology P6–P10 | BIDMC (ECG→PPG), gait PD (L/R stride, heel/toe), CVES (ABP/CO2→CBFV), prcp (posture), UCDDB apnea (breathing→SpO2) | `python experiments/atds_review/physio_extra.py --datasets bidmc,gait,cves,prcp,apnea --jobs 2` | results/physio_*_* |
| Sleep networks | Sleep-EDF SC (78 nights; 37 with all stages), UCDDB (25), CinC 2018 (stage and apnea cohorts) | `python experiments/atds_review/sleep.py analyse <cohort> --workers 4` | results/sleep_*.json |
| Verdicts | Holm-corrected SPEC §6 rule | `python experiments/atds_review/verdict.py`; `python experiments/atds_review/sleep_verdict.py` | results/verdict_physio.csv, verdict_sleep.csv |
| Figures | all of the above | `python experiments/atds_review/figures.py` | paper/figures/*.png |

Variants: `published` (physiology: 60/30/30 s window/step/lag and ±1 s tolerance; fields: pyTDS
defaults); `tol_only` (published window, calibrated tolerance); `win_only` (aTDS window, published
tolerance); `rescaled` (window 30·B, tolerance max(1, L/60)); `atds_nolimit`; `atds_limit` (aTDS with
the field's `max_window_seconds`); `xcorr` (whole-record max |r| within the max lag). Field limits are
fixed in SPEC §2 *before* results: sleep 120 s, Fantasia 300 s, beat-level cardiac 60 s, treadmill
180 s, gait 60 s, CVES 300 s, prcp 120 s, apnea 120 s, hydrology/energy/air/Jena 91 d, climate,
furnace and WTI none.

## 2. Synthetic known-answer results (AUC coupled vs uncoupled, 95 % bootstrap CI)

- **Slow signals (S1, H2):** published AUC falls from 1.00 at r = 1 to 0.63 at r = 4 and 0.54 at
  r = 16. aTDS gives 1.00 / 0.93 / 0.79. The gain at r = 4 is ΔAUC +0.30 [0.22, 0.38]; at r = 8, +0.26
  [0.16, 0.35]; at r = 16, +0.25 [0.15, 0.35]. **H2 holds.** The gain comes from the window: win_only
  and rescaled reach 0.98 at r = 4, and the calibrated tolerance *lowers* AUC (tol_only < published at
  r = 2, ΔAUC −0.10 [−0.16, −0.04]). xcorr = 1.00 at every r.
- **False positives (S2, H1):** every TDS variant has FPR ≤ 0.05 under both the rotation and IAAFT nulls,
  for φ = 0.5 to 0.999 (max 0.07, Wilson upper bound ≤ 0.137). The raw aTDS score under the null is about
  4–5 %, against 0.2–1 % for published. Raw aTDS scores are therefore not comparable to published TDS
  scores; they must be read against a null. The rotation null for xcorr is anticonservative at φ ≥ 0.99
  (FPR 0.13–0.17).
- **Rulkov maps (S3):** published = 1.00 at delays 8 and 16, but 0.44 at delay 32 (outside its ±30
  lag). aTDS = 0.77 / 0.96 / 0.99. At delay 8 the rhythm-based lag cap (13) costs aTDS AUC 0.23.
- **Delay switch (S4):** aTDS tracks a changed delay in 64 % of runs, against 18 % for published.
  Window-level balanced accuracy is weak for every variant (0.51 vs 0.62).
- **Sampling rate (S5, δ–σ EEG):** every variant is significant against rotation (p = 0.005). Published
  in seconds is 55 → 41 % from 0.5 to 4 Hz. aTDS without the limit hits the 10 % record cap (L ≈ 1760 s)
  and scores 83–88 %, but its null 95th percentile is 8–12 %. With the 120 s limit it scores 72–74 %.
- **Benchmark (S6):** MATLAB 43.6 % is reproduced as 43.531 % with `stability_anchor="end"`. The
  default "any" gives 58.07 %.
- **Long memory, rhythms, mixed scales, memory (S7–S9, S11):** aTDS beats published only when the
  window has to grow (fGn H = 0.9: 0.89 vs 0.43; shared rhythm d = 8: 0.93 vs 0.47; slow pair in a
  mixed cohort: 0.77 vs 0.62). One window per cohort did not hurt the fast pair (1.00). xcorr ≥ 0.98
  everywhere. At rhythm delay 30, every method mislocates the delay (aliasing or antiphase).

## 3. Non-physiological fields (H6, descriptive)

| Field | Expected lag | Published | aTDS (limit if any) | xcorr | Note |
|---|---|---|---|---|---|
| Hydrology hourly | 1–24 h | 10 h, p_IAAFT 0.27 (n.s.) | 10 h, p 0.01; tolerance ±134 h | 8 h | aTDS significant, but with a very wide tolerance |
| Hydrology daily | 0–3 d | 2 d ✓ | 2 d ✓ | 2 d ✓ | all agree |
| Electricity vs temperature | 0–2 h | 0 h, n.s. | no stable windows (tolerance calibrated to 0) | n.s. | nobody detects coupling |
| Air quality (wind→PM2.5) | 0–12 h | none | none | 0 h, n.s. | only 5410 gap-free samples |
| Jena weather | −1..1 h | 0 ✓ | 0 ✓ | 0 ✓ | all agree |
| Climate ENSO→temperature | 1–6 mo | 3 mo ✓ | 1 mo ✓ | 2 mo ✓ | win_only 0 mo ✗ |
| Gas furnace | 2–6 samples | 5 ✓ | 5 ✓ | 5 ✓ | all agree |
| WTI→gasoline | 1–2 wk | 0 ✗ | 0 ✗ | 0 ✗ | nobody finds the lead |

**Reading:** published has the correct lag in 6 of 8 fields and is significant under IAAFT in 4. aTDS is
correct and significant in 5 of 8. It never finds a correct lag that published misses. It adds significance on hourly hydrology, at the cost of a ±134 h
tolerance. It loses the signal on energy. xcorr agrees with TDS on every field.

## 4. Physiology (H1, H5; record-cluster bootstrap, Holm over datasets)

| Dataset (n) | Published AUC | aTDS AUC | Δ vs published [95 % CI], Holm p | Cross-subject FPR (aTDS) | Delay vs reference |
|---|---|---|---|---|---|
| Fantasia resp→HR (40) | 0.998 | 1.000 (limit 300 s) | +0.002, p 1.0 | 0.000 limit / 0.100 nolimit | young > elderly: d published 1.19 [0.62, 1.94], limit 1.00, nolimit 0.96 |
| CEBS ECG→SCG (40) | 1.000 | 0.976 | −0.024 [−0.075, 0.000], 1.0 | 0.025 | aTDS 100 % within 50 ms, published 87.5 % |
| PTT ECG→PPG (66) | 1.000 | 0.991 | −0.009 [−0.021, −0.001], 0.23 | 0.015 | all ≈ 0.15 s vs ref 0.31 s; PPG polarity ambiguous (notes/ptt_polarity_check.txt) |
| BIDMC ECG→PPG (53) | 1.000 | 0.968 | −0.032 [−0.072, −0.001], 0.23 | 0.038 | aTDS −0.06 s vs ref 0.48 s (rhythm lag cap 0.34 s); published 0.42 s |
| Treadmill speed→HR (197) | 0.589 | 0.497 | **−0.092 [−0.154, −0.034], 0.025** | 0.127 | no direction-correct detection |
| Gait L/R stride (165) | 0.503 | 0.985 | **+0.482 [0.468, 0.493], <0.001** | 0.036 | published has 3 windows per record |
| Gait heel/toe (165) | 0.503 | 0.976 | **+0.473 [0.455, 0.489], <0.001** | 0.024 | xcorr 1.00 |
| CVES ABP→CBFV (23) | 0.880 | 0.928 | +0.048 [−0.050, 0.153], 1.0 | 0.000 | xcorr 0.938 |
| CVES CO2→CBFV (23) | 0.587 | 0.619 | +0.032, 1.0 | 0.087 | all poor |
| prcp posture (10) | 0.945 | 1.000 | +0.055 [0.000, 0.195], 1.0 | 0.000 | aTDS stable fraction 35 → 66 % on standing |
| UCDDB breathing→SpO2 (18) | 0.927 | 0.983 limit / 1.000 nolimit | +0.056 / +0.073 [0.003, 0.154], 0.72 / 0.25 | 0.056 / 0.000 | ref 25.5 s: nolimit 21.0 s (72 % within 5 s), limit 15.1 s, published 8.5 s; the field limit hurts |

**Pre-registered verdict (SPEC §6), literal:** 10/11 datasets fail H1, because the Wilson upper bound of
the cross-subject FPR is above 0.075. That is mostly a sample-size effect: 0/10 false positives already
gives an upper bound of 0.278. **Post-hoc reading** (point FPR ≤ 0.05, labelled post hoc):
- Gait L/R "works": significant gain, and within 0.02 of xcorr.
- Gait heel/toe "improves TDS, but xcorr does as well".
- Treadmill: aTDS is significantly worse.
- Every other dataset: no significant gain.

Caveat: the `win_only` ablation is degenerate on beat-level and gait data. The published ±1 s tolerance
is at least as large as the aTDS max lag there, so every window is labelled stable
(notes/findings_physio.md).

## 5. Sleep networks (H4; gain in paired dz over published, metric n_links_sm, Holm over cohorts × contrasts)

| Cohort | Contrast | Published dz | aTDS limit 120 s: gain [CI], Holm p | aTDS stage cap | aTDS no limit | Calibrated tolerance only (60 s) |
|---|---|---|---|---|---|---|
| Sleep-EDF (37/36) | LS−DS | 3.57 | **+1.57 [0.56, 2.68], 0.014** | +1.03, n.s. | −0.18 | **+1.63, 0.003** |
| Sleep-EDF | W−DS | 2.64 | +0.31, n.s. | +0.06 | −0.73 (CI excl. 0, Holm 0.06) | **+1.20, 0.003** |
| Sleep-EDF | REM−DS | 0.96 | **+1.19 [0.67, 1.99], <0.001** | **+0.90, 0.002** | +0.55, n.s. | **+1.12, <0.001** |
| UCDDB | … | *running* | | | | |
| CinC 2018 | … | *queued* | | | | |

Window-cap sweep on Sleep-EDF (LS−DS gain): 60 s +1.63, 90 s +1.43, 180 s +0.15, 300 s +0.31,
600 s (= no limit) −0.18. Contrasts are sharpest at caps of 1–1.5 min, and the uncapped window erases the
gain. LOSO stage classification: published 0.754, atds_limit 0.788, atds_nolimit 0.833.

## 6. Then vs now

| Claim | Then (source) | Now (this session) | Status |
|---|---|---|---|
| MATLAB benchmark 43.6 % | 43.53 % with anchor "end" (LEDGER A7; WIN/VS sessions) | 43.531 % "end"; 58.07 % "any" (S6) | reproduced |
| Slow-down AUC fixed vs aTDS at r = 4/8/16 | 0.60/0.349/0.443 vs 0.97/0.914/0.786 (LEDGER B1, WIN cd39491d) | 0.63/0.57/0.54 vs 0.93/0.82/0.79 (S1) | direction reproduced; rescaled matches aTDS (E2 confirmed) |
| False alarms > 5 % in 7 cases | BRIEF d6f216ae (B9) | 0 of 30 cells > 0.07; all ≤ 0.05 except tol_only at φ 0.999 (0.07) (S2) | not reproduced |
| Rulkov: only aTDS detects d = 32 | WIN; VS b0dfafa9 (B7) | published 0.44, aTDS 0.99 at d = 32; aTDS worse at d = 8 (0.77) | reproduced, plus a new failure mode |
| Sampling-rate sweep: fixed 75/58/41/27 %, aTDS 100 % | VS bwyfoc (B12; defaults in samples) | published in seconds 55/44/41/41 %; aTDS no limit 83–88 % (null p95 8–12 %); limit 72–74 % (S5) | old "fixed" collapse was a units artefact |
| Rain→river hourly: fixed 1.2 %, aTDS 82 % at −10 h | WIN f93fcb45 (C1) | published 0.41 % (lag 10 h, n.s. IAAFT); aTDS 52 % at 10 h (p 0.01, ±134 h tolerance) | reproduced in direction |
| Heat→electricity: aTDS 100 % at −1 h | WIN f93fcb45 (C3) | aTDS 0 % (no stable windows); nobody detects | **reversed** |
| ENSO: fixed ✓, aTDS ✗ | WIN (C5) | published 3 mo ✓, aTDS 1 mo ✓ (inside 1–6 mo) | changed (aTDS now correct) |
| Gas furnace: aTDS worse | WIN (C6) | all 5 samples ✓, equal | not reproduced |
| WTI: tie, nobody finds lag | WIN (C7) | same | reproduced |
| Jena: calibration failed | WIN (C8) | all lag 0 ✓ | now runs |
| Fantasia young > elderly d 1.25 → 1.54 | GT; PAPER cec65bfd (D11) | published 1.19, aTDS limit 1.00, nolimit 0.96 | **reversed** (aTDS not better) |
| BIDMC AUC fixed 0.686 vs aTDS 0.96 | PAPER 1dc0e48b (D13) | published (seconds) 1.000 vs aTDS 0.968 | **reversed** (old "fixed" used sample defaults) |
| CEBS AUC 0.57 vs 0.97 | PAPER 9bf76b56 (D14) | 1.000 vs 0.976; aTDS delay better (100 % vs 87.5 % within 50 ms) | AUC gain gone; delay gain remains |
| PTT AUC 0.67 vs 1.00 | PAPER f71a0e1c (D15) | 1.000 vs 0.991 | **reversed** |
| Treadmill uninformative | GT; PAPER (D12) | redesigned, still uninformative; aTDS worse (−0.09) and FPR 0.13 | confirmed negative |
| Sleep-EDF LS−DS dz pub/aTDS 3.57/4.60; pub_caltol +1.63 | RONNY 2997f2cc (D1) | 3.57/4.60 (stage cap); +1.63; field limit 120 s +1.57 | reproduced exactly |
| UCDDB, CinC (D3, D4) | RONNY | *pending* | |
| Bashan 35-subject cohort, Charité apnea, Garmin runs (D17–D19) | VS sessions | not redone (owner decision 2026-12-09) | — |

## 7. Blocked / not done

- SHHS (NSRR access), market data (Yahoo/Stooq blocked): not run.
- Bashan private cohort, Charité, Garmin: dropped by the owner.
- pyTDS issue reported to the owner, not fixed: windows containing NaN get τ ≈ −max_lag and are labelled
  stable. The experiments guard against it (`check_finite`).
- No LaTeX compiler in the container: the paper is delivered as .tex + HTML.
