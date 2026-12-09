# Extract: session_01Q4UN4wD82smnGXm4JSp6tC — "TDS equity markets paper clarifications"

**Coverage:** 17 pages read, has_more reached false (oldest event 3588c457). Readable in full. But the session **starts after the paper already existed**. The first message is "i read the paper you wrote ... file:///C:/Users/marku/projects/learn%20TDS/tdstock/paper/tds-on-equity-markets.html", so the first draft was written in an earlier session that is not this one. The last events (2026-09-25T14:51Z) end with the assistant asking the user for two decisions; no answer is recorded. **No journal/venue suggestions appear anywhere in this session.** The only target mentioned is "an important newsletter" (user, 456cb962). **No mention of aTDS.** Known-lag controls do appear (see below). Grep for venue/journal/arXiv/SSRN/aTDS: 0 hits.

## Paper, thesis and data

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Title | "Time Delay Stability on Equity Markets: A negative result, and the measurement wall that explains it" | 922412e8, e91a73a1 |
| Main thesis | TDS on daily large-cap returns gives no demonstrable trading edge, and the TDS regime index adds nothing to a HAR volatility forecast. The original framing blamed the sampling rate (daily vs the ~250+ samples TDS needs). Reviews pushed it toward: "daily lagged coupling between large caps is below 0.1, and TDS can't resolve it", with sampling rate only part of the explanation. | e0f5a1e2, 922412e8, e91a73a1 |
| Sections | §1 intro (over-synchronisation = stress; epilepsy analogy); §2 method (SPY-subtracted returns, window 30, step 15, max_lag 5, tolerance ±1, time-shift surrogates); §3 network of 100 stocks; §4 positive control (planted lags); §5 lag distribution and sign asymmetry; §6 out-of-sample trading backtest; §7 network TDS stress index vs volatility (HAR, VIX, event study, COVID); §8 sample-budget "measurement wall"; §9 outlook (hourly data); §10 references and reproducibility. Author's prior thesis cited as a reference (Markuza; [9] then [11]). | e0f5a1e2, 7336a461, a1942289 |
| Data source | Yahoo via `yf.download` (data/fetcher.py). Round 2 pinned snapshot `close_2005-01-01_2026-09-21.pkl`: 2005-01-03→2026-09-21, shape [5465,102], sha256 899ee01bd7a9…05b0. 92 of 100 tickers kept for long history. Survivorship: current S&P members. The referee flagged that Yahoo's terms may not allow redistribution. | 2436e1e3, 04456435, e91a73a1, f94a96ff |
| Universe / tickers | 100-stock UNIVERSE in 8 sectors (sizes include 10, 8, 15, 15, 20); named: energy XOM, CVX, COP, EOG, OXY, DVN, SLB, HAL, PSX, MPC; semis KLAC, LRCX, AMAT; NVDA; benchmark SPY; VIX. §3 used a 3-year window (~750 days, 49 windows); §7 index used 80 stocks, 500 pairs, 250-day lookback, 5-day step, 998 decision dates 2006-11-14→2026-09-15. | e0f5a1e2, 922412e8, 340d5107 |
| OOS split | Round 1: train 2021-09-23→2025-03-21 (877 d), test 2025-03-24→2026-09-21 (376 d). Round 2: train 2021-09-22→2025-03-19 (876 d), test 2025-03-20→2026-09-21 (376 d). 150 selected + 150 control pairs; decisions every 5 days. | 413445d0, 04456435 |

## Pre-review user questions (oldest part)

| Type | Content | Source |
|---|---|---|
| User objections | (1) Why is 250 the minimum, and where is the math? (2) Fig. 4 / COVID explanation unclear. (3) Fig. 3 math and purpose unclear. | 3588c457 |
| Answers / fixes | 250 is not a minimum, just one trading year. One verdict needs ≥ 30 + 4×15 = 90 samples. Noise peak in a 30-sample window ≈0.35 over 11 lags, so a single window picks the right lag only 44% of the time at c=0.3. With 15 windows, noise scores 26% ± 22 pts. Simulation: weak coupling (0.3) detected 12% at N=250 and 35% at N=1,000. The index at day t uses returns t−99..t−10 (10-day blind spot). COVID: vol peak Apr 6; index passed 0.70 May 6, peaked May 28. Fig. 3 detection floor (1.96+0.84)×√(252/376) = 2.29 Sharpe; SPY Sharpe 1.29; Lo (2002) added. | ea77e2e8 |

## Review round 1 (assistant acting as "professor", before a newsletter): verdict MAJOR REVISION (no 1–10 score given)

| Type | Content (exact numbers) | Source |
|---|---|---|
| Major 1 | The positive control used c=0.3, about 4× the real lagged coupling: 1-day lagged corr median 0.03, p95 0.08, max 0.16 (same-day median 0.14, p95 0.47). So "a genuine 3-day lag would have been found" is unsupported. | e0f5a1e2 |
| Major 2 | The ±1 lag cluster in Fig. 2 is built in by the method (tolerance ±1 plus τ=0 being dropped at oos_validation.py:310). −1 (58%) vs +1 (34%) unexplained. | e0f5a1e2 |
| Major 3 | §8 is wrongly linked to the 58.4% threshold. The data period is not stated. No multiple-testing correction (4,950 tests, ~248 false positives at p<0.05). "Nothing here is spurious" is too strong. A cross-sector baseline is needed. | e0f5a1e2 |
| Major 4–7 | The abstract contradicts the body: τ=5 at c=0.3 read 4, so 11 of 12, not "exactly"; 150 samples does as well as 250. The forecast overclaims: at h=22, HAR+VIX+TDS RMSE 0.3338 vs 0.3348; a partial r of 0.001 with n=994 only rules out effects above ~0.06. The event study was omitted. The "reproducible" claim is false: the Fig. 5 script was not committed; a rebuild gives 0.676/0.731 vs logged 0.667/0.723. The COVID dates were "derived", not predicted. | e0f5a1e2 |
| Minor | Leakage is ~3 months, not 2; "4–5 orders of magnitude"; noise SD shrinks slower than 1/√windows; Gaussian-noise caveat; survivorship; the Bashan 2012 "stressed system" claim needs a citation; the literature documents daily lead–lag (Lo & MacKinlay 1990; Hou 2007; Cohen & Frazzini 2008); reference numbering bug. | e0f5a1e2 |
| Strong | Look-ahead fix, minimum-detectable-Sharpe framing, HAR partial correlation as the decisive test, open reporting. | e0f5a1e2 |

## Results from the round-1 revision (pre-labeller fix)

| Type | Content (exact numbers) | Source |
|---|---|---|
| Known-lag positive control (realistic c) | Null N=880: mean 29.87, sd 11.92, thr95 49.12. τ=1: c=0.9 score 99.98, exact 1.00; c=0.6 93.75; c=0.3 45.80, exact 0.96, det 0.39–0.45; c=0.15 32.02, exact 0.48, det 0.07–0.11; c=0.10 30.21, det 0.04–0.05; c=0.05 28.21, det 0.03–0.04. τ=5: c=0.6 81.99 exact 1.00; c=0.3 33.04 exact 0.49; c ≤ 0.15 exact 0.00–0.04. Measured real lagged coupling: median 0.027, p95 0.077, max 0.164. | 83ebd341 |
| Sample budget | Single 30-sample window, τ=2: right \|lag\| 0.999 / 0.908 / 0.441 at c=0.9 / 0.6 / 0.3. Detection at N=250 (15 windows): c=0.6 0.94–0.97, c=0.3 0.11–0.17, c=0.1 0.02–0.05. At N=1000: c=0.3 0.34–0.41. | 83ebd341 |
| Bug found: leader/follower swap in §6 | Corrected direction_mom Sharpe +0.364 [−1.37, 1.69], p 0.046 (shuffle) / 0.142 (sign-flip); direction_tau −0.896; control −0.02 (was +0.30); break-even 14.7 bp (was 1.4); MDS 2.29. τ=0 was 96.2% of stable labels (9,171/9,530). §3: 1,247 pairs at p<0.05; 712 above 58.4%; within-sector 293/629 vs cross-sector 954/4,321. COVID window rule failed in 4/4 out-of-sample episodes (Bear2022, VolSpike2024, Volmageddon, Aug2011). | 7a956d4a, 413445d0 |

## Review round 2 (fresh professor agent): MAJOR REVISION; planner check NOT APPROVED (9 fixes)

| Type | Content | Source |
|---|---|---|
| Major 1 | pyTDS `stable_label` is order-dependent and biases toward τ=−1 (symmetric τ gives −1/+1 = 29,745/21,438; tds(a,b) 207/121 vs tds(b,a) 134/198). An order-independent rerun gives Sharpe +0.39 [−1.32, 1.71], p 0.056/0.156. Led to the pyTDS 0.2.1 fix (prompt in 6d13d80c). | 922412e8, 6d13d80c, 70dadfa5 |
| Major 2–6 | The sign asymmetry is not "real" (overlapping signals; D splits 44/44 in test and 27/61 in train). Measured lagged coupling ≈ noise (iid median 0.024, p95 0.071, max 0.134). The "<0.15 threshold" contradicts the tables (50% power between c=0.3 and 0.6). §3 multiple testing gives 540 (BH) / 130 (Bonferroni). Energy: only 16 of 45 score 100%. Pearson flags 3,574 pairs vs 1,247. §7: volatility confound (Forbes & Rigobon 2002), event window 0–20 is blind, use Clark–West not DM. Reproducibility: fetcher end = today. | 922412e8 |

## Round 2 rerun results (pyTDS 0.2.1, pinned data) and round 3

| Type | Content | Source |
|---|---|---|
| Round-2 numbers | §3: 1,323 at p<0.05, 642 BH, 135 Bonferroni, 820 above 58.4%. §6: Sharpe −0.19 [−1.68, 1.17], p 0.23/0.27, control −0.83, break-even 5.2 bp, SPY 1.28. Walk-forward 50% detection at c≈0.43–0.51 (false-positive rate 0.09–0.12). Index tracks a rolling correlation (Spearman 0.909, same −22 lag). Clark–West lowest p 0.095. Partial r +0.0064 [−0.056, 0.069]. | 04456435, 340d5107, f94a96ff |
| Round 3 verdict | **Minor revision**; blockers are (1) "idiosyncratic" premise false (betas −0.10 to 2.34, median 0.79) and (5) reproducibility (scripts and paper untracked, `*.pkl` gitignored, pyTDS not pinned). Others: c≈0.03 is a noise floor (debiased RMS c ≈ 0.016); "any trailing window" claim contradicted for excess returns (+66 peak); coarse k-grid; §9 "genuinely promising" → "worth testing"; coupling strength, not sampling rate, is the binding constraint. No numeric score. | e91a73a1, f94a96ff |
| Open decisions at end | Full beta-residual rerun vs text-only fix; permission to commit; snapshot redistribution; which pyTDS tag to pin. | f94a96ff |
| Planned follow-ups | Beat the rolling-correlation baseline; explain the sign asymmetry (stock-level regression on size/liquidity); hourly regime test judged against intraday HAR. | a1942289, e91a73a1 |
