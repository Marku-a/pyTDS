# NUMBER_MAP: old -> new (aTDS re-run with master `pyTDS.adaptive.adaptive_params`)

Old = `git show c7a0266:paper/figures/reader.json`; new = `rerun_v2/reader/reader.json`. Structure identical (689 leaf values, same key paths/order/list lengths, no type changes); **154 values changed**.
Index in paths: `groundtruth.effects[i]` rows are in the same order as the old file (see `reader.json`); `fields[i]` likewise.

## 1. Prose / in-page hard-coded text changes (reader.html)

| where in page | old | new | JSON source |
|---|---|---|---|
| 2.4 prose | with a 5-min cap the score at 1x is 90 % with chance about 5 % | 79 % with chance about 4 % | fields[17] sleep_eeg_delta_sigma adaptive: score 89.9 -> 78.5, null_mean 4.68 -> 3.95 (cap now the 120-s sleep limit) |
| 2.5 caption | 18 nights with all stages | 19 nights | groundtruth.effects[4..15].n 18 -> 19 |
| 2.7 bullet (HR-resp) | aTDS picked a 59-sample window | 61-sample | synthetic.R3_hr_resp[3..5].window 59 -> 61 |
| 2.7 bullet (HR-resp) | scores 32.5-75 % (aTDS) | 36.8-71.2 % | synthetic.R3_hr_resp[3..5].score 32.5/75.0/52.63 -> 36.84/71.21/50.0 |
| Scoreboard, synthetic 4-16x slower | 8x: 0.91 / 95 % | 0.89 / 95 % | E1 v2_calibrated.auc[3] 0.9137 -> 0.8888 (hit_rate[3] 0.95 unchanged) |
| Scoreboard, Rulkov delay 32 | 100 % vs 0 % | 60 % vs 0 % | E2 v2_calibrated.hit_rate[2] 1.0 -> 0.6 |
| Scoreboard, Sleep-EDF | 18 nights; LS>DS +1.30, REM>DS +0.72; W>DS -0.23 | 19 nights; +0.36, +0.44; -0.01 | groundtruth.effects[6,14,10].diff_vs_published |
| Scoreboard, Fantasia | d 1.54 vs 1.25 | d 1.18 vs 1.25 | groundtruth.effects[2].estimate 1.543 -> 1.177 |

Unchanged on purpose: all private-cohort numbers (Part 1, Appendix; `figdata.json`), Garmin numbers (3.2; GarminTDS repo, not a source of this page's JSON), parameters 60/30/+-1/61/5 %, 2.4 'Fixed TDS 75 % -> 27 %', 'aTDS 100 % at every rate', 'windows of 19-119 min', 2.6 false links 1/40 vs 4/40 (new 1/40 vs 4/40), ECG->pulse '-80 ms' (R2 identical), El Nino '1 month instead of about 3' (tau unchanged: -1 months), E1c worst case 1.00 vs 0.76, E1d on/off, Rulkov delay 16 '20 % vs 0 %'.

## 2. All changed values in reader.json (JSON path: old -> new)

| path | old | new |
|---|---|---|
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.auc[1]` | 0.9962 | 0.9925 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.auc[2]` | 0.97 | 0.9762 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.auc[3]` | 0.9137 | 0.8888 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.auc[4]` | 0.7863 | 0.685 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.hit_rate[4]` | 0.65 | 0.45 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.window[1]` | 126 | 125 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.window[2]` | 246 | 239 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.window[3]` | 492 | 486 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.window[4]` | 1066 | 1019 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.tolerance[2]` | 13 | 12 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.tolerance[3]` | 31 | 24 |
| `synthetic.E1_weak_coupling_vs_slowness.v2_calibrated.tolerance[4]` | 62 | 42 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.auc[0]` | 0.985 | 1.0 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.auc[1]` | 0.945 | 0.975 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.auc[2]` | 1.0 | 0.89 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.hit_rate[0]` | 0.0 | 0.1 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.hit_rate[2]` | 1.0 | 0.6 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.window[0]` | 263 | 190 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.window[1]` | 129 | 122 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.window[2]` | 128 | 115 |
| `synthetic.E2_rulkov_vs_delay.v2_calibrated.tolerance[0]` | 0 | 2 |
| `synthetic.E1d_on_off[1].balanced_acc_mean` | 0.9006 | 0.9044 |
| `synthetic.E1d_on_off[3].balanced_acc_mean` | 0.8743 | 0.8738 |
| `synthetic.R4_sampling_rate.v2_calibrated.tolerance[0]` | 73 | 55 |
| `synthetic.R4_sampling_rate.v2_calibrated.tolerance[1]` | 116 | 103 |
| `synthetic.R4_sampling_rate.v2_calibrated.tolerance[2]` | 269 | 180 |
| `synthetic.R4_sampling_rate.v2_calibrated.tolerance[3]` | 526 | 399 |
| `synthetic.R3_hr_resp[3].score` | 32.5 | 36.84 |
| `synthetic.R3_hr_resp[3].null_p95` | 17.5 | 13.16 |
| `synthetic.R3_hr_resp[3].window` | 59 | 61 |
| `synthetic.R3_hr_resp[3].tolerance` | 1 | 2 |
| `synthetic.R3_hr_resp[4].score` | 75.0 | 71.21 |
| `synthetic.R3_hr_resp[4].null_p95` | 11.76 | 9.242 |
| `synthetic.R3_hr_resp[4].window` | 59 | 61 |
| `synthetic.R3_hr_resp[4].tolerance` | 1 | 2 |
| `synthetic.R3_hr_resp[5].score` | 52.63 | 50.0 |
| `synthetic.R3_hr_resp[5].null_p95` | 21.05 | 22.22 |
| `synthetic.R3_hr_resp[5].window` | 59 | 61 |
| `synthetic.R3_hr_resp[5].tolerance` | 1 | 2 |
| `fields[1].score` | 55.0 | 100.0 |
| `fields[1].null95` | 25.0 | 50.0 |
| `fields[1].window_phys` | 4.35 min | 9.15 min |
| `fields[1].tolerance_phys` | 9 s | 45 s |
| `fields[3].null95` | 26.32 | 0.0 |
| `fields[3].tolerance_phys` | 10 months | 4 months |
| `fields[5].score` | 81.82 | 79.55 |
| `fields[5].null95` | 13.64 | 9.091 |
| `fields[5].tolerance_phys` | 2.96 days | 1.79 days |
| `fields[7].score` | 97.56 | 74.79 |
| `fields[7].null95` | 19.51 | 5.577 |
| `fields[7].window_phys` | 501 days | 91 days |
| `fields[7].tolerance_phys` | 24 days | 3 days |
| `fields[9].null95` | 26.32 | 21.05 |
| `fields[9].tolerance_phys` | 1.85 days | 1.02 days |
| `fields[11].null95` | 12.32 | 9.42 |
| `fields[11].tolerance_phys` | 1.58 days | 1.38 days |
| `fields[13].score` | 100.0 | 96.83 |
| `fields[13].null95` | 42.11 | 17.54 |
| `fields[13].window_phys` | 292 days | 91 days |
| `fields[15].score` | 94.34 | 92.45 |
| `fields[15].null95` | 18.87 | 15.09 |
| `fields[15].tolerance_phys` | 4 weeks | 3 weeks |
| `fields[17].score` | 89.9 | 78.51 |
| `fields[17].null95` | 10.13 | 7.028 |
| `fields[17].window_phys` | 5 min | 2 min |
| `fields[17].tolerance_phys` | 14 s | 5 s |
| `fields[19].score` | 78.95 | 42.11 |
| `fields[19].null95` | 21.05 | 0.0 |
| `fields[19].tolerance_phys` | 0.25 s | 0 |
| `groundtruth.effects[2].estimate` | 1.543 | 1.177 |
| `groundtruth.effects[2].ci_lo` | 0.9648 | 0.5481 |
| `groundtruth.effects[2].ci_hi` | 2.44 | 2.101 |
| `groundtruth.effects[2].diff_vs_published` | 0.2929 | -0.07301 |
| `groundtruth.effects[2].diff_ci_lo` | -0.3705 | -0.7533 |
| `groundtruth.effects[2].diff_ci_hi` | 1.07 | 0.7098 |
| `groundtruth.effects[4].estimate` | 2.668 | 2.546 |
| `groundtruth.effects[4].ci_lo` | 2.032 | 1.995 |
| `groundtruth.effects[4].ci_hi` | 4.312 | 3.911 |
| `groundtruth.effects[4].n` | 18.0 | 19.0 |
| `groundtruth.effects[5].estimate` | 2.782 | 2.615 |
| `groundtruth.effects[5].ci_lo` | 2.055 | 1.992 |
| `groundtruth.effects[5].ci_hi` | 4.704 | 4.103 |
| `groundtruth.effects[5].diff_vs_published` | 0.1148 | 0.06969 |
| `groundtruth.effects[5].diff_ci_lo` | -0.008205 | -0.04907 |
| `groundtruth.effects[5].diff_ci_hi` | 0.4587 | 0.321 |
| `groundtruth.effects[5].n` | 18.0 | 19.0 |
| `groundtruth.effects[6].estimate` | 3.972 | 2.907 |
| `groundtruth.effects[6].ci_lo` | 3.163 | 2.202 |
| `groundtruth.effects[6].ci_hi` | 5.992 | 4.752 |
| `groundtruth.effects[6].diff_vs_published` | 1.305 | 0.3614 |
| `groundtruth.effects[6].diff_ci_lo` | 0.5171 | 0.04583 |
| `groundtruth.effects[6].diff_ci_hi` | 2.504 | 1.083 |
| `groundtruth.effects[6].n` | 18.0 | 19.0 |
| `groundtruth.effects[7].estimate` | 3.636 | 2.784 |
| `groundtruth.effects[7].ci_lo` | 2.707 | 2.069 |
| `groundtruth.effects[7].ci_hi` | 5.827 | 4.7 |
| `groundtruth.effects[7].diff_vs_published` | 0.9688 | 0.2385 |
| `groundtruth.effects[7].diff_ci_lo` | 0.3455 | -0.05085 |
| `groundtruth.effects[7].diff_ci_hi` | 2.171 | 0.9863 |
| `groundtruth.effects[7].n` | 18.0 | 19.0 |
| `groundtruth.effects[8].estimate` | 1.402 | 1.438 |
| `groundtruth.effects[8].ci_lo` | 0.8464 | 0.8675 |
| `groundtruth.effects[8].ci_hi` | 2.834 | 2.812 |
| `groundtruth.effects[8].n` | 18.0 | 19.0 |
| `groundtruth.effects[9].estimate` | 1.467 | 1.496 |
| `groundtruth.effects[9].ci_lo` | 0.8907 | 0.9266 |
| `groundtruth.effects[9].ci_hi` | 2.985 | 2.946 |
| `groundtruth.effects[9].diff_vs_published` | 0.06517 | 0.05762 |
| `groundtruth.effects[9].diff_ci_lo` | -0.02817 | -0.04778 |
| `groundtruth.effects[9].diff_ci_hi` | 0.2146 | 0.1955 |
| `groundtruth.effects[9].n` | 18.0 | 19.0 |
| `groundtruth.effects[10].estimate` | 1.176 | 1.427 |
| `groundtruth.effects[10].ci_lo` | 0.7012 | 0.8576 |
| `groundtruth.effects[10].ci_hi` | 2.178 | 2.748 |
| `groundtruth.effects[10].diff_vs_published` | -0.2261 | -0.01165 |
| `groundtruth.effects[10].diff_ci_lo` | -1.067 | -0.2212 |
| `groundtruth.effects[10].diff_ci_hi` | 0.1504 | 0.1982 |
| `groundtruth.effects[10].n` | 18.0 | 19.0 |
| `groundtruth.effects[11].estimate` | 1.139 | 1.332 |
| `groundtruth.effects[11].ci_lo` | 0.6407 | 0.8063 |
| `groundtruth.effects[11].ci_hi` | 2.202 | 2.575 |
| `groundtruth.effects[11].diff_vs_published` | -0.2625 | -0.1063 |
| `groundtruth.effects[11].diff_ci_lo` | -1.019 | -0.4543 |
| `groundtruth.effects[11].diff_ci_hi` | 0.04446 | 0.04299 |
| `groundtruth.effects[11].n` | 18.0 | 19.0 |
| `groundtruth.effects[12].estimate` | 0.4068 | 0.3932 |
| `groundtruth.effects[12].ci_lo` | -0.02722 | -0.04227 |
| `groundtruth.effects[12].ci_hi` | 0.924 | 0.915 |
| `groundtruth.effects[12].n` | 18.0 | 19.0 |
| `groundtruth.effects[13].estimate` | 0.4919 | 0.4604 |
| `groundtruth.effects[13].ci_lo` | 0.05391 | 0.03119 |
| `groundtruth.effects[13].ci_hi` | 1.088 | 0.9945 |
| `groundtruth.effects[13].diff_vs_published` | 0.08509 | 0.06721 |
| `groundtruth.effects[13].diff_ci_lo` | 0.003187 | -0.0197 |
| `groundtruth.effects[13].diff_ci_hi` | 0.2057 | 0.1805 |
| `groundtruth.effects[13].n` | 18.0 | 19.0 |
| `groundtruth.effects[14].estimate` | 1.13 | 0.8283 |
| `groundtruth.effects[14].ci_lo` | 0.6464 | 0.4417 |
| `groundtruth.effects[14].ci_hi` | 2.134 | 1.407 |
| `groundtruth.effects[14].diff_vs_published` | 0.7232 | 0.435 |
| `groundtruth.effects[14].diff_ci_lo` | 0.3117 | 0.2367 |
| `groundtruth.effects[14].diff_ci_hi` | 1.494 | 0.7498 |
| `groundtruth.effects[14].n` | 18.0 | 19.0 |
| `groundtruth.effects[15].estimate` | 1.003 | 0.6857 |
| `groundtruth.effects[15].ci_lo` | 0.6019 | 0.2668 |
| `groundtruth.effects[15].ci_hi` | 1.703 | 1.259 |
| `groundtruth.effects[15].diff_vs_published` | 0.5967 | 0.2925 |
| `groundtruth.effects[15].diff_ci_lo` | 0.3385 | 0.1708 |
| `groundtruth.effects[15].diff_ci_hi` | 1.049 | 0.5315 |
| `groundtruth.effects[15].n` | 18.0 | 19.0 |
| `groundtruth.independent_samples[1].v2_window_s` | 300.0 | 120.0 |
| `groundtruth.independent_samples[1].n_eff_v2` | 0.7565 | 0.3026 |
| `groundtruth.independent_samples[2].v2_window_s` | 240.0 | 122.0 |
| `groundtruth.independent_samples[2].n_eff_v2` | 13.47 | 6.848 |

## 3. Claims needing wording change (NOT rewritten in reader.html; numbers are the new ones)

1. **2.6 Fantasia (direction flips).** Sentence: "aTDS separates young from elderly a little more (d 1.54 vs 1.25, gain not significant) ...". New: aTDS d = **1.18** [0.55, 2.10] vs TDS 1.25 [0.64, 2.08]; gain **-0.07** [-0.75, +0.71]. aTDS is now slightly *lower*, still not significant. Detection 40/40 for both, false links 1/40 vs 4/40 unchanged. (Only the scoreboard cell, whose verdict "tie" still holds, was updated to d 1.18.)
2. **2.2 Rulkov, delay 32.** "aTDS finds it every time" -> aTDS hit rate is now **60 %** (AUC 0.89, was 1.00); fixed TDS 0 %. aTDS still clearly better than fixed, but not "every time".
3. **2.2 Rulkov, delay 8 / Fig. 2.2 caption.** "At delay 8 no setting, not even the oracle, reported the exact delay" and "aTDS (orange) and the oracle (gray) have the same values and lie on top of each other" -> aTDS now reports the exact delay in **10 %** of trials at delay 8 (oracle 0 %), and at delay 32 aTDS 60 % vs oracle 100 %, so the curves no longer coincide in panel b. (Delay 16: aTDS 0 %, reports 18-20; "This is the one ground-truth test aTDS lost" still holds.)
3b. **2.1 / Part 2 verdict ("stays close to the oracle").** E1 at 16x: aTDS AUC 0.69 / hit 45 % (was 0.79 / 65 %) vs oracle 0.93 / 85 %; at 8x AUC 0.89 (was 0.91). Direction unchanged, but the gap to the oracle at 16x widened.
4. **2.5 Sleep-EDF ("aTDS made two of the three known differences much clearer ...; wake > deep slightly weaker").** New gains over TDS (sleep window limit 120 s, was 300 s): light>deep **+0.36** [+0.05, +1.08] (dz 2.91 vs 2.55; was +1.30), REM>deep **+0.44** [+0.24, +0.75] (dz 0.83 vs 0.39; TDS CI [-0.04, 0.92] still not significant, aTDS [0.44, 1.41] significant), wake>deep **-0.01** [-0.22, +0.20] (equal, no longer "slightly weaker"). "much clearer" is now true only for REM>deep; light>deep is a small, borderline-significant gain.
5. **3.1 verdict counts (hr-resp flips tie -> TDS) and FIELD_VERDICT.** "aTDS better in 4, tie or mixed in 4, worse in 1", Part 3 verdict "better or equal in 8 of 9 fields ... worse only on very short data (296 samples)", scoreboard "Nine fields: 4 better, 4 tie/mixed, 1 worse (296 samples)", and `FIELD_VERDICT.neurokit_hr_rsp = "tie"`. New: heart rate <-> breathing, score minus chance: TDS 59.1 vs aTDS **42.1** (aTDS 42.1 % with chance95 0, window 50.2 s, tolerance 0; was 78.9 / 21.1, tolerance 0.25 s), i.e. TDS clearly better. With that row relabelled "TDS better" the counts would read: aTDS better 4, tie/mixed 3, worse 2; "better or equal in 7 of 9", and "worse only on very short data" would no longer be true (also worse on HR-resp 4 Hz). The other 8 verdicts stay valid (score above chance, aTDS - TDS: gas furnace 50 vs 100 TDS; climate 68.4 vs 28.8; hydro hourly 70.5 vs 0.1; hydro daily 69.2 vs 56.5; energy 78.9 vs 8.8; Beijing 47.8 vs 3.8; Jena 79.3 vs 49.9; gasoline 77.4 vs 78.9; sleep EEG 71.5 vs 55.6).
6. **3.1 Jena temperature <-> humidity (control).** aTDS now has `calibration_failed = true` (window capped at 91 days, chance stability above 5 % even at tolerance 0; the figure tooltip shows "calibration warning"). Score 96.8 vs chance95 17.5, delay 0 correct; verdict "tie" kept, but the page says nothing about the warning.
7. **"5-min cap" (2.4 prose, Fig. 3.1 caption "Sleep EEG uses aTDS with the 5-min cap, as in Report 07").** The sleep-EEG limit is now 120 s (window 2 min, tolerance 5 s, was 5 min / 14 s). The label "5-min" is stale; the number in the 2.4 sentence was updated (79 %, chance 4 %).
8. **Fig. 3.1 aTDS values for several datasets** changed because of the new calibrated tolerance and the 91-day limits (e.g. hydrology daily window 501 -> 91 days; Jena 292 -> 91 days), see section 2. Nothing in the prose cites them.
9. **El Nino** "came out at 1 month instead of about 3": still true (tau -1 months), tolerance now 4 months (was 10), window unchanged.
