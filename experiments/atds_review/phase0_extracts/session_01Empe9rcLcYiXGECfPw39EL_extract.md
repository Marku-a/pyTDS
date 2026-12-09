# Extract: session_01Empe9rcLcYiXGECfPw39EL ("ATDS algorithm review summary")

Coverage: all 20 list_events pages read (has_more reached false), from session start on 2026-10-31 to the newest event, the message to the professor. Event uuids are given as 8-character prefixes. The referee was agent ab8def9d945b5f4d9, "Referee 1 (network physiology)". It gave verdicts in words; it never gave a numeric 1–10 score.

## Starting point (Oct 31)

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Summary of earlier work | A 60-s window holds 0.36 independent samples of EEG δ and 0.93 of heart rate. aTDS keeps the 4-of-5 rule. Earlier results restated: H5 inconclusive; H6 AUC 0.778 vs 0.736; Rulkov d=16 a loss; Sleep-EDF 2.67→3.97. Pre-send fixes needed: blanks in the paper (examples.json), the 43.6% claim (only stability_anchor="end"), circular vs linear cross-correlation (r=0.95). Tests: 67/67 passed on master. | 3ed92595 |
| User goal | "use TDS in different places… generically good for everything." Main claim reframed as "TDS you can use on any system without knowing the right settings". | 6773ab29, dec0d02f |
| Objection (user) | The nine-fields comparison is unfair because the pyTDS defaults were designed for medical data. The assistant agreed: Report 07 supports "found known couplings", not "better than fixed TDS". The fair comparisons are the Bashan cohort (AUC 0.778 vs 0.736) and Garmin (8 vs 4, p=0.29). Expert-chosen settings per field were never compared. | 3ae47b15, 9662cec5 |
| Method detail | In the nine fields, fixed TDS used TDSParams() = 60/30/30/±1 counted in samples (60 h for rivers, 60 months for El Niño, 15 s for HR). The aTDS rule asks for about 83 min for EEG δ. The automatic cap is 10% of the recording (electricity: 48 days requested, 27 days used). | 756a8585, 9662cec5 |

## One-pager brief: first version and rebuild

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Brief v0 (artifact Ji7ju8xZzQQTRVyRsDFyP8) | Fig 2: fixed 5.2% vs aTDS 88.2% on the same pair (true delay 20); τ₀ within ±2 in 28% vs 88% of windows. Fig 3: chance crosses 5% at ±14; real-pair score 86–90% at every tolerance. Fig 5 (ECG→PPG): with fixed ±1, chance rises from 7% to 42% as the sampling rate drops; with the calibrated tolerance it stays at 3–9%. | e193fb37, d26fe0b9 |
| User request | Remove references to earlier reports and runs; make the report objective, with theory graphs for each hyperparameter | e3ee54c5 |
| Rebuilt brief | Fig 1 score 5.2% vs 88.2%. Fixed 60 window AUC 0.78 / 0.47; aTDS windows 121→515, AUC 0.97 / 0.76. Lag: all 45 delays exact up to 160 (fixed only up to 20). Chance 1.8–6.3%. Overall r=1/2/4/8/16: fixed 1.00/0.89/0.36/0.34/0.45 vs aTDS 1.00/0.98/0.87/0.82/0.67. True delay found at r=8: 0% vs 60%. Fig 7 AUC 0.82–0.98. | 399836af, 102a5817 |
| User | "It needs to be that it's better". Results table moved to a Verdict section at the bottom. | e7bf9611, 20468e98, 3a1e1626 |
| Isolated tests | Calibrated tolerance AUC .87/.83/.67 vs .83/.78/.58; delay found 90/60/35% vs 65/55/15% | ba4d23ef |

## Review rounds

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Review R1 (verdict: "promising idea… not yet a result") | Nine major issues: (1) straw-man baseline (r=8 AUC 0.343 vs 0.825); (2) overstated verdict, no CIs; (3) tests too easy; (4) the choice of 30 is untested; (5) sleep stages; (6) circular-shift null vs cross-subject surrogates; (7) 5% is not a significance level; (8) mixed speeds (B_xy); (9) unsupported claims. Plus 8 minor points. | 8eb45aea |
| Fixes after R1 | Rescaled-by-hand baseline 60r/30r/±30r/±r; oracle grid of 7 windows × 13 tolerances = 91 settings on 20+20 training pairs; CIs | f60268e1 |
| Review R2 (verdict: "fit to show as an idea once N1–N5 corrected") | Status of M1–M9 checked; new issues N1–N8. N1: false-alarm rate exceeded 5% in 7 cases (EEG 10.1%, r=16 6.66%, …). Six required steps. | d6f216ae |
| aTDS v2.1 | Minimum window 61. Tolerance chosen so mean + 2 SE ≤ 5%, with rotations pooled over recordings. TOST (±0.05 AUC margin): equivalent at r=1–2, better at r=8, undecided at r=4 and 16. Nonstationary test 0.96 / 0.98 vs 0.71. Table 3: 77% of true links found. | 4b75ae77, 2d584ba6 |
| Review R3 | TOST intervals: r=1 [−0.009, +0.006]; r=2 [−0.029, −0.002]; r=8 [+0.007, +0.142]. r=16 AUC fell 0.722→0.645 (rescaled baseline 0.688). Best L/B grows with episode length: 45 / 60 / 120. B_xy: 339/±19 vs 939/±51. Conditional delay accuracy 100% vs 90/91/79%. New problems: the 61 constant; Rulkov +3 offset (19 / 35); 0 false links is built in (99 rotations); SE should be clustered. Required items 1–5. | e6c4704d |
| Design decision (user) | Minimum window 61 vs 20 debated; final choice is 61, plus an optional input d_max (longest plausible delay) giving window = max(61, 2·d_max+1). Window capped at 10% of T. | 6653e230, 76a0d815, 65a48aa4, 03763157, 96c541de, dee36559 |
| Review R4 (verdict: ready to show once fixed) | Rulkov AUC 1.00 vs 0.73 / 0.79. Table 3 with 999 rotations: true links 27/30 and 26/30; FDP 8.3% and 2.5%; raw p≤0.05 rates 2.7–5.8%. Common driver: indirect correlation 0.16. Error in Limits: 600 samples, not 1,200. d_max tested only with a correct value. Silent failure: 4.81% vs 4.37%. d_max test: AUC 0.56 → 1.00. | 381f0c49 |
| Review R5 (verdict: APPROVED as an idea) | Ten text edits: define the TDS score; p = (1+count)/1000; Benjamini–Hochberg FDR; intervals; describe the oracle as a practical upper bound (r=16 oracle 0.84); others. | e6165612, 99e13c98 |
| Brief checks | First check: "Not yet". Second check: APPROVED with edits. | 3b81870a, 586451b6 |

## Final brief and message to the professor

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Final brief | Artifact T2wbNs2czosxrEtzzbx3H3, about 1,900 words. Numbers: 5.2% vs 91.3%; 259/±129/±13; 16 of 50 delays with the wrong sign. | 83919974 |
| Saved | Branch claude/atds-algorithm-summary-dtc8ng, folder atds_brief/ | 95f1cfff |
| Message to professor | Drafted; the spelling "Ronny" still to be checked | 68ea1bfa |
| Animation | B≈7.9, L=237, lag ±118, chosen tolerance ±14 (chance 5.63% at ±15) | 618c6286 |

## Open questions for the professor

| Type | Content (exact numbers) | Source (event uuid) |
|---|---|---|
| Open questions | Is a calibrated tolerance alone worth recommending? Is the window cap acceptable as a user choice? Is one window per system wrong when signals are fast and slow? Can the apnea input signals be obtained? Is "≤5% chance stability" the right principle? The nine-fields test is the weakest evidence (single unplanned run, partly GitHub mirrors, approximate delays). | 3ed92595, dec0d02f |
