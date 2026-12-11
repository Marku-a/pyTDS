# SPEC: NComm 2012 sleep-stage networks on the original cohort, published TDS vs aTDS

Pre-registered 2026-12-11, before any full-cohort run (only a 4-subject timing pilot with
10 surrogate draws was run to check that the code works; its numbers are not used).
Ronny Bartsch's request, mission 1: "check whether it reproduces the sleep-stage differences
of our Nature Comm. paper, and whether these differences become sharper or weaker compared
to the published parameters."

## Data

The cohort of Bashan et al. 2012 (Nat. Commun. 3:702) as prepared in the MSc project
(`01 repreduce NCOM/surrogate test/All_data_clean.mat`, built by `get_clean_data.m`):
35 subjects, 10 nodes at 1 Hz (HR, Resp, Chin, Leg, Eye; EEG delta, theta, alpha, sigma,
beta band power from one channel), one stage per second (W, LS, DS, REM; NA = excluded).
The paper used 36 subjects. Converted with `prepare_ncom.py` into a local cache
that never enters the repository. Results from this cohort stay outside GitHub until Asaf
decides otherwise. Known preparation caveat: `get_clean_data.m` dropped rows with
any NaN/zero value and joined the remaining rows, so a gap inside a night becomes a jump.

## Amendment 1 (2026-12-11, before any run on the original files): data source

Asaf supplied the original NComm 2012 files (`NCOMM-2012-data/<subject>.dat` and
`<subject>_sleepstages_conv.dat`). These are now the **primary data**, converted with
`prepare_ncom_raw.py`, which keeps the time axis intact: leading/trailing invalid seconds are
cut, the record starts on a 30-s epoch boundary, and interior invalid seconds (any NaN or 0,
the MSc rule) are only filled by interpolation so the FFT is defined; every window that
touches one is dropped from all stage scores (`analysis.py`, `valid` mask), for real pairs,
surrogates and rotations alike (for rotations, gaps in the rotated signal are not masked).
Subjects present in the original folder are used; the subject count is reported.

The full-cohort run on `All_data_clean.mat` (described above) had already been run once when
this amendment was written; its output was not opened. It becomes a secondary sensitivity
check (cleaned/spliced vs original time axis), reported after the primary run. Check on
the one original file in the MSc repo (M001602): the cleaned rows equal the original rows
30 s onwards exactly; the cleaned stage labels are shifted by 1 s.

## Settings (one parameter set per setting for the whole cohort; all via pyTDS on this branch)

| Name | Window / step / max lag / tolerance | Role |
|---|---|---|
| `published` | 60 / 30 / 30 / ±1 (Bashan et al. 2012) | baseline |
| `atds` | `adaptive_params(cohort, hypnograms, max_window=stage_window_cap)`: Bartlett window inside stage bouts, capped for stage networks; rhythm lag cap; rotation-calibrated tolerance | aTDS, primary |
| `atds_cap120` | as `atds`, window capped at 120 s | aTDS with Ronny's ~2 min limit, primary |
| `pub_caltol` | published window, rotation-calibrated tolerance | the aTDS part that helped on open cohorts, primary |
| `atds_tol1` | `atds` window, tolerance ±1 | ablation |
| `atds_cap300` | as `atds`, window capped at 300 s | comparison with the old 300-s run (ccr-e180a963) |
| `atds_nocap` | whole-night Bartlett, 10 % ceiling, tolerance ±1 | real scores only, to show the window problem |

Stability rule: **"any"** (pyTDS 0.3.0 default, Bashan et al. 2012; master b7f4950) for the
primary run. Secondary run: **"center"** (Bartsch/TDS.m), everything else identical.
Which rule counts as "published TDS" is Asaf's decision; both are reported, labelled.

Window-to-stage assignment: primary **center** (stage of the window's middle second, as the
MSc reproduction did). Secondary: **purity** (≥ 80 % of the window in one stage, as in
the open-cohort sleep_networks runs). A stage needs ≥ 3 windows in a subject.

## Part A: does published TDS reproduce the paper? (`published`, both rules)

Group-weighted scores as in the paper: per link and stage, %TDS = Σ stable windows /
Σ tested windows over subjects. A link exists if %TDS ≥ 7 % (paper's threshold; 5 % and
9 % as sensitivity). Checks, each reported as reproduced / not reproduced:

- R1 number of links: W and LS > REM > DS.
- R2 W and LS do not differ much (per-subject W−LS contrast, number of significant links, not significant at 0.05).
- R3 mean link strength (mean %TDS over the 45 links): W, LS > REM, DS.
- R4 the stage pattern is stronger in brain–organ and organ–organ links than in brain–brain links; the number of brain–brain links is about the same in all stages.
- R5 brain–brain strength highest in LS and DS, lowest in REM, W in between.
- R6 no HR links in DS at 7 %.

Per-subject checks of R1 and R3 use the stage-matched null (below): Wilcoxon signed-rank tests over subjects.

## Part B: sharper or weaker? (primary family)

Per subject and stage, metric **M1 = number of links significant against the stage-matched
null** (95th percentile of 200 cross-subject surrogate pairs per link and stage, each setting
against its own null; Bashan-style surrogates rebuilt on the first subject's hypnogram,
`pyTDS.stages.stage_matched_surrogate`). Raw %TDS is not comparable across settings (wider
tolerances raise it), so it is only a secondary metric (M2 = mean %TDS; M3 = mean excess
over the null mean).

Contrasts (paired over subjects that have ≥ 3 windows in both stages under every compared
setting): LS−DS, W−DS, REM−DS, LS−REM, W−REM. Effect size: paired Cohen d_z.
Gain of setting S = d_z(S) − d_z(published), 95 % percentile bootstrap over subjects
(5000 resamples, seed 0).

Primary family: 3 settings (`atds`, `atds_cap120`, `pub_caltol`) × 5 contrasts on M1 = 15
gains. A setting is called **sharper** (or **weaker**) on a contrast only if the
Bonferroni-adjusted interval (99.67 %, = 1 − 0.05/15) lies above (below) 0; a nominal 95 %
interval that excludes 0 is reported as "suggestive". Everything else in this SPEC is
secondary and described, not tested.

Secondary: the same for the rotation null (10 rotations per subject and link), for the
"center" rule, for purity assignment, for M2/M3, link classes (brain–brain, brain–organ,
organ–organ), leave-one-subject-out stage classification accuracy, and the number of links
whose contrast is significant after BH-FDR (`link_level`).

## Reporting

Every number names the setting, stability rule, assignment, branch and file. Settings with
fewer than 25 subjects in a contrast are flagged. Results are written to the project files
(not GitHub). Prior result for comparison (older aTDS, 300-s cap, other rules, ccr-e180a963
`paper/simple/atds_simple.tex`): no sharpening; W−DS significant-links gain −1.17.

## Amendment 2 (2026-12-11, after the first results): 120 s aTDS as the main comparison

At Asaf's request, after he had seen the first results: the main aTDS comparison is now aTDS with
`TDSParams(fs=1, max_window_seconds=120)` passed as `base` to `adaptive_params` (with hypnograms),
reported under the default "any" rule only. The 120 s limit comes from the open-cohort evidence
(Ronny only said that 11 min is too long). The primary family is this one setting × 5 contrasts
(Bonferroni level 99 %). Asaf also approved a 90 s limit as a sensitivity check. Because this choice
was made after the first results, these verdicts are not confirmatory; the 120 s cap was already a
primary setting in the original family (`atds_cap120`, identical parameters).

# Ronny's remaining requests (pre-registered 2026-12-11, before the runs below)

Same data, "any" rule, centre assignment, published parameters vs aTDS with a 120 s window limit,
as in mission 1. Each section of the report quotes Ronny's sentence and answers only that.

## Mission 2: "Please use stage-matched surrogates across subjects in addition to your rotation null."

No new run: the mission-1 run (`raw_any_mws.json`) computed both nulls for published and aTDS 120 s.
Report per stage: the null level (median over links of the 95th percentile) and the mean number of
significant links per subject under each null; and the five stage contrasts (d_z of significant links)
under each null. Question answered: do the two nulls give the same picture?

## Mission 3: "aTDS chose an 11-minute window. This is too long for stage-wise networks, so you will need an upper limit for the window size."

aTDS as in the brief (whole-night Bartlett factor, no hypnogram), with `TDSParams.max_window_seconds`
= 90, 120, 180, 300, 600 s and without a limit. Report per limit: window and tolerance chosen; number
of subjects with at least 3 windows in each stage; the five stage contrasts (d_z of significant links,
stage-matched null). Also the window aTDS chooses on the delta–sigma example with the 120 s limit.
Question answered: which limit keeps stage-wise networks possible and the stage differences intact?

## Mission 4: "the age dependence of the networks and the effect of sleep apnea"

The NComm files hold neither per-subject ages nor apnea events. Plan: the open PhysioNet cohorts
(Sleep-EDF for age, UCDDB and CinC 2018 for apnea), published vs aTDS 120 s, "any" rule; age: Spearman
correlation of significant links per stage with age; apnea: within-subject light-sleep windows with vs
without scored events, and between-subject correlation with AHI. Blocked at the time of writing:
physionet.org is not reachable from this environment.
