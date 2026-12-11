# SPEC — aTDS example re-runs on pyTDS v0.3.0 (pre-registered 2026-12-11, before any run)

Purpose: the numbers for Part 2 ("examples") and the simulation support for Part 1 of the new aTDS paper draft.
This re-runs the pre-registered aTDS review (`ccr-ad593f4c-l8ax8p:experiments/atds_review/`, SPEC v1.4) with
one change only: the stability rule.

## 1. What changes and what does not

- Code: pyTDS master `b7f4950` (v0.3.0), installed editable. Scripts copied unchanged from
  `ccr-ad593f4c-l8ax8p:experiments/atds_review/` except:
  - `ANCHOR = "any"` (v0.3.0 default, Bashan et al. 2012 rule) instead of `"end"`, for every variant;
  - `tds_score(lbl, p)` is passed its params (score denominator follows the rule; for `"any"` all windows);
  - paths (data cache outside the repo, results to `experiments/atds_v030/results/`).
- Variants, nulls, K, seeds, metrics, preprocessing, record selection: unchanged (review SPEC §1, §3).
- Field window limits: unchanged from review SPEC §2 (fixed there before any result). The paper states for each
  limit whether it rests on a published field convention (sleep 120 s: stage-bout length / Ronny Bartsch's
  request; Fantasia 300 s: Task Force 1996 short-term HRV; CVES 300 s: Claassen et al. 2016 TFA) or only on a
  field argument without a citation (beat-level 60 s, treadmill 180 s, season 91 d). Where the review SPEC set
  no limit (climate, gas furnace, WTI, synthetic) none is used. `atds_nolimit` is always reported next to it.

## 2. Blocks to run

| Block | Script | Notes |
|---|---|---|
| Synthetic S1–S6 | `synthetic.py --jobs 4` | S6 = benchmark both anchors |
| Synthetic S7–S11 | `synthetic_extra.py --jobs 4` | |
| Synthetic S12 | `synthetic_s12.py --jobs 4` | |
| Fields (8) | `fields.py --jobs 4` | public data, cached outside repo |
| Physiology | `physio.py --datasets fantasia,cebs,ptt,treadmill`; `physio_extra.py --datasets gait,cves,prcp,apnea` | PhysioNet S3 mirror |
| Verdict | `verdict.py` | Holm over the datasets actually run |

Not run, stated in the draft: BIDMC (not on the S3 mirror; physionet.org is blocked from this environment);
open sleep cohorts Sleep-EDF / UCDDB stage networks / CinC 2018 (the sleep example is the original NComm 2012
cohort, run separately in `/mnt/project-files/ncom_mission1/`, "any" rule, aTDS with 120 s limit).

## 3. Reading rules (fixed now)

- aTDS "better" on a dataset only if the paired 95 % CI of (aTDS − published) excludes 0 and the Holm p < 0.05,
  and the point FPR of aTDS ≤ 0.05. Same rule against `rescaled` and `xcorr` to say whether the gain is specific to aTDS.
- Fields: right lag (within the expected range) and IAAFT p < 0.05.
- Sleep (NCom): as in `ncom_mission1/SPEC_ncom.md`.
- Every number in the draft names this branch, the results file and the stability rule (`"any"`).

## 4. Data rules

Raw data and caches stay in `/home/claude/data_atds/` (outside the repo). Only code and derived CSV/JSON are
committed. No NCOM-derived numbers in the repo (they stay in `/mnt/project-files/`).

## 5. Run record (added after the runs, 2026-12-11)

- All blocks of §2 ran on commit 42708e0 (pyTDS b7f4950 + these scripts), `"any"` rule. Commands as in §2;
  `physio.py` was restarted once after a transient download error (curl exit 52); no code change.
- BIDMC not run (not on the S3 mirror), as stated in §2.
- `verdict.py` ran over the 10 data sets present (Holm over 10, not 11).
