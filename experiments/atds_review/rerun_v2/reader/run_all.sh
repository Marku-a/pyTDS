#!/bin/bash
# resumable: each step writes logs/<name>.done (wall seconds); re-run after a container restart
R=/home/user/pyTDS/experiments/atds_review/rerun_v2/reader; L=$R/logs
P=$R/prior/experiments/adaptive; G=$R/gt/experiments/adaptive_groundtruth; D=/home/user/data_atds
step() { local name=$1 dir=$2; shift 2; [ -f $L/$name.done ] && return 0
  local s=$(date +%s); (cd $dir && "$@") > $L/$name.log 2>&1 && echo $(( $(date +%s)-s )) > $L/$name.done || echo "FAIL $name" >> $L/failed; }
step gt_fantasia $G python fantasia.py --jobs 4 --data-dir $D/physio/fantasia
step gt_treadmill $G python treadmill.py --jobs 4 --data-dir $D/physio/treadmill
step gt_sleep_edf $G python sleep_edf.py --jobs 4 --data-dir $D/sleep_gt/sleepedf
step gt_bootstrap $G python bootstrap_effects.py
step gt_indep $G python independent_samples.py
step real_R2 $P python exp_real.py --exp R2
step real_R3 $P python exp_real.py --exp R3
step real_R4 $P python exp_real.py --exp R4
step fields $P python exp_fields.py
echo ALLDONE >> $L/failed.txt
