#!/bin/bash
cd /home/user/pyTDS/experiments/atds_review/rerun_v2/reader/prior/experiments/adaptive
L=/home/user/pyTDS/experiments/atds_review/rerun_v2/reader/logs
for e in E1 E1c E1d E2; do
  [ -f $L/synth_$e.done ] && continue
  s=$(date +%s); python exp_synthetic.py --exp $e > $L/synth_$e.log 2>&1 && echo $(( $(date +%s)-s )) > $L/synth_$e.done
done
