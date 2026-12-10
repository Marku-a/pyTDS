#!/bin/bash
# resumable: each step skipped if logs/<step>.done exists. outputs to results_new/
R=/home/user/pyTDS/experiments/atds_review/rerun_v2; W=$R/W; BD=$R/atds_brief/experiments; O=$R/atds_brief/results_new; L=$R/logs
cd $BD
step() { n=$1; shift; [ -f $L/$n.done ] && return; s=$(date +%s); "$@" >> $L/$n.log 2>&1 && { echo $(( $(date +%s)-s )) > $L/$n.done; } ; }
step theory python -I theory.py $W $O/theory.json
step tests python -I tests.py $W $O/tests.json 4 $BD
step tests2 python -I tests2.py $W $O/tests2.json 4 $BD
for t in T1 T2 T3 T4 T5 T6 T7 T8 T9; do step exp3_$t python -I exp3.py $W $BD $O/exp3.json $t; done
for t in U12 U8 U6 U7 U5 U4 U10 U9 U3 U11 U2m U2 U1; do step exp4_$t python -I exp4.py $W $BD $O/exp4.json $t; done
step exp5_V1 python -I exp5.py $W $BD $O/exp5_V1.json V1
step exp5_V2 python -I exp5.py $W $BD $O/exp5_V2.json V2
step exp6 python -I exp6.py $W $BD $O/exp6.json
touch $L/ALL.done
