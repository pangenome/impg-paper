#!/usr/bin/env bash
# Every pair of sequences whose identity is more than 0.01 from ksw2 although we count every gap once, and every pair whose Jaccard similarity (exact runs
# of 20 bp) is more than 0.1 lower, alone in SPOA 4.1.6, which gives the alignments of the SPOA of impg without vector instructions.
# Then the pairs whose identity still differs, alone in SPOA with spoa.patch, and the pairs that lose shared sequence in stretches of 70%. Usage, on octopus02 after 21-spoa.sh: 25-alone-all.sh CPUS GB, or 25-alone-all.sh fixed CPUS GB for the second part
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/alone.all; if [ $1 != fixed ]; then rm -rf $O; mkdir -p $O; log "start on $(hostname)"
timed alone_all_list $PY $W/scripts/25-alone-all.py $W $L list > $O/jobs
timed alone_all_run $PY $W/scripts/sched.py $1 $2 < $O/jobs
timed alone_all_table $PY $W/scripts/25-alone-all.py $W $L table; else shift; fi
timed alone_fixed_list $PY $W/scripts/25-alone-all.py $W $L fixedlist > $O/fixed.jobs
timed alone_fixed_run $PY $W/scripts/sched.py $1 $2 < $O/fixed.jobs
timed alone_fixed_table $PY $W/scripts/25-alone-all.py $W $L fixedtable
timed alone_good_list $PY $W/scripts/25-alone-all.py $W $L goodlist > $O/good.jobs
timed alone_good_run $PY $W/scripts/sched.py $1 $2 < $O/good.jobs
timed alone_good_table $PY $W/scripts/25-alone-all.py $W $L goodtable; log done
