#!/usr/bin/env bash
# One SYNG setting on the yeast11 windows of window-offtarget c4a2e65: 129 S288C#0 100 kb tiles, 100 windows of 2 kb, 100 of 5 kb
# (-d 0, -t 1, 32 queries at a time, as run-scaffold-mass.sh). Usage: 01-yeast11.sh LABEL BINARY [impg query options...]
# Writes $W/y11/LABEL/<i>.{bed,err} and $W/y11/LABEL.done.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
lab=$1; bin=$2; shift 2
O=$W/y11/$lab; rm -f $O.done; mkdir -p $O
log "start y11 $lab: $bin $*, $(wc -l < $Y11W/queries.tsv) queries"
t0=$(date +%s.%N)
taskset -c $CORES xargs -P 32 -L 1 bash -c "/usr/bin/time -v $bin query -a $Y11/yeast11.syng -r \"\$1\" -o bed -d 0 --sequence-files $Y11/yeast11.fa -t 1 $* > $O/\$0.bed 2> $O/\$0.err" < $Y11W/queries.tsv
bad=$(grep -L 'Exit status: 0' $O/*.err | wc -l)
log "end y11 $lab: batch wall $(echo "$(date +%s.%N) - $t0" | bc) s, $(cat $O/*.bed | wc -l) rows, non-zero exits $bad"
test $bad = 0
echo 0 > $O.done
