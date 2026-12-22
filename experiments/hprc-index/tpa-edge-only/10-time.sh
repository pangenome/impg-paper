#!/usr/bin/env bash
# octopus09: wall seconds of exact BED queries, full CIGAR (impg-tpaoff) against border-only (impg-tpaedge3) against --approximate, 1 thread, one at a time.
# Usage: 10-time.sh SIZE N
set -euo pipefail
R=/scratch/guarracino/tmp/impg-paper/hprc-index; O=$R/tpaoff
q() { local s=$(date +%s.%N); /moosefs/guarracino/tools/impg-$1/impg query -i $O/idx/after.t48.impg --alignment-list $O/lists/tpa.txt "${@:3}" -r $2 --no-merge -o bed -t 1 -v 0 | md5sum | cut -c1-8 | tr '\n' ' '; echo "$(date +%s.%N) - $s" | bc | cut -c1-6 | tr '\n' '\t'; }
awk -F'\t' -v z=$1 '$2==z{print $1, $3":"$4"-"$5}' $R/lists/regions.tsv | head -$2 | while read i r; do
  echo -ne "$i\t"; q tpaoff $r --sequence-list $R/lists/fa.txt; q tpaedge3 $r --sequence-list $R/lists/fa.txt; q tpaedge3 $r --approximate; echo; done
