#!/usr/bin/env bash
# octopus09: seconds of exact BED queries, both border segments always realigned (impg-tpaedge3, 15d7f64) against only the ends the region cuts (impg-tpaedge4, ad6d792), 1 thread, one at a time.
# Usage: 13-time-cut.sh > time.cut.tsv (first 10 regions per size)
set -euo pipefail
R=/scratch/guarracino/tmp/impg-paper/hprc-index; O=$R/tpaoff
q() { local s=$(date +%s.%N) m; m=$(/moosefs/guarracino/tools/impg-$1/impg query -i $O/idx/after.t48.impg --alignment-list $O/lists/tpa.txt --sequence-list $R/lists/fa.txt -r $2 --no-merge -o bed -t 1 -v 0 | md5sum | cut -c1-32); echo "$(echo "$(date +%s.%N) - $s" | bc) $m"; }
echo -e "region_bp\tregion\tboth_ends_s\tcut_ends_s\tsame_output"
for z in 10000 100000 1000000 10000000; do awk -F'\t' -v z=$z '$2==z && n++<10{print $1, $3":"$4"-"$5}' $R/lists/regions.tsv | while read i r; do
  read a x < <(q tpaedge3 $r); read b y < <(q tpaedge4 $r); echo -e "$z\t$i\t$a\t$b\t$([ $x = $y ] && echo yes || echo NO)"; done; done
