#!/usr/bin/env bash
# Smallest real-data cases: subgraphs of the y176 control graph (indel-concordance/subgfa.py) with S288C, BY4742 and one
# more path, povu-vcf base and fix (built by 03-fix-test.sh), LV=0 summary.
# Usage: 04-minimal.sh   (on lambda01); writes runs/minimal/, done-file runs/minimal/done
set -euxo pipefail
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs/y176/fix-graphs/control/impg.gfa
O=$P/runs/minimal; REF='S288C#0#chrV'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $O; rm -f $O/done $O/summary.tsv; log "start 04-minimal"
lv0() { grep -v '^#' "$1" | awk -F'\t' '{n++} $8 ~ /(^|;)LV=0(;|$)/ {z++; l = length($4); if (l > m) {m = l; p = $2; a = split($5, x, ",")}}
  END {printf "%d records\t%d LV=0\tlongest LV=0 REF %d bp at POS %d (end %d) with %d ALT\n", n, z, m, p, p + m - 1, a}'; }
for extra in none 'CLL#2#chrV_1' 'BAF#1#chrV_2' 'AIF#2#chrV' 'CLL#2#chrV_1 BAF#1#chrV_2 AIF#2#chrV'; do
  n=$(echo "$extra" | tr ' #' '_-'); printf '%s\n' "$REF" 'BY4742#0#chrV' > $O/$n.txt
  [ "$extra" = none ] || printf '%s\n' $extra >> $O/$n.txt
  python3 $P/src/subgfa.py $G $O/$n.txt $O/$n.gfa 2> $O/$n.subgfa.log
  for v in base fix; do
    log "$n $v"
    taskset -c 0-31 $P/target-driver-$v/release/povu-vcf $O/$n.gfa "$REF" > $O/$n.$v.vcf
    echo -e "S288C BY4742 + $extra\t$v\t$(lv0 $O/$n.$v.vcf)" >> $O/summary.tsv
  done
done
cat $O/summary.tsv >&2; log "end 04-minimal"; touch $O/done
