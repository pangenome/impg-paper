#!/usr/bin/env bash
# Can the filter of impg align keep more homologs near the chromosome ends without returning much more other sequence? (user, 2026-12-28)
# Unfiltered FastGA alignments of the 48 haplotypes (experiments/sub48/ty/02-raw.sh) -> sweepga with other settings, the filter that impg align calls (sweepga 81ee448, same filter files as 29655df of impg 323d957)
# -> index, query and refine with -d 25k on the 7,191 regions, scored with the programs of experiments/supp-correctness-cost. Choose on the odd chromosomes ("tuning"), report the even ones ("holdout").
# Usage: run.sh NAME...   (lambda01, NAME of SET below, writes $W/runs/paf.NAME.d25k and $W/summary.tsv)
set -euxo pipefail
source "$(dirname "$0")/../supp-correctness-cost/config.sh"
A=$W; W=$Y/ci-tmp/align-filter; X=$Y/ci-tmp/sweepga-tpa/target/release/sweepga; RAW=$W/raw.paf; P="$(cd "$(dirname "$0")/../supp-correctness-cost" && pwd)"
declare -A SET=([def]="" [n2]="--num-mappings 2:2" [n3]="--num-mappings 3:3" [n5]="--num-mappings 5:5" [n10]="--num-mappings 10:10" [many]="--num-mappings many:many"
  [m5k]="--scaffold-mass 5k" [m2k]="--scaffold-mass 2k" [n2m5k]="--num-mappings 2:2 --scaffold-mass 5k" [n3m5k]="--num-mappings 3:3 --scaffold-mass 5k" [n5m5k]="--num-mappings 5:5 --scaffold-mass 5k"
  [ani]="--scoring ani" [matches]="--scoring matches" [ov1]="--overlap 1.0" [n2ov1]="--num-mappings 2:2 --overlap 1.0"
  [q1]="--num-mappings 1:many" [t1]="--num-mappings many:1" [q1m5k]="--num-mappings 1:many --scaffold-mass 5k" [q2]="--num-mappings 2:many" [none]="--no-filter" [either]="")   # either: best on the query or on the target, the union of q1 and t1 (give it after both are filtered)
mkdir -p $W/{paf,index,runs,pieces,tables,logs}; ln -sfn $S/regions $W/regions; ln -sfn $A/copies $W/copies
[ -s $RAW ] || { cp /moosefs/guarracino/tmp/impg-paper/depth-check/fastga.unfiltered.paf $RAW.tmp; mv $RAW.tmp $RAW; }; [ "$(stat -c %s $RAW)" = 4693429584 ]
export IMPG X W RAW S; export B=$S/regions/regions.bed
one() { local n=$1; shift; local f=$W/paf/$n.paf O=$W/runs/paf.$n.d25k; [ ! -e $O.done ] || return 0
  if [ "$n" = none ]; then ln -sf $RAW $f; elif [ "$n" = either ]; then awk -F'\t' '{k = $1; for (i = 3; i < 13; i++) k = k FS $i} !s[k]++' $W/paf/q1.paf $W/paf/t1.paf > $f.tmp; mv $f.tmp $f
  elif [ ! -s $f ]; then local d="--scaffold-jump 50k --scaffold-filter many:many"; [[ "$*" == *num-mappings* ]] || d+=" --num-mappings 1:1"; [[ "$*" == *scaffold-mass* ]] || d+=" --scaffold-mass 10k"   # the settings of impg align, each option once
    $X $RAW $d "$@" -t 4 > $f.tmp 2> $W/logs/$n.filter; mv $f.tmp $f; fi
  mkdir -p $O; I="-a $f -i $W/index/$n.impg"; $IMPG index $I -f -t 4 -v 1 2> $W/logs/$n.index
  $IMPG query $I -b $B --no-merge -o bedpe -t 4 -v 1 > $W/pieces/paf.$n.bedpe 2> $O/p.err
  $IMPG query $I -b $B -d 25k -o bed -t 4 -v 1 > $O/q.bed 2> $O/q.err
  $IMPG refine $I -b $B -d 25k --max-extension 0 --pansn-mode haplotype --support-output $O/r0.sup -t 4 -v 1 > $O/r0.tsv 2> $O/r0.err
  echo 0 > $O.done; echo "[$(date '+%T %Z')] $n: $* $(wc -l < $f) alignments, $(stat -Lc %s $W/index/$n.impg) bytes of index" >&2; }; export -f one
for n in "$@"; do echo "$n${SET[$n]:+ ${SET[$n]}}"; done | taskset -c $CORES nice -n 10 xargs -P 8 -L 1 bash -euo pipefail -c 'one "$@"' _
ln -sfn paf.def.d25k $W/runs/paf.d25k; ln -sfn paf.def.d25k.done $W/runs/paf.d25k.done; ln -sfn paf.def.bedpe $W/pieces/paf.bedpe   # 05-place.py compares each setting with this name
py() { taskset -c $CORES nice -n 10 python3 -I "$@"; }; ALL=$(cd $W/runs; ls -d *.done | sed 's/\.done$//')
py $S/scripts/05-eval.py $W $SPECIES $W/tables/metrics.tsv $ALL 2> $W/logs/eval.log & py $P/05-place.py $S $W $SPECIES $W/tables/place.tsv "minimap2 asm20=$S/truth" 2> $W/logs/place.log & py $P/05-copies.py $S $W $W/tables/copies.tsv $ALL & wait %1; wait %2; wait %3
py "$(dirname "$0")/summary.py" $W > $W/summary.tsv; column -t -s$'\t' $W/summary.tsv
